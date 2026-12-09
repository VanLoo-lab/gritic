import warnings
from collections.abc import Mapping
from numbers import Integral
from pathlib import Path

import numpy as np
import pandas as pd

from gritic import tableio, timingio, validation
from gritic.distributiontools import DEFAULT_TIMING_INTERVALS, get_interval_bounds
from gritic.route_inference import POSTERIOR_DRAW_COUNT
from gritic.tableschemas import (
    GAIN_DRAW_COLUMNS,
    GAIN_TIMING_KEY_COLUMNS,
    GAIN_TIMING_TABLE_COLUMNS,
    NODE_PHASING_LABELS,
    ROUTE_PARTICLES_REPRESENTATION,
    ROUTE_DRAW_COLUMNS,
    ROUTE_KEY_COLUMNS,
    ROUTE_TABLE_COLUMNS,
    SEGMENT_KEY_COLUMNS,
    SEGMENT_METADATA_COLUMNS,
    SUMMARY_COLUMNS,
    SUMMARY_VALUE_COLUMNS,
    TIMING_REPRESENTATION_COLUMN,
    TIMING_REPRESENTATIONS,
    UNIFORM_NO_GAIN_REPRESENTATION,
)
from gritic.timingio import get_timing_archive_paths, load_timing_archive

NON_PARSIMONY_PENALTY_COEFFICIENT = 2.7

_SEGMENT_CONSTANT_COLUMNS = SEGMENT_METADATA_COLUMNS + [
    TIMING_REPRESENTATION_COLUMN,
    'WGD_Timing',
    'WGD_Timing_CI_Low',
    'WGD_Timing_CI_High',
]


def _missing_columns(table, required_columns):
    return [column for column in required_columns if column not in table.columns]


def _require_columns(table, required_columns, table_name):
    missing_columns = _missing_columns(table, required_columns)
    if missing_columns:
        raise ValueError(
            f"The {table_name} is missing columns: "
            f"{', '.join(missing_columns)}"
        )


def _invalid_identifier(value):
    return pd.isna(value) or not str(value).strip()


def _validate_identifiers(table, columns, table_name):
    for column in columns:
        values = table[column].unique()
        if any(_invalid_identifier(value) for value in values):
            raise ValueError(
                f'{column} must be present for every {table_name} row'
            )
        if column in ('Sample_ID', 'Sample'):
            for value in values:
                validation.validate_sample_id(value)
        elif column in ('Segment_ID', 'Segment'):
            for value in values:
                validation.validate_segment_id(value)


def _format_keys(keys):
    return ', '.join(':'.join(map(str, key)) for key in keys)


def _validate_route_rows(route_table):
    _require_columns(route_table, ROUTE_KEY_COLUMNS, 'route table')
    _validate_identifiers(route_table, ROUTE_KEY_COLUMNS, 'route table')

    duplicate_routes = route_table.duplicated(
        subset=ROUTE_KEY_COLUMNS,
        keep=False,
    )
    if duplicate_routes.any():
        keys = (
            route_table.loc[duplicate_routes, ROUTE_KEY_COLUMNS]
            .drop_duplicates()
            .itertuples(index=False, name=None)
        )
        raise ValueError(
            'The route table must contain exactly one row per route; '
            f'duplicate routes: {_format_keys(keys)}'
        )


def add_penalized_probability(route_table):
    """Return a route table with normalized post-hoc route probabilities."""
    required_columns = ROUTE_KEY_COLUMNS + [
        'Average_N_Events',
        'Probability',
    ]
    _require_columns(route_table, required_columns, 'route table')
    _validate_route_rows(route_table)

    penalized_table = route_table.copy()
    penalized_table['Probability'] = pd.to_numeric(
        penalized_table['Probability'],
        errors='coerce',
    )
    penalized_table['Average_N_Events'] = pd.to_numeric(
        penalized_table['Average_N_Events'],
        errors='coerce',
    )
    penalized_table['Penalized_Probability'] = np.nan

    if (penalized_table['Probability'] < 0).any():
        raise ValueError('Route probabilities must be non-negative')
    if (penalized_table['Average_N_Events'] < 0).any():
        raise ValueError('Average_N_Events values must be non-negative')

    for _, segment_indexes in penalized_table.groupby(
        SEGMENT_KEY_COLUMNS,
        sort=False,
    ).groups.items():
        segment_indexes = list(segment_indexes)
        probabilities = penalized_table.loc[
            segment_indexes,
            'Probability',
        ].to_numpy(dtype=float)
        average_events = penalized_table.loc[
            segment_indexes,
            'Average_N_Events',
        ].to_numpy(dtype=float)

        valid_segment = (
            np.isfinite(probabilities).all()
            and np.isfinite(average_events).all()
            and probabilities.sum() > 0
        )
        if not valid_segment:
            penalized_table.loc[
                segment_indexes,
                'Penalized_Probability',
            ] = np.nan
            if 'Penalized_Probability_SE' in penalized_table.columns:
                penalized_table.loc[
                    segment_indexes,
                    'Penalized_Probability_SE',
                ] = np.nan
            continue

        with np.errstate(divide='ignore', over='ignore'):
            log_weights = (
                np.log(probabilities)
                - NON_PARSIMONY_PENALTY_COEFFICIENT * average_events
            )
        finite_weights = np.isfinite(log_weights)
        if not finite_weights.any():
            penalized_table.loc[
                segment_indexes,
                'Penalized_Probability',
            ] = np.nan
            if 'Penalized_Probability_SE' in penalized_table.columns:
                penalized_table.loc[
                    segment_indexes,
                    'Penalized_Probability_SE',
                ] = np.nan
            continue

        log_weights -= np.max(log_weights[finite_weights])
        weights = np.exp(log_weights)
        normalizer = weights.sum()
        if not np.isfinite(normalizer) or normalizer <= 0:
            penalized_table.loc[
                segment_indexes,
                'Penalized_Probability',
            ] = np.nan
            if 'Penalized_Probability_SE' in penalized_table.columns:
                penalized_table.loc[
                    segment_indexes,
                    'Penalized_Probability_SE',
                ] = np.nan
            continue
        penalized_table.loc[
            segment_indexes,
            'Penalized_Probability',
        ] = weights / normalizer

    return penalized_table


def _read_table(path, table_name):
    try:
        table = tableio.read_csv(
            path,
            sep='\t',
            dtype={
                'Sample_ID': str,
                'Segment_ID': str,
                'Sample': str,
                'Segment': str,
                'Route': str,
                'Inference_Route': str,
                'Chromosome': str,
            },
            keep_default_na=False,
        )
    except pd.errors.EmptyDataError as error:
        raise ValueError(f'The {table_name} has no header') from error
    return table


def _validate_route_table(route_table, sample_id):
    _require_columns(route_table, ROUTE_TABLE_COLUMNS, 'route table')
    _validate_route_rows(route_table)

    unexpected_sample_ids = sorted(
        set(route_table['Sample_ID']) - {sample_id}
    )
    if unexpected_sample_ids:
        raise ValueError(
            f'The route table for sample {sample_id} contains other '
            f"Sample_ID values: {', '.join(unexpected_sample_ids)}"
        )

    for probability_column in ('Probability', 'Penalized_Probability'):
        route_table[probability_column] = pd.to_numeric(
            route_table[probability_column],
            errors='coerce',
        )
    for se_column in ('Probability_SE', 'Penalized_Probability_SE'):
        raw_se = route_table[se_column]
        if pd.api.types.is_bool_dtype(raw_se.dtype) or (
            raw_se.dtype == object
            and any(isinstance(value, (bool, np.bool_)) for value in raw_se)
        ):
            raise ValueError('Route probability standard errors must be finite and non-negative')
        numeric_se = pd.to_numeric(raw_se, errors='coerce')
        if numeric_se.isna().any() or not np.isfinite(numeric_se).all() or (numeric_se < 0).any():
            raise ValueError('Route probability standard errors must be finite and non-negative')
        route_table[se_column] = numeric_se
    route_table['Average_N_Events'] = pd.to_numeric(
        route_table['Average_N_Events'],
        errors='coerce',
    )
    if (route_table[['Probability', 'Penalized_Probability']] < 0).any().any():
        raise ValueError('Route probabilities must be non-negative')
    if (route_table['Average_N_Events'] < 0).any():
        raise ValueError('Average_N_Events values must be non-negative')

    invalid_timing_representations = ~route_table[
        TIMING_REPRESENTATION_COLUMN
    ].isin(TIMING_REPRESENTATIONS)
    if invalid_timing_representations.any():
        invalid_values = sorted({
            '<missing/NaN>' if pd.isna(value) else repr(value)
            for value in route_table.loc[
                invalid_timing_representations,
                TIMING_REPRESENTATION_COLUMN,
            ]
        })
        permitted_values = ', '.join(repr(value) for value in TIMING_REPRESENTATIONS)
        raise ValueError(
            f'{TIMING_REPRESENTATION_COLUMN} must contain one of the exact, '
            f'case-sensitive values {permitted_values}; invalid value(s): '
            + ', '.join(invalid_values)
        )

    for segment_key, segment_table in route_table.groupby(
        SEGMENT_KEY_COLUMNS,
        sort=False,
    ):
        inconsistent_columns = [
            column
            for column in _SEGMENT_CONSTANT_COLUMNS
            if segment_table[column].nunique(dropna=False) != 1
        ]
        if inconsistent_columns:
            raise ValueError(
                'Route rows for segment '
                f'{segment_key[1]} have inconsistent segment metadata: '
                f"{', '.join(inconsistent_columns)}"
            )


def _validate_gain_timing_table(gain_timing_table, route_table, sample_id):
    _require_columns(
        gain_timing_table,
        GAIN_TIMING_TABLE_COLUMNS,
        'gain timing table',
    )
    if gain_timing_table.empty:
        return

    _validate_identifiers(
        gain_timing_table,
        [*GAIN_TIMING_KEY_COLUMNS, 'Inference_Route'],
        'gain timing table',
    )
    unexpected_sample_ids = sorted(
        set(gain_timing_table['Sample']) - {sample_id}
    )
    if unexpected_sample_ids:
        raise ValueError(
            f'The gain timing table for sample {sample_id} contains other '
            f"Sample values: {', '.join(unexpected_sample_ids)}"
        )

    invalid_node_phasing = ~gain_timing_table['Node_Phasing'].isin(
        NODE_PHASING_LABELS
    )
    if invalid_node_phasing.any():
        def describe_value(value):
            if pd.isna(value):
                return '<missing/NaN>'
            if isinstance(value, str) and not value.strip():
                return '<blank>'
            return repr(value)

        invalid_values = sorted({
            describe_value(value)
            for value in gain_timing_table.loc[
                invalid_node_phasing,
                'Node_Phasing',
            ]
        })
        raise ValueError(
            'The gain timing table Node_Phasing column must contain only '
            'the exact, case-sensitive values Major or Minor; invalid '
            f"value(s): {', '.join(invalid_values)}"
        )

    duplicate_nodes = gain_timing_table.duplicated(
        subset=GAIN_TIMING_KEY_COLUMNS,
        keep=False,
    )
    if duplicate_nodes.any():
        duplicate_table = gain_timing_table.loc[
            duplicate_nodes,
            GAIN_TIMING_KEY_COLUMNS,
        ].drop_duplicates()
        keys = duplicate_table.itertuples(index=False, name=None)
        raise ValueError(
            'The gain timing table must contain exactly one row per '
            f'route/node; duplicate rows: {_format_keys(keys)}'
        )

    route_keys = set(
        route_table[ROUTE_KEY_COLUMNS].itertuples(index=False, name=None)
    )
    timing_route_keys = set(
        gain_timing_table[GAIN_TIMING_KEY_COLUMNS[:3]].itertuples(
            index=False,
            name=None,
        )
    )
    unexpected_routes = sorted(timing_route_keys - route_keys, key=str)
    if unexpected_routes:
        raise ValueError(
            'The gain timing table contains routes absent from the route '
            f'table: {_format_keys(unexpected_routes)}'
        )

    if 'Inference_Route' in route_table.columns:
        route_inference = dict(
            zip(
                route_table[ROUTE_KEY_COLUMNS].itertuples(index=False, name=None),
                route_table['Inference_Route'],
                strict=True,
            )
        )
        mismatched = sorted({
            key
            for key, inference_route in zip(
                gain_timing_table[GAIN_TIMING_KEY_COLUMNS[:3]].itertuples(
                    index=False,
                    name=None,
                ),
                gain_timing_table['Inference_Route'],
                strict=True,
            )
            if route_inference[key] != inference_route
        }, key=str)
        if mismatched:
            raise ValueError(
                'The gain timing table Inference_Route disagrees with the route '
                f'table for: {_format_keys(mismatched)}'
            )

    uniform_segment_keys = set(
        route_table.loc[
            route_table[TIMING_REPRESENTATION_COLUMN].eq(
                UNIFORM_NO_GAIN_REPRESENTATION
            ),
            SEGMENT_KEY_COLUMNS,
        ].itertuples(index=False, name=None)
    )
    gain_segment_keys = set(
        gain_timing_table[['Sample', 'Segment']].itertuples(
            index=False,
            name=None,
        )
    )
    invalid_uniform_segments = sorted(
        uniform_segment_keys & gain_segment_keys,
        key=str,
    )
    if invalid_uniform_segments:
        raise ValueError(
            'Segments using the '
            f'{UNIFORM_NO_GAIN_REPRESENTATION} timing representation must '
            'not have gain timing rows: '
            + _format_keys(invalid_uniform_segments)
        )


def _validate_timing_array(array, segment_id, route, label, ndim):
    if not isinstance(array, np.ndarray):
        raise ValueError(
            f'Timing dictionary {label} for segment {segment_id}, route '
            f'{route} must be a numpy array'
        )
    if array.ndim != ndim:
        raise ValueError(
            f'Timing dictionary {label} for segment {segment_id}, route '
            f'{route} must be {ndim}-dimensional'
        )
    if array.shape[0] == 0:
        raise ValueError(
            f'Timing dictionary {label} for segment {segment_id}, route '
            f'{route} must not be empty'
        )
    if not np.issubdtype(array.dtype, np.number):
        raise ValueError(
            f'Timing dictionary {label} for segment {segment_id}, route '
            f'{route} must be numeric'
        )


def _validate_route_particle_entry(
    route_entry,
    route_row,
    route_timing_metadata,
    segment_id,
    route,
):
    if set(route_entry) != timingio.ROUTE_PARTICLE_ARCHIVE_FIELDS:
        missing = sorted(
            timingio.ROUTE_PARTICLE_ARCHIVE_FIELDS - set(route_entry)
        )
        unexpected = sorted(
            set(route_entry) - timingio.ROUTE_PARTICLE_ARCHIVE_FIELDS
        )
        details = []
        if missing:
            details.append('missing: ' + ', '.join(missing))
        if unexpected:
            details.append('unexpected: ' + ', '.join(unexpected))
        raise ValueError(
            f'Self-describing timing dictionary entry for segment '
            f'{segment_id}, route {route} has invalid fields ('
            + '; '.join(details)
            + ')'
        )

    timing = route_entry[timingio.ROUTE_PARTICLE_TIMING_KEY]
    wgd_timing = route_entry[timingio.ROUTE_PARTICLE_WGD_TIMING_KEY]
    mult = route_entry[timingio.ROUTE_PARTICLE_MULT_KEY]
    timing_node_ids = route_entry[
        timingio.ROUTE_PARTICLE_TIMING_NODE_ID_KEY
    ]
    _validate_timing_array(timing, segment_id, route, 'Timing', 2)
    _validate_timing_array(wgd_timing, segment_id, route, 'WGD_Timing', 1)
    _validate_timing_array(mult, segment_id, route, 'Mult', 2)
    if not isinstance(timing_node_ids, np.ndarray) or timing_node_ids.ndim != 1 or timing_node_ids.dtype.kind not in 'iu':
        raise ValueError('Timing_Node_ID must be a one-dimensional array of integer node identifiers')
    if np.unique(timing_node_ids).size != timing_node_ids.size:
        raise ValueError('Timing_Node_ID values must be unique within a route')
    if timing.shape[1] != timing_node_ids.size:
        raise ValueError(
            'Timing must have one column per Timing_Node_ID value'
        )
    if timing.shape[0] != wgd_timing.size or timing.shape[0] != mult.shape[0]:
        raise ValueError(
            f'Aligned Timing, WGD_Timing, and Mult arrays for segment '
            f'{segment_id}, route {route} must have the same row count'
        )
    metadata_nodes = set(route_timing_metadata['Node'])
    archive_nodes = set(timing_node_ids.tolist())
    missing_nodes = sorted(metadata_nodes - archive_nodes, key=str)
    unexpected_nodes = sorted(archive_nodes - metadata_nodes, key=str)
    if missing_nodes or unexpected_nodes:
        details = []
        if missing_nodes:
            details.append(
                f"missing: {', '.join(map(str, missing_nodes))}"
            )
        if unexpected_nodes:
            details.append(
                f"unexpected: {', '.join(map(str, unexpected_nodes))}"
            )
        raise ValueError(
            'Timing_Node_ID coverage does not match the gain timing table '
            f'for segment {segment_id}, route {route} '
            f"({'; '.join(details)})"
        )

    timingio.validate_timing_ranks(route_entry[timingio.ROUTE_PARTICLE_TIMING_RANK_KEY],
                                   route_entry[timingio.ROUTE_PARTICLE_WGD_RANK_KEY], timing, wgd_timing)
    for archive_key, table_column in (
        (timingio.ROUTE_PARTICLE_PROBABILITY_KEY, 'Probability'),
        (
            timingio.ROUTE_PARTICLE_PENALIZED_PROBABILITY_KEY,
            'Penalized_Probability',
        ),
    ):
        value = route_entry[archive_key]
        if (
            not isinstance(value, np.ndarray)
            or value.shape != (1,)
            or not np.issubdtype(value.dtype, np.floating)
            or not np.isfinite(value[0])
            or value[0] < 0
        ):
            raise ValueError(f'{archive_key} must be one finite float value')
        if not np.isclose(
            float(value[0]),
            float(route_row[table_column]),
            rtol=1e-12,
            atol=1e-15,
        ):
            raise ValueError(
                f'{archive_key} in the timing archive must match the route '
                'table'
            )

    scalar_integer_keys = (
        timingio.ROUTE_PARTICLE_TARGET_MAJOR_CN_KEY,
        timingio.ROUTE_PARTICLE_TARGET_MINOR_CN_KEY,
        timingio.ROUTE_PARTICLE_N_SUBCLONES_KEY,
        timingio.ROUTE_PARTICLE_TARGET_WGD_STATUS_KEY,
        timingio.ROUTE_PARTICLE_MODEL_MAJOR_CN_KEY,
        timingio.ROUTE_PARTICLE_MODEL_MINOR_CN_KEY,
        timingio.ROUTE_PARTICLE_MODEL_WGD_STATUS_KEY,
        timingio.ROUTE_PARTICLE_ARCHIVE_KIND_KEY,
    )
    for archive_key in scalar_integer_keys:
        value = route_entry[archive_key]
        if (
            not isinstance(value, np.ndarray)
            or value.shape != (1,)
            or not np.issubdtype(value.dtype, np.integer)
        ):
            raise ValueError(f'{archive_key} must be one integer value')

    interval_keys = (
        timingio.ROUTE_PARTICLE_INTERVAL_START_SOURCE_KEY,
        timingio.ROUTE_PARTICLE_INTERVAL_END_SOURCE_KEY,
        timingio.ROUTE_PARTICLE_INTERVAL_MULTIPLICITY_KEY,
        timingio.ROUTE_PARTICLE_INTERVAL_PHASING_KEY,
    )
    interval_count = None
    for archive_key in interval_keys:
        value = route_entry[archive_key]
        if (
            not isinstance(value, np.ndarray)
            or value.ndim != 1
            or not np.issubdtype(value.dtype, np.integer)
        ):
            raise ValueError(f'{archive_key} must be an integer vector')
        if interval_count is None:
            interval_count = value.size
        elif value.size != interval_count:
            raise ValueError(
                'Every interval descriptor must contain the same number of '
                'values'
            )
    if interval_count == 0:
        raise ValueError('A gained route must describe at least one interval')

    max_source = timingio.TIMING_SOURCE_COLUMN_OFFSET + timing.shape[1] - 1
    for archive_key in (
        timingio.ROUTE_PARTICLE_INTERVAL_START_SOURCE_KEY,
        timingio.ROUTE_PARTICLE_INTERVAL_END_SOURCE_KEY,
    ):
        sources = route_entry[archive_key]
        if np.any(sources < 0) or np.any(sources > max_source):
            raise ValueError(f'{archive_key} contains an unknown timing source')
    if np.any(
        route_entry[timingio.ROUTE_PARTICLE_INTERVAL_MULTIPLICITY_KEY] <= 0
    ):
        raise ValueError('Interval_Multiplicity values must be positive')
    valid_phasing_bits = int(
        timingio.PHASING_BIT_NON_PHASED
        | timingio.PHASING_BIT_MAJOR
        | timingio.PHASING_BIT_MINOR
    )
    phasing_masks = route_entry[
        timingio.ROUTE_PARTICLE_INTERVAL_PHASING_KEY
    ]
    if np.any(phasing_masks <= 0) or np.any(phasing_masks > valid_phasing_bits):
        raise ValueError('Interval_Phasing contains an unknown phasing mask')

    offsets = route_entry[
        timingio.ROUTE_PARTICLE_STATE_COLUMN_OFFSETS_KEY
    ]
    state_columns = route_entry[timingio.ROUTE_PARTICLE_STATE_COLUMNS_KEY]
    if (
        not isinstance(offsets, np.ndarray)
        or offsets.shape != (4,)
        or not np.issubdtype(offsets.dtype, np.integer)
        or offsets[0] != 0
        or np.any(np.diff(offsets) < 0)
        or not isinstance(state_columns, np.ndarray)
        or state_columns.ndim != 1
        or not np.issubdtype(state_columns.dtype, np.integer)
        or offsets[-1] != state_columns.size
    ):
        raise ValueError(
            'State_Column_Offsets and State_Columns have invalid shapes or '
            'offsets'
        )
    if np.any(state_columns < 0) or np.any(state_columns >= mult.shape[1]):
        raise ValueError('State_Columns contains an unknown Mult column')


def _validate_segment_timing_dict(
    segment_route_table,
    segment_timing_table,
    timing_dict,
    segment_id,
):
    if not isinstance(timing_dict, Mapping):
        raise ValueError(
            f'Timing dictionary for segment {segment_id} must be a mapping'
        )

    expected_routes = set(segment_route_table['Route'])
    actual_routes = set(timing_dict)
    missing_routes = sorted(expected_routes - actual_routes, key=str)
    unexpected_routes = sorted(actual_routes - expected_routes, key=str)
    if missing_routes or unexpected_routes:
        details = []
        if missing_routes:
            details.append(f"missing: {', '.join(map(str, missing_routes))}")
        if unexpected_routes:
            details.append(
                f"unexpected: {', '.join(map(str, unexpected_routes))}"
            )
        raise ValueError(
            'Timing dictionary route coverage does not match the route '
            f"table for segment {segment_id} ({'; '.join(details)})"
        )

    for route in segment_route_table['Route']:
        route_entry = timing_dict[route]
        if not isinstance(route_entry, Mapping):
            raise ValueError(
                f'Timing dictionary entry for segment {segment_id}, route '
                f'{route} must be a mapping'
            )
        route_timing_metadata = segment_timing_table.loc[
            segment_timing_table['Route'] == route
        ]
        route_row = segment_route_table.loc[
            segment_route_table['Route'] == route
        ].iloc[0]
        _validate_route_particle_entry(
            route_entry,
            route_row,
            route_timing_metadata,
            segment_id,
            route,
        )


def _normalized_route_probabilities(
    segment_route_table,
    probability_column='Probability',
):
    probabilities = segment_route_table[probability_column].to_numpy(
        dtype=float,
    )
    normalizer = probabilities.sum()
    if (
        not np.isfinite(probabilities).all()
        or not np.isfinite(normalizer)
        or normalizer <= 0
    ):
        return None
    return probabilities / normalizer


def produce_timing_segment_tables(
    segment_route_table,
    segment_timing_table,
    timing_dict,
    segment_id,
    n_samples=POSTERIOR_DRAW_COUNT,
    probability_column='Probability',
    *,
    rng=None,
):
    """Draw routes once per posterior sample and timings jointly per route."""
    if rng is None:
        rng = np.random.default_rng()
    probabilities = _normalized_route_probabilities(
        segment_route_table,
        probability_column,
    )
    if probabilities is None:
        return None, None
    _validate_segment_timing_dict(
        segment_route_table,
        segment_timing_table,
        timing_dict,
        segment_id,
    )
    archive_probability_key = {
        'Probability': timingio.ROUTE_PARTICLE_PROBABILITY_KEY,
        'Penalized_Probability': (
            timingio.ROUTE_PARTICLE_PENALIZED_PROBABILITY_KEY
        ),
    }[probability_column]
    archive_probabilities = np.asarray([
        timing_dict[route][archive_probability_key][0]
        for route in segment_route_table['Route']
    ], dtype=np.float64)
    archive_probability_sum = archive_probabilities.sum()
    if (
        not np.all(np.isfinite(archive_probabilities))
        or np.any(archive_probabilities < 0)
        or not np.isfinite(archive_probability_sum)
        or archive_probability_sum <= 0
    ):
        raise ValueError(
            f'Timing archive {archive_probability_key} values must contain '
            'finite nonnegative mass'
        )
    probabilities = archive_probabilities / archive_probability_sum

    sampled_routes = rng.choice(
        segment_route_table['Route'].to_numpy(),
        size=n_samples,
        replace=True,
        p=probabilities,
    )
    segment_metadata = segment_route_table.iloc[0][
        SEGMENT_METADATA_COLUMNS
    ].to_dict()
    timing_metadata_by_route = {
        route: route_table.set_index('Node')['Node_Phasing'].to_dict()
        for route, route_table in segment_timing_table.groupby(
            'Route',
            sort=False,
        )
    }

    gain_draws = []
    route_draws = []
    for posterior_sample_index, route in enumerate(sampled_routes):
        route_entry = timing_dict[route]
        route_timing = route_entry[timingio.ROUTE_PARTICLE_TIMING_KEY]
        wgd_timing_store = route_entry[
            timingio.ROUTE_PARTICLE_WGD_TIMING_KEY
        ]
        timing_node_ids = route_entry[
            timingio.ROUTE_PARTICLE_TIMING_NODE_ID_KEY
        ]
        timing_sample_index = rng.integers(
            0,
            wgd_timing_store.size,
        )
        wgd_timing = wgd_timing_store[timing_sample_index]
        wgd_rank = route_entry[timingio.ROUTE_PARTICLE_WGD_RANK_KEY][timing_sample_index]
        gain_ranks = route_entry[timingio.ROUTE_PARTICLE_TIMING_RANK_KEY][timing_sample_index]

        route_draws.append({
            **segment_metadata,
            'Posterior_Sample_Index': posterior_sample_index,
            'Route': route,
            'WGD_Timing': wgd_timing,
            'WGD_Rank': wgd_rank,
        })

        node_phasing = timing_metadata_by_route.get(route, {})
        for gain_index, column in enumerate(np.argsort(gain_ranks), start=1):
            node = timing_node_ids[column]
            gain_draws.append({
                **segment_metadata,
                'Posterior_Sample_Index': posterior_sample_index,
                'Route': route,
                'Node': node,
                'Node_Phasing': node_phasing[node],
                'Gain_Timing': route_timing[timing_sample_index, column],
                'Gain_Rank': gain_ranks[column],
                'WGD_Timing': wgd_timing,
                'WGD_Rank': wgd_rank,
                'Gain_Index': gain_index,
            })

    return (
        pd.DataFrame(gain_draws, columns=GAIN_DRAW_COLUMNS),
        pd.DataFrame(route_draws, columns=ROUTE_DRAW_COLUMNS),
    )


def _segment_posterior_draws(
    route_table_path,
    timing_table_path,
    input_dir,
    sample_id: str,
    n_posterior_samples,
    apply_penalty,
    *,
    rng=None,
):
    """Read each particle archive once and yield its joint gain and route draws."""
    validation.validate_sample_id(sample_id)
    if rng is None:
        rng = np.random.default_rng()
    apply_penalty = validation.validate_boolean(apply_penalty, 'apply_penalty')
    n_posterior_samples = validation.validate_integer(
        n_posterior_samples, 'n_posterior_samples', minimum=1,
    )

    route_table = _read_table(route_table_path, 'route table')
    gain_timing_table = _read_table(
        timing_table_path,
        'gain timing table',
    )
    _validate_route_table(route_table, sample_id)
    _validate_gain_timing_table(gain_timing_table, route_table, sample_id)
    probability_column = (
        'Penalized_Probability' if apply_penalty else 'Probability'
    )

    timing_dict_dir = Path(input_dir) / f'{sample_id}_timing_dicts'
    for (_, segment_id), segment_route_table in route_table.groupby(
        SEGMENT_KEY_COLUMNS,
        sort=False,
    ):
        segment_timing_table = gain_timing_table.loc[
            (gain_timing_table['Sample'] == sample_id)
            & (gain_timing_table['Segment'] == segment_id)
        ]
        timing_representation = segment_route_table[
            TIMING_REPRESENTATION_COLUMN
        ].iloc[0]
        if timing_representation == UNIFORM_NO_GAIN_REPRESENTATION:
            if not segment_timing_table.empty:
                raise ValueError(
                    'Segments using the '
                    f'{UNIFORM_NO_GAIN_REPRESENTATION} timing '
                    'representation must not have gain timing rows: '
                    f'{sample_id}:{segment_id}'
                )
            continue
        if timing_representation != ROUTE_PARTICLES_REPRESENTATION:
            raise ValueError(
                f'Unsupported {TIMING_REPRESENTATION_COLUMN} '
                f'{timing_representation!r} for segment {segment_id}'
            )
        timing_archive_path, timing_manifest_path = get_timing_archive_paths(
            timing_dict_dir,
            segment_id,
        )
        missing_timing_paths = [
            path
            for path in (timing_archive_path, timing_manifest_path)
            if not path.is_file()
        ]
        if missing_timing_paths:
            raise FileNotFoundError(
                f'Incomplete timing archive pair for segment {segment_id}; '
                'missing: '
                + ', '.join(map(str, missing_timing_paths))
            )
        timing_dict = load_timing_archive(
            timing_archive_path,
            timing_manifest_path,
            expected_inference_routes=segment_route_table.set_index('Route')['Inference_Route'].to_dict(),
        )

        gain_frame, route_frame = produce_timing_segment_tables(
            segment_route_table,
            segment_timing_table,
            timing_dict,
            segment_id,
            n_samples=n_posterior_samples,
            probability_column=probability_column,
            rng=rng,
        )
        if gain_frame is None:
            warnings.warn(
                f'WARNING {segment_id} has invalid route probabilities; '
                'skipping in posterior.',
                stacklevel=2,
            )
            continue
        yield gain_frame, route_frame


def get_sample_posterior_tables(
    route_table_path,
    timing_table_path,
    input_dir,
    sample_id: str,
    n_posterior_samples: int = POSTERIOR_DRAW_COUNT,
    apply_penalty: bool = False,
    *,
    rng=None,
):
    """Return gain draws and the one-row-per-draw route ledger for the whole sample."""
    gain_frames = []
    route_frames = []
    for gains, routes in _segment_posterior_draws(
        route_table_path, timing_table_path, input_dir, sample_id,
        n_posterior_samples, apply_penalty, rng=rng,
    ):
        if not gains.empty:
            gain_frames.append(gains)
        route_frames.append(routes)

    if gain_frames:
        gain_draw_table = pd.concat(gain_frames, ignore_index=True)
        gain_draw_table = gain_draw_table.sort_values(
            by=SEGMENT_KEY_COLUMNS
            + ['Posterior_Sample_Index', 'Gain_Index'],
            kind='stable',
        ).reset_index(drop=True)
    else:
        gain_draw_table = pd.DataFrame(columns=GAIN_DRAW_COLUMNS)

    if route_frames:
        route_draw_table = pd.concat(route_frames, ignore_index=True)
        route_draw_table = route_draw_table.sort_values(
            by=SEGMENT_KEY_COLUMNS + ['Posterior_Sample_Index'],
            kind='stable',
        ).reset_index(drop=True)
    else:
        route_draw_table = pd.DataFrame(columns=ROUTE_DRAW_COLUMNS)

    return gain_draw_table, route_draw_table


def summarize_posterior_archives(
    route_table_path, timing_table_path, input_dir, sample_id, *, apply_penalty, rng, interval,
):
    """Summarize each segment before drawing the next to bound the memory used by draw tables."""
    summaries = []
    for gains, routes in _segment_posterior_draws(
        route_table_path, timing_table_path, input_dir, sample_id,
        POSTERIOR_DRAW_COUNT, apply_penalty, rng=rng,
    ):
        summary = get_sample_posterior_table_summary(gains, routes, interval=interval)
        if not summary.empty:
            summaries.append(summary)
    if not summaries:
        return pd.DataFrame(columns=SUMMARY_COLUMNS)
    return pd.concat(summaries, ignore_index=True).sort_values(
        SEGMENT_KEY_COLUMNS + ['Gain_Index'], ignore_index=True,
    )


def _validate_draw_tables(gain_draw_table, route_draw_table):
    _require_columns(gain_draw_table, GAIN_DRAW_COLUMNS, 'gain draw table')
    _require_columns(route_draw_table, ROUTE_DRAW_COLUMNS, 'route draw table')
    if route_draw_table.empty:
        if not gain_draw_table.empty:
            raise ValueError(
                'The gain draw table cannot contain rows when the route draw '
                'table is empty'
            )
        return

    draw_key_columns = SEGMENT_KEY_COLUMNS + ['Posterior_Sample_Index']
    _validate_identifiers(
        route_draw_table,
        SEGMENT_KEY_COLUMNS + ['Route'],
        'route draw table',
    )
    duplicate_draws = route_draw_table.duplicated(
        subset=draw_key_columns,
        keep=False,
    )
    if duplicate_draws.any():
        raise ValueError(
            'The route draw table must contain exactly one row per segment '
            'and Posterior_Sample_Index'
        )
    wgd_rank = route_draw_table['WGD_Rank']
    if (not pd.api.types.is_integer_dtype(wgd_rank) or wgd_rank.isna().any() or (wgd_rank < 0).any()
            or not np.array_equal(wgd_rank == 0, route_draw_table['WGD_Timing'].isna())):
        raise ValueError('WGD_Rank must be a nonnegative integer, zero only for an absent WGD')

    if gain_draw_table.empty:
        if (wgd_rank > 1).any():
            raise ValueError('WGD_Rank must be one when WGD is the only event in a draw')
        return

    invalid_gain_indexes = gain_draw_table['Gain_Index'].map(
        lambda value: (
            isinstance(value, (bool, np.bool_))
            or not isinstance(value, Integral)
            or value < 1
        )
    )
    if invalid_gain_indexes.any():
        raise ValueError('Gain_Index values must be positive integers')

    duplicate_gains = gain_draw_table.duplicated(
        subset=draw_key_columns + ['Gain_Index'],
        keep=False,
    )
    if duplicate_gains.any():
        raise ValueError(
            'The gain draw table must contain at most one row per segment, '
            'Posterior_Sample_Index, and Gain_Index'
        )

    _validate_identifiers(
        gain_draw_table,
        SEGMENT_KEY_COLUMNS + ['Route'],
        'gain draw table',
    )
    ledger = route_draw_table.set_index(draw_key_columns)[['Route', 'WGD_Rank', 'WGD_Timing']]
    gain_keys = pd.MultiIndex.from_frame(gain_draw_table[draw_key_columns])
    matching = ledger.reindex(gain_keys)
    if matching['Route'].isna().any():
        raise ValueError(
            'Every gain draw must reference a draw in the route draw table'
        )
    no_gain_draws = ~ledger.index.isin(gain_keys)
    if (ledger.loc[no_gain_draws, 'WGD_Rank'] > 1).any():
        raise ValueError('WGD_Rank must be one when WGD is the only event in a draw')
    if not np.array_equal(
        matching['Route'].to_numpy(),
        gain_draw_table['Route'].to_numpy(),
    ):
        raise ValueError(
            'Gain draw routes must match the corresponding route draw rows'
        )
    gain_rank = gain_draw_table['Gain_Rank']
    wgd_rank = gain_draw_table['WGD_Rank']
    if (not pd.api.types.is_integer_dtype(wgd_rank) or wgd_rank.isna().any()
            or not np.array_equal(wgd_rank, matching['WGD_Rank'])
            or not np.array_equal(gain_draw_table['WGD_Timing'], matching['WGD_Timing'], equal_nan=True)):
        raise ValueError('Gain draw WGD_Rank and WGD_Timing must match the corresponding route draw')
    gain_index = gain_draw_table['Gain_Index']
    after = (wgd_rank > 0) & (gain_index >= wgd_rank)
    if (not pd.api.types.is_integer_dtype(gain_rank) or gain_rank.isna().any()
            or not np.array_equal(gain_rank, gain_index + after)
            or (after & (gain_draw_table['Gain_Timing'] < gain_draw_table['WGD_Timing'])).any()
            or (~after & (gain_draw_table['Gain_Timing'] > gain_draw_table['WGD_Timing'])).any()):
        raise ValueError('Gain_Rank must agree with Gain_Index, WGD_Rank and the order of the event times')


def get_segment_posterior_table_summary(
    segment_gain_draw_table,
    segment_route_draw_table,
    interval=DEFAULT_TIMING_INTERVALS.posterior_summary,
):
    """Summarize one segment using every route draw as the denominator."""
    _validate_draw_tables(
        segment_gain_draw_table,
        segment_route_draw_table,
    )
    segment_keys = segment_route_draw_table[
        SEGMENT_KEY_COLUMNS
    ].drop_duplicates()
    if len(segment_keys) > 1:
        raise ValueError('Segment summary inputs must contain one segment')

    n_samples = len(segment_route_draw_table)
    summary_rows = []
    for gain_index, gain_index_table in segment_gain_draw_table.groupby(
        'Gain_Index',
        sort=True,
    ):
        gain_timings = gain_index_table['Gain_Timing'].to_numpy(dtype=float)
        timing_low_ci, timing_high_ci = get_interval_bounds(
            gain_timings,
            interval,
        )
        proportion = (
            gain_index_table['Posterior_Sample_Index'].nunique() / n_samples
        )

        wgd_timings = gain_index_table['WGD_Timing'].to_numpy(dtype=float)
        if np.isnan(wgd_timings).any():
            wgd_timing_median = np.nan
            wgd_timing_mean = np.nan
            wgd_timing_std = np.nan
            wgd_timing_low_ci = np.nan
            wgd_timing_high_ci = np.nan
            pre_wgd_probability = np.nan
            post_wgd_probability = np.nan
        else:
            wgd_timing_median = np.median(wgd_timings)
            wgd_timing_mean = np.mean(wgd_timings)
            wgd_timing_std = np.std(wgd_timings, ddof=0)
            wgd_timing_low_ci, wgd_timing_high_ci = get_interval_bounds(
                wgd_timings,
                interval,
            )
            pre_wgd_probability = (gain_index_table['Gain_Rank'] < gain_index_table['WGD_Rank']).mean()
            post_wgd_probability = 1 - pre_wgd_probability

        summary_rows.append({
            'Gain_Index': gain_index,
            'Proportion': proportion,
            'Timing_Median': np.median(gain_timings),
            'Timing_Mean': np.mean(gain_timings),
            'Timing_Std': np.std(gain_timings, ddof=0),
            'Timing_Low_CI': timing_low_ci,
            'Timing_High_CI': timing_high_ci,
            'Pre_WGD_Probability': pre_wgd_probability,
            'Post_WGD_Probability': post_wgd_probability,
            'WGD_Timing_Median': wgd_timing_median,
            'WGD_Timing_Mean': wgd_timing_mean,
            'WGD_Timing_Std': wgd_timing_std,
            'WGD_Timing_Low_CI': wgd_timing_low_ci,
            'WGD_Timing_High_CI': wgd_timing_high_ci,
        })
    return pd.DataFrame(summary_rows, columns=SUMMARY_VALUE_COLUMNS)


def get_sample_posterior_table_summary(
    gain_draw_table,
    route_draw_table,
    min_proportion_threshold=0.8,
    interval=DEFAULT_TIMING_INTERVALS.posterior_summary,
):
    """Summarize gain draws with route-ledger draw counts as denominators."""
    min_proportion_threshold = validation.validate_proportion(
        min_proportion_threshold, 'min_proportion_threshold',
    )
    _validate_draw_tables(gain_draw_table, route_draw_table)
    if route_draw_table.empty:
        return pd.DataFrame(columns=SUMMARY_COLUMNS)

    segment_metadata = route_draw_table[
        SEGMENT_METADATA_COLUMNS
    ].drop_duplicates()
    inconsistent_metadata = segment_metadata.duplicated(
        subset=SEGMENT_KEY_COLUMNS,
        keep=False,
    )
    if inconsistent_metadata.any():
        raise ValueError(
            'Route draw rows for a segment must have consistent metadata'
        )

    summary_frames = []
    for segment_key, segment_route_draw_table in route_draw_table.groupby(
        SEGMENT_KEY_COLUMNS,
        sort=False,
    ):
        segment_gain_draw_table = gain_draw_table.loc[
            (gain_draw_table['Sample_ID'] == segment_key[0])
            & (gain_draw_table['Segment_ID'] == segment_key[1])
        ]
        segment_summary = get_segment_posterior_table_summary(
            segment_gain_draw_table,
            segment_route_draw_table,
            interval=interval,
        )
        if segment_summary.empty:
            continue
        segment_summary['Sample_ID'] = segment_key[0]
        segment_summary['Segment_ID'] = segment_key[1]
        summary_frames.append(segment_summary)

    if not summary_frames:
        return pd.DataFrame(columns=SUMMARY_COLUMNS)

    summary_table = pd.concat(summary_frames, ignore_index=True)
    summary_table = pd.merge(
        segment_metadata,
        summary_table,
        on=SEGMENT_KEY_COLUMNS,
        how='inner',
        validate='one_to_many',
    )
    summary_table = summary_table.loc[
        summary_table['Proportion'] >= min_proportion_threshold
    ]
    return summary_table[SUMMARY_COLUMNS].reset_index(drop=True)
