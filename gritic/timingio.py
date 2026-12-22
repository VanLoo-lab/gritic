"""Safe, linear storage for GRITIC timing-array hierarchies."""

import hashlib
import hmac
import json
import os
from collections import Counter
from collections.abc import Mapping
from dataclasses import dataclass
from numbers import Integral
from pathlib import Path

import numpy as np

from gritic.priors import Priors
from gritic.tempfiles import make_temp_file
from gritic.validation import TIMING_MANIFEST_SUFFIX, validate_integer, validate_proportion, validate_segment_id


TIMING_ARCHIVE_FORMAT = 'gritic_timing_archive'
# Gained-route particle entries are self-describing. Keep these field and
# encoding constants in this dependency-light module so downstream
# consumers do not need to import GRITIC's inference or route-tree machinery.
TIMING_ARCHIVE_SUFFIX = '_timing_dict.npz'
WGD_TIMING_DRAWS_FILE = 'WGD_timing_draws.tsv'
WGD_TIMING_DRAWS_COLUMN = 'WGD_Timing'
_WGD_TIMES = ('WGD_Timing', 'WGD_Timing_CI_Low', 'WGD_Timing_CI_High')
_PRIOR_FIELDS = ('Gain_Timing_Prior', 'WGD_Timing_Prior', 'Subclonal_Mass_Prior', 'Subclone_Split_Prior')


def model_settings(min_alt, min_depth, min_mutations, priors=Priors(), *, purity):
    """Mandatory model provenance, also present when diagnostics are disabled."""
    return {
        'Purity': validate_proportion(purity, 'Purity', allow_zero=False),
        'Read_Likelihood': 'depth_conditional_binomial',
        **{key: getattr(priors, key.lower()) for key in _PRIOR_FIELDS},
        'Min_Alt': validate_integer(min_alt, 'Min_Alt'),
        'Min_Depth': validate_integer(min_depth, 'Min_Depth'),
        'Min_Mutations': validate_integer(min_mutations, 'Min_Mutations'),
    }


_WGD_CALL_FIELDS = frozenset((*_WGD_TIMES, *model_settings(0, 0, 0, purity=1), 'WGD_Status', 'Major_CN_Mode',
                              'Overlap_Proportion', 'Best_Overlap_Timing'))
_WGD_INTERVAL_FIELDS = {'WGD_Timing_CI_Width', 'WGD_Timing_CI_Method'}

# Finite route-particle timings within this absolute distance of the unit
# interval are numerical boundary noise.  GRITIC serialization and MUTIC
# ingestion canonicalize accepted values to [0, 1].
ROUTE_PARTICLE_TIMING_TOLERANCE = 1e-12

ROUTE_PARTICLE_PROBABILITY_KEY = 'Probability'
ROUTE_PARTICLE_PENALIZED_PROBABILITY_KEY = 'Penalized_Probability'
ROUTE_PARTICLE_TIMING_KEY = 'Timing'
ROUTE_PARTICLE_TIMING_RANK_KEY = 'Timing_Rank'
ROUTE_PARTICLE_WGD_RANK_KEY = 'WGD_Rank'
ROUTE_PARTICLE_TIMING_NODE_ID_KEY = 'Timing_Node_ID'
ROUTE_PARTICLE_WGD_TIMING_KEY = 'WGD_Timing'
ROUTE_PARTICLE_MULT_KEY = 'Mult'
ROUTE_PARTICLE_INTERVAL_START_SOURCE_KEY = 'Interval_Start_Source'
ROUTE_PARTICLE_INTERVAL_END_SOURCE_KEY = 'Interval_End_Source'
ROUTE_PARTICLE_INTERVAL_MULTIPLICITY_KEY = 'Interval_Multiplicity'
ROUTE_PARTICLE_INTERVAL_PHASING_KEY = 'Interval_Phasing'
ROUTE_PARTICLE_STATE_COLUMN_OFFSETS_KEY = 'State_Column_Offsets'
ROUTE_PARTICLE_STATE_COLUMNS_KEY = 'State_Columns'
ROUTE_PARTICLE_TARGET_MAJOR_CN_KEY = 'Target_Major_CN'
ROUTE_PARTICLE_TARGET_MINOR_CN_KEY = 'Target_Minor_CN'
ROUTE_PARTICLE_N_SUBCLONES_KEY = 'N_Subclones'
ROUTE_PARTICLE_TARGET_WGD_STATUS_KEY = 'Target_WGD_Status'
ROUTE_PARTICLE_MODEL_MAJOR_CN_KEY = 'Model_Major_CN'
ROUTE_PARTICLE_MODEL_MINOR_CN_KEY = 'Model_Minor_CN'
ROUTE_PARTICLE_MODEL_WGD_STATUS_KEY = 'Model_WGD_Status'
ROUTE_PARTICLE_ARCHIVE_KIND_KEY = 'Archive_Kind'

ROUTE_PARTICLE_ARCHIVE_FIELDS = frozenset({
    ROUTE_PARTICLE_PROBABILITY_KEY,
    ROUTE_PARTICLE_PENALIZED_PROBABILITY_KEY,
    ROUTE_PARTICLE_TIMING_KEY,
    ROUTE_PARTICLE_TIMING_RANK_KEY,
    ROUTE_PARTICLE_WGD_RANK_KEY,
    ROUTE_PARTICLE_TIMING_NODE_ID_KEY,
    ROUTE_PARTICLE_WGD_TIMING_KEY,
    ROUTE_PARTICLE_MULT_KEY,
    ROUTE_PARTICLE_INTERVAL_START_SOURCE_KEY,
    ROUTE_PARTICLE_INTERVAL_END_SOURCE_KEY,
    ROUTE_PARTICLE_INTERVAL_MULTIPLICITY_KEY,
    ROUTE_PARTICLE_INTERVAL_PHASING_KEY,
    ROUTE_PARTICLE_STATE_COLUMN_OFFSETS_KEY,
    ROUTE_PARTICLE_STATE_COLUMNS_KEY,
    ROUTE_PARTICLE_TARGET_MAJOR_CN_KEY,
    ROUTE_PARTICLE_TARGET_MINOR_CN_KEY,
    ROUTE_PARTICLE_N_SUBCLONES_KEY,
    ROUTE_PARTICLE_TARGET_WGD_STATUS_KEY,
    ROUTE_PARTICLE_MODEL_MAJOR_CN_KEY,
    ROUTE_PARTICLE_MODEL_MINOR_CN_KEY,
    ROUTE_PARTICLE_MODEL_WGD_STATUS_KEY,
    ROUTE_PARTICLE_ARCHIVE_KIND_KEY,
})

ROUTE_PARTICLE_ARCHIVE_KIND_SEGMENT = np.uint8(0)
ROUTE_PARTICLE_ARCHIVE_KIND_POOLED_WGD = np.uint8(1)


def validate_timing_ranks(timing_rank, wgd_rank, timing, wgd):
    """Check that each ranked history orders every modeled event exactly once by date."""
    if (not isinstance(timing_rank, np.ndarray) or timing_rank.dtype.kind not in 'iu'
            or timing_rank.shape != timing.shape or timing.ndim != 2
            or not isinstance(wgd_rank, np.ndarray) or wgd_rank.dtype.kind not in 'iu'
            or wgd_rank.shape != (len(timing),) or wgd.shape != wgd_rank.shape):
        raise ValueError('Timing_Rank and WGD_Rank must be integer arrays aligned with Timing and WGD_Timing')
    if not np.isfinite(timing).all() or np.isinf(wgd).any():
        raise ValueError('Timing_Rank and WGD_Rank require finite gain dates and finite or absent WGD dates')
    has_wgd = np.isfinite(wgd)
    n_events = timing.shape[1] + 1
    if np.any(wgd_rank[has_wgd] < 1) or np.any(wgd_rank[~has_wgd] != 0):
        raise ValueError('WGD_Rank must be positive for a WGD date and zero for an absent WGD')
    ranks = np.column_stack((timing_rank, np.where(has_wgd, wgd_rank, n_events)))
    order = np.argsort(ranks, axis=1)
    if not np.all(np.take_along_axis(ranks, order, axis=1) == np.arange(1, n_events + 1)):
        raise ValueError('Timing_Rank and WGD_Rank must order every modeled event exactly once')
    dates = np.column_stack((timing, np.where(has_wgd, wgd, np.inf)))
    ordered = np.take_along_axis(dates, order, axis=1)
    if np.any(ordered[:, 1:] < ordered[:, :-1]):
        raise ValueError('Timing_Rank and WGD_Rank disagree with the order of the event dates')


# Interval endpoint sources.  Values from TIMING_SOURCE_COLUMN_OFFSET onward
# select a column from the route's two-dimensional Timing array.
TIMING_SOURCE_ZERO = 0
TIMING_SOURCE_ONE = 1
TIMING_SOURCE_WGD = 2
TIMING_SOURCE_COLUMN_OFFSET = 3

# Interval_Phasing bit assignments and State_Column_Offsets ordering.
ROUTE_PARTICLE_PHASING_ORDER = ('non_phased', 'major', 'minor')
PHASING_BIT_NON_PHASED = np.uint8(1)
PHASING_BIT_MAJOR = np.uint8(2)
PHASING_BIT_MINOR = np.uint8(4)
ROUTE_PARTICLE_PHASING_BITS = {
    'non_phased': PHASING_BIT_NON_PHASED,
    'major': PHASING_BIT_MAJOR,
    'minor': PHASING_BIT_MINOR,
}

_MANIFEST_KEYS = {
    'format',
    'archive',
    'archive_sha256',
    'table_count',
    'hierarchy',
    'tables',
}
_TABLE_KEYS = {'index', 'archive_key', 'dtype', 'shape'}
_MAPPING_NODE_KEYS = {'type', 'entries'}
_TABLE_NODE_KEYS = {'type', 'table_index'}
_ENTRY_KEYS = {'key', 'value'}
_KEY_KEYS = {'type', 'value'}


@dataclass(frozen=True)
class UnphasedMirror:
    """One ordered route's weights and topology, referencing its fitted particles."""

    source_route: str
    source_timing_nodes: list[int]  # In this orientation's Timing_Node_ID order.
    fields: dict[str, np.ndarray]


def mirror_multiplicity_columns(copy_number, n_subclones):
    """Exchange the two allelic blocks, preserving unphased and subclonal columns."""
    columns = np.arange(3 * copy_number + n_subclones)
    return np.concatenate((columns[:copy_number], columns[2 * copy_number:3 * copy_number],
                           columns[copy_number:2 * copy_number], columns[3 * copy_number:]))


def get_timing_archive_paths(directory, segment_id):
    """Return the canonical NPZ and JSON paths for one logical timing object."""
    validate_segment_id(segment_id)
    directory = Path(directory)
    return (
        directory / f'{segment_id}{TIMING_ARCHIVE_SUFFIX}',
        directory / f'{segment_id}{TIMING_MANIFEST_SUFFIX}',
    )


def get_timing_manifest_path(archive_path):
    """Return the same-stem manifest path paired with an NPZ archive path."""
    archive_path = Path(archive_path)
    if archive_path.suffix != '.npz':
        raise ValueError('GRITIC timing archive path must end in .npz')
    return archive_path.with_suffix('.manifest.json')


def _encode_mapping_key(key):
    if isinstance(key, str):
        return {'type': 'string', 'value': key}
    if isinstance(key, Integral) and not isinstance(key, (bool, np.bool_)):
        return {'type': 'integer', 'value': int(key)}
    raise TypeError(
        'GRITIC timing hierarchy keys must be strings or non-boolean integers; '
        f'observed {type(key).__name__}'
    )


def _linearize_hierarchy(value, tables):
    if isinstance(value, UnphasedMirror):
        return {'type': 'unphased_mirror', 'source_route': value.source_route,
                'source_timing_nodes': value.source_timing_nodes,
                'fields': _linearize_hierarchy(value.fields, tables)}
    if isinstance(value, Mapping):
        entries = []
        for key, child in value.items():
            entries.append({
                'key': _encode_mapping_key(key),
                'value': _linearize_hierarchy(child, tables),
            })
        return {'type': 'mapping', 'entries': entries}

    if not isinstance(value, np.ndarray):
        raise TypeError(
            'GRITIC timing hierarchy leaves must be numpy arrays; observed '
            f'{type(value).__name__}'
        )
    if value.dtype.kind not in 'biufc' or value.dtype.fields is not None:
        raise TypeError(
            'GRITIC timing archives support only plain numeric arrays'
        )

    table_index = len(tables)
    tables.append(value)
    return {'type': 'table', 'table_index': table_index}


def _temporary_path(target_path):
    target_path = Path(target_path)
    descriptor, temporary_path = make_temp_file(
        dir=target_path.parent,
        prefix='.gritic-',
        suffix='.tmp',
    )
    os.close(descriptor)
    return temporary_path


def _validate_wgd_draws(values):
    values = np.asarray(values)
    if (values.dtype.kind != 'f' or values.ndim != 1 or not len(values)
            or not np.isfinite(values).all() or np.any((values < 0) | (values > 1))):
        raise ValueError(f'{WGD_TIMING_DRAWS_FILE} requires a nonempty vector '
                         'of finite floating-point posterior draws in [0, 1]')
    return values


def write_wgd_timing_draws(directory, values):
    """Save the equal-weight pooled SMC draws as a TSV, retaining order and multiplicities."""
    values = _validate_wgd_draws(values)
    path = Path(directory) / WGD_TIMING_DRAWS_FILE
    temporary = _temporary_path(path)
    try:
        with temporary.open('w', encoding='utf-8', newline='\n') as stream:
            stream.write(f'{WGD_TIMING_DRAWS_COLUMN}\n')
            stream.writelines(f'{float(value)!r}\n' for value in values)
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def load_wgd_timing_draws(directory):
    path = Path(directory) / WGD_TIMING_DRAWS_FILE
    with path.open('r', encoding='utf-8') as stream:
        try:
            header = stream.readline()
            if not header:
                raise ValueError('file is empty')
            if header.rstrip('\n') != WGD_TIMING_DRAWS_COLUMN:
                raise ValueError(f'expected a single {WGD_TIMING_DRAWS_COLUMN!r} header column')
            draws = []
            for line_number, line in enumerate(stream, start=2):
                if line == '\n':
                    raise ValueError(f'line {line_number}: blank line in table')
                text = line[:-1] if line.endswith('\n') else line
                if not text or '\t' in text or '_' in text or text != text.strip():
                    raise ValueError(f'line {line_number}: invalid draw value {text!r}')
                draws.append(float(text))
            return _validate_wgd_draws(np.asarray(draws, dtype=np.float64))
        except ValueError as error:
            raise ValueError(f'{path}: {error}') from error


def load_wgd_draws_and_median(directory, reported_median):
    """Load the full-precision pooled clock and verify the WGD calling report's median."""
    reported_median = validate_proportion(reported_median, 'calling-info WGD_Timing')
    draws = load_wgd_timing_draws(directory)
    # Both files preserve binary64 values. Use the producer's interpolation for even draw counts.
    median = float(np.quantile(draws, 0.5))
    if median != reported_median:
        raise ValueError(f'{Path(directory) / WGD_TIMING_DRAWS_FILE}: pooled WGD median {median!r} '
                         f'disagrees with calling-info WGD_Timing {reported_median!r}')
    return draws, median


def validate_wgd_calling_info(info):
    """Validate the positive or negative WGD call from one GRITIC sample."""
    from gritic.distributiontools import IntervalSpec

    if not isinstance(info, dict):
        raise ValueError('WGD calling-info JSON must contain an object')
    if 'WGD_Status' in info and type(info['WGD_Status']) is not bool:
        raise ValueError('WGD_Status must be a JSON boolean')
    positive = info.get('WGD_Status') is True
    required = _WGD_CALL_FIELDS | _WGD_INTERVAL_FIELDS if positive else _WGD_CALL_FIELDS
    if info.keys() != required:
        missing = sorted(required - info.keys())
        extra = sorted(info.keys() - required)
        raise ValueError(f'WGD calling-info does not match the required schema '
                         f'(missing keys: {missing}, unexpected keys: {extra})')

    priors = Priors(**{key.lower(): info[key] for key in _PRIOR_FIELDS})
    expected = model_settings(info['Min_Alt'], info['Min_Depth'], info['Min_Mutations'], priors,
                              purity=info['Purity'])
    if info['Read_Likelihood'] != expected['Read_Likelihood']:
        raise ValueError('Unrecognized GRITIC read likelihood')
    validate_integer(info['Major_CN_Mode'], 'Major_CN_Mode', allow_none=True)
    for field in ('Overlap_Proportion', 'Best_Overlap_Timing'):
        if info[field] is not None:
            validate_proportion(info[field], field)
    if positive:
        for field in _WGD_TIMES:
            validate_proportion(info[field], field)
        if info['WGD_Timing_CI_Low'] > info['WGD_Timing_CI_High']:
            raise ValueError('WGD timing interval lower bound exceeds upper bound')
        IntervalSpec(info['WGD_Timing_CI_Width'], info['WGD_Timing_CI_Method'])
    elif any(info[field] is not None for field in _WGD_TIMES):
        raise ValueError('WGD timing must be null when WGD_Status is false')


def load_wgd_calling_info(path):
    """Read and validate a sample's WGD calling-info JSON file."""
    with Path(path).open(encoding='utf-8') as stream:
        try:
            info = json.load(stream)
            validate_wgd_calling_info(info)
        except ValueError as error:
            raise ValueError(f'{path}: {error}') from error
    return info


def _file_sha256(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as input_file:
        for chunk in iter(lambda: input_file.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def write_timing_archive(timing_hierarchy, directory, segment_id):
    """Write one compressed linear NPZ and its hierarchy manifest."""
    if not isinstance(timing_hierarchy, Mapping):
        raise TypeError('GRITIC timing hierarchy must be a mapping')

    archive_path, manifest_path = get_timing_archive_paths(
        directory,
        segment_id,
    )
    archive_path.parent.mkdir(parents=True, exist_ok=True)

    tables = []
    hierarchy = _linearize_hierarchy(timing_hierarchy, tables)
    table_metadata = []
    archive_tables = {}
    for table_index, table in enumerate(tables):
        archive_key = f'table_{table_index:06d}'
        archive_tables[archive_key] = table
        table_metadata.append({
            'index': table_index,
            'archive_key': archive_key,
            'dtype': table.dtype.str,
            'shape': [int(dimension) for dimension in table.shape],
        })

    temporary_archive = _temporary_path(archive_path)
    temporary_manifest = _temporary_path(manifest_path)
    try:
        with temporary_archive.open('wb') as archive_file:
            np.savez_compressed(archive_file, **archive_tables)

        manifest = {
            'format': TIMING_ARCHIVE_FORMAT,
            'archive': archive_path.name,
            'archive_sha256': _file_sha256(temporary_archive),
            'table_count': len(tables),
            'hierarchy': hierarchy,
            'tables': table_metadata,
        }
        with temporary_manifest.open('w', encoding='utf-8') as manifest_file:
            json.dump(
                manifest,
                manifest_file,
                ensure_ascii=False,
                allow_nan=False,
                indent=2,
            )
            manifest_file.write('\n')

        os.replace(temporary_archive, archive_path)
        os.replace(temporary_manifest, manifest_path)
    finally:
        temporary_archive.unlink(missing_ok=True)
        temporary_manifest.unlink(missing_ok=True)

    return archive_path, manifest_path


def _require_exact_keys(value, expected_keys, description):
    if not isinstance(value, dict):
        raise ValueError(f'{description} must be a JSON object')
    observed_keys = set(value)
    if observed_keys != expected_keys:
        missing = sorted(expected_keys - observed_keys)
        unexpected = sorted(observed_keys - expected_keys)
        details = []
        if missing:
            details.append('missing: ' + ', '.join(missing))
        if unexpected:
            details.append('unexpected: ' + ', '.join(unexpected))
        raise ValueError(
            f'{description} has invalid fields ({"; ".join(details)})'
        )


def _require_nonnegative_integer(value, description):
    if isinstance(value, bool) or not isinstance(value, int) or value < 0:
        raise ValueError(f'{description} must be a non-negative integer')
    return value


def _reject_duplicate_json_keys(pairs):
    value = {}
    for key, child in pairs:
        if key in value:
            raise ValueError(
                f'GRITIC timing manifest contains duplicate JSON key {key!r}'
            )
        value[key] = child
    return value


def _validate_table_metadata(manifest):
    table_count = _require_nonnegative_integer(
        manifest['table_count'],
        'GRITIC timing manifest table_count',
    )
    table_metadata = manifest['tables']
    if not isinstance(table_metadata, list):
        raise ValueError('GRITIC timing manifest tables must be a JSON array')
    if len(table_metadata) != table_count:
        raise ValueError(
            'GRITIC timing manifest table_count does not match tables length'
        )

    expected_archive_keys = []
    for expected_index, metadata in enumerate(table_metadata):
        _require_exact_keys(
            metadata,
            _TABLE_KEYS,
            f'GRITIC timing table metadata {expected_index}',
        )
        table_index = _require_nonnegative_integer(
            metadata['index'],
            f'GRITIC timing table metadata {expected_index} index',
        )
        if table_index != expected_index:
            raise ValueError(
                'GRITIC timing manifest table indexes must be consecutive and '
                'match their linear order'
            )

        expected_archive_key = f'table_{expected_index:06d}'
        if metadata['archive_key'] != expected_archive_key:
            raise ValueError(
                'GRITIC timing manifest archive keys must match linear table '
                f'order; expected {expected_archive_key!r}'
            )
        expected_archive_keys.append(expected_archive_key)

        try:
            dtype = np.dtype(metadata['dtype'])
        except (TypeError, ValueError) as error:
            raise ValueError(
                f'GRITIC timing table {expected_index} has an invalid dtype'
            ) from error
        if dtype.kind not in 'biufc' or dtype.fields is not None:
            raise ValueError(
                f'GRITIC timing table {expected_index} has an unsupported dtype'
            )

        shape = metadata['shape']
        if not isinstance(shape, list):
            raise ValueError(
                f'GRITIC timing table {expected_index} shape must be a JSON array'
            )
        for dimension in shape:
            _require_nonnegative_integer(
                dimension,
                f'GRITIC timing table {expected_index} shape dimension',
            )

    return table_metadata, expected_archive_keys


def _decode_mapping_key(encoded_key, description):
    _require_exact_keys(encoded_key, _KEY_KEYS, description)
    key_type = encoded_key['type']
    key_value = encoded_key['value']
    if key_type == 'string':
        if not isinstance(key_value, str):
            raise ValueError(f'{description} string value must be text')
        return key_value
    if key_type == 'integer':
        if isinstance(key_value, bool) or not isinstance(key_value, int):
            raise ValueError(f'{description} integer value must be an integer')
        return key_value
    raise ValueError(f'{description} has unsupported key type {key_type!r}')


def _restore_hierarchy(node, tables, used_indexes, description='hierarchy', *, route_entry=False):
    if not isinstance(node, dict):
        raise ValueError(f'GRITIC timing manifest {description} must be an object')
    node_type = node.get('type')
    if node_type == 'unphased_mirror':
        if not route_entry:
            raise ValueError('An unphased mirror must be a top-level route entry')
        _require_exact_keys(node, {'type', 'source_route', 'source_timing_nodes', 'fields'},
                            'GRITIC unphased mirror')
        if not isinstance(node['source_route'], str) or not node['source_route']:
            raise ValueError('An unphased mirror must name its source route')
        nodes = node['source_timing_nodes']
        if not isinstance(nodes, list) or any(type(n) is not int for n in nodes):
            raise ValueError('An unphased mirror must identify its source timing nodes')
        fields = _restore_hierarchy(node['fields'], tables, used_indexes, description + '.fields')
        return UnphasedMirror(node['source_route'], nodes, fields)
    if node_type == 'mapping':
        _require_exact_keys(
            node,
            _MAPPING_NODE_KEYS,
            f'GRITIC timing manifest {description}',
        )
        entries = node['entries']
        if not isinstance(entries, list):
            raise ValueError(
                f'GRITIC timing manifest {description} entries must be an array'
            )
        restored = {}
        for entry_index, entry in enumerate(entries):
            entry_description = f'{description}.entries[{entry_index}]'
            _require_exact_keys(
                entry,
                _ENTRY_KEYS,
                f'GRITIC timing manifest {entry_description}',
            )
            key = _decode_mapping_key(
                entry['key'],
                f'GRITIC timing manifest {entry_description}.key',
            )
            if key in restored:
                raise ValueError(
                    f'GRITIC timing manifest {description} has duplicate key '
                    f'{key!r}'
                )
            restored[key] = _restore_hierarchy(
                entry['value'],
                tables,
                used_indexes,
                f'{entry_description}.value',
                route_entry=description == 'hierarchy',
            )
        return restored

    if node_type == 'table':
        _require_exact_keys(
            node,
            _TABLE_NODE_KEYS,
            f'GRITIC timing manifest {description}',
        )
        table_index = _require_nonnegative_integer(
            node['table_index'],
            f'GRITIC timing manifest {description} table_index',
        )
        if table_index >= len(tables):
            raise ValueError(
                f'GRITIC timing manifest {description} references missing '
                f'table {table_index}'
            )
        if table_index in used_indexes:
            raise ValueError(
                f'GRITIC timing manifest references table {table_index} more '
                'than once'
            )
        used_indexes.add(table_index)
        return tables[table_index]

    raise ValueError(
        f'GRITIC timing manifest {description} has unsupported node type '
        f'{node_type!r}'
    )


def _interval_counts(fields, endpoints, masks):
    """Count route branches in a common timing-column and allele orientation."""
    starts, ends, multiplicities, phasing = (fields[key] for key in (
        ROUTE_PARTICLE_INTERVAL_START_SOURCE_KEY, ROUTE_PARTICLE_INTERVAL_END_SOURCE_KEY,
        ROUTE_PARTICLE_INTERVAL_MULTIPLICITY_KEY, ROUTE_PARTICLE_INTERVAL_PHASING_KEY))
    if (starts.ndim != 1 or any(a.shape != starts.shape or a.dtype.kind not in 'iu'
                                for a in (starts, ends, multiplicities, phasing))
            or any(np.any((a < 0) | (a >= len(endpoints))) for a in (starts, ends))
            or np.any((phasing < 0) | (phasing >= len(masks)))):
        raise ValueError('Invalid interval topology in unphased mirror or source')
    return Counter(zip(endpoints[starts], endpoints[ends], multiplicities, masks[phasing]))


def _resolve_unphased_mirrors(routes):
    # Resolve against full source entries only. A mirror cannot reference another mirror.
    resolved = {}
    mirror_sources = set()
    for key, mirror in routes.items():
        if not isinstance(mirror, UnphasedMirror):
            continue
        source = routes.get(mirror.source_route)
        if (not isinstance(source, dict) or source.keys() != ROUTE_PARTICLE_ARCHIVE_FIELDS
                or not all(isinstance(v, np.ndarray) for v in source.values())):
            raise ValueError(f'Unphased mirror {key!r} requires a fitted source route')
        if mirror.source_route in mirror_sources:
            raise ValueError(f'Fitted route {mirror.source_route!r} has multiple unphased mirrors')
        mirror_sources.add(mirror.source_route)
        expected = {ROUTE_PARTICLE_PROBABILITY_KEY, ROUTE_PARTICLE_PENALIZED_PROBABILITY_KEY,
                    ROUTE_PARTICLE_TIMING_NODE_ID_KEY, ROUTE_PARTICLE_INTERVAL_START_SOURCE_KEY,
                    ROUTE_PARTICLE_INTERVAL_END_SOURCE_KEY, ROUTE_PARTICLE_INTERVAL_MULTIPLICITY_KEY,
                    ROUTE_PARTICLE_INTERVAL_PHASING_KEY}
        if (not isinstance(mirror.fields, dict) or mirror.fields.keys() != expected
                or not all(isinstance(v, np.ndarray) for v in mirror.fields.values())):
            raise ValueError(f'Unphased mirror {key!r} has invalid orientation fields')
        major, minor, n_subclones = (source[field] for field in (
            ROUTE_PARTICLE_MODEL_MAJOR_CN_KEY, ROUTE_PARTICLE_MODEL_MINOR_CN_KEY,
            ROUTE_PARTICLE_N_SUBCLONES_KEY))
        if (any(a.shape != (1,) or a.dtype.kind not in 'iu' for a in (major, minor, n_subclones))
                or major[0] != minor[0] or major[0] <= 0 or n_subclones[0] < 0):
            raise ValueError(f'Unphased mirror {key!r} requires balanced copy number')
        cn, subclones = int(major[0]), int(n_subclones[0])
        source_nodes = source[ROUTE_PARTICLE_TIMING_NODE_ID_KEY]
        target_nodes = mirror.fields[ROUTE_PARTICLE_TIMING_NODE_ID_KEY]
        timing, mult = source[ROUTE_PARTICLE_TIMING_KEY], source[ROUTE_PARTICLE_MULT_KEY]
        if (source_nodes.ndim != 1 or source_nodes.dtype.kind not in 'iu'
                or target_nodes.shape != source_nodes.shape or target_nodes.dtype.kind not in 'iu'
                or len(np.unique(target_nodes)) != len(target_nodes)
                or len(np.unique(source_nodes)) != len(source_nodes)
                or sorted(mirror.source_timing_nodes) != sorted(source_nodes.tolist())
                or timing.ndim != 2 or timing.shape[1] != len(source_nodes)
                or mult.shape != (len(timing), 3 * cn + subclones)):
            raise ValueError(f'Unphased mirror {key!r} has invalid particle or node mapping')
        positions = {node: index for index, node in enumerate(source_nodes)}
        columns = np.asarray([positions[n] for n in mirror.source_timing_nodes], dtype=int)
        # Endpoints 0, 1, and WGD keep their fixed codes. Other endpoints refer
        # to this orientation's timing columns and must be mapped to the source.
        offset = TIMING_SOURCE_COLUMN_OFFSET
        source_endpoints = np.arange(offset + len(columns))
        mirror_endpoints = np.concatenate((source_endpoints[:offset], offset + columns))
        masks = np.arange(8)
        swapped_masks = ((masks & PHASING_BIT_NON_PHASED)
                         | ((masks & PHASING_BIT_MAJOR) << 1)
                         | ((masks & PHASING_BIT_MINOR) >> 1))
        if (_interval_counts(source, source_endpoints, masks)
                != _interval_counts(mirror.fields, mirror_endpoints, swapped_masks)):
            raise ValueError(f'Unphased mirror {key!r} interval topology disagrees with its source')
        ranks = source[ROUTE_PARTICLE_TIMING_RANK_KEY]
        validate_timing_ranks(ranks, source[ROUTE_PARTICLE_WGD_RANK_KEY], timing,
                              source[ROUTE_PARTICLE_WGD_TIMING_KEY])
        resolved[key] = {**source, **mirror.fields,
                         ROUTE_PARTICLE_TIMING_KEY: timing[:, columns],
                         ROUTE_PARTICLE_TIMING_RANK_KEY: ranks[:, columns],
                         ROUTE_PARTICLE_MULT_KEY: mult[:, mirror_multiplicity_columns(cn, subclones)]}
    routes.update(resolved)


def load_timing_archive(archive_path, manifest_path=None, *, expected_inference_routes=None):
    """Read the NPZ/JSON pair, optionally checking each ordered route's fit against its TSV."""
    archive_path = Path(archive_path)
    if manifest_path is None:
        manifest_path = get_timing_manifest_path(archive_path)
    else:
        manifest_path = Path(manifest_path)

    with manifest_path.open('r', encoding='utf-8') as manifest_file:
        manifest = json.load(
            manifest_file,
            object_pairs_hook=_reject_duplicate_json_keys,
        )
    _require_exact_keys(
        manifest,
        _MANIFEST_KEYS,
        'GRITIC timing manifest',
    )
    if manifest['format'] != TIMING_ARCHIVE_FORMAT:
        raise ValueError(
            f'Unsupported GRITIC timing archive format {manifest["format"]!r}'
        )
    if manifest['archive'] != archive_path.name:
        raise ValueError(
            'GRITIC timing manifest archive name does not match its NPZ pair'
        )
    archive_sha256 = manifest['archive_sha256']
    if (
        not isinstance(archive_sha256, str)
        or len(archive_sha256) != 64
        or any(character not in '0123456789abcdef' for character in archive_sha256)
    ):
        raise ValueError(
            'GRITIC timing manifest archive_sha256 must be a lowercase SHA-256'
        )
    if not hmac.compare_digest(_file_sha256(archive_path), archive_sha256):
        raise ValueError(
            'GRITIC timing NPZ SHA-256 does not match its JSON manifest'
        )

    table_metadata, expected_archive_keys = _validate_table_metadata(manifest)
    tables = []
    with np.load(archive_path, allow_pickle=False) as archive:
        if archive.files != expected_archive_keys:
            raise ValueError(
                'GRITIC timing NPZ entries do not match manifest linear order'
            )
        for table_index, metadata in enumerate(table_metadata):
            archive_key = metadata['archive_key']
            try:
                table = archive[archive_key]
            except ValueError as error:
                raise ValueError(
                    f'GRITIC timing table {table_index} cannot be loaded '
                    'without pickle'
                ) from error
            if table.dtype.str != metadata['dtype']:
                raise ValueError(
                    f'GRITIC timing table {table_index} dtype does not match '
                    'the manifest'
                )
            if list(table.shape) != metadata['shape']:
                raise ValueError(
                    f'GRITIC timing table {table_index} shape does not match '
                    'the manifest'
                )
            if table.dtype.kind not in 'biufc' or table.dtype.fields is not None:
                raise ValueError(
                    f'GRITIC timing table {table_index} has an unsupported dtype'
                )
            tables.append(table)

    used_indexes = set()
    timing_hierarchy = _restore_hierarchy(
        manifest['hierarchy'],
        tables,
        used_indexes,
    )
    if used_indexes != set(range(len(tables))):
        unused_indexes = sorted(set(range(len(tables))) - used_indexes)
        raise ValueError(
            'GRITIC timing manifest hierarchy does not reference every table; '
            f'unused: {unused_indexes}'
        )
    if not isinstance(timing_hierarchy, dict):
        raise ValueError('GRITIC timing manifest root must be a mapping')
    if expected_inference_routes is not None:
        recorded = {key: entry.source_route if isinstance(entry, UnphasedMirror) else key
                    for key, entry in timing_hierarchy.items()}
        if recorded != expected_inference_routes:
            raise ValueError(f'{manifest_path}: archive source routes disagree with the route table Inference_Route mapping')
    _resolve_unphased_mirrors(timing_hierarchy)
    return timing_hierarchy
