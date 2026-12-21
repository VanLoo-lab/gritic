"""Mandatory per-gain SMC precision table for GRITIC and shared precision constants."""

from contextlib import contextmanager
import csv
import gzip
import io
import math
from numbers import Real
from pathlib import Path
import re
from typing import NamedTuple
import zlib

from gritic import validation
from gritic.tableio import gzip_or_plain, nonblank_lines, open_table_input
from gritic.tableschemas import (
    GRITIC_PRECISION_COLUMNS,
    GRITIC_PRECISION_METHOD,
    GRITIC_PRECISION_STATUSES,
    GRITIC_PRECISION_SUFFIX,
    NODE_PHASING_LABELS,
)


# At equal odds, a change of .075 nat changes either probability by .01875
# to first order. Use this probability scale across the posterior.
ROUTE_PROBABILITY_TARGET = .075 / 4
TIMING_TARGET = .008
DEFAULT_ESS_FRACTION = 0.8
ANCESTORS = 512
INITIAL_POPULATIONS = 4
MAX_POPULATIONS = 16
POSTERIOR_DRAW_COUNT = INITIAL_POPULATIONS * ANCESTORS
TAIL_PROB = .025

STATUS_MET, STATUS_UNMET, STATUS_UNDEFINED = GRITIC_PRECISION_STATUSES
_INTEGER_TEXT = re.compile(r'[0-9]+\Z')


def _integer(value, label, minimum):
    if type(value) is not int or value < minimum:
        raise ValueError(f'{label} must be an integer of at least {minimum}')
    return value


def _nonnegative_number(value, label):
    """A nonnegative SE as repr text, or literal NaN / Infinity."""
    if isinstance(value, str) and value in {'NaN', 'Infinity'}:
        return value
    if not isinstance(value, bool) and isinstance(value, Real):
        number = float(value)
        if math.isnan(number):
            return 'NaN'
        if math.isinf(number) and number > 0:
            return 'Infinity'
        if math.isfinite(number) and number >= 0:
            return repr(number)
    raise ValueError(f'{label} must be a nonnegative number or NaN/Infinity')


def _unit_probability(value, label):
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValueError(f'{label} must be a finite probability in [0, 1]')
    number = float(value)
    if not math.isfinite(number) or number < 0.0 or number > 1.0:
        raise ValueError(f'{label} must be a finite probability in [0, 1]')
    return number


def _positive_target(value, label):
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValueError(f'{label} must be a finite positive number')
    number = float(value)
    if not math.isfinite(number) or number <= 0.0:
        raise ValueError(f'{label} must be a finite positive number')
    return number


def _trimmed_identifier(value, label):
    if (not isinstance(value, str) or not value or value != value.strip()
            or any(ord(character) < 32 or ord(character) == 127 for character in value)):
        raise ValueError(f'{label} must be a nonempty trimmed identifier without control characters')
    return value


class GriticPrecisionRow(NamedTuple):
    sample_id: str
    segment: str
    route: str
    node: int
    node_phasing: str
    route_probability: float
    penalized_route_probability: float
    route_higher_probability_mass: float
    penalized_route_higher_probability_mass: float
    interval_se: float
    interval_se_target: float
    status: str
    populations: int
    draws: int
    method: str


def gritic_precision_status(interval_se, target):
    target = _positive_target(target, 'Interval_SE_Target')
    if isinstance(interval_se, bool) or not isinstance(interval_se, Real):
        raise ValueError('Interval_SE must be numeric')
    value = float(interval_se)
    if not math.isfinite(value):
        if math.isinf(value) and value < 0:
            raise ValueError('Interval_SE cannot be negative')
        return STATUS_UNDEFINED
    if value < 0.0:
        raise ValueError('Interval_SE cannot be negative')
    return STATUS_MET if value <= target else STATUS_UNMET


def higher_probability_masses(route_probabilities):
    """Normalized mass of all routes in a segment with strictly higher probability."""
    checked = {}
    for route_id, value in route_probabilities.items():
        checked[route_id] = _unit_probability(value, 'Route probability')
    total = math.fsum(checked.values())
    if total <= 0.0:
        return {route_id: 0.0 for route_id in checked}
    masses = {}
    values = list(checked.values())
    for route_id, probability in checked.items():
        higher = math.fsum(other for other in values if other > probability) / total
        masses[route_id] = min(1.0, max(0.0, float(higher)))
    return masses


def gritic_precision_rows(
    *,
    sample_id,
    segment_id,
    segment_route_table,
    output_routes,
    interval_se_target=TIMING_TARGET,
):
    """Build one self-describing precision row per independently fitted gain node."""
    validation.validate_sample_id(sample_id)
    validation.validate_segment_id(segment_id)
    target = _positive_target(interval_se_target, 'Interval_SE_Target')

    route_probs = dict(zip(
        segment_route_table['Route'],
        segment_route_table['Probability'],
        strict=True,
    ))
    penalized_probs = dict(zip(
        segment_route_table['Route'],
        segment_route_table['Penalized_Probability'],
        strict=True,
    ))
    higher_mass = higher_probability_masses(route_probs)
    penalized_higher_mass = higher_probability_masses(penalized_probs)

    rows = []
    seen = set()
    for route, _ in output_routes:
        if getattr(route, 'unphased_mirror_source', None) is not None:
            continue
        nodes = tuple(route.route_tree.timeable_nodes)
        if not nodes:
            continue
        route_id = _trimmed_identifier(route.short_id, 'Route')
        if route_id not in route_probs:
            raise ValueError(f'Route {route_id!r} for segment {segment_id!r} missing from segment route table')
        precision = getattr(route, 'smc_precision', None)
        if not isinstance(precision, dict):
            raise ValueError(f'Route {route_id!r} for segment {segment_id!r} lacks SMC precision diagnostics')
        populations = _integer(precision.get('populations'), 'populations', 2)
        ancestors = _integer(precision.get('ancestors'), 'ancestors', 1)
        draws = populations * ancestors
        prob = _unit_probability(route_probs[route_id], 'Route_Probability')
        pen_prob = _unit_probability(penalized_probs[route_id], 'Penalized_Route_Probability')
        mass = higher_mass[route_id]
        pen_mass = penalized_higher_mass[route_id]
        for node in nodes:
            node_id = _integer(int(node), 'Node', 0)
            key = (route_id, node_id)
            if key in seen:
                raise ValueError(f'Duplicate GRITIC precision key for segment {segment_id!r}: {route_id}:{node_id}')
            seen.add(key)
            phasing = route.route_tree.node_attributes[node]['Phasing']
            if phasing not in NODE_PHASING_LABELS:
                raise ValueError(f'Node_Phasing must be one of {NODE_PHASING_LABELS}, got {phasing!r}')
            se_text = _nonnegative_number(route.gain_interval_se[node], 'Interval_SE')
            status = gritic_precision_status(float(se_text), target)
            rows.append((
                sample_id,
                segment_id,
                route_id,
                node_id,
                phasing,
                repr(prob),
                repr(pen_prob),
                repr(mass),
                repr(pen_mass),
                se_text,
                repr(target),
                status,
                populations,
                draws,
                GRITIC_PRECISION_METHOD,
            ))
    return rows


@contextmanager
def open_gritic_precision_table(path):
    """Open a GRITIC precision TSV with its header and yield the writable file stream."""
    path = Path(path)
    with path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(GRITIC_PRECISION_COLUMNS)
        yield stream


def write_gritic_precision_rows(stream, rows):
    """Append validated GRITIC precision rows to an open precision table stream."""
    writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
    writer.writerows(rows)


def write_gritic_precision_table(path, rows):
    """Write a complete GRITIC precision TSV."""
    path = Path(path)
    with open_gritic_precision_table(path) as stream:
        write_gritic_precision_rows(stream, rows)
    return path


def _table_error(text):
    if text in ('NaN', 'Infinity'):
        return float(text)
    value = float(text)
    if not math.isfinite(value) or value < 0.0:
        raise ValueError('Interval_SE must be nonnegative and finite, or literal NaN/Infinity')
    return value


def _table_probability(text, label):
    try:
        value = float(text)
    except ValueError as error:
        raise ValueError(f'{label} must be a finite probability in [0, 1]') from error
    if not math.isfinite(value) or value < 0.0 or value > 1.0:
        raise ValueError(f'{label} must be a finite probability in [0, 1]')
    return value


def _parse_row(fields):
    if len(fields) != len(GRITIC_PRECISION_COLUMNS):
        raise ValueError('Wrong number of GRITIC precision fields')
    (
        sample_id,
        segment,
        route,
        node_text,
        phasing,
        prob_text,
        pen_prob_text,
        mass_text,
        pen_mass_text,
        se_text,
        target_text,
        status,
        populations_text,
        draws_text,
        method,
    ) = fields
    validation.validate_sample_id(sample_id)
    validation.validate_segment_id(segment)
    route = _trimmed_identifier(route, 'Route')
    if not _INTEGER_TEXT.fullmatch(node_text):
        raise ValueError('Node must be a nonnegative decimal integer')
    node = int(node_text)
    if phasing not in NODE_PHASING_LABELS:
        raise ValueError('Node_Phasing must be Major or Minor')
    prob = _table_probability(prob_text, 'Route_Probability')
    pen_prob = _table_probability(pen_prob_text, 'Penalized_Route_Probability')
    mass = _table_probability(mass_text, 'Route_Higher_Probability_Mass')
    pen_mass = _table_probability(pen_mass_text, 'Penalized_Route_Higher_Probability_Mass')
    interval_se = _table_error(se_text)
    target = _positive_target(float(target_text), 'Interval_SE_Target')
    if status not in GRITIC_PRECISION_STATUSES:
        raise ValueError('Invalid GRITIC precision status')
    if status != gritic_precision_status(interval_se, target):
        raise ValueError('Invalid GRITIC precision status for the recorded Interval_SE and Interval_SE_Target')
    if not (_INTEGER_TEXT.fullmatch(populations_text) and _INTEGER_TEXT.fullmatch(draws_text)):
        raise ValueError('Populations and Draws_Total must be decimal integers')
    populations = _integer(int(populations_text), 'Populations', 2)
    draws = _integer(int(draws_text), 'Draws_Total', 2)
    if method != GRITIC_PRECISION_METHOD:
        raise ValueError('Unsupported GRITIC precision method')
    return GriticPrecisionRow(
        sample_id,
        segment,
        route,
        node,
        phasing,
        prob,
        pen_prob,
        mass,
        pen_mass,
        interval_se,
        target,
        status,
        populations,
        draws,
        method,
    )


def read_gritic_precision_table(path, *, sample_id=None):
    """Read and validate a published GRITIC gain precision table (possibly empty)."""
    path = Path(path).expanduser()
    try:
        if sample_id is not None:
            validation.validate_sample_id(sample_id)
        with (
            open_table_input(path) as raw,
            gzip_or_plain(raw, gzip_file=path.suffix.lower() == '.gz') as stream,
            io.TextIOWrapper(stream, encoding='utf-8-sig', newline='') as handle,
        ):
            reader = csv.reader(nonblank_lines(handle, 'GRITIC precision table'), delimiter='\t', strict=True)
            if next(reader, []) != list(GRITIC_PRECISION_COLUMNS):
                raise ValueError('Invalid GRITIC precision table header')
            rows = [_parse_row(fields) for fields in reader]
        table_name = path.stem if path.suffix.lower() == '.gz' else path.name
        filename_sample = (
            table_name.removesuffix(GRITIC_PRECISION_SUFFIX)
            if table_name.endswith(GRITIC_PRECISION_SUFFIX)
            else None
        )
        if filename_sample is not None:
            validation.validate_sample_id(filename_sample)
        expected_sample = filename_sample if filename_sample is not None else (
            sample_id if sample_id is not None else (rows[0].sample_id if rows else None)
        )
        if sample_id is not None and expected_sample is not None and expected_sample != sample_id:
            raise ValueError('Precision Sample_ID differs from its filename or specimen')
        if expected_sample is not None and any(r.sample_id != expected_sample for r in rows):
            raise ValueError('Precision Sample_ID differs from its filename or specimen')
        if len({(r.sample_id, r.segment, r.route, r.node) for r in rows}) != len(rows):
            raise ValueError('Duplicate GRITIC precision key (Sample_ID, Segment, Route, Node)')
        if len({r.interval_se_target for r in rows}) > 1:
            raise ValueError('Inconsistent GRITIC Interval_SE_Target across rows')
        return rows
    except (ValueError, csv.Error, EOFError, gzip.BadGzipFile, zlib.error) as error:
        raise ValueError(f'{path}: {error}') from error
