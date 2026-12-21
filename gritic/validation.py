"""Shared scalar argument checks; table and model validation stay with callers."""

import argparse
import math
import re
import unicodedata
from numbers import Integral, Real

_WINDOWS_FORBIDDEN_FILENAME_CHARACTERS = frozenset('<>:"/\\|?*')
_WINDOWS_RESERVED_DEVICE_NAMES = frozenset({
    'CON',
    'PRN',
    'AUX',
    'NUL',
    'CLOCK$',
    'CONIN$',
    'CONOUT$',
    *(f'COM{number}' for number in range(1, 10)),
    *(f'LPT{number}' for number in range(1, 10)),
    'COM¹',
    'COM²',
    'COM³',
    'LPT¹',
    'LPT²',
    'LPT³',
})
_MAX_PATH_COMPONENT_UNITS = 255
_LONGEST_SAMPLE_ID_OUTPUT_SUFFIX = (
    '_posterior_timing_table_summary_penalty_False.tsv'
)
SAMPLE_ID_PATTERN = re.compile(r'[A-Za-z0-9_][A-Za-z0-9_.-]*')
TIMING_MANIFEST_SUFFIX = '_timing_dict.manifest.json'


def _validate_filename_component(value, label, suffix):
    if not isinstance(value, str):
        raise ValueError(f'{label} must be a string')
    if not value:
        raise ValueError(f'{label} must not be empty')
    if value in {'.', '..'}:
        raise ValueError(f"{label} must not be '.' or '..'")

    forbidden_characters = sorted(
        set(value) & _WINDOWS_FORBIDDEN_FILENAME_CHARACTERS
    )
    if forbidden_characters:
        raise ValueError(
            f'{label} contains a path separator or Windows-forbidden '
            f'filename character: {forbidden_characters[0]!r}'
        )

    for character in value:
        if unicodedata.category(character) in {'Cc', 'Cf', 'Cs'}:
            raise ValueError(
                f'{label} must not contain Unicode control, format, or '
                'surrogate characters'
            )

    if value.endswith(('.', ' ')):
        raise ValueError(f'{label} must not end in a dot or space')

    if value != value.strip():
        raise ValueError(f'{label} must not start or end with whitespace')

    # Windows reserves device names even when followed by an extension and
    # ignores spaces immediately before that extension during device lookup.
    device_stem = value.partition('.')[0].rstrip(' ').upper()
    if device_stem in _WINDOWS_RESERVED_DEVICE_NAMES:
        raise ValueError(
            f'{label} uses a reserved Windows device name: {device_stem!r}'
        )

    derived_filename = value + suffix
    try:
        utf8_bytes = len(derived_filename.encode('utf-8'))
        utf16_code_units = len(derived_filename.encode('utf-16-le')) // 2
    except UnicodeEncodeError as error:
        raise ValueError(f'{label} must contain valid Unicode text') from error
    if (
        utf8_bytes > _MAX_PATH_COMPONENT_UNITS
        or utf16_code_units > _MAX_PATH_COMPONENT_UNITS
    ):
        raise ValueError(
            f'{label} is too long: GRITIC-derived filenames must be at most '
            f'{_MAX_PATH_COMPONENT_UNITS} UTF-8 bytes and UTF-16 code units'
        )

    return value


def validate_sample_id(sample_id):
    """Return the exact sample identifier accepted in filenames and scheduler jobs."""
    _validate_filename_component(sample_id, 'Sample_ID', _LONGEST_SAMPLE_ID_OUTPUT_SUFFIX)
    if not SAMPLE_ID_PATTERN.fullmatch(sample_id):
        raise ValueError(
            f'Sample_ID {sample_id!r} must match {SAMPLE_ID_PATTERN.pattern} '
            '(scheduler-safe ASCII)'
        )
    return sample_id


def validate_segment_id(segment_id):
    """Return a portable segment archive name without normalizing the identifier."""
    return _validate_filename_component(segment_id, 'Segment_ID', TIMING_MANIFEST_SUFFIX)


def validate_integer(
    value,
    parameter_name,
    *,
    minimum=0,
    maximum=None,
    allow_none=False,
):
    """Return a builtin integer within inclusive bounds, rejecting booleans."""
    if value is None and allow_none:
        return None
    if maximum is not None:
        requirement = f'an integer between {minimum} and {maximum}'
    elif minimum == 0:
        requirement = 'a non-negative integer'
    elif minimum == 1:
        requirement = 'a positive integer'
    else:
        requirement = f'an integer greater than or equal to {minimum}'
    if allow_none:
        requirement = f'None or {requirement}'
    if (
        isinstance(value, bool)
        or not isinstance(value, Integral)
        or value < minimum
        or (maximum is not None and value > maximum)
    ):
        raise ValueError(f'{parameter_name} must be {requirement}')
    return int(value)


def validate_proportion(value, parameter_name, *, allow_zero=True):
    """Return a finite builtin float in [0, 1], or (0, 1] if zero is excluded."""
    bounds = (
        'between 0 and 1'
        if allow_zero
        else 'greater than 0 and at most 1'
    )
    if (
        isinstance(value, bool)
        or not isinstance(value, Real)
        or not 0 <= value <= 1
        or (not allow_zero and value == 0)
    ):
        raise ValueError(f'{parameter_name} must be a finite number {bounds}')
    return float(value)


def validate_ess_fraction(value):
    """Return an incremental ESS target representable strictly inside (0, 1)."""
    if isinstance(value, Real) and 0 < value < 1:
        fraction = float(value)
        if 0 < fraction < 1:
            return fraction
    raise ValueError('ess_fraction must be a finite number strictly between 0 and 1')


def ess_fraction_number(value):
    """Parse the shared SMC target for argparse."""
    try:
        return validate_ess_fraction(float(value))
    except (TypeError, ValueError, OverflowError) as error:
        raise argparse.ArgumentTypeError(
            'must be a finite number strictly between 0 and 1'
        ) from error


def positive_unit_interval_number(value):
    """Parse an argparse value as a finite number in (0, 1]."""
    try:
        return validate_proportion(float(value), 'value', allow_zero=False)
    except (TypeError, ValueError, OverflowError) as error:
        raise argparse.ArgumentTypeError(
            'must be a finite number greater than 0 and at most 1'
        ) from error


def validate_nonnegative_number(value, parameter_name):
    """Return a finite non-negative builtin float, rejecting booleans."""
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValueError(
            f'{parameter_name} must be a finite non-negative number'
        )
    try:
        numeric_value = float(value)
    except OverflowError as error:
        raise ValueError(
            f'{parameter_name} must be a finite non-negative number'
        ) from error
    if not math.isfinite(numeric_value) or numeric_value < 0:
        raise ValueError(
            f'{parameter_name} must be a finite non-negative number'
        )
    return numeric_value


def nonnegative_number(value):
    """Parse an argparse value as a finite non-negative number."""
    try:
        return validate_nonnegative_number(float(value), 'value')
    except (TypeError, ValueError, OverflowError) as error:
        raise argparse.ArgumentTypeError(
            'must be a finite non-negative number'
        ) from error


def validate_boolean(value, parameter_name):
    """Return a builtin boolean, accepting Python and NumPy booleans only."""
    from numpy import bool_

    if not isinstance(value, (bool, bool_)):
        raise ValueError(f'{parameter_name} must be a boolean')
    return bool(value)
