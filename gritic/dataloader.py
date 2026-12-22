import csv
import io
import math
import warnings
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from urllib.parse import quote

import numpy as np
import pandas as pd

from gritic import tableio, validation
from gritic.outcomes import IneligibleSampleError

DEFAULT_MIN_MUTATION_ALT_COUNT = 3
DEFAULT_MIN_MUTATION_COVERAGE = 10
DEFAULT_MIN_MUTATION_COUNT = 4
DEFAULT_MIN_NRPCC = 5.0
DEFAULT_AUTOSOME_COUNT = 22
DEFAULT_MAX_MERGE_GAP = None


@dataclass(frozen=True)
class SegmentMap:
    """Original half-open intervals, input mutation owners and assignable gaps.

    Row keys are zero-based positions before filtering or sorting. A missing
    Reason indicates retention. Only coordinate assignment interpolates gaps.
    """

    mode: str
    intervals: pd.DataFrame
    observations: pd.DataFrame
    gaps: pd.DataFrame


@dataclass(frozen=True)
class PreparedSampleInputs:
    """Canonical inputs with the source profile separate from analysis spans."""

    source_copy_number_table: pd.DataFrame
    copy_number_table: pd.DataFrame
    mutation_table: pd.DataFrame
    sex: str
    supplied_segment_id_map: dict[str, str] | None
    segment_map: SegmentMap
    nrpcc: float | None = None
    mean_coverage: float | None = None
    tumor_ploidy: float | None = None


COPY_NUMBER_REQUIRED_COLUMNS = (
    'Chromosome',
    'Segment_Start',
    'Segment_End',
    'Major_CN',
    'Minor_CN',
)
MUTATION_REQUIRED_COLUMNS = (
    'Chromosome',
    'Tumor_Ref_Count',
    'Tumor_Alt_Count',
)
MUTATION_COPY_NUMBER_ANNOTATION_COLUMNS = (
    'Segment_Start',
    'Segment_End',
    'Major_CN',
    'Minor_CN',
)
SUBCLONE_COLUMNS = ('Cluster', 'Subclone_CCF')

VALID_PHASING_LABELS = ('major', 'minor')

VALID_SEX_KARYOTYPES = frozenset({'XX', 'XY', 'ZZ', 'ZW'})
SEX_CHROMOSOME_PAIR = {
    'XX': ('X', 'Y'),
    'XY': ('X', 'Y'),
    'ZZ': ('Z', 'W'),
    'ZW': ('Z', 'W'),
}
PRESENT_SEX_CHROMOSOMES = {
    'XX': ('X',),
    'XY': ('X', 'Y'),
    'ZZ': ('Z',),
    'ZW': ('Z', 'W'),
}


def validate_input_table_headers(copy_number_columns, mutation_columns):
    """Validate both input schemas and return whether supplied IDs can be used."""
    copy_number_columns = set(copy_number_columns)
    mutation_columns = set(mutation_columns)

    missing_copy_number_columns = [
        column for column in COPY_NUMBER_REQUIRED_COLUMNS
        if column not in copy_number_columns
    ]
    if missing_copy_number_columns:
        raise ValueError(
            "Copy number table is missing required column(s): "
            + ", ".join(missing_copy_number_columns)
        )

    missing_mutation_columns = [
        column for column in MUTATION_REQUIRED_COLUMNS
        if column not in mutation_columns
    ]
    if missing_mutation_columns:
        raise ValueError(
            "Mutation table is missing required column(s): "
            + ", ".join(missing_mutation_columns)
        )

    use_supplied_segment_ids = (
        'Segment_ID' in copy_number_columns
        and 'Segment_ID' in mutation_columns
    )
    if not {'Mutation_ID', 'Position'} & mutation_columns:
        raise ValueError(
            "Mutation table must contain either Mutation_ID or Position to "
            "identify each mutation"
        )
    if not use_supplied_segment_ids and 'Position' not in mutation_columns:
        raise ValueError(
            "Mutation table must contain Position for copy-number segment "
            "assignment unless Segment_ID is present in both the copy number "
            "and mutation tables"
        )

    reserved_mutation_columns = sorted(
        column for column in mutation_columns
        if column in {
            'Count_Group_ID',
            'Phase_Group_ID',
            'Likelihood_Context_ID',
            'GRITIC_Mutation_ID',
            'Segment_Mutation_Index',
        } or (isinstance(column, str) and column.startswith(('Log_Prob_', 'Alt_Count_Correction_')))
    )
    if reserved_mutation_columns:
        raise ValueError(
            "Mutation table contains reserved GRITIC output column(s): "
            + ", ".join(reserved_mutation_columns)
        )

    return use_supplied_segment_ids


def validate_sex_karyotype(sex):
    """Validate a supported diploid sex-chromosome karyotype."""
    if sex is not None and sex not in VALID_SEX_KARYOTYPES:
        raise ValueError(
            'sex must be None or one of XX, XY, ZZ, or ZW'
        )
    return sex


def get_autosome_labels(autosome_count):
    autosome_count = validation.validate_integer(
        autosome_count, 'autosome_count', minimum=1,
    )
    return tuple(map(str, range(1, autosome_count + 1)))


def get_normal_total_copy_number(chromosome, sex):
    """Return normal-cell copy number for a chromosome and karyotype."""
    if sex is None:
        return 2
    validate_sex_karyotype(sex)
    first_chromosome, second_chromosome = SEX_CHROMOSOME_PAIR[sex]
    if chromosome == first_chromosome:
        return 2 if sex in {'XX', 'ZZ'} else 1
    if chromosome == second_chromosome:
        return 0 if sex in {'XX', 'ZZ'} else 1
    return 2


def normalize_chromosome_labels(table):
    """Canonicalize chromosome labels, removing one optional ``chr`` prefix."""
    table = table.copy()
    table['Chromosome'] = (
        table['Chromosome']
        .astype(str)
        .str.replace(r'^chr', '', regex=True)
    )
    return table


def get_allowed_chromosome_labels(autosome_count, sex):
    """Return canonical chromosome labels permitted by a genome/karyotype."""
    autosome_count = validation.validate_integer(
        autosome_count, 'autosome_count', minimum=1,
    )
    validate_sex_karyotype(sex)
    if sex is None:
        raise ValueError(
            'sex must be resolved before chromosome labels can be validated'
        )
    allowed_chromosomes = set(get_autosome_labels(autosome_count))
    allowed_chromosomes.update(PRESENT_SEX_CHROMOSOMES[sex])
    return allowed_chromosomes


def validate_or_drop_chromosome_rows(
    table,
    autosome_count,
    sex,
    *,
    table_name,
    drop_unmatched_chromosomes=False,
    warn=True,
):
    """Validate chromosome labels, optionally warning and dropping bad rows."""
    table = normalize_chromosome_labels(table)
    allowed_chromosomes = get_allowed_chromosome_labels(
        autosome_count,
        sex,
    )
    normalized_chromosomes = table['Chromosome']
    matched_rows = normalized_chromosomes.isin(allowed_chromosomes)
    invalid_chromosomes = sorted(
        set(normalized_chromosomes.loc[~matched_rows])
    )
    if not invalid_chromosomes:
        return table

    invalid_description = ', '.join(map(repr, invalid_chromosomes))
    allowed_sex_chromosomes = '/'.join(PRESENT_SEX_CHROMOSOMES[sex])
    requirement = (
        f'numbered autosomes 1 through {autosome_count} or '
        f'{allowed_sex_chromosomes} for sex {sex}'
    )
    if not drop_unmatched_chromosomes:
        raise ValueError(
            f'{table_name} Chromosome values must be {requirement}; '
            f'unmatched value(s): {invalid_description}'
        )
    if warn:
        row_count = int((~matched_rows).sum())
        row_label = 'row' if row_count == 1 else 'rows'
        warnings.warn(
            f'Dropping {row_count} {table_name.lower()} {row_label} with '
            f'unmatched Chromosome value(s): {invalid_description}.',
            UserWarning,
            stacklevel=2,
        )
    return table.loc[matched_rows].copy()


def validate_or_drop_input_chromosomes(
    copy_number_table,
    mutation_table,
    autosome_count,
    sex,
    *,
    drop_unmatched_chromosomes=False,
):
    """Resolve sex, then validate/filter chromosome rows in both inputs."""
    resolved_sex = (
        infer_sex_from_copy_number_table(copy_number_table)
        if sex is None
        else validate_sex_karyotype(sex)
    )
    copy_number_table = validate_or_drop_chromosome_rows(
        copy_number_table,
        autosome_count,
        resolved_sex,
        table_name='Copy number table',
        drop_unmatched_chromosomes=drop_unmatched_chromosomes,
    )
    mutation_table = validate_or_drop_chromosome_rows(
        mutation_table,
        autosome_count,
        resolved_sex,
        table_name='Mutation table',
        drop_unmatched_chromosomes=drop_unmatched_chromosomes,
    )
    if copy_number_table.empty and mutation_table.empty:
        raise ValueError(
            'No copy-number segments or mutations remain after chromosome '
            'filtering'
        )
    if copy_number_table.empty:
        raise ValueError(
            'No copy-number segments remain after chromosome filtering'
        )
    if mutation_table.empty:
        raise ValueError(
            'No mutations remain after chromosome filtering'
        )
    return copy_number_table, mutation_table, resolved_sex


def get_gritic_mutation_id_components(mutation_table):
    """Select the Mutation_ID or canonical Position used for GRITIC IDs."""
    identity_column = (
        'Mutation_ID'
        if 'Mutation_ID' in mutation_table.columns
        else 'Position'
    )
    id_components = mutation_table[identity_column].astype('string')
    missing_ids = (
        id_components.isna()
        | id_components.str.strip().eq('').fillna(True)
    )
    if missing_ids.any():
        raise ValueError(
            f"Every mutation table row must have a {identity_column} value "
            "that is not null, empty, or whitespace-only"
        )
    return id_components.astype(str)


def validate_source_scoped_mutation_components(
    source_segment_ids,
    id_components,
):
    """Require selected identity components to be unique within their source."""
    identity_table = pd.DataFrame({
        'Source_Segment_ID': source_segment_ids.astype(str),
        'Identity_Component': id_components.astype(str),
    })
    duplicate_identities = identity_table[
        identity_table.duplicated(
            subset=['Source_Segment_ID', 'Identity_Component'],
            keep=False,
        )
    ].drop_duplicates()
    if not duplicate_identities.empty:
        duplicate_pairs = ', '.join(
            f"({row.Source_Segment_ID}, {row.Identity_Component})"
            for row in duplicate_identities.itertuples(index=False)
        )
        raise ValueError(
            "The selected Mutation_ID or Position values must be unique "
            "within each source Segment_ID; "
            "duplicate pair(s): " + duplicate_pairs
        )


def generate_gritic_mutation_ids(
    source_segment_ids,
    id_components,
):
    """Build opaque GRITIC IDs from source-scoped mutation IDs."""
    return pd.Series(
        [
            f"{quote(str(source_id), safe='')}:"
            f"{quote(str(mutation_id), safe='')}"
            for source_id, mutation_id in zip(
                source_segment_ids,
                id_components,
            )
        ],
        index=source_segment_ids.index,
        dtype='string',
    )


def parse_positions(positions):
    """Parse non-negative genomic positions without float precision loss."""
    maximum_position = np.iinfo(np.int64).max
    parsed_positions = []
    invalid_values = []
    for value in positions:
        try:
            decimal_value = Decimal(str(value))
            if (
                not decimal_value.is_finite()
                or decimal_value != decimal_value.to_integral_value()
                or not 0 <= decimal_value <= maximum_position
            ):
                raise ValueError
            integer_value = int(decimal_value)
        except (InvalidOperation, ValueError, OverflowError):
            invalid_values.append(str(value))
            parsed_positions.append(0)
        else:
            parsed_positions.append(integer_value)

    if invalid_values:
        unique_invalid_values = list(dict.fromkeys(invalid_values))
        raise ValueError(
            "Position must be a finite non-negative integer within the "
            "signed 64-bit range; invalid value(s): "
            + ", ".join(unique_invalid_values)
        )
    return pd.Series(
        parsed_positions,
        index=positions.index,
        dtype=np.int64,
    )


def validate_segment_coordinates(copy_number_table):
    """Validate nonempty half-open segments and canonicalize coordinates."""
    copy_number_table = copy_number_table.copy()
    minimum_coordinate = np.iinfo(np.int64).min
    maximum_coordinate = np.iinfo(np.int64).max
    violations = []
    parsed_coordinates = {}
    for column in ('Segment_Start', 'Segment_End'):
        parsed_values = []
        invalid_values = []
        for value in copy_number_table[column]:
            try:
                decimal_value = Decimal(str(value))
                if (
                    not decimal_value.is_finite()
                    or decimal_value != decimal_value.to_integral_value()
                    or not minimum_coordinate
                    <= decimal_value
                    <= maximum_coordinate
                ):
                    raise ValueError
                parsed_value = int(decimal_value)
            except (InvalidOperation, ValueError, OverflowError):
                invalid_values.append(str(value))
                parsed_values.append(0)
            else:
                parsed_values.append(parsed_value)

        if invalid_values:
            violations.append(
                f'{column} must contain finite integers within the signed '
                '64-bit range; invalid value(s): '
                + ', '.join(dict.fromkeys(invalid_values))
            )
        parsed_coordinates[column] = pd.Series(
            parsed_values,
            index=copy_number_table.index,
            dtype=np.int64,
        )

    if violations:
        raise ValueError(
            'Invalid copy number table: ' + '; '.join(violations)
        )

    segment_starts = parsed_coordinates['Segment_Start']
    segment_ends = parsed_coordinates['Segment_End']
    if (segment_starts < 0).any():
        violations.append('Segment_Start must be non-negative')
    if (segment_ends < 0).any():
        violations.append('Segment_End must be non-negative')
    if (segment_ends <= segment_starts).any():
        violations.append(
            'Segment_End must be greater than Segment_Start'
        )
    segment_widths = [
        int(segment_end) - int(segment_start)
        for segment_start, segment_end in zip(
            segment_starts,
            segment_ends,
        )
    ]
    if any(width > maximum_coordinate for width in segment_widths):
        violations.append(
            'segment width must not exceed the maximum signed '
            '64-bit integer'
        )
    if violations:
        raise ValueError(
            'Invalid copy number table: ' + '; '.join(violations)
        )
    for column, values in parsed_coordinates.items():
        copy_number_table[column] = values
    return copy_number_table


def get_segment_widths(copy_number_table):
    """Return exact Python-integer widths for validated half-open segments."""
    return pd.Series(
        [
            int(segment_end) - int(segment_start)
            for segment_start, segment_end in zip(
                copy_number_table['Segment_Start'],
                copy_number_table['Segment_End'],
            )
        ],
        index=copy_number_table.index,
        dtype=object,
    )


def validate_mutation_read_counts(mutation_table):
    """Validate and canonicalize mutation read counts as int64 values."""
    mutation_table = mutation_table.copy()
    parsed_counts = {}
    violations = []
    maximum_count = np.iinfo(np.int64).max

    for column in ('Tumor_Ref_Count', 'Tumor_Alt_Count'):
        parsed_values = []
        invalid_values = []
        for value in mutation_table[column]:
            try:
                decimal_value = Decimal(str(value))
                if (
                    not decimal_value.is_finite()
                    or decimal_value != decimal_value.to_integral_value()
                    or not 0 <= decimal_value <= maximum_count
                ):
                    raise ValueError
                parsed_value = int(decimal_value)
            except (InvalidOperation, ValueError, OverflowError):
                invalid_values.append(str(value))
                parsed_values.append(0)
            else:
                parsed_values.append(parsed_value)

        if invalid_values:
            unique_invalid_values = list(dict.fromkeys(invalid_values))
            violations.append(
                f'{column} must contain finite non-negative integers within '
                'the signed 64-bit range; invalid value(s): '
                + ', '.join(unique_invalid_values)
            )
        parsed_counts[column] = pd.Series(
            parsed_values,
            index=mutation_table.index,
            dtype=np.int64,
        )

    if violations:
        raise ValueError('Invalid mutation table: ' + '; '.join(violations))

    total_counts = [
        int(reference_count) + int(alternate_count)
        for reference_count, alternate_count in zip(
            parsed_counts['Tumor_Ref_Count'],
            parsed_counts['Tumor_Alt_Count'],
        )
    ]
    if any(total_count == 0 for total_count in total_counts):
        raise ValueError(
            'Invalid mutation table: Tumor_Ref_Count + Tumor_Alt_Count must '
            'be greater than 0'
        )
    coverage_too_large = any(
        total_count > maximum_count for total_count in total_counts
    )
    if coverage_too_large:
        raise ValueError(
            'Invalid mutation table: Tumor_Ref_Count + Tumor_Alt_Count must '
            'not exceed the maximum signed 64-bit integer'
        )

    for column, parsed_values in parsed_counts.items():
        mutation_table[column] = parsed_values
    return mutation_table


def validate_or_drop_phasing_labels(
    mutation_table,
    *,
    drop_unrecognized_phasing=False,
):
    """Canonicalize phasing, rejecting or dropping rows with bad labels."""
    mutation_table = mutation_table.copy()
    if 'Phasing' not in mutation_table.columns:
        return mutation_table

    phasing_labels = mutation_table['Phasing'].astype('string')
    canonical_labels = phasing_labels.str.strip().str.lower()
    recognized_labels = (
        canonical_labels.isna()
        | canonical_labels.isin(VALID_PHASING_LABELS)
    )
    unrecognized_labels = ~recognized_labels

    mutation_table['Phasing'] = (
        canonical_labels.astype(object).where(
            canonical_labels.notna(),
            np.nan,
        )
    )
    if not unrecognized_labels.any():
        return mutation_table

    invalid_values = list(dict.fromkeys(
        repr(value)
        for value in phasing_labels.loc[unrecognized_labels].astype(str)
    ))
    invalid_description = ', '.join(invalid_values)
    if not drop_unrecognized_phasing:
        raise ValueError(
            'Mutation table Phasing values must be major, minor, or missing; '
            f'unrecognized value(s): {invalid_description}'
        )

    mutation_count = int(unrecognized_labels.sum())
    mutation_label = 'mutation' if mutation_count == 1 else 'mutations'
    warnings.warn(
        f'Dropping {mutation_count} {mutation_label} with unrecognized '
        f'Phasing value(s): {invalid_description}.',
        UserWarning,
        stacklevel=2,
    )
    mutation_table = mutation_table.loc[recognized_labels].copy()
    if mutation_table.empty:
        raise ValueError(
            'No mutations remain after dropping mutations with unrecognized '
            'Phasing values'
        )
    return mutation_table


def validate_phasing_copy_number_consistency(mutation_table):
    """Reject minor-phased mutations assigned to zero-minor-copy segments."""
    if 'Phasing' not in mutation_table.columns:
        return mutation_table

    invalid_minor_phasing = (
        mutation_table['Phasing'].eq('minor').fillna(False)
        & mutation_table['Minor_CN'].eq(0)
    )
    if not invalid_minor_phasing.any():
        return mutation_table

    affected_mutations = mutation_table.loc[invalid_minor_phasing]
    # Direct Segment inputs need not have sample-wide mutation identifiers.
    ids = affected_mutations.get('GRITIC_Mutation_ID', affected_mutations.index)
    affected_description = ', '.join(
        f"({mutation!r}, {segment!r})"
        for mutation, segment in zip(ids, affected_mutations['Segment_ID'], strict=True)
    )
    raise ValueError(
        "Mutation table contains mutation(s) phased to the minor allele in "
        "copy-number segments with Minor_CN=0. Minor-phased mutations require "
        "Minor_CN > 0; correct the Phasing value or copy-number assignment for "
        "the affected (mutation ID or row index, Segment_ID) pair(s): "
        + affected_description
    )


def validate_copy_number_values(copy_number_table):
    """Validate and canonicalize allele-specific copy numbers."""
    copy_number_table = copy_number_table.copy()
    parsed_copy_numbers = {}
    violations = []
    maximum_copy_number = np.iinfo(np.int64).max
    for column in ('Major_CN', 'Minor_CN'):
        parsed_values = []
        invalid_values = []
        for value in copy_number_table[column]:
            try:
                decimal_value = Decimal(str(value))
                if (
                    not decimal_value.is_finite()
                    or decimal_value != decimal_value.to_integral_value()
                    or not -maximum_copy_number - 1
                    <= decimal_value
                    <= maximum_copy_number
                ):
                    raise ValueError
                parsed_value = int(decimal_value)
            except (InvalidOperation, ValueError, OverflowError):
                invalid_values.append(str(value))
                parsed_values.append(0)
            else:
                parsed_values.append(parsed_value)

        if invalid_values:
            unique_invalid_values = list(dict.fromkeys(invalid_values))
            violations.append(
                f'{column} must contain finite integers within the signed '
                '64-bit range; invalid value(s): '
                + ', '.join(unique_invalid_values)
            )
        parsed_copy_numbers[column] = pd.Series(
            parsed_values,
            index=copy_number_table.index,
            dtype=np.int64,
        )

    if violations:
        raise ValueError(
            'Invalid copy number table: ' + '; '.join(violations)
        )

    major_copy_number = parsed_copy_numbers['Major_CN']
    minor_copy_number = parsed_copy_numbers['Minor_CN']
    invalid_major_copy_number = major_copy_number < 0
    invalid_minor_copy_number = minor_copy_number < 0
    inverted_copy_number = minor_copy_number > major_copy_number

    violations = []
    if invalid_major_copy_number.any():
        violations.append('Major_CN must be non-negative')
    if invalid_minor_copy_number.any():
        violations.append('Minor_CN must be non-negative')
    if inverted_copy_number.any():
        violations.append('Minor_CN must not exceed Major_CN')
    if violations:
        raise ValueError(
            'Invalid copy number table: ' + '; '.join(violations)
        )
    copy_number_table['Major_CN'] = major_copy_number
    copy_number_table['Minor_CN'] = minor_copy_number
    return copy_number_table


def validate_subclone_values(subclone_table):
    """Validate preselected peaks in their original likelihood-column order."""
    if tuple(subclone_table.columns) != SUBCLONE_COLUMNS:
        raise ValueError('Subclone table requires exactly Cluster and Subclone_CCF in that order')
    table = subclone_table.copy()
    labels = table['Cluster'].astype('string').str.strip()
    if labels.isna().any() or labels.eq('').any() or labels.duplicated().any():
        raise ValueError('Cluster labels must be nonempty and unique')
    table['Cluster'] = labels
    try:
        peaks = np.array([float(x) for x in table['Subclone_CCF']], dtype=float)
    except (TypeError, ValueError, OverflowError) as error:
        raise ValueError('Subclone_CCF must contain numbers') from error
    if not np.all((peaks > 0) & (peaks < 1)):
        raise ValueError('Subclone_CCF values must be finite and strictly between 0 and 1')
    if np.unique(peaks).size != len(peaks):
        raise ValueError('Duplicate Subclone_CCF locations must be combined before timing')
    table['Subclone_CCF'] = peaks
    return table


def validate_supplied_segment_ids(
    copy_number_table,
    mutation_table,
    allow_unmatched=False,
):
    """Validate the value-level contract for supplied segment IDs."""
    copy_number_id_strings = copy_number_table['Segment_ID'].astype('string')
    mutation_id_strings = mutation_table['Segment_ID'].astype('string')

    missing_copy_number_ids = (
        copy_number_id_strings.isna()
        | copy_number_id_strings.str.strip().eq('').fillna(True)
    )
    if missing_copy_number_ids.any():
        raise ValueError(
            "Every copy number table row must have a Segment_ID that is not "
            "null, empty, or whitespace-only"
        )

    missing_mutation_ids = (
        mutation_id_strings.isna()
        | mutation_id_strings.str.strip().eq('').fillna(True)
    )
    if missing_mutation_ids.any():
        raise ValueError(
            "Every mutation table row must have a Segment_ID that is not "
            "null, empty, or whitespace-only"
        )

    copy_number_ids = copy_number_id_strings.astype(str)
    mutation_ids = mutation_id_strings.astype(str)
    duplicate_copy_number_ids = copy_number_ids[
        copy_number_ids.duplicated(keep=False)
    ].unique()
    if duplicate_copy_number_ids.size:
        raise ValueError(
            "Copy number table Segment_ID values must be globally unique; "
            "duplicate value(s): " + ", ".join(duplicate_copy_number_ids)
        )

    matched_mutation_ids = mutation_ids.isin(copy_number_ids)
    unknown_mutation_ids = mutation_ids[~matched_mutation_ids].unique()
    if unknown_mutation_ids.size and not allow_unmatched:
        raise ValueError(
            "Mutation table Segment_ID value(s) not present in the copy "
            "number table: " + ", ".join(unknown_mutation_ids)
        )

    chromosome_by_segment_id = pd.Series(
        copy_number_table['Chromosome'].astype(str).str.replace(
            r'^chr',
            '',
            regex=True,
        ).to_numpy(),
        index=copy_number_ids,
    )
    mutation_chromosomes = mutation_table['Chromosome'].astype(str).str.replace(
        r'^chr',
        '',
        regex=True,
    )
    expected_chromosomes = mutation_ids.map(chromosome_by_segment_id)
    chromosome_mismatches = matched_mutation_ids & (
        mutation_chromosomes != expected_chromosomes
    )
    if chromosome_mismatches.any():
        mismatched_segment_ids = mutation_ids[
            chromosome_mismatches
        ].unique()
        raise ValueError(
            "Chromosome does not match the copy number table for Segment_ID "
            "value(s): " + ", ".join(mismatched_segment_ids)
        )


def drop_unmatched_segment_id_mutations(copy_number_table, mutation_table):
    """Drop mutations whose supplied segment ID has no copy-number match."""
    copy_number_ids = copy_number_table['Segment_ID'].astype('string')
    mutation_ids = mutation_table['Segment_ID'].astype('string')
    matched_mutations = mutation_ids.isin(copy_number_ids)
    unmatched_snv_count = int((~matched_mutations).sum())

    if unmatched_snv_count:
        snv_label = 'SNV' if unmatched_snv_count == 1 else 'SNVs'
        warnings.warn(
            f'Dropping {unmatched_snv_count} unmatched {snv_label} because '
            'their Segment_ID is not present in the copy number table.',
            UserWarning,
            stacklevel=2,
        )

    return mutation_table.loc[matched_mutations].copy()


# pandas' standard TSV missing-value spellings apply to inferred columns.
# Identifiers and exact numeric input text must reach their validators verbatim.
_TSV_MISSING_VALUES = (
    '', '#N/A', '#N/A N/A', '#NA', '-1.#IND', '-1.#QNAN', '-NaN', '-nan',
    '1.#IND', '1.#QNAN', '<NA>', 'N/A', 'NA', 'NULL', 'NaN', 'None',
    'n/a', 'nan', 'null',
)


class _TableHeaderReader:
    """Replay only what pandas consumed during header inspection on a one-shot input."""

    def __init__(self, source):
        self.source = source
        self.prefix = io.StringIO() if isinstance(source.read(0), str) else io.BytesIO()
        self.inspecting = True

    def columns(self):
        columns = pd.read_csv(self, sep='\t', nrows=0).columns
        self.inspecting = False
        self.prefix.seek(0)
        return columns

    def read(self, size=-1):
        if size is None:
            size = -1
        if self.inspecting:
            chunk = self.source.read(size)
            self.prefix.write(chunk)
            return chunk
        head = self.prefix.read(size)
        return head + self.source.read(-1 if size < 0 else size - len(head))


def read_tsv(path, *, text_columns, columns=None, usecols=None):
    """Read literal text columns and infer values and missingness in the rest."""
    with tableio.pandas_table_input(path) as stream:
        if columns is None:
            stream = _TableHeaderReader(stream)
            columns = stream.columns()
        return pd.read_csv(
            stream,
            sep='\t',
            dtype={column: str for column in text_columns},
            keep_default_na=False,
            na_values={
                column: _TSV_MISSING_VALUES for column in columns
                if column not in text_columns
            },
            usecols=usecols,
        )


def load_subclone_table(path):
    """Check peak widths before pandas can interpret extra fields as an index."""
    with tableio.pandas_table_input(path) as stream:
        text = stream.read()
    if isinstance(text, bytes):
        text = text.decode('utf-8')
    reader = csv.reader(io.StringIO(text.removeprefix('\ufeff'), newline=''),
                        delimiter='\t', strict=True)
    rows = []
    try:
        for row in reader:
            if len(row) != len(SUBCLONE_COLUMNS):
                raise ValueError(f'Subclone table line {reader.line_num} requires exactly two fields')
            rows.append(row)
    except csv.Error as error:
        raise ValueError(f'Invalid subclone table at line {reader.line_num}: {error}') from error
    if not rows:
        raise ValueError('Subclone table requires a header')
    return pd.DataFrame(rows[1:], columns=rows[0])


def load_input_tables(
    copy_number_path,
    mutation_table_path,
):
    """Read input text without validation, filtering, or numeric precision loss.

    Pass the returned tables to ``Sample`` or ``prepare_sample_inputs`` for
    joint normalization, validation, filtering, and segment assignment.
    """
    # Keep source annotations literal for replay. Preparation parses the CN and coordinates.
    copy_number_table = tableio.read_csv(
        copy_number_path, sep='\t', dtype=str, keep_default_na=False,
    )
    mutation_table = read_tsv(
        mutation_table_path,
        text_columns=(*MUTATION_REQUIRED_COLUMNS, 'Segment_ID', 'Position', 'Mutation_ID'),
        usecols=lambda column: (
            column not in MUTATION_COPY_NUMBER_ANNOTATION_COLUMNS
        ),
    )
    return copy_number_table, mutation_table


def _drop_zero_copy_mutations(mutation_table, source, owners, supplied):
    """Drop SNVs belonging to deleted intervals before merging the flanks."""
    deleted = source['Major_CN'].eq(0).to_numpy()
    zero_copy_mutations = (owners >= 0) & deleted[owners]
    mutation_count = int(zero_copy_mutations.sum())
    if not mutation_count:
        return mutation_table

    affected = source.iloc[np.unique(owners[zero_copy_mutations])]
    if not supplied:
        affected = generate_segment_ids(affected)
    affected_source_ids = sorted(affected['Segment_ID'].astype(str))
    segment_count = len(affected_source_ids)
    snv_label = 'SNV' if mutation_count == 1 else 'SNVs'
    segment_label = 'segment' if segment_count == 1 else 'segments'
    warnings.warn(
        f'Dropping {mutation_count} {snv_label} assigned to {segment_count} '
        'zero-copy (Major_CN=0, Minor_CN=0) copy-number '
        f'{segment_label} because GRITIC does not model '
        'mutations in 0+0 segments. Source Segment_ID value(s): '
        + ', '.join(affected_source_ids)
        + '.',
        UserWarning,
        stacklevel=2,
    )
    mutation_table = mutation_table.loc[~zero_copy_mutations].copy()
    if mutation_table.empty:
        raise IneligibleSampleError(
            'no_mutations_after_zero_copy_filter',
            'No mutations remain after dropping SNVs assigned to '
            'zero-copy (0+0) segments'
        )
    return mutation_table


def format_mutation_table(mutation_table):
    """Format final mutation rows and assign canonical per-segment indices."""
    mutation_table = mutation_table.reset_index(drop=True)
    for column in ('Mutation_ID', 'Position'):
        if column not in mutation_table.columns:
            mutation_table[column] = pd.NA
    if 'Phasing' not in mutation_table.columns:
        mutation_table['Phasing'] = np.nan
    if 'Context' not in mutation_table.columns:
        mutation_table['Context'] = np.nan
    canonical_order = mutation_table.sort_values(
        ['Segment_ID', 'GRITIC_Mutation_ID'],
        kind='mergesort',
    )
    canonical_indices = canonical_order.groupby(
        'Segment_ID',
        sort=False,
    ).cumcount()
    mutation_table.loc[
        canonical_order.index,
        'Segment_Mutation_Index',
    ] = canonical_indices.to_numpy()
    mutation_table['Segment_Mutation_Index'] = mutation_table[
        'Segment_Mutation_Index'
    ].astype(np.int64)
    mutation_columns = [
        'Segment_ID',
        'Source_Segment_ID',
        'Mutation_ID',
        'GRITIC_Mutation_ID',
        'Segment_Mutation_Index',
        'Chromosome',
        'Segment_Start',
        'Segment_End',
        'Major_CN',
        'Minor_CN',
        'Total_CN',
        'Tumor_Ref_Count',
        'Tumor_Alt_Count',
        'Position',
    ]
    mutation_columns.extend(['Phasing', 'Context'])
    mutation_table = mutation_table[mutation_columns].copy()
    mutation_table['Chromosome'] = mutation_table['Chromosome'].astype(str)
    mutation_table['Gain_Type'] = (
        mutation_table['Major_CN'].astype(str)
        + '_'
        + mutation_table['Minor_CN'].astype(str)
    )
    return mutation_table


def filter_mutation_table(
    mutation_table,
    *,
    min_mutation_alt_count=DEFAULT_MIN_MUTATION_ALT_COUNT,
    min_mutation_coverage=DEFAULT_MIN_MUTATION_COVERAGE,
):
    """Apply alternate-read and coverage thresholds before segment merging."""
    mutation_table = mutation_table.copy()
    if mutation_table['Tumor_Alt_Count'].min() > 10:
        warnings.warn(
            'There are no mutations with less than 10 alt reads. This '
            'may indicate a higher threshold for mutation calling than '
            'the minimum alternate-read count configured for GRITIC '
            f'({min_mutation_alt_count})'
        )
    if mutation_table.empty:
        raise ValueError(
            'There are no mutations in the mutation table. Please check '
            'the mutation table is formatted correctly'
        )
    mutation_table['Total_Count'] = (
        mutation_table['Tumor_Ref_Count'] + mutation_table['Tumor_Alt_Count']
    )
    mutation_table = mutation_table.loc[
        mutation_table['Tumor_Alt_Count'].ge(min_mutation_alt_count)
        & mutation_table['Total_Count'].ge(min_mutation_coverage)
    ].copy()
    if mutation_table.empty:
        raise IneligibleSampleError(
            'no_mutations_after_read_filters',
            'No mutations remain after applying the configured minimum '
            'alternate-read count and coverage thresholds'
        )

    return mutation_table


def _source_owners(copy_number_table, mutation_table, use_supplied_segment_ids):
    """Return positional owners, with -1 for uncovered input rows."""
    if use_supplied_segment_ids:
        owners = pd.Index(copy_number_table['Segment_ID'].astype(str)).get_indexer(
            mutation_table['Segment_ID'].astype(str)
        )
    else:
        owners = np.full(len(mutation_table), -1, dtype=np.int64)
        mutation_indexes = mutation_table.groupby('Chromosome').indices
        for chromosome, segment_indexes in copy_number_table.groupby('Chromosome').indices.items():
            indexes = mutation_indexes.get(chromosome)
            if indexes is None:
                continue
            segments = copy_number_table.iloc[segment_indexes]
            order = np.argsort(segments['Segment_Start'].to_numpy())
            segments = segments.iloc[order]
            positions = mutation_table.iloc[indexes]['Position'].to_numpy(dtype=np.int64)
            matches = np.searchsorted(
                segments['Segment_Start'].to_numpy(), positions, side='right',
            ) - 1
            covered = (matches >= 0) & (
                positions < segments['Segment_End'].to_numpy()[np.maximum(matches, 0)]
            )
            owners[indexes[covered]] = segment_indexes[order[matches[covered]]]

    return owners


def _filter_copy_number_segments(source, mutations, owners, minimum):
    """Only read-passing SNVs owned by a source interval count as support."""
    owned = owners >= 0
    counts = np.bincount(owners[owned], minlength=len(source))
    supported = (counts >= minimum) & source['Major_CN'].gt(0).to_numpy()
    retained = source.loc[supported].copy()
    if retained.empty:
        raise IneligibleSampleError(
            'no_segments_meeting_mutation_count',
            f'No copy-number segments contain at least {minimum} '
            'retained mutations before merging'
        )
    keep = ~owned | supported[owners]
    return retained, mutations.loc[keep].copy(), counts


def _segment_map(original, source, source_rows, counts, sex, supplied, retained_ids,
                 spans, owners, passed, reasons, mutations):
    """Use the actual filtering and merging decisions, including rejected islands."""
    intervals = source[list(COPY_NUMBER_REQUIRED_COLUMNS)].copy()
    intervals['Source_Row'] = source_rows
    intervals['Normal_Total_CN'] = intervals['Chromosome'].map(
        lambda chrom: get_normal_total_copy_number(chrom, sex)
    ).astype('Int64')
    deleted = intervals.Major_CN.eq(0)
    intervals['Support'] = pd.array(counts, dtype='Int64')
    intervals.loc[deleted, 'Support'] = pd.NA
    intervals['Segment_ID'] = retained_ids
    intervals['Reason'] = np.select(
        [deleted, intervals.Segment_ID.isna()], ['zero-copy', 'insufficient-support'], default=None,
    )
    spans = spans.set_index('Segment_ID')
    for field in ('Start', 'End'):
        intervals['Final_' + field] = intervals.Segment_ID.map(
            spans['Segment_' + field].astype('Int64')
        )

    # An interpolated gap must be inside a merged span and outside *all*
    # original intervals, including zero-copy and low-support islands.
    gaps = []
    if not supplied:
        previous = active = None
        for row in intervals.itertuples(index=False):
            if (active is not None and active.Chromosome == row.Chromosome
                    and previous.Segment_End < row.Segment_Start < active.Final_End):
                gaps.append((row.Chromosome, previous.Segment_End, row.Segment_Start, active.Segment_ID))
            if pd.notna(row.Segment_ID):
                active = row
            previous = row
    gaps = pd.DataFrame(gaps, columns=['Chromosome', 'Segment_Start', 'Segment_End', 'Segment_ID'])
    if len(original) != len(source):
        omitted = original.loc[~original.index.isin(source_rows), list(COPY_NUMBER_REQUIRED_COLUMNS)]
        intervals = pd.concat([intervals, omitted.assign(Source_Row=omitted.index,
                                                         Reason='unmatched-chromosome')])
    intervals = intervals.set_index('Source_Row').sort_index().reset_index()
    intervals['Source_Segment_ID'] = (
        original['Segment_ID'].astype('string') if 'Segment_ID' in original else pd.NA
    )

    kept = mutations[['_GRITIC_Row', 'Segment_ID', 'GRITIC_Mutation_ID']].set_index('_GRITIC_Row')
    reasons[kept.index] = None
    read_passed = pd.arrays.BooleanArray(passed == 1, passed < 0)
    observations = pd.DataFrame({
        'Mutation_Row': np.arange(len(owners)),
        'Source_Row': pd.arrays.IntegerArray(source_rows[owners], owners < 0),
        'Read_Passed': read_passed,
        'Reason': reasons,
    })
    for key in ('Segment_ID', 'GRITIC_Mutation_ID'):
        observations[key] = kept[key]
    return SegmentMap('supplied' if supplied else 'coordinate', intervals, observations, gaps)


def prepare_sample_inputs(
    copy_number_table,
    mutation_table,
    *,
    sex=None,
    autosome_count=DEFAULT_AUTOSOME_COUNT,
    merge_cn=True,
    max_merge_gap=DEFAULT_MAX_MERGE_GAP,
    drop_unmatched_snvs=False,
    drop_unmatched_chromosomes=False,
    drop_unrecognized_phasing=False,
    min_mutation_alt_count=DEFAULT_MIN_MUTATION_ALT_COUNT,
    min_mutation_coverage=DEFAULT_MIN_MUTATION_COVERAGE,
    min_mutation_count=DEFAULT_MIN_MUTATION_COUNT,
    purity=None,
    min_nrpcc=DEFAULT_MIN_NRPCC,
):
    """Prepare paired inputs before building any segment or model groups.

    Zero-copy ownership is resolved against the original profile. When purity
    is supplied, sample NRPCC is calculated from the original validated CN
    profile and pre-read-filter mutations and checked against min_nrpcc before
    read-count filters are applied. Read-count filters are applied before
    removing intervals below min_mutation_count and their owned mutations.
    Supported intervals are then merged and mutations assigned to the final
    spans, preserving interpolation across genuinely uncovered gaps. The
    original normalized profile remains available for genome-wide statistics.
    """
    validate_sex_karyotype(sex)
    autosome_count = validation.validate_integer(
        autosome_count, 'autosome_count', minimum=1,
    )
    merge_cn = validation.validate_boolean(merge_cn, 'merge_cn')
    max_merge_gap = validation.validate_integer(
        max_merge_gap, 'max_merge_gap', allow_none=True,
    )
    min_mutation_alt_count = validation.validate_integer(
        min_mutation_alt_count, 'min_mutation_alt_count',
    )
    min_mutation_coverage = validation.validate_integer(
        min_mutation_coverage, 'min_mutation_coverage',
    )
    min_mutation_count = validation.validate_integer(
        min_mutation_count, 'min_mutation_count',
    )
    if purity is not None:
        purity = validation.validate_proportion(
            purity, 'purity', allow_zero=False,
        )
    min_nrpcc = validation.validate_nonnegative_number(
        min_nrpcc, 'min_nrpcc',
    )
    use_supplied_segment_ids = validate_input_table_headers(
        copy_number_table.columns,
        mutation_table.columns,
    )
    copy_number_table = copy_number_table.reset_index(drop=True)
    original = copy_number_table
    mutation_table = mutation_table.reset_index(drop=True)
    reasons = np.full(len(mutation_table), 'unmatched-chromosome', dtype=object)
    passed = np.full(len(mutation_table), -1, dtype=np.int8)
    owners = np.full(len(mutation_table), -1, dtype=np.int64)
    source_copy_number_table, mutation_table, sex = (
        validate_or_drop_input_chromosomes(
            copy_number_table,
            mutation_table,
            autosome_count,
            sex,
            drop_unmatched_chromosomes=drop_unmatched_chromosomes,
        )
    )
    reasons[mutation_table.index] = 'unrecognized-phasing'
    mutation_table = validate_or_drop_phasing_labels(
        mutation_table,
        drop_unrecognized_phasing=drop_unrecognized_phasing,
    )
    source_copy_number_table['_GRITIC_Row'] = source_copy_number_table.index
    source_copy_number_table = validate_segment_coordinates(
        source_copy_number_table
    )
    source_copy_number_table = validate_non_overlapping_segments(
        source_copy_number_table
    )
    source_copy_number_table = validate_copy_number_values(
        source_copy_number_table
    )
    source_rows = source_copy_number_table.pop('_GRITIC_Row').to_numpy()
    mutation_table = validate_mutation_read_counts(mutation_table)
    if 'Position' in mutation_table.columns:
        mutation_table['Position'] = parse_positions(mutation_table['Position'])
    id_components = get_gritic_mutation_id_components(mutation_table)
    if use_supplied_segment_ids:
        validate_supplied_segment_ids(
            source_copy_number_table,
            mutation_table,
            allow_unmatched=drop_unmatched_snvs,
        )
        validate_source_scoped_mutation_components(
            mutation_table['Segment_ID'], id_components,
        )
    # Carry identity components through drops and joins without relying on the
    # caller's row index or choosing Position after adding a blank Mutation_ID.
    mutation_table['_GRITIC_Mutation_ID_Component'] = id_components
    if 'Mutation_ID' in mutation_table.columns:
        mutation_table['Mutation_ID'] = id_components
    reasons[mutation_table.index] = 'unmatched-segment'
    if use_supplied_segment_ids and drop_unmatched_snvs:
        mutation_table = drop_unmatched_segment_id_mutations(
            source_copy_number_table, mutation_table,
        )

    owners[mutation_table.index] = _source_owners(
        source_copy_number_table, mutation_table, use_supplied_segment_ids,
    )
    reasons[mutation_table.index] = 'zero-copy'
    mutation_table = _drop_zero_copy_mutations(
        mutation_table, source_copy_number_table, owners[mutation_table.index], use_supplied_segment_ids,
    )
    if source_copy_number_table['Major_CN'].eq(0).all():
        raise IneligibleSampleError(
            'no_nonzero_copy_segments',
            'No copy-number segments remain after dropping zero-copy '
            '(0+0) segments'
        )

    nrpcc = None
    mean_coverage = None
    tumor_ploidy = None
    if purity is not None:
        nrpcc, mean_coverage, tumor_ploidy = _calculate_nrpcc_from_validated(
            source_copy_number_table,
            mutation_table,
            purity,
            sex,
        )
        if nrpcc < min_nrpcc:
            formatted_nrpcc = f'{nrpcc:.6g}'
            formatted_min = f'{min_nrpcc:g}'
            if formatted_nrpcc == formatted_min:
                formatted_nrpcc = repr(nrpcc)
                formatted_min = repr(min_nrpcc)
            raise IneligibleSampleError(
                'nrpcc_below_minimum',
                f'Sample NRPCC ({formatted_nrpcc}) is below the configured '
                f'minimum ({formatted_min})',
            )

    reasons[mutation_table.index] = 'read-filters'
    passed[mutation_table.index] = 0
    mutation_table = filter_mutation_table(
        mutation_table,
        min_mutation_alt_count=min_mutation_alt_count,
        min_mutation_coverage=min_mutation_coverage,
    )
    passed[mutation_table.index] = 1
    reasons[mutation_table.index] = 'insufficient-support'
    retained, mutation_table, counts = _filter_copy_number_segments(
        source_copy_number_table, mutation_table, owners[mutation_table.index], min_mutation_count,
    )
    reasons[mutation_table.index] = 'unmatched-segment'
    mutation_table['_GRITIC_Row'] = mutation_table.index
    if not use_supplied_segment_ids:
        retained['Segment_ID'] = retained.index.astype(str)
    if merge_cn:
        copy_number_table, merged_ids = merge_segments(
            retained, return_segment_id_map=True, max_merge_gap=max_merge_gap, _validated=True,
        )
    else:
        copy_number_table = generate_segment_ids(retained).reset_index(drop=True)
        merged_ids = dict(zip(retained['Segment_ID'].astype(str), copy_number_table['Segment_ID']))
    retained_ids = retained['Segment_ID'].astype(str).map(merged_ids)
    supplied_segment_id_map = merged_ids if use_supplied_segment_ids else None
    copy_number_table['Total_CN'] = (
        copy_number_table['Major_CN'] + copy_number_table['Minor_CN']
    )

    if use_supplied_segment_ids:
        mutation_table['Source_Segment_ID'] = (
            mutation_table['Segment_ID'].astype(str)
        )
        mutation_table['Segment_ID'] = (
            mutation_table['Source_Segment_ID'].map(supplied_segment_id_map)
        )
    mutation_table = assign_cn_to_snv(
        mutation_table,
        copy_number_table,
        use_supplied_segment_ids=use_supplied_segment_ids,
        drop_unmatched_snvs=drop_unmatched_snvs,
        _validated=True,
    )
    if not use_supplied_segment_ids:
        mutation_table['Source_Segment_ID'] = (
            mutation_table['Segment_ID'].astype(str)
        )
        validate_source_scoped_mutation_components(
            mutation_table['Source_Segment_ID'],
            mutation_table['_GRITIC_Mutation_ID_Component'],
        )
    mutation_table['GRITIC_Mutation_ID'] = generate_gritic_mutation_ids(
        mutation_table['Source_Segment_ID'],
        mutation_table.pop('_GRITIC_Mutation_ID_Component'),
    )
    validate_phasing_copy_number_consistency(mutation_table)
    segment_map = _segment_map(
        original, source_copy_number_table, source_rows, counts, sex,
        use_supplied_segment_ids, retained_ids, copy_number_table, owners, passed, reasons, mutation_table,
    )
    mutation_table = format_mutation_table(mutation_table)
    return PreparedSampleInputs(
        source_copy_number_table=source_copy_number_table,
        copy_number_table=copy_number_table,
        mutation_table=mutation_table,
        sex=sex,
        supplied_segment_id_map=supplied_segment_id_map,
        segment_map=segment_map,
        nrpcc=nrpcc,
        mean_coverage=mean_coverage,
        tumor_ploidy=tumor_ploidy,
    )


def calculate_ploidy(
    cn_table,
    autosome_count=22,
    sex=None,
    drop_unmatched_chromosomes=False,
):
    if sex is None:
        sex = infer_sex_from_copy_number_table(cn_table)
    else:
        validate_sex_karyotype(sex)
    cn_table = validate_or_drop_chromosome_rows(
        cn_table,
        autosome_count,
        sex,
        table_name='Copy number table',
        drop_unmatched_chromosomes=drop_unmatched_chromosomes,
    )
    if cn_table.empty:
        raise ValueError(
            'No copy-number segments remain after chromosome filtering'
        )
    cn_table = validate_segment_coordinates(cn_table)
    cn_table = validate_non_overlapping_segments(cn_table)
    cn_table = validate_copy_number_values(cn_table)
    cn_width = get_segment_widths(cn_table).astype(float)
    cn_total = cn_table['Major_CN'] + cn_table['Minor_CN']
    ploidy = np.average(cn_total,weights=cn_width)
    return ploidy


def infer_sex_from_copy_number_table(cn_table):
    """Infer an X/Y or Z/W karyotype from exact chromosome labels.

    A Y or W segment identifies the corresponding heterogametic karyotype.
    With only a homogametic chromosome present, X identifies XX and Z
    identifies ZZ. When no sex chromosome is represented, XX remains the
    default; callers can override this explicitly.
    """
    chromosomes = set(
        cn_table['Chromosome']
        .astype(str)
        .str.replace(r'^chr', '', regex=True)
    )
    xy_chromosomes = chromosomes & {'X', 'Y'}
    zw_chromosomes = chromosomes & {'Z', 'W'}
    if xy_chromosomes and zw_chromosomes:
        raise ValueError(
            'Cannot infer sample sex because the copy number table mixes '
            'X/Y and Z/W chromosome systems'
        )
    if 'Y' in chromosomes:
        return 'XY'
    if 'W' in chromosomes:
        return 'ZW'
    if 'Z' in chromosomes:
        return 'ZZ'
    return 'XX'


def calculate_normal_ploidy(
    cn_table,
    sex=None,
    autosome_count=22,
    drop_unmatched_chromosomes=False,
):
    if sex is None:
        sex = infer_sex_from_copy_number_table(cn_table)
    else:
        validate_sex_karyotype(sex)
    normal_table = validate_or_drop_chromosome_rows(
        cn_table,
        autosome_count,
        sex,
        table_name='Copy number table',
        drop_unmatched_chromosomes=drop_unmatched_chromosomes,
    )
    if normal_table.empty:
        raise ValueError(
            'No copy-number segments remain after chromosome filtering'
        )
    normal_table = validate_segment_coordinates(normal_table)
    normal_table = validate_non_overlapping_segments(normal_table)
    chromosome_width = get_segment_widths(normal_table).astype(
        float
    )
    normal_copy_number = normal_table['Chromosome'].map(
        lambda chromosome: get_normal_total_copy_number(chromosome, sex)
    )
    return np.average(normal_copy_number, weights=chromosome_width)


def _calculate_nrpcc_from_validated(cn_table, mutation_table, purity, sex):
    cn_width = get_segment_widths(cn_table).astype(float)
    tumor_ploidy = float(np.average(
        cn_table['Major_CN'] + cn_table['Minor_CN'],
        weights=cn_width,
    ))
    normal_copy_number = cn_table['Chromosome'].map(
        lambda chromosome: get_normal_total_copy_number(chromosome, sex)
    )
    normal_ploidy = float(np.average(normal_copy_number, weights=cn_width))
    sample_ploidy = math.sumprod((purity, 1 - purity), (tumor_ploidy, normal_ploidy))
    coverage = float(
        (mutation_table['Tumor_Ref_Count'] + mutation_table['Tumor_Alt_Count']).mean()
    )
    nrpcc = float(purity * coverage / sample_ploidy)
    return nrpcc, coverage, tumor_ploidy


def calculate_nrpcc(
    cn_table,
    mutation_table,
    purity,
    sex=None,
    autosome_count=22,
    drop_unmatched_chromosomes=False,
):
    purity = validation.validate_proportion(purity, 'purity', allow_zero=False)
    cn_table, mutation_table, sex = validate_or_drop_input_chromosomes(
        cn_table,
        mutation_table,
        autosome_count,
        sex,
        drop_unmatched_chromosomes=drop_unmatched_chromosomes,
    )
    cn_table = validate_segment_coordinates(cn_table)
    cn_table = validate_non_overlapping_segments(cn_table)
    cn_table = validate_copy_number_values(cn_table)
    if mutation_table.empty:
        raise ValueError(
            'Cannot calculate NRPCC because there are no mutations on the '
            'configured chromosomes'
        )
    mutation_table = validate_mutation_read_counts(mutation_table)
    return _calculate_nrpcc_from_validated(
        cn_table,
        mutation_table,
        purity,
        sex,
    )
def generate_segment_ids(cn_table):
    """Replace segment IDs with IDs generated from genomic coordinates."""
    cn_table = cn_table.copy()
    cn_table.loc[:, 'Segment_ID'] = (
        cn_table['Chromosome'].astype(str)
        + "-"
        + cn_table['Segment_Start'].astype(str)
        + "-"
        + cn_table['Segment_End'].astype(str)
    )
    for segment_id in cn_table['Segment_ID'].unique():
        validation.validate_segment_id(segment_id)
    return cn_table


def sort_copy_number_segments(copy_number_table):
    """Return copy-number rows in deterministic genomic coordinate order."""
    copy_number_table = copy_number_table.copy().reset_index(drop=True)
    chromosome_labels = (
        copy_number_table['Chromosome']
        .astype(str)
        .str.replace(r'^chr', '', regex=True)
    )
    numbered_chromosomes = chromosome_labels.str.fullmatch(r'[1-9]\d*')
    sex_chromosome_rank = chromosome_labels.map({
        'X': 0,
        'Y': 1,
        'Z': 2,
        'W': 3,
    })
    chromosome_group = pd.Series(
        np.select(
            [numbered_chromosomes, sex_chromosome_rank.notna()],
            [0, 1],
            default=2,
        ),
        index=copy_number_table.index,
    )
    numbered_chromosome_rank = pd.to_numeric(
        chromosome_labels.where(numbered_chromosomes),
        errors='coerce',
    )
    sort_keys = pd.DataFrame({
        'Chromosome_Group': chromosome_group,
        'Numbered_Chromosome_Rank': numbered_chromosome_rank,
        'Sex_Chromosome_Rank': sex_chromosome_rank,
        'Chromosome_Label': chromosome_labels,
        'Segment_Start': copy_number_table['Segment_Start'],
        'Segment_End': copy_number_table['Segment_End'],
    })
    ordered_indices = sort_keys.sort_values(
        [
            'Chromosome_Group',
            'Numbered_Chromosome_Rank',
            'Sex_Chromosome_Rank',
            'Chromosome_Label',
            'Segment_Start',
            'Segment_End',
        ],
        kind='mergesort',
        na_position='last',
    ).index
    return copy_number_table.iloc[ordered_indices].reset_index(drop=True)


def validate_non_overlapping_segments(copy_number_table):
    """Sort half-open copy-number intervals and reject any overlap."""
    copy_number_table = sort_copy_number_segments(copy_number_table)
    overlapping_intervals = []
    for chromosome, chromosome_table in copy_number_table.groupby(
        'Chromosome',
        sort=False,
    ):
        active_start = None
        active_end = None
        for segment in chromosome_table.itertuples(index=False):
            segment_start = int(segment.Segment_Start)
            segment_end = int(segment.Segment_End)
            if active_end is not None and segment_start < active_end:
                overlapping_intervals.append(
                    f'{chromosome}:{active_start}-{active_end} and '
                    f'{chromosome}:{segment_start}-{segment_end}'
                )
            if active_end is None or segment_end > active_end:
                active_start = segment_start
                active_end = segment_end

    if overlapping_intervals:
        raise ValueError(
            'Copy number segments must not overlap within a chromosome; '
            'overlapping interval(s): '
            + ', '.join(overlapping_intervals)
        )
    return copy_number_table


def merge_segments(
    cn_table,
    return_segment_id_map=False,
    *,
    max_merge_gap=None,
    _validated=False,
):
    """Merge consecutive equal-CN segments within an optional maximum gap."""

    max_merge_gap = validation.validate_integer(
        max_merge_gap, 'max_merge_gap', allow_none=True,
    )
    if _validated:
        cn_table = cn_table.copy()
    else:
        cn_table = validate_segment_coordinates(cn_table)
        cn_table = validate_non_overlapping_segments(cn_table)
    cn_table.loc[:,'Gain_Type'] = cn_table['Major_CN'].astype(str) + "_"+cn_table['Minor_CN'].astype(str)
    source_ids_by_index = None
    if return_segment_id_map:
        source_ids_by_index = {
            index: [str(segment_id)]
            for index, segment_id in cn_table['Segment_ID'].items()
        }
    indexes_to_delete = []
    for _, chr_data in cn_table.groupby("Chromosome"):
        for i in range(len(chr_data.index)-1):
            index = chr_data.index[i]
            forward_index= chr_data.index[i+1]

            equal_copy_number = (
                chr_data.loc[index, 'Gain_Type']
                == chr_data.loc[forward_index, 'Gain_Type']
            )
            gap = (
                int(chr_data.loc[forward_index, 'Segment_Start'])
                - int(chr_data.loc[index, 'Segment_End'])
            )
            within_maximum_gap = (
                max_merge_gap is None or gap <= max_merge_gap
            )
            if equal_copy_number and within_maximum_gap:
                
                indexes_to_delete.append(index)
                cn_table.loc[forward_index,'Segment_Start'] = cn_table.loc[index,'Segment_Start']
                if return_segment_id_map:
                    # Move the accumulated list to avoid retaining every prefix
                    # of a long run of adjacent equal-copy intervals.
                    joined = source_ids_by_index.pop(index)
                    joined.extend(source_ids_by_index[forward_index])
                    source_ids_by_index[forward_index] = joined

    merged_table = cn_table.loc[~cn_table.index.isin(indexes_to_delete)].copy()
    if not _validated:
        merged_table = validate_segment_coordinates(merged_table)
    merged_table = generate_segment_ids(merged_table)
    if not return_segment_id_map:
        return merged_table.reset_index(drop=True)

    segment_id_map = {}
    for index, merged_segment_id in merged_table['Segment_ID'].items():
        for source_segment_id in source_ids_by_index[index]:
            segment_id_map[source_segment_id] = merged_segment_id
    return merged_table.reset_index(drop=True), segment_id_map


def assign_cn_to_snv(
    snv_table,
    cn_table,
    use_supplied_segment_ids,
    drop_unmatched_snvs=False,
    *,
    _validated=False,
):
    """Attach copy number annotations using supplied IDs or genomic position."""
    if _validated:
        cn_table = cn_table.copy()
    else:
        cn_table = validate_segment_coordinates(cn_table)
        cn_table = validate_non_overlapping_segments(cn_table)
    snv_table = snv_table.copy()

    if use_supplied_segment_ids:
        cn_table['Segment_ID'] = cn_table['Segment_ID'].astype(str)
        snv_table['Segment_ID'] = snv_table['Segment_ID'].astype(str)
    else:
        cn_table = generate_segment_ids(cn_table)
        if not _validated:
            snv_table['Position'] = parse_positions(snv_table['Position'])
        # Use the same half-open ownership rule for original and merged spans.
        owners = _source_owners(cn_table, snv_table, False)
        matched_mutations = owners >= 0
        unmatched_snv_count = int((~matched_mutations).sum())
        if unmatched_snv_count:
            snv_label = 'SNV' if unmatched_snv_count == 1 else 'SNVs'
            message = (
                f'{unmatched_snv_count} unmatched {snv_label} whose '
                'Chromosome and Position do not match any copy number segment'
            )
            if not drop_unmatched_snvs:
                raise ValueError(
                    'Mutation table contains ' + message + '.'
                )
            warnings.warn(
                'Dropping ' + message + '.',
                UserWarning,
                stacklevel=2,
            )
            snv_table = snv_table.loc[matched_mutations].copy()
        snv_table['Segment_ID'] = cn_table['Segment_ID'].to_numpy()[owners[matched_mutations]]

    copy_number_annotation_columns = [
        'Chromosome',
        'Segment_ID',
        'Segment_Start',
        'Segment_End',
        'Major_CN',
        'Minor_CN',
    ]
    existing_annotation_columns = [
        column for column in copy_number_annotation_columns[2:]
        if column in snv_table.columns
    ]
    snv_table = snv_table.drop(columns=existing_annotation_columns)
    snv_table = snv_table.merge(
        cn_table[copy_number_annotation_columns],
        on=['Chromosome', 'Segment_ID'],
        how='inner',
        validate='many_to_one',
    )
    snv_table.loc[:,'Total_CN'] = snv_table['Major_CN'] + snv_table['Minor_CN']
    return snv_table
