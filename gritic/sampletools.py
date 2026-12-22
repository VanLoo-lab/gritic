import math

import numpy as np
import pandas as pd
from scipy.stats import binom
from scipy.special import logsumexp

import gritic.dataloader as dataloader
from gritic import validation
from gritic.dataloader import (
    DEFAULT_AUTOSOME_COUNT,
    DEFAULT_MAX_MERGE_GAP,
    DEFAULT_MIN_MUTATION_ALT_COUNT,
    DEFAULT_MIN_MUTATION_COVERAGE,
    DEFAULT_MIN_MUTATION_COUNT,
    DEFAULT_MIN_NRPCC,
)
from gritic.route_smc_numba import MULT_NEGATIVE_TOLERANCE

PHASE_GROUP_ORDER = {
    'non_phased': 0,
    'major': 1,
    'minor': 2,
}


def get_normal_total_copy_number(chromosome, sex):
    """Return normal-cell copy number for an autosome or sex chromosome."""
    return dataloader.get_normal_total_copy_number(chromosome, sex)


def _canonical_phase_labels(phasing):
    """Return the compact phase labels used by the grouping tables."""
    return phasing.where(phasing.notna(), 'non_phased').astype(str)


def build_sample_group_tables(mutation_table):
    """Build sample-wide count/phase dictionaries and segment weights.

    Count groups are unique read-count pairs across the sample. Phase groups
    are unique ``(Count_Group_ID, Phasing)`` pairs across the sample. Only the
    sparse segment/phase-group association carries mutation frequencies.
    """
    if mutation_table.empty:
        raise ValueError('Cannot group an empty mutation table')

    mutation_table = mutation_table.drop(
        columns=['Count_Group_ID', 'Phase_Group_ID'],
        errors='ignore',
    ).copy()
    if 'Phasing' not in mutation_table.columns:
        mutation_table['Phasing'] = np.nan

    count_columns = ['Tumor_Ref_Count', 'Tumor_Alt_Count']
    count_group_table = (
        mutation_table[count_columns]
        .drop_duplicates()
        .sort_values(count_columns, kind='mergesort')
        .reset_index(drop=True)
    )
    count_group_table.insert(
        0,
        'Count_Group_ID',
        np.arange(len(count_group_table), dtype=np.int64),
    )

    count_lookup = count_group_table.set_index(count_columns)[
        'Count_Group_ID'
    ]
    mutation_count_index = pd.MultiIndex.from_frame(
        mutation_table[count_columns]
    )
    mutation_count_groups = count_lookup.reindex(
        mutation_count_index
    ).to_numpy(dtype=np.int64)

    phase_rows = pd.DataFrame({
        'Count_Group_ID': mutation_count_groups,
        'Phasing': _canonical_phase_labels(
            mutation_table['Phasing']
        ).to_numpy(),
    })
    phase_group_table = phase_rows.drop_duplicates().copy()
    phase_group_table['_Phase_Order'] = (
        phase_group_table['Phasing'].map(PHASE_GROUP_ORDER).fillna(3)
    )
    phase_group_table = (
        phase_group_table
        .sort_values(
            ['Count_Group_ID', '_Phase_Order', 'Phasing'],
            kind='mergesort',
        )
        .drop(columns='_Phase_Order')
        .reset_index(drop=True)
    )
    phase_group_table.insert(
        0,
        'Phase_Group_ID',
        np.arange(len(phase_group_table), dtype=np.int64),
    )

    phase_lookup = phase_group_table.set_index(
        ['Count_Group_ID', 'Phasing']
    )['Phase_Group_ID']
    mutation_phase_index = pd.MultiIndex.from_frame(phase_rows)
    mutation_table['Phase_Group_ID'] = phase_lookup.reindex(
        mutation_phase_index
    ).to_numpy(dtype=np.int64)

    segment_group_table = (
        mutation_table
        .groupby(
            ['Segment_ID', 'Phase_Group_ID'],
            sort=True,
            as_index=False,
        )
        .size()
        .rename(columns={'size': 'N_Mutations'})
        .sort_values(
            ['Segment_ID', 'Phase_Group_ID'],
            kind='mergesort',
        )
        .reset_index(drop=True)
    )
    segment_group_table['Phase_Group_ID'] = segment_group_table[
        'Phase_Group_ID'
    ].astype(np.int64)
    segment_group_table['N_Mutations'] = segment_group_table[
        'N_Mutations'
    ].astype(np.int64)

    if int(segment_group_table['N_Mutations'].sum()) != len(mutation_table):
        raise AssertionError('Segment-group weights do not cover all mutations')

    return (
        mutation_table,
        count_group_table,
        phase_group_table,
        segment_group_table,
    )


def build_likelihood_context_tables(mutation_table, sex):
    """Build deterministic observation contexts and a segment/context map."""
    segment_columns = [
        'Segment_ID',
        'Chromosome',
        'Major_CN',
        'Minor_CN',
    ]
    segment_rows = mutation_table[segment_columns].drop_duplicates()
    duplicate_segments = segment_rows.duplicated('Segment_ID', keep=False)
    if duplicate_segments.any():
        raise ValueError(
            'Chromosome and copy number must be unique within each segment'
        )
    segment_rows = segment_rows.copy()
    segment_rows['Normal_Total_CN'] = [
        get_normal_total_copy_number(chromosome, sex)
        for chromosome in segment_rows['Chromosome']
    ]

    context_columns = ['Major_CN', 'Minor_CN', 'Normal_Total_CN']
    likelihood_context_table = (
        segment_rows[context_columns]
        .drop_duplicates()
        .sort_values(context_columns, kind='mergesort')
        .reset_index(drop=True)
    )
    likelihood_context_table.insert(
        0,
        'Likelihood_Context_ID',
        np.arange(len(likelihood_context_table), dtype=np.int64),
    )
    segment_context_table = (
        segment_rows[['Segment_ID'] + context_columns]
        .merge(
            likelihood_context_table,
            on=context_columns,
            how='left',
            sort=False,
            validate='many_to_one',
        )[['Segment_ID', 'Likelihood_Context_ID']]
        .sort_values('Segment_ID', kind='mergesort')
        .reset_index(drop=True)
    )
    segment_context_table['Likelihood_Context_ID'] = segment_context_table[
        'Likelihood_Context_ID'
    ].astype(np.int64)
    return likelihood_context_table, segment_context_table


def _normalised_count_log_likelihoods(
    ref_counts,
    alt_counts,
    state_vafs,
):
    """Keep finite binomial log likelihoods until the admissible states are known."""
    total_counts = ref_counts + alt_counts
    log_probabilities = binom.logpmf(
        alt_counts[None, :],
        total_counts[None, :],
        state_vafs[:, None],
    )
    peaks = np.max(log_probabilities, axis=0, initial=-np.inf)
    supported = np.isfinite(peaks)
    # Leave impossible groups at -inf so the segment can identify the
    # observation, its phasing and its read counts in the error message.
    centered = log_probabilities[:, supported] - peaks[supported]
    log_probabilities[:, supported] = centered - np.log(
        np.exp(centered).sum(axis=0)
    )
    return log_probabilities


def build_count_group_likelihood_table(
    count_group_table,
    phase_group_table,
    segment_group_table,
    likelihood_context_table,
    segment_context_table,
    purity,
    subclone_table,
    min_alt,
):
    """Calculate each observed ``(context, count-group)`` likelihood once."""
    observed_pairs = (
        segment_group_table[['Segment_ID', 'Phase_Group_ID']]
        .merge(
            phase_group_table,
            on='Phase_Group_ID',
            how='left',
            sort=False,
            validate='many_to_one',
        )
        .merge(
            segment_context_table,
            on='Segment_ID',
            how='left',
            sort=False,
            validate='many_to_one',
        )[['Likelihood_Context_ID', 'Count_Group_ID']]
        .drop_duplicates()
        .sort_values(
            ['Likelihood_Context_ID', 'Count_Group_ID'],
            kind='mergesort',
        )
        .reset_index(drop=True)
    )
    if observed_pairs.isna().any().any():
        raise AssertionError('Grouping tables contain an unresolved key')

    max_major_cn = int(likelihood_context_table['Major_CN'].max())
    n_subclones = 0 if subclone_table is None else len(subclone_table)
    log_probability_columns = [
        f'Log_Prob_Mult_{multiplicity}'
        for multiplicity in range(1, max_major_cn + 1)
    ]
    log_probability_columns.extend(
        f'Log_Prob_Subclone_{index}' for index in range(n_subclones)
    )
    log_probability_values = np.full(
        (len(observed_pairs), len(log_probability_columns)),
        np.nan,
        dtype=np.float64,
    )
    count_lookup = count_group_table.set_index('Count_Group_ID')

    detection = {}
    for context in likelihood_context_table.itertuples(index=False):
        context_mask = observed_pairs['Likelihood_Context_ID'].eq(
            context.Likelihood_Context_ID
        )
        if not context_mask.any():
            continue
        context_count_ids = observed_pairs.loc[
            context_mask,
            'Count_Group_ID',
        ].to_numpy(dtype=np.int64)
        context_counts = count_lookup.loc[context_count_ids]
        ref_counts = context_counts['Tumor_Ref_Count'].to_numpy(
            dtype=np.int64
        )
        alt_counts = context_counts['Tumor_Alt_Count'].to_numpy(
            dtype=np.int64
        )
        total_cn = context.Major_CN + context.Minor_CN
        mult_one_vaf = purity / (
            total_cn * purity
            + context.Normal_Total_CN * (1 - purity)
        )
        clonal_multiplicities = np.arange(
            1,
            context.Major_CN + 1,
            dtype=np.float64,
        )
        if subclone_table is None:
            state_multiplicities = clonal_multiplicities
        else:
            state_multiplicities = np.concatenate((
                clonal_multiplicities,
                subclone_table['Subclone_CCF'].to_numpy(dtype=np.float64),
            ))
        state_vafs = np.minimum(1, mult_one_vaf * state_multiplicities)
        depths = np.unique(ref_counts + alt_counts)
        detection[context.Likelihood_Context_ID] = (
            depths, log_binomial_tails(depths, state_vafs, min_alt),
        )
        context_log_probabilities = _normalised_count_log_likelihoods(
            ref_counts,
            alt_counts,
            state_vafs,
        ).T
        context_row_indices = np.flatnonzero(context_mask.to_numpy())
        log_probability_values[
            context_row_indices,
            :context.Major_CN,
        ] = context_log_probabilities[:, :context.Major_CN]
        if n_subclones:
            log_probability_values[
                context_row_indices,
                max_major_cn:,
            ] = context_log_probabilities[:, context.Major_CN:]

    log_probability_table = pd.DataFrame(
        log_probability_values,
        columns=log_probability_columns,
    )
    return pd.concat(
        [observed_pairs, log_probability_table],
        axis=1,
    ), detection


def get_major_cn_mode_from_cn_table(cn_table, *, _validated=False):
    if _validated:
        cn_table = cn_table.copy()
    else:
        cn_table = dataloader.validate_segment_coordinates(cn_table)
        cn_table = dataloader.validate_non_overlapping_segments(cn_table)
    cn_table['Segment_Width'] = (
        dataloader.get_segment_widths(cn_table)
    )
    major_cn_mode = cn_table.groupby('Major_CN')['Segment_Width'].sum().idxmax()
    return major_cn_mode

def get_major_cn_mode(sample):
    cn_table = sample.cn_table.copy()
    normalized_chromosomes = (
        cn_table['Chromosome']
        .astype(str)
        .str.replace(r'^chr', '', regex=True)
    )
    cn_table = cn_table.loc[
        normalized_chromosomes.isin(sample.autosomes)
    ].copy()
    if cn_table.empty:
        raise ValueError(
            'Cannot infer WGD status because the copy number table contains '
            'no segments on the configured numbered autosomes'
        )
    return get_major_cn_mode_from_cn_table(cn_table, _validated=True)

def log_binomial_tails(depths, state_vafs, min_alt):
    """Log P(ALT >= min_alt | depth, state), retaining tiny positive tails."""
    n = np.asarray(depths, dtype=np.int64)
    p = np.asarray(state_vafs, dtype=float)
    if min_alt == 0:
        return np.zeros((n.size, p.size))
    tails = binom.sf(min_alt - 1, n[:, None], p)
    with np.errstate(divide='ignore'):
        result = np.log(tails)
    # When sf underflows, the right tail is decreasing. Sum it relative
    # to the first term without allocating an array proportional to depth.
    tiny = (tails < np.finfo(float).tiny) & (p > 0) & (n[:, None] >= min_alt)
    for row, col in zip(*np.nonzero(tiny)):
        depth, vaf = int(n[row]), float(p[col])
        total = term = 1.0
        for a in range(min_alt, depth):
            term *= (depth - a) * vaf / ((a + 1) * (1 - vaf))
            if total + term == total:
                break
            total += term
        result[row, col] = binom.logpmf(min_alt, depth, vaf) + math.log(total)
    return result


def nonnegative_multiplicity_mass(values, *, out=None):
    """Remove roundoff at zero before normalizing mutation opportunities."""
    if np.any(values < -MULT_NEGATIVE_TOLERANCE):
        raise ValueError('Material negative multiplicity mass')
    return np.maximum(values, 0.0, out=out)


class PhaseData:
    """Observation rows and depth rows for the same SNVs and admissible states."""

    def __init__(self, log_probabilities, weights, log_tails, depth_weights):
        self.log_probabilities = np.ascontiguousarray(log_probabilities, dtype=float)
        self.log_tails = np.ascontiguousarray(log_tails, dtype=float)
        for counts in (weights, depth_weights):
            if not np.issubdtype(np.asarray(counts).dtype, np.integer):
                raise ValueError('Read and depth frequencies must be integers')
        self.weights = np.ascontiguousarray(weights, dtype=np.int64)
        self.depth_weights = np.ascontiguousarray(depth_weights, dtype=np.int64)
        for rows, counts in ((self.log_probabilities, self.weights),
                             (self.log_tails, self.depth_weights)):
            if (rows.ndim != 2 or rows.shape[1] != self.log_probabilities.shape[1]
                    or counts.shape != (len(rows),) or not len(rows) or np.any(counts <= 0)):
                raise ValueError('Expected matching grouped likelihoods and positive counts')
            if np.isnan(rows).any() or np.any(rows > 0):
                raise ValueError('Log probabilities must be nonpositive and defined')
        if self.weights.sum() != self.depth_weights.sum():
            raise ValueError('Read and depth frequencies must cover the same SNVs')
        with np.errstate(under='ignore'):
            self.probabilities = np.exp(self.log_probabilities)
            self.tails = np.exp(self.log_tails)
        if not np.allclose(self.probabilities.sum(axis=1), 1., rtol=0, atol=1e-8):
            raise ValueError('Every grouped read likelihood must sum to one')

    def log_likelihood(self, states):
        """Independent log-space score for fixed routes and reference calculations."""
        with np.errstate(divide='ignore'):
            log_w = np.log(nonnegative_multiplicity_mass(states))
        result = np.full(len(states), -np.inf)
        # Bound temporary storage even when verifying many particles at once.
        size = max(1, 1_000_000 // self.log_probabilities.size)
        for start in range(0, len(states), size):
            sl = slice(start, start + size)
            w = log_w[sl, None, :]
            top = logsumexp(w + self.log_probabilities, axis=2) @ self.weights
            bottom = logsumexp(w + self.log_tails, axis=2) @ self.depth_weights
            np.subtract(top, bottom, out=result[sl], where=np.isfinite(bottom))
        return result


class MultProbabilityStore:
    def __init__(self, non_phased, major, minor, combined, major_cn, minor_cn, n_subclones,
                 *, segment_id=None):
        self.non_phased, self.major, self.minor = non_phased, major, minor
        if combined is None:
            raise ValueError('No combined observations')
        self.combined = combined
        self.use_non_phased = non_phased is not None
        self.use_major = major is not None
        self.use_minor = minor is not None
        self.major_cn, self.minor_cn = major_cn, minor_cn
        self.n_subclones = n_subclones
        self.segment_id = segment_id
        if combined.log_probabilities.shape[1] != major_cn + n_subclones:
            raise ValueError('Combined likelihood columns disagree with copy number and peak count')
        self.n_mutations = int(combined.weights.sum())
        self._expected_state_columns = 2 * major_cn + minor_cn + n_subclones
        # The final subclone columns are shared by all three phasing blocks.
        self.blocks = []
        offset = 0
        for phase, width in ((non_phased, major_cn), (major, major_cn), (minor, minor_cn)):
            if phase is not None:
                if phase.log_probabilities.shape[1] != width + n_subclones:
                    raise ValueError('Likelihood columns disagree with copy number and peak count')
                indices = np.r_[offset:offset+width, 2*major_cn+minor_cn:self._expected_state_columns]
                self.blocks.append((phase, indices))
            offset += width
        if sum(int(phase.weights.sum()) for phase, _ in self.blocks) != self.n_mutations:
            raise ValueError('Phase groups must cover the combined observations exactly once')

    def has_detectable_states(self, possible_clonal_states):
        """Every read and depth must be supported on this same prior slice."""
        possible = np.r_[possible_clonal_states, np.ones(self.n_subclones, dtype=bool)]
        for phase, indices in self.blocks:
            for matrix in (phase.log_probabilities, phase.log_tails):
                if not np.isfinite(matrix[:, possible[indices]]).any(axis=1).all():
                    return False
        return True

    def evaluate_likelihood_array(self, full_states):
        if full_states.shape[1] != self._expected_state_columns:
            raise ValueError('Invalid multiplicity state width')
        ll = np.zeros(len(full_states))
        for phase, indices in self.blocks:
            ll += phase.log_likelihood(full_states[:, indices])
        return ll


class Sample:

    def __init__(
        self,
        mutation_table,
        cn_table,
        subclone_table,
        sample_id,
        purity,
        sex=None,
        merge_cn=True,
        drop_unmatched_snvs=False,
        drop_unmatched_chromosomes=False,
        min_mutation_alt_count=DEFAULT_MIN_MUTATION_ALT_COUNT,
        min_mutation_coverage=DEFAULT_MIN_MUTATION_COVERAGE,
        autosome_count=DEFAULT_AUTOSOME_COUNT,
        *,
        max_merge_gap=DEFAULT_MAX_MERGE_GAP,
        min_mutation_count=DEFAULT_MIN_MUTATION_COUNT,
        min_nrpcc=DEFAULT_MIN_NRPCC,
        drop_unrecognized_phasing=False,
    ):

        self.sample_id = validation.validate_sample_id(sample_id)
        self.purity = validation.validate_proportion(
            purity, 'purity', allow_zero=False,
        )
        sex = dataloader.validate_sex_karyotype(sex)
        self.autosome_count = validation.validate_integer(
            autosome_count, 'autosome_count', minimum=1,
        )
        self.autosomes = dataloader.get_autosome_labels(self.autosome_count)
        self.merge_cn = merge_cn
        self.max_merge_gap = validation.validate_integer(
            max_merge_gap, 'max_merge_gap', allow_none=True,
        )
        self.drop_unmatched_snvs = drop_unmatched_snvs
        self.drop_unmatched_chromosomes = drop_unmatched_chromosomes
        self.drop_unrecognized_phasing = drop_unrecognized_phasing
        self.min_mutation_alt_count = validation.validate_integer(
            min_mutation_alt_count,
            'min_mutation_alt_count',
        )
        self.min_mutation_coverage = validation.validate_integer(
            min_mutation_coverage,
            'min_mutation_coverage',
        )
        self.min_mutation_count = validation.validate_integer(
            min_mutation_count,
            'min_mutation_count',
        )
        self.min_nrpcc = validation.validate_nonnegative_number(
            min_nrpcc,
            'min_nrpcc',
        )
        prepared = dataloader.prepare_sample_inputs(
            cn_table,
            mutation_table,
            sex=sex,
            autosome_count=self.autosome_count,
            merge_cn=self.merge_cn,
            max_merge_gap=self.max_merge_gap,
            drop_unmatched_snvs=drop_unmatched_snvs,
            drop_unmatched_chromosomes=drop_unmatched_chromosomes,
            drop_unrecognized_phasing=drop_unrecognized_phasing,
            min_mutation_alt_count=self.min_mutation_alt_count,
            min_mutation_coverage=self.min_mutation_coverage,
            min_mutation_count=self.min_mutation_count,
            purity=self.purity,
            min_nrpcc=self.min_nrpcc,
        )
        self.sex = prepared.sex
        self.chromosome_order = [
            *self.autosomes,
            *dataloader.SEX_CHROMOSOME_PAIR[self.sex],
        ]
        self.cn_table = prepared.source_copy_number_table
        self.copy_number_table = prepared.copy_number_table
        self.mutation_table = prepared.mutation_table
        self.supplied_segment_id_map = prepared.supplied_segment_id_map
        self.nrpcc = prepared.nrpcc
        self.mean_coverage = prepared.mean_coverage
        self.tumor_ploidy = prepared.tumor_ploidy
        self.subclone_table = self.format_subclone_table(subclone_table)
        (
            self.mutation_table,
            self.count_group_table,
            self.phase_group_table,
            self.segment_group_table,
        ) = build_sample_group_tables(self.mutation_table)
        (
            self.likelihood_context_table,
            self.segment_context_table,
        ) = build_likelihood_context_tables(
            self.mutation_table,
            self.sex,
        )
        self.count_group_likelihood_table, self._detection = (
            build_count_group_likelihood_table(
                self.count_group_table,
                self.phase_group_table,
                self.segment_group_table,
                self.likelihood_context_table,
                self.segment_context_table,
                self.purity,
                self.subclone_table,
                self.min_mutation_alt_count,
            )
        )
        self.segments = self.get_segments(_validated=True)

    @staticmethod
    def format_subclone_table(subclone_table):
        if subclone_table is None:
            return None

        table = dataloader.validate_subclone_values(subclone_table)
        return None if table.empty else table

    def get_segments(self,min_mutations=0, *, _validated=False):
        segments = []
        sample_group_tables = {
            'detection': self._detection,
            'count_group_table': self.count_group_table,
            'phase_group_table': self.phase_group_table,
            'segment_group_table': self.segment_group_table,
            'likelihood_context_table': self.likelihood_context_table,
            'segment_context_table': self.segment_context_table,
            'count_group_likelihood_table': (
                self.count_group_likelihood_table
            ),
        }
        for _,segment_table in self.mutation_table.groupby('Segment_ID'):
            if len(segment_table.index) >= min_mutations:
                segment = Segment(
                    segment_table,
                    self.subclone_table,
                    self.purity,
                    self.sex,
                    min_mutation_alt_count=self.min_mutation_alt_count,
                    min_mutation_coverage=self.min_mutation_coverage,
                    _validated=_validated,
                    _sample_group_tables=sample_group_tables,
                )
                segments.append(segment)
        return segments
    
    def get_mutation_table(self):
        mutation_table = pd.concat([segment.mutation_table for segment in self.segments])
        return self.sort_table_by_chromosome(mutation_table)

    def get_count_group_table(self):
        return self.count_group_table.copy()

    def get_phase_group_table(self):
        return self.phase_group_table.copy()

    def get_likelihood_context_table(self):
        return self.likelihood_context_table.copy()

    def get_segment_context_table(self):
        return self.segment_context_table.copy()

    def get_count_group_likelihood_table(self):
        return self.count_group_likelihood_table.copy()

    def get_segment_group_table(self):
        return self.segment_group_table.copy()
    
    def get_subclone_table(self):
        return self.subclone_table
    
    
    def sort_table_by_chromosome(self,table):
        table =table.copy()
        table['Chromosome'] = pd.Categorical(table['Chromosome'],categories=self.chromosome_order)
        return table.sort_values(by=['Chromosome','Segment_Start']).reset_index(drop=True)


class Segment:
    
    def __init__(
        self,
        mutation_table,
        subclone_table,
        purity,
        sex,
        min_mutation_alt_count=DEFAULT_MIN_MUTATION_ALT_COUNT,
        min_mutation_coverage=DEFAULT_MIN_MUTATION_COVERAGE,
        *,
        _validated=False,
        _sample_group_tables=None,
    ):
        if _validated:
            self.mutation_table = mutation_table.copy().reset_index(drop=True)
        else:
            self.mutation_table = dataloader.validate_mutation_read_counts(
                mutation_table
            )
            self.mutation_table = dataloader.validate_segment_coordinates(
                self.mutation_table
            ).reset_index(drop=True)
            self.mutation_table = dataloader.validate_copy_number_values(self.mutation_table)
            if 'Phasing' in self.mutation_table:
                self.mutation_table = dataloader.validate_or_drop_phasing_labels(self.mutation_table)
                dataloader.validate_phasing_copy_number_consistency(self.mutation_table)
        if 'Phasing' not in self.mutation_table.columns:
            self.mutation_table['Phasing'] = np.nan
        self.n_mutations = len(self.mutation_table.index)
        if subclone_table is None:
            self.subclone_table = None
        elif _validated:
            self.subclone_table = subclone_table.copy()
        else:
            self.subclone_table = dataloader.validate_subclone_values(
                subclone_table
            )
        self.sex = sex
        self.min_mutation_alt_count = validation.validate_integer(
            min_mutation_alt_count,
            'min_mutation_alt_count',
        )
        self.min_mutation_coverage = validation.validate_integer(
            min_mutation_coverage, 'min_mutation_coverage',
        )
        alt = self.mutation_table['Tumor_Alt_Count']
        depth = alt + self.mutation_table['Tumor_Ref_Count']
        if (alt < self.min_mutation_alt_count).any() or (depth < self.min_mutation_coverage).any():
            raise ValueError('Segment contains reads below the ALT or depth threshold')
        self.n_subclones = self.get_n_subclones()
        self.purity = validation.validate_proportion(
            purity, 'purity', allow_zero=False,
        )

        self.segment_id = validation.validate_segment_id(self.get_unique_attribute_from_table('Segment_ID'))

        self.major_cn = self.get_unique_attribute_from_table('Major_CN')
        self.minor_cn = self.get_unique_attribute_from_table('Minor_CN')
        self.total_cn = self.major_cn + self.minor_cn

        self.chromosome = self.get_unique_attribute_from_table('Chromosome')
        self.start = self.get_unique_attribute_from_table('Segment_Start')
        self.end = self.get_unique_attribute_from_table('Segment_End')
        self.width = int(self.end) - int(self.start)

        self.assign_mutation_groups(_sample_group_tables)
        self.multiplicity_probabilities = self.get_multiplicity_probabilities()

    def __str__(self):
        if self.n_mutations ==1:
            mutation_text = 'Mutation'
        else:
            mutation_text ='Mutations'
        return f"{self.segment_id}- {self.major_cn}+{self.minor_cn} - {self.n_mutations} {mutation_text}"
    
    def get_n_subclones(self):
        if self.subclone_table is None:
            return 0
        return len(self.subclone_table.index)
    
    def get_unique_attribute_from_table(self,attribute):
        if len(self.mutation_table[attribute].unique()) >1:
            raise ValueError(f"Attribute {attribute} is not unique for segment")
        return self.mutation_table[attribute].iloc[0]

    
    def assign_mutation_groups(self, sample_group_tables=None):
        """Attach this segment to the sample-wide grouping dictionaries."""
        represented_sex_chromosomes = (
            set(self.mutation_table['Chromosome'].unique())
            & {'X', 'Y', 'Z', 'W'}
        )
        if represented_sex_chromosomes and self.sex is None:
            raise ValueError(
                'sex must be specified when timing sex-chromosome segments'
            )

        if sample_group_tables is None:
            (
                self.mutation_table,
                count_group_dictionary,
                phase_group_dictionary,
                segment_group_table,
            ) = build_sample_group_tables(self.mutation_table)
            (
                likelihood_context_table,
                segment_context_table,
            ) = build_likelihood_context_tables(
                self.mutation_table,
                self.sex,
            )
            count_group_likelihood_table, detection = (
                build_count_group_likelihood_table(
                    count_group_dictionary,
                    phase_group_dictionary,
                    segment_group_table,
                    likelihood_context_table,
                    segment_context_table,
                    self.purity,
                    self.subclone_table,
                    self.min_mutation_alt_count,
                )
            )
        else:
            detection = sample_group_tables['detection']
            required_tables = {
                'count_group_table',
                'phase_group_table',
                'segment_group_table',
                'likelihood_context_table',
                'segment_context_table',
                'count_group_likelihood_table',
            }
            missing_tables = required_tables - set(sample_group_tables)
            if missing_tables:
                raise ValueError(
                    'Missing sample grouping tables: '
                    + ', '.join(sorted(missing_tables))
                )
            count_group_dictionary = sample_group_tables[
                'count_group_table'
            ]
            phase_group_dictionary = sample_group_tables[
                'phase_group_table'
            ]
            segment_group_table = sample_group_tables[
                'segment_group_table'
            ]
            likelihood_context_table = sample_group_tables[
                'likelihood_context_table'
            ]
            segment_context_table = sample_group_tables[
                'segment_context_table'
            ]
            count_group_likelihood_table = sample_group_tables[
                'count_group_likelihood_table'
            ]

        segment_context = segment_context_table.loc[
            segment_context_table['Segment_ID'].eq(self.segment_id)
        ]
        if len(segment_context) != 1:
            raise ValueError(
                f'Expected one likelihood context for {self.segment_id}'
            )
        self.likelihood_context_id = int(
            segment_context.iloc[0]['Likelihood_Context_ID']
        )
        context_row = likelihood_context_table.loc[
            likelihood_context_table['Likelihood_Context_ID'].eq(
                self.likelihood_context_id
            )
        ]
        if len(context_row) != 1:
            raise ValueError(
                f'Likelihood context {self.likelihood_context_id} is missing'
            )
        self._depths, self._log_tails = detection[self.likelihood_context_id]
        self.normal_total_cn = int(context_row.iloc[0]['Normal_Total_CN'])
        if (
            int(context_row.iloc[0]['Major_CN']) != self.major_cn
            or int(context_row.iloc[0]['Minor_CN']) != self.minor_cn
        ):
            raise ValueError('Likelihood context copy number does not match')

        self.segment_group_table = (
            segment_group_table.loc[
                segment_group_table['Segment_ID'].eq(self.segment_id)
            ]
            .sort_values('Phase_Group_ID', kind='mergesort')
            .reset_index(drop=True)
            .copy()
        )
        if self.segment_group_table.empty:
            raise ValueError(f'No mutation groups exist for {self.segment_id}')

        phase_group_table = self.segment_group_table.merge(
            phase_group_dictionary,
            on='Phase_Group_ID',
            how='left',
            sort=False,
            validate='many_to_one',
        )
        if phase_group_table[['Count_Group_ID', 'Phasing']].isna().any().any():
            raise AssertionError('Segment references an unknown phase group')
        self.phase_group_table = phase_group_table[[
            'Segment_ID',
            'Phase_Group_ID',
            'Count_Group_ID',
            'Phasing',
            'N_Mutations',
        ]].copy()

        count_weights = (
            self.phase_group_table
            .groupby('Count_Group_ID', sort=True, as_index=False)[
                'N_Mutations'
            ]
            .sum()
        )
        segment_count_groups = count_group_dictionary.merge(
            count_weights,
            on='Count_Group_ID',
            how='inner',
            sort=False,
            validate='one_to_one',
        )
        context_likelihoods = count_group_likelihood_table.loc[
            count_group_likelihood_table['Likelihood_Context_ID'].eq(
                self.likelihood_context_id
            )
        ].drop(columns='Likelihood_Context_ID')
        segment_count_groups = segment_count_groups.merge(
            context_likelihoods,
            on='Count_Group_ID',
            how='left',
            sort=False,
            validate='one_to_one',
        ).sort_values('Count_Group_ID', kind='mergesort').reset_index(
            drop=True
        )
        probability_columns = [
            column
            for column in segment_count_groups.columns
            if column.startswith('Log_Prob_')
        ]
        required_probability_columns = [
            f'Log_Prob_Mult_{multiplicity}'
            for multiplicity in range(1, self.major_cn + 1)
        ]
        required_probability_columns.extend(
            f'Log_Prob_Subclone_{index}'
            for index in range(self.n_subclones)
        )
        missing_probabilities = (
            set(required_probability_columns) - set(probability_columns)
        )
        if missing_probabilities:
            raise ValueError(
                'Missing count-group probabilities: '
                + ', '.join(sorted(missing_probabilities))
            )
        if segment_count_groups[required_probability_columns].isna().any().any():
            raise ValueError('Count-group likelihood lookup is incomplete')
        segment_count_groups.insert(0, 'Segment_ID', self.segment_id)
        self.count_group_table = segment_count_groups

        observed_phase_counts = self.mutation_table[
            'Phase_Group_ID'
        ].value_counts(sort=False).sort_index()
        expected_phase_counts = self.segment_group_table.set_index(
            'Phase_Group_ID'
        )['N_Mutations'].sort_index()
        if not observed_phase_counts.equals(expected_phase_counts):
            raise AssertionError('Mutation/segment-group mapping is inconsistent')
        if int(self.count_group_table['N_Mutations'].sum()) != self.n_mutations:
            raise AssertionError('Count-group weights do not cover the segment')
        if int(self.phase_group_table['N_Mutations'].sum()) != self.n_mutations:
            raise AssertionError('Phase-group weights do not cover the segment')

    def get_count_group_table(self):
        return self.count_group_table.copy()

    def get_phase_group_table(self):
        return self.phase_group_table.copy()

    def _phase_data(self, phase):
        if phase == 'all':
            source = self.count_group_table
            weights = source['N_Mutations'].to_numpy(dtype=np.int64)
        else:
            groups = self.phase_group_table.loc[self.phase_group_table['Phasing'].eq(phase)]
            if groups.empty:
                return None
            source = self.count_group_table.set_index('Count_Group_ID').loc[groups['Count_Group_ID']]
            weights = groups['N_Mutations'].to_numpy(dtype=np.int64)
        width = self.minor_cn if phase == 'minor' else self.major_cn
        names = [f'Log_Prob_Mult_{m}' for m in range(1, width + 1)]
        names.extend(f'Log_Prob_Subclone_{j}' for j in range(self.n_subclones))
        log_evidence = source[names].to_numpy(dtype=float)
        constants = logsumexp(log_evidence, axis=1)
        unsupported = np.flatnonzero(~np.isfinite(constants))
        if unsupported.size:
            row = source.iloc[unsupported[0]]
            raise ValueError(
                f'Segment {self.segment_id}, phase {phase}, '
                f'Tumor_Ref_Count={int(row.Tumor_Ref_Count)}, '
                f'Tumor_Alt_Count={int(row.Tumor_Alt_Count)}: '
                'observation has zero likelihood in every admissible state'
            )
        log_evidence = log_evidence - constants[:, None]
        totals = source['Tumor_Ref_Count'].to_numpy() + source['Tumor_Alt_Count'].to_numpy()
        depths, group = np.unique(totals, return_inverse=True)
        depth_counts = np.zeros(depths.size, dtype=np.int64)
        np.add.at(depth_counts, group, weights)
        rows = np.searchsorted(self._depths, depths)
        columns = np.r_[:width, self.major_cn:self.major_cn + self.n_subclones]
        return PhaseData(log_evidence, weights, self._log_tails[np.ix_(rows, columns)], depth_counts)

    def get_multiplicity_probabilities(self):
        unphased, major, minor = (self._phase_data(phase) for phase in PHASE_GROUP_ORDER)
        combined = unphased if major is None and minor is None else self._phase_data('all')
        return MultProbabilityStore(
            unphased, major, minor, combined, self.major_cn, self.minor_cn, self.n_subclones,
            segment_id=self.segment_id,
        )

    def get_info_dict(self):
        return {
            'Segment_ID': self.segment_id,
            'Chromosome': self.chromosome,
            'Segment_Start': self.start,
            'Segment_End': self.end,
            'Major_CN': self.major_cn,
            'Minor_CN': self.minor_cn,
            'Total_CN': self.total_cn,
            'N_Mutations': self.n_mutations,
        }
