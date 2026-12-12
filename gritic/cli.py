import argparse
import json
import traceback
from zipfile import BadZipFile

from gritic import dataloader, gritictimer, distributiontools, progress, sampletools, tableio, validation
from gritic.dataloader import load_subclone_table
from gritic.outcomes import EXIT_INELIGIBLE, IneligibleSampleError


def nonnegative_integer(value):
    try:
        return validation.validate_integer(int(value), 'value')
    except (TypeError, ValueError, OverflowError) as error:
        raise argparse.ArgumentTypeError('must be a non-negative integer') from error


def positive_integer(value):
    try:
        return validation.validate_integer(int(value), 'value', minimum=1)
    except (TypeError, ValueError, OverflowError) as error:
        raise argparse.ArgumentTypeError('must be a positive integer') from error


def random_seed(value):
    try:
        return validation.validate_integer(
            int(value), 'random_seed', maximum=2**64 - 1,
        )
    except (TypeError, ValueError, OverflowError) as error:
        raise argparse.ArgumentTypeError(
            'must be an integer between 0 and 2**64 - 1'
        ) from error


def unit_interval_number(value):
    try:
        return validation.validate_proportion(float(value), 'value')
    except (TypeError, ValueError, OverflowError) as error:
        raise argparse.ArgumentTypeError(
            'must be a finite number between 0 and 1'
        ) from error


def build_interval_config(args):
    return distributiontools.TimingIntervalConfig(
        route_gain=distributiontools.IntervalSpec(
            args.route_gain_interval_width,
            args.route_gain_interval_method,
        ),
        wgd_overlap=distributiontools.IntervalSpec(
            args.wgd_overlap_interval_width,
            args.wgd_overlap_interval_method,
        ),
        sample_wgd=distributiontools.IntervalSpec(
            args.wgd_timing_interval_width,
            args.wgd_timing_interval_method,
        ),
        posterior_summary=distributiontools.IntervalSpec(
            args.posterior_summary_interval_width,
            args.posterior_summary_interval_method,
        ),
    )


def build_parser():
    parser = argparse.ArgumentParser(
        allow_abbrev=False,
        description=(
            'Time copy-number gains from mutation, copy-number, and optional '
            'subclone tables. Use - for one table on standard input. Progress '
            'and diagnostics go to standard error and the result goes to standard output.'
        ),
    )
    required_arguments = parser.add_argument_group('Required run arguments')
    output_arguments = parser.add_argument_group('Output handling')
    genome_and_input_arguments = parser.add_argument_group(
        'Genome and input handling'
    )
    mutation_arguments = parser.add_argument_group(
        'Mutation filtering and detection correction'
    )
    subclone_arguments = parser.add_argument_group('Subclone handling')
    inference_arguments = parser.add_argument_group(
        'Inference model and WGD calling'
    )
    reported_interval_arguments = parser.add_argument_group(
        'Reported timing intervals'
    )

    required_arguments.add_argument(
        '--mutation-table',
        required=True,
        help=(
            'A tab separated file containing Chromosome, Tumor_Ref_Count, '
            'Tumor_Alt_Count, and either Mutation_ID or Position. Mutation_ID '
            'takes precedence; otherwise the non-negative integer Position '
            'is used to generate GRITIC_Mutation_ID. Position is additionally '
            'required '
            'to assign copy number unless both input tables contain '
            'Segment_ID. '
            'The selected values must be unique within each source segment; '
            'GRITIC emits a sample-unique GRITIC_Mutation_ID.'
        ),
    )
    required_arguments.add_argument(
        '--copy-number-table',
        required=True,
        help=(
            'A tab separated file containing Chromosome, Segment_Start, '
            'Segment_End, Major_CN, Minor_CN and optionally Segment_ID. Copy '
            'numbers must be non-negative integers with Major_CN greater than '
            'or equal to Minor_CN.'
        ),
    )
    required_arguments.add_argument(
        '--purity',
        type=validation.positive_unit_interval_number,
        required=True,
        help=(
            'The purity of the sample as determined by the copy number '
            'caller; must be greater than 0 and at most 1.'
        ),
    )
    required_arguments.add_argument(
        '--sample-id',
        required=True,
        type=validation.validate_sample_id,
        help=(
            'A scheduler-safe ASCII sample ID matching [A-Za-z0-9_][A-Za-z0-9_.-]* '
            'and usable as a portable output filename prefix.'
        ),
    )
    required_arguments.add_argument(
        '--sample-dir',
        required=True,
        help=(
            'Directory for this sample. GRITIC writes its output directly '
            'here; use the same --sample-dir for MUTIC and SIGTIC.'
        ),
    )
    output_arguments.add_argument(
        '--details', action='store_true',
        help='Show individual segment and batch details on standard error.',
    )
    output_arguments.add_argument(
        '--no-diagnostics',
        dest='write_diagnostics',
        action='store_false',
        help='Do not write the run diagnostics JSON (written by default).',
    )
    output_arguments.add_argument(
        '--overwrite',
        action='store_true',
        help=(
            'Reuse the existing sample directory and its '
            'subdirectories, overwriting files with matching names. Other '
            'files are preserved. By default the sample directory must '
            'not exist, even if empty.'
        ),
    )
    genome_and_input_arguments.add_argument(
        '--autosome-count',
        type=positive_integer,
        default=sampletools.DEFAULT_AUTOSOME_COUNT,
        help=(
            'Number of numbered autosomes in the organism. This defines the '
            'accepted numbered chromosome labels and the chromosomes '
            'eligible for WGD inference (default: 22).'
        ),
    )
    genome_and_input_arguments.add_argument(
        '--sample-sex',
        default=None,
        choices=('XX', 'XY', 'ZZ', 'ZW'),
        help=(
            'Override the sample sex with XX, XY, ZZ, or ZW. If omitted, '
            'GRITIC infers the sex-chromosome system and karyotype from X, Y, '
            'Z, and W copy-number segments. XX accepts X, XY accepts X/Y, ZZ '
            'accepts Z, and ZW accepts Z/W.'
        ),
    )
    genome_and_input_arguments.add_argument(
        '--drop-unmatched-chromosomes',
        action='store_true',
        help=(
            'Drop copy-number and mutation rows whose Chromosome is outside '
            'the configured autosomes and sex karyotype, and warn with the '
            'number dropped. By default, unmatched chromosomes raise an '
            'error.'
        ),
    )
    genome_and_input_arguments.add_argument(
        '--drop-unmatched-snvs',
        action='store_true',
        help=(
            'Drop mutations that cannot be matched to a copy-number segment, '
            'whether matching by Segment_ID or Position, and emit one warning '
            'with the number dropped. By default, unmatched mutations raise '
            'an error.'
        ),
    )
    genome_and_input_arguments.add_argument(
        '--drop-unrecognized-phasing',
        action='store_true',
        help=(
            'Drop mutations whose non-missing Phasing value is not major or '
            'minor, and warn with the number dropped. By default, '
            'unrecognized phasing values raise an error.'
        ),
    )
    genome_and_input_arguments.add_argument(
        '--keep-adjacent-segments',
        dest='merge_adjacent_segments',
        action='store_false',
        default=True,
        help=(
            'Keep retained copy-number intervals separate. Zero-copy '
            'intervals and those below --min-mutation-count are still '
            'removed. By default, GRITIC merges consecutive retained '
            'segments on the same chromosome with identical Major_CN '
            'and Minor_CN.'
        ),
    )
    genome_and_input_arguments.add_argument(
        '--max-merge-gap',
        type=nonnegative_integer,
        default=sampletools.DEFAULT_MAX_MERGE_GAP,
        metavar='BASES',
        help=(
            'Maximum gap in bases between consecutive retained '
            'equal-copy-number segments that may be merged, including '
            'removed intervals. By default there is no maximum; use 0 '
            'to merge only intervals that touch.'
        ),
    )
    mutation_arguments.add_argument(
        '--min-mutation-count',
        type=nonnegative_integer,
        default=sampletools.DEFAULT_MIN_MUTATION_COUNT,
        help=(
            'Minimum retained mutations required to keep a source '
            'copy-number segment, counted after per-mutation read filters '
            'and before merging (default: 4). Mutations assigned to dropped '
            'segments are removed with them.'
        ),
    )
    mutation_arguments.add_argument(
        '--min-mutation-alt-count',
        type=nonnegative_integer,
        default=sampletools.DEFAULT_MIN_MUTATION_ALT_COUNT,
        help=(
            'Minimum Tumor_Alt_Count required to retain a mutation '
            '(default: 3).'
        ),
    )
    mutation_arguments.add_argument(
        '--min-mutation-coverage',
        type=nonnegative_integer,
        default=sampletools.DEFAULT_MIN_MUTATION_COVERAGE,
        help=(
            'Minimum Tumor_Ref_Count + Tumor_Alt_Count required to retain a '
            'mutation (default: 10).'
        ),
    )
    mutation_arguments.add_argument(
        '--min-nrpcc',
        type=validation.nonnegative_number,
        default=sampletools.DEFAULT_MIN_NRPCC,
        help=(
            'Minimum number of reads per chromosome copy (NRPCC) required '
            'to analyze the sample, computed from the validated copy-number '
            'profile and pre-read-filter mutations (default: '
            f'{sampletools.DEFAULT_MIN_NRPCC:g}). Use 0 to disable this '
            'filter.'
        ),
    )
    mutation_arguments.add_argument(
        '--coverage-vaf-quantile',
        type=unit_interval_number,
        default=sampletools.DEFAULT_COVERAGE_VAF_QUANTILE,
        metavar='QUANTILE',
        help=(
            'Observed-SNV VAF quantile between 0 and 1 used to select '
            'mutations for the '
            'mean-coverage estimate in the exact Poisson-thinning detection '
            'correction (default: 0.9). '
            'This high-VAF coverage heuristic differs from the publication/'
            'thesis method, which averages detection power over every SNV\'s '
            'observed depth in the segment; 0.9 is the unit-interval form of '
            'the historical code value (the 90th percentile). '
            'It affects the likelihood correction in both subclone-fraction '
            'prior modes and the prior adjustment only in adjusted mode.'
        ),
    )
    subclone_arguments.add_argument(
        '--subclone-table',
        default=None,
        help=(
            'An optional tab separated file containing Cluster, Subclone_CCF '
            'and Subclone_Fraction. Subclone_CCF is cellular prevalence; '
            'Subclone_Fraction is the fraction of called/input SNVs assigned '
            'to the subclone.'
        ),
    )
    subclone_arguments.add_argument(
        '--clip-subclone-ccf',
        action='store_true',
        help=(
            'Clip finite Subclone_CCF values outside [0, 1] to the nearest '
            'boundary before validation and filtering. Non-numeric and '
            'non-finite values remain errors. Disabled by default.'
        ),
    )
    subclone_arguments.add_argument(
        '--min-subclone-ccf',
        type=validation.positive_unit_interval_number,
        default=sampletools.DEFAULT_MIN_SUBCLONE_CCF,
        help=(
            'Minimum Subclone_CCF retained as a subclone, inclusive; it must '
            'not exceed --max-subclone-ccf (default: 0.01).'
        ),
    )
    subclone_arguments.add_argument(
        '--max-subclone-ccf',
        type=unit_interval_number,
        default=sampletools.DEFAULT_MAX_SUBCLONE_CCF,
        help=(
            'Maximum Subclone_CCF retained as a subclone, inclusive; it must '
            'not be below --min-subclone-ccf (default: 0.9).'
        ),
    )
    subclone_arguments.add_argument(
        '--min-subclone-fraction',
        type=unit_interval_number,
        default=sampletools.DEFAULT_MIN_SUBCLONE_FRACTION,
        help=(
            'Minimum normalized share of subclonal mutations required to '
            'retain a subclone; retention is strictly above this threshold '
            '(default: 0.1).'
        ),
    )
    subclone_arguments.add_argument(
        '--subclone-fraction-prior',
        choices=gritictimer.SUBCLONE_FRACTION_PRIOR_MODES,
        default=gritictimer.DEFAULT_SUBCLONE_FRACTION_PRIOR,
        help=(
            'How supplied Subclone_Fraction values are used to construct the '
            'prior over clonal and subclonal mutation shares. adjusted '
            '(default) divides the supplied called-SNV shares by estimated '
            'detection probabilities separately for each copy-number segment '
            'and renormalizes them; supplied uses the values directly and '
            'reproduces the publication/thesis sample-wide prior. This option '
            'does not modify Subclone_CCF. The likelihood detection correction '
            'remains active per segment in both modes.'
        ),
    )

    inference_arguments.add_argument(
        '--wgd-count',
        type=int,
        choices=(0, 1),
        default=None,
        help=(
            'Override the inferred whole-genome-duplication count with 0 or '
            '1. By default, GRITIC infers the count.'
        ),
    )
    inference_arguments.add_argument(
        '--random-seed',
        type=random_seed,
        default=None,
        help=(
            'Seed stochastic inference with an integer '
            'between 0 and 2**64 - 1. '
            'Generated with secrets.randbits(64) if omitted.'
        ),
    )
    defaults = distributiontools.DEFAULT_TIMING_INTERVALS
    inference_arguments.add_argument(
        '--wgd-overlap-interval-width',
        dest='wgd_overlap_interval_width',
        type=validation.positive_unit_interval_number,
        default=defaults.wgd_overlap.width,
        metavar='PROPORTION',
        help=(
            'Probability mass of each candidate segment timing interval used '
            'to infer WGD. Must be greater than 0 and at most 1 '
            f'(default: {defaults.wgd_overlap.width:g}).'
        ),
    )
    inference_arguments.add_argument(
        '--wgd-overlap-interval-method',
        dest='wgd_overlap_interval_method',
        choices=distributiontools.INTERVAL_METHODS,
        default=defaults.wgd_overlap.method,
        help=(
            f'Method for WGD candidate overlap intervals (default: {defaults.wgd_overlap.method}). '
            'HPD selects the shortest contiguous credible interval.'
            ' This choice can change WGD inference.'
        ),
    )
    inference_arguments.add_argument(
        '--unordered-balanced-route-prior',
        action='store_true',
        default=gritictimer.DEFAULT_UNORDERED_BALANCED_ROUTE_PRIOR,
        help=(
            'Use the former uniform prior over unordered allele-route pairs. '
            'In a balanced N+N segment, each ordered route whose Major and '
            'Minor component histories differ receives half the prior weight '
            'of an identical-component route before normalization. Reciprocal '
            'orientations remain separate and together carry one prior unit. '
            'Disabled by default.'
        ),
    )

    reported_interval_arguments.add_argument(
        '--route-gain-interval-width',
        dest='route_gain_interval_width',
        type=validation.positive_unit_interval_number,
        default=defaults.route_gain.width,
        metavar='PROPORTION',
        help=(
            'Route-conditional gain-table and WGD-candidate display'
            ' interval width as a proportion greater than 0 and at most 1 '
            f'(default: {defaults.route_gain.width:g}).'
        ),
    )
    reported_interval_arguments.add_argument(
        '--route-gain-interval-method',
        dest='route_gain_interval_method',
        choices=distributiontools.INTERVAL_METHODS,
        default=defaults.route_gain.method,
        help=(
            f'Method for route-conditional gain and displayed WGD candidate intervals (default: {defaults.route_gain.method}). '
            'HPD selects the shortest contiguous credible interval.'
        ),
    )
    reported_interval_arguments.add_argument(
        '--wgd-timing-interval-width',
        dest='wgd_timing_interval_width',
        type=validation.positive_unit_interval_number,
        default=defaults.sample_wgd.width,
        metavar='PROPORTION',
        help=(
            'Final sample-level WGD timing'
            ' interval width as a proportion greater than 0 and at most 1 '
            f'(default: {defaults.sample_wgd.width:g}).'
        ),
    )
    reported_interval_arguments.add_argument(
        '--wgd-timing-interval-method',
        dest='wgd_timing_interval_method',
        choices=distributiontools.INTERVAL_METHODS,
        default=defaults.sample_wgd.method,
        help=(
            f'Method for the final sample-level WGD interval (default: {defaults.sample_wgd.method}). '
            'HPD selects the shortest contiguous credible interval.'
        ),
    )
    reported_interval_arguments.add_argument(
        '--posterior-summary-interval-width',
        dest='posterior_summary_interval_width',
        type=validation.positive_unit_interval_number,
        default=defaults.posterior_summary.width,
        metavar='PROPORTION',
        help=(
            'Route-marginalized posterior summary'
            ' interval width as a proportion greater than 0 and at most 1 '
            f'(default: {defaults.posterior_summary.width:g}).'
        ),
    )
    reported_interval_arguments.add_argument(
        '--posterior-summary-interval-method',
        dest='posterior_summary_interval_method',
        choices=distributiontools.INTERVAL_METHODS,
        default=defaults.posterior_summary.method,
        help=(
            f'Method for route-marginalized posterior summary intervals (default: {defaults.posterior_summary.method}). '
            'HPD selects the shortest contiguous credible interval.'
        ),
    )

    return parser


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    if tableio.have_duplicate_input_streams((args.copy_number_table, args.mutation_table, args.subclone_table)):
        parser.error('Each piped input table requires a distinct stream')
    if args.min_subclone_ccf > args.max_subclone_ccf:
        parser.error(
            '--min-subclone-ccf must be less than or equal to '
            '--max-subclone-ccf'
        )
    interval_config = build_interval_config(args)

    try:
        with progress.command('gritic', details=args.details):
            _run_analysis(args, interval_config)
    except IneligibleSampleError as error:
        progress.diagnostic(json.dumps(error.as_dict(args.sample_id)))
        return EXIT_INELIGIBLE
    except (OSError, ValueError, FloatingPointError, EOFError, BadZipFile) as error:
        if args.details:
            progress.diagnostic(traceback.format_exc().rstrip())
            progress.diagnostic(f'gritic: {error}')
        else:
            progress.diagnostic(f'gritic: {progress.summary_text(str(error))}')
        return 1
    destination = ' '.join(args.sample_dir.splitlines())
    print(f'GRITIC wrote results for {args.sample_id} to {destination}')
    return 0


def _run_analysis(args, interval_config):
    progress.phase(f'Reading input tables for {args.sample_id}')
    copy_number_table, mutation_table = dataloader.load_input_tables(
        args.copy_number_table,
        args.mutation_table,
    )
    subclone_table = (
        None
        if args.subclone_table is None
        else load_subclone_table(args.subclone_table)
    )

    progress.phase(f'Preparing segments for {args.sample_id}')
    sample = sampletools.Sample(
        mutation_table,
        copy_number_table,
        subclone_table,
        args.sample_id,
        args.purity,
        sex=args.sample_sex,
        merge_cn=args.merge_adjacent_segments,
        max_merge_gap=args.max_merge_gap,
        min_mutation_count=args.min_mutation_count,
        min_mutation_alt_count=args.min_mutation_alt_count,
        min_mutation_coverage=args.min_mutation_coverage,
        min_nrpcc=args.min_nrpcc,
        coverage_vaf_quantile=args.coverage_vaf_quantile,
        min_subclone_ccf=args.min_subclone_ccf,
        max_subclone_ccf=args.max_subclone_ccf,
        min_subclone_fraction=args.min_subclone_fraction,
        clip_subclone_ccf=args.clip_subclone_ccf,
        autosome_count=args.autosome_count,
        drop_unmatched_snvs=args.drop_unmatched_snvs,
        drop_unmatched_chromosomes=args.drop_unmatched_chromosomes,
        drop_unrecognized_phasing=args.drop_unrecognized_phasing,
    )
    gritictimer.process_sample(
        sample,
        args.sample_dir,
        wgd_count=args.wgd_count,
        interval_config=interval_config,
        subclone_fraction_prior=args.subclone_fraction_prior,
        unordered_balanced_route_prior=(
            args.unordered_balanced_route_prior
        ),
        random_seed=args.random_seed,
        overwrite=args.overwrite,
        write_diagnostics=args.write_diagnostics,
        input_paths={
            'mutation_table': args.mutation_table,
            'copy_number_table': args.copy_number_table,
            'subclone_table': args.subclone_table,
        },
    )


if __name__ == '__main__':
    raise SystemExit(main())
