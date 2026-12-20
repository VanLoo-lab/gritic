<img src="docs/figures/gritic-logo.png" alt="GRITIC — Timing gains and whole-genome doubling" width="490">

# GRITIC

GRITIC estimates the timing and route histories of clonal copy number gains from single-sample bulk whole-genome sequencing of cancer genomes. It supports complex allele-specific copy-number states and up to one whole-genome duplication (WGD). The method is described in [Baker et al. (2024), *The History of Chromosomal Instability in Genome-Doubled Tumors*][publication].

## Table of contents

- [Installation](#installation)
- [Release notes](docs/release-notes.md)
- [Quick start](#quick-start)
- [Input tables](#input-tables)
  - [Mutation table](#mutation-table)
  - [Copy number table](#copy-number-table)
  - [Subclone table](#subclone-table)
- [Input processing](#input-processing)
  - [Preparation order](#preparation-order)
  - [Grouping retained mutations](#grouping-retained-mutations)
- [Run options](#run-options)
  - [Required run arguments](#required-run-arguments)
  - [Output handling](#output-handling)
  - [Genome and input handling](#genome-and-input-handling)
  - [Mutation filtering and detection correction](#mutation-filtering-and-detection-correction)
  - [Subclone handling](#subclone-handling)
  - [Inference model and WGD calling](#inference-model-and-wgd-calling)
  - [Timing intervals](#timing-intervals)
- [Outputs](#outputs)
  - [Posterior timing summaries](#posterior-timing-summaries)
  - [`_route_table.tsv`](#_route_tabletsv)
  - [`_gain_timing_table.tsv`](#_gain_timing_tabletsv)
  - [`_gritic_precision.tsv`](#_gritic_precisiontsv)
  - [`_wgd_calling_info.json`](#_wgd_calling_infojson)
  - [`_gritic_diagnostics.json`](#_gritic_diagnosticsjson)
  - [`_gain_timing_table_wgd_segments.tsv`](#_gain_timing_table_wgd_segmentstsv)
  - [Processed inputs and downstream tables](#processed-inputs-and-downstream-tables)
- [Model details](#model-details)
  - [Balanced route priors](#balanced-route-priors)
  - [Balanced WGD segments](#balanced-wgd-segments)
  - [WGD timing estimation](#wgd-timing-estimation)
  - [Multiplicity likelihoods](#multiplicity-likelihoods)
  - [Detection correction and mutation-share priors](#detection-correction-and-mutation-share-priors)
  - [Posterior sampling](#posterior-sampling)
- [Downstream formats](#downstream-formats)
  - [`_count_group_table.tsv`](#_count_group_tabletsv)
  - [`_phase_group_table.tsv`](#_phase_group_tabletsv)
  - [`_likelihood_context_table.tsv`](#_likelihood_context_tabletsv)
  - [`_segment_context_table.tsv`](#_segment_context_tabletsv)
  - [`_count_group_likelihood_table.tsv`](#_count_group_likelihood_tabletsv)
  - [`_segment_group_table.tsv`](#_segment_group_tabletsv)
  - [Timing archives](#timing-archives)
- [Python API](#python-api)
  - [Running GRITIC](#running-gritic)
  - [Input handling](#input-handling)
  - [Timing intervals and WGD inference](#timing-intervals-and-wgd-inference)
  - [Writing route and gain timing tables](#writing-route-and-gain-timing-tables)
  - [Reading timing archives](#reading-timing-archives)

## Installation

GRITIC requires Python 3.13 or newer and uses [SPEC 0](https://scientific-python.org/specs/spec-0000/) as a baseline for scientific package versions. It requires pandas 3.1 or newer to preserve floating-point values when reading TSV files.

Activate your existing virtual environment and install from this repository checkout:

```bash
python -m pip install .
```

### Numba compilation and disk cache

The first run in a fresh environment compiles GRITIC's Numba SMC and likelihood kernels (~24 s) and caches the compiled code on disk for subsequent runs. Set `NUMBA_CACHE_DIR` to redirect the cache to an isolated directory (for example, per-job node-local scratch on a cluster), or set `GRITIC_NUMBA_CACHE=0` to disable on-disk caching.

## Quick start

Run this example from the repository root. It writes directly to `examples/output/TEST_ID`, which must not already exist, even if empty. To reuse it, supply `--overwrite`.

```bash
gritic \
    --mutation-table examples/snv_table_example.tsv \
    --copy-number-table examples/cn_table_example.tsv \
    --subclone-table examples/subclone_table_example.tsv \
    --purity 0.5 \
    --sample-id TEST_ID \
    --sample-dir examples/output/TEST_ID \
    --wgd-count 1 \
    --random-seed 20260828
```

Use `gritic --help` for command-line help or see [run options](#run-options). For programmatic use, see [Python API](#python-api).

GRITIC announces analysis phases on standard error. During long phases it reports elapsed time about every 15 seconds, with completed work and estimated time remaining when available. Add `--details` to see individual segments and batch sizes. Warnings are visible in either mode. On success, one line on standard output gives the sample ID and output directory. `--help` also writes to standard output.

The command returns 0 on success, 1 for input, filesystem or numerical failures, and 2 for invalid command-line arguments. For a biologically ineligible sample it returns 3 and writes the structured `gritic-outcome` JSON object as the final line of standard error. Python API calls emit progress when wrapped in `with gritic.progress.command("gritic"):` after importing `gritic.progress`.

## Input tables

Supply tab-separated copy-number and mutation tables, plus an optional subclone table. Inputs from any caller are accepted if they follow these schemas; see [`examples/`](examples/).

Pass `-` to `--mutation-table`, `--copy-number-table`, or `--subclone-table` to read that table from standard input. Each option also accepts a named pipe. Empty physical lines in a table raise an error with the line number. Each run writes its output bundle to `--sample-dir`.

Column names are case-sensitive. Additional caller-supplied columns are accepted, but only the canonical mutation fields described below are retained after formatting. See [input processing](#input-processing) for the order of validation, filtering, segment assignment, and likelihood construction.

### Mutation table

All SNVs for the sample, with either `Mutation_ID` or `Position` required alongside the three mandatory columns below.

| Column | Requirement | Values |
| --- | --- | --- |
| `Chromosome` | Required | Labels following the [chromosome-handling rules](#chromosome-handling). |
| `Tumor_Ref_Count` | Required | Number of reads supporting the reference allele. |
| `Tumor_Alt_Count` | Required | Number of reads supporting the alternate allele. |
| `Mutation_ID` | Required unless `Position` is supplied | Literal text, preserving values such as `000123`, `NA`, and `NULL`. |
| `Position` | Required unless `Mutation_ID` is supplied | Non-negative integer genomic position. |
| `Segment_ID` | Optional | Enables supplied-ID assignment when also present in the copy number table. |
| `Phasing` | Optional | `major` or `minor`, case-insensitive, ignoring surrounding whitespace. Missing values remain unphased. |
| `Context` | Optional | Retained annotation; not used in the gain-timing read likelihood. |

Supplying `--drop-unrecognized-phasing` drops mutations with unrecognized phasing and reports the number dropped and the unrecognized values.

Input mutation columns named `Segment_Start`, `Segment_End`, `Major_CN`, or `Minor_CN` are ignored because GRITIC always annotates those values from the copy-number table. Do not use GRITIC's internal reserved mutation columns (`Count_Group_ID`, `Phase_Group_ID`, `Likelihood_Context_ID`, `GRITIC_Mutation_ID`, `Segment_Mutation_Index`) or columns prefixed with `Log_Prob_` or `Alt_Count_Correction_` as input column names.

GRITIC selects the segment-assignment mode from the columns present in the two tables:

| Behavior | Supplied-ID mode | Coordinate mode |
| --- | --- | --- |
| Selected when | Both tables contain `Segment_ID`. | Otherwise, including when only one table contains `Segment_ID`. |
| Assignment | Input segment ID maps to its final segment after the selected merge behavior. | Same chromosome and `Segment_Start <= Position < Segment_End` in the final analysis spans. |
| Use of `Position` | Not needed for assignment. If supplied, validated numerically but not checked against the named interval. | Required and used for assignment. |
| `Source_Segment_ID` | Original input segment ID. | Final assigned coordinate-derived segment ID. |
| Mutation-identity uniqueness scope | Original input segment. | Final assigned segment. |

In supplied-ID mode, both tables require nonblank `Segment_ID` values, and those IDs must be unique in the copy-number table. Every mutation's `Segment_ID` must match a copy-number row, including its `Chromosome`. If `--drop-unmatched-snvs` is supplied, GRITIC drops mutations unmatched by either assignment mode and reports the number dropped. Missing or blank supplied IDs and chromosome mismatches remain errors.

GRITIC drops zero-copy `0+0` segments and their mutations before merging. GRITIC
warns when dropping these mutations, independently of `--drop-unmatched-snvs`.
It then applies the alternate-read and coverage filters and removes positive-CN
source segments with fewer than `--min-mutation-count` retained mutations
(default: 4), together with their mutations, before merging.

The selected `Mutation_ID` or canonical integer `Position` value must be nonblank and unique within the scope shown above. An explicit `Mutation_ID` column takes precedence for every row; GRITIC does not fall back to `Position` for blank values in that column. The same selected value may be reused in different source segments. With supplied segment IDs, this also applies to source segments that GRITIC subsequently merges. In coordinate mode, repeated identities in the same final merged segment are rejected.

### Copy number table

The rounded allele-specific copy-number profile for the sample requires `Chromosome`, `Segment_Start`, `Segment_End`, `Major_CN`, and `Minor_CN`. Chromosome labels follow the [rules below](#chromosome-handling). Segments use zero-based, half-open intervals. Intervals on the same chromosome must not overlap. Supplied `Segment_ID` values enable the assignment mode described under [Mutation table](#mutation-table).

#### Timing eligibility

The supported allele-specific copy-number states are:

| `Major_CN` | Permitted `Minor_CN` |
| --- | --- |
| 1–5 | 0 through `Major_CN` |
| 6 | 0–4 |
| 7 | 0–3 |
| 8 | 0–1 |

The `1+0` and `1+1` states use uniform no-gain timing. In WGD runs, major-copy-number-two segments are excluded from the ordinary per-segment fit. [WGD timing estimation](#wgd-timing-estimation) uses those on configured autosomes with at least 10 retained SNVs. Balanced `2+2` segments use a [WGD-specific allele model](#balanced-wgd-segments).

Input validation, segment retention, and timing eligibility are separate: a valid positive-CN source segment meeting `--min-mutation-count` remains in the analysis profile even when its state is outside these fitting limits. The retention threshold defaults to 4 mutations and is applied before merging. Ordinary per-segment fitting has no additional hard 10-mutation minimum; 10 is the WGD-candidate cutoff and a recommendation for interpreting gained segments.

#### Segment merging

Before merging, GRITIC removes zero-copy `0+0` intervals and positive-CN source intervals with fewer than `--min-mutation-count` retained mutations (default: 4) from the analysis profile. Mutations assigned to those removed source intervals are also dropped. Mutation support is counted after the configured read filters (by default, at least 3 alternate reads and 10 total reads). Supplied-ID mode counts mutations by original input segment ID; coordinate mode counts mutations within each original half-open interval. A mutation in an uncovered gap does not establish support for either neighboring interval. The threshold applies to each source interval, so two adjacent intervals with fewer than four mutations each are removed before their counts could be combined by merging.

By default, GRITIC then merges consecutive retained segments on the same chromosome having identical `Major_CN` and `Minor_CN`. The merged interval runs from the first retained segment's start through the last retained segment's end, including intervening bases. Use `--max-merge-gap` to limit gaps or `--keep-adjacent-segments` to keep the retained input intervals separate. Disabling merging does not disable the mutation-count threshold or removal of zero-copy intervals. Final segment IDs are generated from `Chromosome`, `Segment_Start`, and `Segment_End` after merging.

Removing intervals can make equal-copy-number segments consecutive: both `2+1 → 0+0 → 2+1` and `2+1 → 3+1 (fewer than four retained mutations) → 2+1` become one `2+1` segment by default when both flanks meet the retention threshold. The gap limit includes the removed intervals. Mutations assigned to removed zero-copy or low-count source intervals remain excluded even when a merged interval spans them; in coordinate mode, retained mutations in genuinely uncovered gaps can still be assigned to the final merged span. Removing source intervals at the edges can shorten an analysis span. GRITIC preserves the original validated copy-number profile for WGD copy-number-mode calculations.

![Coordinate assignment across a zero-copy interval, an uncovered gap, and a positive-CN interval with no retained mutations](docs/figures/segment_assignment.png)

These schematic examples use `--min-mutation-count 1`: each flank contains one retained mutation and the final span is `1-0-300`. In A, the middle mutation is removed because the original profile assigns it to `0+0`; in B, the mutation in the uncovered gap joins the merged interval. In C, the middle mutation fails the alternate-read filter, leaving the `3+1` interval with no retained mutations, so that interval is removed before the `2+1` flanks merge. Setting `--max-merge-gap 0` keeps the flanking intervals separate in all three examples. A positive-CN interval with a different state remains a merge barrier only if it meets the mutation-count threshold; a retained interval remains a barrier even when its state is ineligible for timing.

#### Chromosome handling

Both input tables accept numbered chromosomes from 1 through `--autosome-count` and the sex chromosomes present under the selected karyotype. Chromosome labels are case-sensitive; one leading lowercase `chr` prefix is removed, without other spelling or case normalization.

| Karyotype | Present sex chromosomes | Normal X or Z copies | Normal Y or W copies |
| --- | --- | --- | --- |
| XX | X | 2 | 0 |
| XY | X, Y | 1 | 1 |
| ZZ | Z | 2 | 0 |
| ZW | Z, W | 1 | 1 |

When sample sex is not supplied, GRITIC infers it from the copy-number table: Y implies `XY` and W implies `ZW`; otherwise X alone implies XX and Z alone implies ZZ. If no sex chromosome is represented, GRITIC defaults to `XX`, so callers using another system should supply `--sample-sex`. Mixing X/Y and Z/W labels prevents automatic sex inference. Inference happens before chromosome filtering. Chromosomes outside the configured set follow `--drop-unmatched-chromosomes` behavior.

### Subclone table

The optional subclone table gives the identified subclonal peaks and their assigned mutation fractions for the sample.

Required columns are:

- `Cluster`: the subclone identifier.
- `Subclone_CCF`: cancer cell fraction. CCF determines the expected VAF of a subclone state.
- `Subclone_Fraction`: the fraction of input SNVs assigned to the subclone. Mutation shares determine its mixture prior.

Candidates are filtered using the [subclone-handling options](#subclone-handling). If no subclones remain, GRITIC uses its clonal-only model. If there are more than two subclones, GRITIC groups them into two: the subclone with the largest CCF is unmodified and the remaining clones are combined by summing their fractions and taking their fraction-weighted mean CCF.

Retained `Subclone_Fraction` values keep their input scale; the remaining share is treated as clonal.

## Input processing

GRITIC converts the paired tables into segment-specific, weighted likelihoods over mutation multiplicity. The CLI follows `load_input_tables` → `Sample` → `prepare_sample_inputs`, then builds the model inputs and calls `process_sample`. The Python `Sample` API enters the same preparation path with DataFrames, without the TSV-reading step.

```mermaid
flowchart TD
    A[Mutation and copy number tables] --> B[Validate schemas, chromosomes, phasing and values]
    B --> C[Preserve original validated CN profile]
    C --> W[Autosomal major-CN mode for WGD assessment]
    C --> D[Remove zero-copy analysis regions and their mutations]
    D --> N[Check sample NRPCC against minimum threshold]
    N --> E[Filter mutations by alternate reads and total coverage]
    E --> F[Remove source CN intervals below the mutation-count threshold and their mutations]
    F --> G[Optionally merge consecutive equal-CN segments]
    G --> H[Assign mutations to final segments and generate GRITIC IDs]
    H --> I[Check minor phasing, format rows and assign mutation indices]
    I --> J[Build count groups, phase groups and CN contexts]
    P[Purity and optional processed subclones] --> K
    J --> K[Multiplicity likelihoods and detection corrections]
    K --> L[WGD assessment and eligible segment timing]
    W --> L
```

The original validated CN profile (`sample.cn_table`) retains original boundaries, zero-copy intervals, and low-count intervals for the width-weighted autosomal major-CN mode. The analysis profile (`sample.copy_number_table`) removes zero-copy source intervals and those below `--min-mutation-count` before merging the remaining intervals. Its final spans with retained mutations become model `Segment` objects with likelihood contexts. These mutations are grouped before timing eligibility is applied.

### Preparation order

The order below matters: a malformed mutation can fail validation even if its read counts would later cause it to be discarded.

1. **Read and check the schemas.** The TSV reader preserves identifiers and integer-valued fields as text before numeric validation, avoiding loss of leading zeros in IDs or precision in large coordinates. The paired headers select supplied-ID or coordinate assignment. Mutation identity uses `Mutation_ID` whenever that column exists, otherwise `Position`.
2. **Resolve sex and chromosomes.** Infer or validate the karyotype, remove the optional `chr` prefix, then validate chromosome labels in both tables. With `--drop-unmatched-chromosomes`, unsupported rows are dropped with warnings. Empty inputs after chromosome filtering are errors.
3. **Normalize mutation phasing.** Strip surrounding whitespace and lowercase labels. Missing values remain unphased. Unrecognized non-missing labels cause an error unless `--drop-unrecognized-phasing` is enabled. A literal whitespace-only value is not a recognized label; an empty TSV field normally reads as missing.
4. **Validate CN intervals and values.** Coordinates must be finite nonnegative signed-64-bit integers with `Segment_End > Segment_Start`. Sort intervals in genomic order and reject overlaps, including overlapping equal-CN intervals. Touching intervals are allowed. Copy numbers must be finite integers with `0 <= Minor_CN <= Major_CN`; GRITIC does not round fractional estimates or swap inverted major/minor values.
5. **Validate mutation values and identity.** Read counts must be finite nonnegative signed-64-bit integers; their sum must be positive and fit signed 64-bit. If `Position` is present, every value must be a finite nonnegative signed-64-bit integer, including in supplied-ID mode. The selected mutation identity must be nonblank.
6. **Validate supplied segment IDs, when used.** Check nonblank IDs, unique CN IDs, and chromosome agreement. Check mutation-identity uniqueness within each input segment before dropping unknown-ID or zero-copy mutations. Unknown IDs cause an error or are dropped with `--drop-unmatched-snvs`; missing IDs and chromosome mismatches remain errors.
7. **Remove zero-copy regions from analysis.** Resolve mutation ownership against the original profile, using IDs in supplied-ID mode or original half-open intervals in coordinate mode. Drop these mutations with a warning, independently of `--drop-unmatched-snvs`, and remove `0+0` rows from the analysis CN profile.
8. **Check sample NRPCC.** Calculate the number of reads per chromosome copy ($\mathrm{NRPCC} = \rho \overline{D} / (\rho\psi_T + (1-\rho)\psi_N)$) using the original validated CN profile and the remaining pre-read-filter mutations. Samples below `--min-nrpcc` (default: 5) are excluded as biologically ineligible (exit code 3).
9. **Filter reads.** Keep mutations satisfying both `Tumor_Alt_Count >= 3` and `Tumor_Ref_Count + Tumor_Alt_Count >= 10` by default; both thresholds are configurable and inclusive. Empty retained mutation sets are errors.
10. **Apply the source-segment mutation-count threshold.** Count retained mutations by original supplied segment IDs or by original half-open coordinates. Remove positive-CN intervals with fewer than `--min-mutation-count` mutations (default: 4), together with mutations assigned to those intervals, even when merging is disabled. Mutations in uncovered gaps do not establish source-interval support, but can still match a merged span later. Preserve the original CN profile separately for genome-wide statistics.
11. **Apply the selected segment-merging behavior.** Merge consecutive equal-CN retained intervals unless disabled, respecting `--max-merge-gap` when supplied. The gap includes any removed intervals. Generate final `Chromosome-Start-End` segment IDs even when merging is disabled; retain an input-to-final ID map in supplied-ID mode. See [segment merging](#segment-merging).
12. **Assign mutations and generate GRITIC IDs.** Map supplied IDs or match coordinates to final analysis spans, then attach CN annotations. Unmatched coordinates cause an error or are dropped with `--drop-unmatched-snvs`. In coordinate mode, check mutation-identity uniqueness within each final assigned segment. Form `GRITIC_Mutation_ID` from URL-escaped `Source_Segment_ID`, a colon, and the URL-escaped selected mutation identity.
13. **Validate phasing against assigned CN.** A retained mutation marked `minor` in a segment with `Minor_CN=0` is an error.
14. **Format the retained rows.** Fill absent optional canonical columns with missing values and assign dense zero-based `Segment_Mutation_Index` values by sorting `GRITIC_Mutation_ID` lexically within each final segment. These indices are not genomic-position ranks.

The read filter also warns when the minimum alternate-read count before filtering is greater than 10, because the upstream mutation caller's threshold may differ from GRITIC's detection assumption. The temporary total-read-count column is not retained in the canonical mutation table.

After paired-input preparation, `Sample` validates and filters the optional [subclone table](#subclone-table), reduces excess subclones, and derives `N_SNVs` from the retained mutation count. It then constructs the grouping tables and segment likelihoods. The implementation is in [`dataloader.py`](gritic/dataloader.py) and [`sampletools.py`](gritic/sampletools.py).

### Grouping retained mutations

GRITIC retains each mutation's identity while sharing repeated likelihood calculations through sample-wide dictionaries:

| Table | One row represents |
| --- | --- |
| [Count group](#_count_group_tabletsv) | A distinct `(Tumor_Ref_Count, Tumor_Alt_Count)` pair. |
| [Phase group](#_phase_group_tabletsv) | A distinct `(Count_Group_ID, Phasing)` pair; missing phasing becomes `non_phased` here. |
| [Segment group](#_segment_group_tabletsv) | A `(Segment_ID, Phase_Group_ID)` pair and its `N_Mutations` weight. |
| [Likelihood context](#_likelihood_context_tabletsv) | A distinct `(Major_CN, Minor_CN, Normal_Total_CN)` triple. |
| [Segment context](#_segment_context_tabletsv) | A final segment's likelihood-context ID. |
| [Count-group likelihood](#_count_group_likelihood_tabletsv) | A state-likelihood vector for each context/count-group pair actually observed. |

Dictionary IDs are zero-based, consecutive, and deterministic. Count groups sort by reference then alternate count; phase groups sort by count group, then `non_phased`, `major`, `minor`; contexts sort by the three CN fields. Equal VAF alone does not define a count group: 3 alternate reads out of 10 and 30 out of 100 provide different read evidence. Group counts retain every mutation's statistical weight.

`Normal_Total_CN` is 2 on autosomes and follows the [karyotype-specific rules](#chromosome-handling) on sex chromosomes. An autosome and a sex chromosome with one normal copy require different likelihood contexts even if their tumour CN states agree. Coordinates and mutation identifiers determine assignment and provenance; [multiplicity likelihoods](#multiplicity-likelihoods) use read counts, purity, CN, and any retained subclone CCFs.

## Run options

### Required run arguments

- `--mutation-table` A path to the [mutation table](#mutation-table) for the sample.
- `--copy-number-table` A path to the [copy-number table](#copy-number-table) for the sample.
- `--purity` The estimated cellular purity for the sample.
- `--sample-id` Sample ID used for scheduler jobs and output filenames. Start with an ASCII letter, digit or underscore. Subsequent characters may also include dots and hyphens. Trailing dots and Windows device names are rejected. IDs are used exactly as supplied, including case and leading zeros.
- `--sample-dir` Sample output directory.

### Output handling

- `--details` Show individual segment and batch details on standard error.
- `--no-diagnostics` Do not write the run diagnostics JSON (written by default).
- `--overwrite` Reuse the existing `--sample-dir` directory and its subdirectories. Files with the same names as new outputs are overwritten; all other files are preserved.

### Genome and input handling

- `--autosome-count` Number of numbered autosomes in the organism (default: 22). This defines the accepted numbered chromosome labels and the chromosomes eligible for WGD inference.
- `--sample-sex` Override the inferred karyotype with `XX`, `XY`, `ZZ`, or `ZW`. See [chromosome handling](#chromosome-handling) for inference rules and normal copy numbers.
- `--drop-unmatched-chromosomes` Drop copy-number and mutation rows whose chromosome is not one of the configured autosomes or present sex chromosomes and report the number of rows dropped. By default, any such chromosome is an error.
- `--drop-unmatched-snvs` Drop mutation rows that cannot be associated with a copy-number segment by either supplied `Segment_ID` or genomic `Position` and report the number dropped. By default, unmatched mutations raise an error.
- `--drop-unrecognized-phasing` Drop mutation rows whose non-missing `Phasing` value is not `major` or `minor` and report the number dropped. By default, unrecognized phasing labels raise an error.
- `--keep-adjacent-segments` Keep retained input copy-number intervals separate; zero-copy intervals and those below `--min-mutation-count` are still removed. See [segment merging](#segment-merging) for the default behavior.
- `--max-merge-gap N` Merge consecutive equal-copy-number segments only when the gap is at most `N` bases. If omitted, there is no maximum; use `0` to merge only intervals that touch.

### Mutation filtering and detection correction

- `--min-mutation-count` Minimum retained mutations needed to keep each source copy-number segment (default: 4). Counted after alternate-read and coverage filtering, before segment merging. Dropped segments' mutations are also removed. Accepts nonnegative integers; `0` disables this count threshold.
- `--min-mutation-alt-count` Minimum `Tumor_Alt_Count` needed to retain a mutation (default: 3).
- `--min-mutation-coverage` Minimum `Tumor_Ref_Count + Tumor_Alt_Count` needed to retain a mutation (default: 10).
- `--min-nrpcc` Minimum number of reads per chromosome copy (NRPCC) required to analyze the sample (default: 5). Computed from the validated genome-wide copy-number profile and pre-read-filter mutations; samples below this threshold exit with code 3 (`nrpcc_below_minimum`). Accepts finite nonnegative numbers; `0` disables this filter.
- `--coverage-vaf-quantile` Observed-SNV VAF quantile used to select mutations for the mean-coverage estimate in the detection correction (default: 0.9). See [detection correction and mutation-share priors](#detection-correction-and-mutation-share-priors).

### Subclone handling

- `--subclone-table` A path to the [subclone table](#subclone-table) for the sample. If omitted, GRITIC assumes every SNV is clonal, which can bias gain timings earlier.
- `--clip-subclone-ccf` Clip out-of-range `Subclone_CCF` values before filtering. With the default CCF filters, values clipped to either boundary are subsequently excluded.
- `--min-subclone-ccf` Minimum `Subclone_CCF` retained as a subclone, inclusive (default: 0.01).
- `--max-subclone-ccf` Maximum `Subclone_CCF` retained as a subclone, inclusive (default: 0.9).
- `--min-subclone-fraction` A subclone's normalized share of the subclonal mutation fractions after CCF filtering must be strictly greater than this threshold (default: 0.1).
- `--subclone-fraction-prior {adjusted,supplied}` Use detection-adjusted mutation fractions or the supplied fractions in the mutation-share prior (default: `adjusted`). See [detection correction and mutation-share priors](#detection-correction-and-mutation-share-priors).

The value of `--min-subclone-ccf` must be greater than 0.

### Inference model and WGD calling

Every run requires configured autosomal segments with a segment-width-weighted modal `Major_CN` of 1 or 2, including runs with a supplied WGD count.

- `--wgd-count {0,1}` Override GRITIC's inferred WGD count. If omitted, GRITIC infers the count. GRITIC warns when the supplied count conflicts with modal major copy number. See [WGD timing estimation](#wgd-timing-estimation).
- `--random-seed` Seed stochastic inference with an unsigned 64-bit integer. If omitted, GRITIC generates a random seed using sources provided by the operating system.
- `--unordered-balanced-route-prior` Use a uniform prior over unordered allele-route pairs. See [balanced route priors](#balanced-route-priors) for the weighting of ordered routes.

### Timing intervals

Intervals default to `equal-tailed`, with equal posterior probability in each tail. Choose `hpd` for the shortest contiguous credible interval. Interval widths specify probability mass.

| Interval family | Options | Default width | Controls |
| --- | --- | --- | --- |
| Route gain | `--route-gain-interval-width`, `--route-gain-interval-method` | 0.95 | Route-conditional gain bounds in both gain timing tables. |
| WGD overlap | `--wgd-overlap-interval-width`, `--wgd-overlap-interval-method` | 0.9 | Internal candidate-segment bounds that determine WGD overlap and can change WGD inference. |
| Sample WGD | `--wgd-timing-interval-width`, `--wgd-timing-interval-method` | 0.9 | Final sample-level WGD bounds shared by the calling-info JSON and route table. |
| Posterior summary | `--posterior-summary-interval-width`, `--posterior-summary-interval-method` | 0.95 | Gain and gain-conditioned WGD bounds in posterior summaries. |

## Outputs

GRITIC writes floating-point values to TSV and JSON with enough digits to recover the original values. Use the posterior intervals and Monte Carlo errors to judge uncertainty. Round values for display after analysis.

Append each suffix below to `SAMPLE_ID`. We recommend only considering gained segments with 10 or more SNVs. `process_sample` writes the processed mutation, grouping, context, likelihood, and subclone tables before timing inference. Presence in a processed-input table does not imply that a segment received a timing fit; see [timing eligibility](#timing-eligibility).

| File or directory suffix | Contents |
| --- | --- |
| [`_posterior_timing_table_summary_penalty_*.tsv`](#posterior-timing-summaries) | Main gain-timing summaries, with ordinary and penalized route weights. |
| [`_route_table.tsv`](#_route_tabletsv) | Route probabilities and segment metadata. |
| [`_gain_timing_table.tsv`](#_gain_timing_tabletsv) | Gain-node timing conditional on each route. |
| [`_gritic_precision.tsv`](#_gritic_precisiontsv) | Mandatory per-gain SMC precision, targets, route probabilities, and status for independently fitted routes. |
| [`_wgd_calling_info.json`](#_wgd_calling_infojson) | Sample WGD call, timing and interval settings. |
| `_timing_dicts/WGD_timing_draws.tsv` | Equal-weight SMC draws of the shared tumour WGD time for WGD-positive runs. |
| [`_gritic_diagnostics.json`](#_gritic_diagnosticsjson) | Run settings, software, analysis summaries and execution measurements. |
| [`_gain_timing_table_wgd_segments.tsv`](#_gain_timing_table_wgd_segmentstsv) | Preliminary segment timings used to evaluate WGD. |
| [`_mutation_table.tsv`](#_mutation_tabletsv) | Processed mutations and downstream identifiers. |
| [`_count_group_table.tsv`](#_count_group_tabletsv) | Distinct read-count pairs. |
| [`_phase_group_table.tsv`](#_phase_group_tabletsv) | Read-count groups subdivided by phasing. |
| [`_likelihood_context_table.tsv`](#_likelihood_context_tabletsv) | Distinct copy-number observation contexts. |
| [`_segment_context_table.tsv`](#_segment_context_tabletsv) | Segment-to-context mapping. |
| [`_count_group_likelihood_table.tsv`](#_count_group_likelihood_tabletsv) | Multiplicity likelihoods by count group and context. |
| [`_segment_group_table.tsv`](#_segment_group_tabletsv) | Mutation counts by segment and phase group. |
| [`_subclone_table.tsv`](#_subclone_tabletsv) | Processed subclone inputs. |
| [`_timing_dicts`](#timing-archives) | Posterior archives for downstream mutation timing. |

### Posterior timing summaries

`_posterior_timing_table_summary_penalty_<True|False>.tsv` summarizes independent-gain timing across routes, keyed by (`Sample_ID`, `Segment_ID`, `Gain_Index`). `Gain_Index` is a 1-based chronological index of independent gains.

| Result columns | Interpretation |
| --- | --- |
| `Timing_Median`, `Timing_Low_CI`, `Timing_High_CI` | Gain-timing median and configured posterior-summary interval. |
| `Timing_Mean`, `Timing_Std` | Gain-timing mean and posterior standard deviation. |
| `Proportion` | Fraction of posterior route draws in which this independent gain exists. |
| `WGD_Timing_Median`, `WGD_Timing_Low_CI`, `WGD_Timing_High_CI` | WGD-timing median and interval. |
| `WGD_Timing_Mean`, `WGD_Timing_Std` | WGD-timing mean and posterior standard deviation. |
| `Pre_WGD_Probability`, `Post_WGD_Probability` | Fractions of joint draws containing the gain in which its rank is before or after WGD. |

Each summary samples 2,048 route-and-timing combinations per particle segment. Each draw chooses a route with replacement according to its probability and takes the gain times and WGD time together from one randomly chosen archive row. Only gains with `Proportion >= 0.8` are reported. Its denominator includes all 2,048 draws, including routes with no independent gains.

Gain and WGD statistics on a row use the same subset of draws in which that gain exists. WGD-related fields are blank in non-WGD runs. Segment coordinates, copy numbers, mutation count, mutation rate, and WGD status accompany these results.

Standard deviations describe the spread of the posterior draws, using the population definition (`ddof=0`, dividing by the number of draws). They are not standard errors of the mean. Means and standard deviations use all draws in the subset, regardless of the configured interval width or method.

`_penalty_False.tsv` uses `Probability`; `_penalty_True.tsv` uses a separate set of draws with `Penalized_Probability`. See [posterior sampling](#posterior-sampling) for how these draws are constructed.

### _route_table.tsv

This table contains one row for each supported route of each timed segment, keyed by `(Sample_ID, Segment_ID, Route)`. Routes with no independently timeable gains are retained here. The `Zero_Support` entry in the segment diagnostics lists routes excluded by the detection model.

`Timing_Representation` is `Route_Particles` for ordinary gained routes and `Uniform_No_Gain` when every extant copy spans the `[0,1]` interval. The table stores ordinary `Probability` and post-hoc `Penalized_Probability`, their delete-one-population jackknife Monte Carlo standard errors (`Probability_SE` and `Penalized_Probability_SE`, which are `0.0` for non-SMC/single-route segments and blank when penalized route probabilities cannot be normalized), average event and loss counts, runtime (`Time`), and segment and WGD metadata. `Density` is 1 for the analytic uniform no-gain fit and empty for other fits. For sampled routes, use the segment's `analysis.route_inference` entry to assess route probability and timing precision. [Posterior sampling](#posterior-sampling)

`Route` is the nine-character identifier of the complete allele route in GRITIC's bundled catalogue. The catalogue preserves ordered Major/Minor allele identity, parent–child edges, WGD labels, and the node identifiers used by gain timing tables and archives. GRITIC loads the precomputed topologies once per copy-number state and shares their structural data between segments. [Route catalogue](tools/README.md)

`Inference_Route` identifies the ordered route that supplied the fit. When the copy numbers are balanced and the segment has no allele-phased observations, exchanging the two allele trees gives the same likelihood. Both ordered routes keep their probabilities, gain node IDs, and Major/Minor labels. They name the same `Inference_Route`. With allele-phased observations, each orientation has its own fit.

`Penalized_Probability` is calculated by multiplying each route's ordinary probability by `exp(-2.7 * Average_N_Events)` and renormalizing across routes within the segment. For sampled routes, GRITIC computes event counts on every archived joint draw and averages them. See [Baker et al. (2024)][publication] for details of the penalty.

### _gain_timing_table.tsv

This table contains one row per independently timeable gain node per route and is keyed by four identifier columns: (`Sample`, `Segment`, `Route`, `Node`). `Inference_Route` identifies the ordered route that supplied the fit, matching `_route_table.tsv`; when two balanced unphased mirror orientations reuse a single fit, both name the same `Inference_Route`.

For each gain, `Timing` is the median, `Timing_Mean` is the mean, `Timing_Std` is the posterior standard deviation (`ddof=0`), and `Timing_CI_Low` and `Timing_CI_High` give the configured route-gain interval. These timing summaries are conditional on the route.

`Interval_SE` gives the larger of the two Monte Carlo standard errors for that gain’s lower and upper tail probabilities. GRITIC fixes the cutoffs at the empirical 2.5th and 97.5th percentiles of all completed population endpoints for that gain and route. It then leaves out each population in turn and recalculates the fraction of draws in each tail. GRITIC saves the result at full precision, in probability units, and leaves it blank when fewer than two populations have draws to compare. The per-gain reference tolerance is 0.008. Changing the displayed interval width or method affects the reported timing bounds. The precision check always uses the same two tail probabilities.

Each route has its own rows, including mirror orientations that reuse a fit (which share the fitted route's `Inference_Route` and `Interval_SE` values). A route with no independent gains contributes no rows. The separate segment-level `timing_se` in the diagnostics JSON combines squared jackknife changes across gains and both tails weighted by each route's posterior probability for the stopping decision; because of that weighting and averaging, a converged segment can still contain individual gain rows whose per-gain `Interval_SE` exceeds 0.008.

`Node_Phasing` is `Major` or `Minor`; a route with one extant allele component labels every node `Major`.

### _gritic_precision.tsv

Every successful run writes `SAMPLE_ID_gritic_precision.tsv`, including runs using `--no-diagnostics`. The table contains one row per independently timeable gain node in each independently fitted route (unphased mirror orientations that reuse another route's fit are omitted so each fitted gain appears once; samples with no timeable gains write a header-only table).

Columns are `Sample_ID`, `Segment`, `Route`, `Node`, `Node_Phasing`, `Route_Probability`, `Penalized_Route_Probability`, `Route_Higher_Probability_Mass`, `Penalized_Route_Higher_Probability_Mass`, `Interval_SE`, `Interval_SE_Target`, `Status`, `Populations`, `Draws_Total`, and `Precision_Method`. `Route_Higher_Probability_Mass` and `Penalized_Route_Higher_Probability_Mass` give the normalized probability mass of all routes in the segment (including 0-gain and mirrored routes) with strictly higher probability than the row's route, allowing downstream consumers to filter by cumulative route probability mass without opening `_route_table.tsv`. `Status` is `met` when `Interval_SE <= Interval_SE_Target`, `unmet` when finite and above target, and `undefined` when `NaN` or `Infinity`. Use `gritic.precisionio.read_gritic_precision_table(path)` to read and validate the table without importing Numba.

### _wgd_calling_info.json

The JSON contains `WGD_Status`, `Major_CN_Mode`, `Overlap_Proportion`, `Best_Overlap_Timing`, `WGD_Timing`, `WGD_Timing_CI_Low`, and `WGD_Timing_CI_High`. Missing numeric values are `null`. A positive call also records `WGD_Timing_CI_Width` and `WGD_Timing_CI_Method`, so consumers can reproduce the interval from the saved draws.

Use `gritic.timingio.load_wgd_calling_info(path)` to read and validate either call. It returns the JSON fields as a dictionary. A negative call has null timing and interval bounds, including when GRITIC evaluated candidate timings before rejecting the call.

For a positive call, `gritic.timingio.load_wgd_draws_and_median(directory, reported_median)` checks that `WGD_Timing` matches `numpy.quantile(draws, 0.5)` exactly. Pass the sample's timing archive directory and the median from the JSON report.

See [WGD timing estimation](#wgd-timing-estimation) for eligibility, the overlap decision, and the final timing estimate.

### _gritic_diagnostics.json

A completed run writes `SAMPLE_ID_gritic_diagnostics.json` by default. Use
`--no-diagnostics` or `process_sample(..., write_diagnostics=False)` to omit
the report while retaining the scientific outputs. Disabling diagnostics does
not permit reuse of an existing sample directory: supply `--overwrite` to reuse
it. An overwrite invalidates any previous report even when diagnostics are
disabled.

Before returning successfully, GRITIC checks that the expected scientific files
exist and are nonempty, including when diagnostics are disabled. The route
representation, retained subclones, WGD call and intersecting WGD classes
determine which segment archives, WGD class archives, manifests and pooled clock draws are
required. Header-only tables are valid for results with no rows.

The report has format
`gritic_run_diagnostics`. It records:

- Sample identity, completion status and output paths.
- For a called WGD, `analysis.wgd_inference` records the number of SMC populations and ancestors per population, the saved draw count, and the largest leave-one-population-out tail-equivalent CDF standard error (`timing_se`) evaluated at the quantiles of the saved draws. `quantile_probabilities` gives the probabilities checked. `rejuvenation_steps` gives the number of posterior moves per saved draw. `max_start_correlation` measures the largest absolute correlation between starting and ending WGD times or their tail indicators. `met` records whether both precision checks passed.
- For each timed segment, `analysis.route_inference` lists its routes by fitting method. `Unphased_Mirror` identifies routes that reuse the fit named in `Inference_Route`. For SMC fits, `precision` records the ancestors per population (`ancestors`), independent populations per route (`populations`), and the representative IDs of the two highest-probability distinct fits (`leading_fit_ids`, highest first). An unphased mirror pair contributes its combined posterior mass to one fit. The decision uses the standard error of the runner-up's probability conditional on the leading pair (`leading_pair_probability_se`), the largest standard error of any distinct fit's posterior probability (`max_probability_se`), and the endpoint tail-probability standard error (`timing_se`) when the segment has a monitored time. `met` records whether the applicable checks pass. Supplementary values in nats give the log-odds standard error of the leading distinct pair (`odds_se`) and the root-mean-square log-odds standard error across all distinct pairs (`all_pairs_odds_se`). With one supported fit, the route probabilities are exact.
- In both diagnostics, `timing_quantities` names the times that contribute to `timing_se`. Segments can include `labeled_gain_times`, `earliest_gain_time` and `wgd_time`. The pooled clock checks `wgd_time`. A segment with only clone shares to fit has an empty list and a null `timing_se`. The field `clone_share_precision_assessed` is false because neither stopping rule estimates Monte Carlo error on clone shares.
- The resolved random seed (including an automatically generated seed), WGD
  settings, timing intervals, priors and sample-preprocessing settings.
- CLI input paths; Python API callers can supply these with the optional
  `process_sample(..., input_paths={...})` argument. Input paths are provenance,
  not copies or checksums of the input data.
- The producing GRITIC distribution's version in `package_version`.
- Processed mutation, segment, grouping and subclone counts, timed segments and
  route counts, route-density summaries, and the WGD calling information.
- An `execution` section with timestamps, elapsed seconds, CPU seconds and
  memory peaks.

Execution measurements span entry into `process_sample` through report
construction, including scientific output writing. They exclude CLI input
loading and sample preparation, and the final diagnostic-file write. CPU
seconds are counter differences for the calling process and its terminated,
waited-for children. Children reaped during the measurement contribute their
full lifetime CPU, including any work before measurement began. Memory values
are bytes and explicitly labelled
**process-lifetime** peaks: the worker's own peak and the largest reaped child's
peak, not the simultaneous memory of the whole process tree. A reused Python
process may therefore report memory peaks from earlier calls. Unsupported
measurements are recorded as unavailable rather than zero.

`status: "completed"` and `outputs_written: true` describe completion, not
statistical convergence. The report is published atomically after analysis
finishes. GRITIC writes its scientific outputs incrementally; an overwrite
invalidates the previous completion report before replacing scientific files,
and a failed run does not publish a new completed report. Nonfinite diagnostic
numbers are represented as JSON strings `"NaN"`, `"Infinity"` and `"-Infinity"`.

### _gain_timing_table_wgd_segments.tsv

This table is produced while evaluating WGD timing. It gives the preliminary non-WGD node posterior for every eligible major-copy-number-two segment, including `Timing_Mean` and `Timing_Std` with the same definitions as the gain timing table. Displayed `Timing_CI_Low` and `Timing_CI_High` use the route-gain interval. `Intersecting`, `Best_Overlap_Timing`, and `Overlap_Proportion` use the separate, unrounded internal WGD-overlap intervals. Displayed bounds therefore need not determine `Intersecting`; see [timing intervals](#timing-intervals) for the settings.

### Processed inputs and downstream tables

#### _mutation_table.tsv

The processed mutation table, including identifiers used by downstream mutation timing. `Segment_ID` is GRITIC's final coordinate-derived segment ID after the selected merge behavior.

Every output row contains these mutation identity, mapping, and provenance columns:

- `Source_Segment_ID` is the input segment ID when both input tables supplied matching `Segment_ID` columns. For position-based copy-number assignment it is the final assigned segment ID.
- `Mutation_ID` contains the literal input `Mutation_ID` when supplied and is blank otherwise.
- `Position` contains the canonical input position when supplied and is blank otherwise.
- `GRITIC_Mutation_ID` is the canonical sample-unique identifier formed by joining the URL-escaped source segment and selected mutation identity with a colon. The identity is `Mutation_ID` when supplied, otherwise canonical `Position`.
- `Segment_Mutation_Index` is a zero-based, consecutive index within the final `Segment_ID`, assigned by lexical `GRITIC_Mutation_ID` order.
- `Phase_Group_ID` links the mutation to one row of [`_phase_group_table.tsv`](#_phase_group_tabletsv). Together with `Segment_ID`, it also links to the mutation count in [`_segment_group_table.tsv`](#_segment_group_tabletsv).

Use `GRITIC_Mutation_ID` for downstream mutation joins.

Follow `Phase_Group_ID` through the [phase](#_phase_group_tabletsv) and [count](#_count_group_tabletsv) dictionaries to recover phasing and read counts. Follow `Segment_ID` through [`_segment_context_table.tsv`](#_segment_context_tabletsv) and [`_likelihood_context_table.tsv`](#_likelihood_context_tabletsv) to recover `Major_CN`, `Minor_CN`, and total copy number.

```mermaid
flowchart LR
    M[Mutation row] -->|Phase_Group_ID| P[Phase group: phasing and Count_Group_ID]
    P --> C[Count group: reference and alternate counts]
    M -->|Segment_ID| S[Segment-to-context mapping]
    S --> X[Likelihood context: major, minor and normal CN]
    C --> L[Context/count-group likelihood vector]
    X --> L
    M -->|Segment_ID and Phase_Group_ID| G[Segment group: N_Mutations]
```

The exported mutation TSV retains coordinates and `Context`, but omits repeated read counts, phasing, CN values, and likelihood vectors. Those values reside in the linked tables above.

#### _subclone_table.tsv

The retained and processed subclone inputs with the fixed columns `Cluster`, `Subclone_CCF`, `Subclone_Fraction`, and `N_SNVs`. This file is always written. If no subclone table was supplied, or no candidate survived filtering, it contains the header and zero rows.

GRITIC derives `N_SNVs` from the retained mutation count and each retained/combined `Subclone_Fraction`, overwriting an input `N_SNVs` column.

## Model details

### Balanced route priors

For an allele-balanced `N+N` state, GRITIC defaults to a uniform prior over the ordered Cartesian product of single-allele histories, conditional on the copy-number and WGD setting.

With `--unordered-balanced-route-prior`, an `A/A` route retains weight 1 and each orientation of an `A/B` pair receives weight 0.5, so the pair carries the same total prior weight as `A/A`.

Without phased SNVs, reciprocal routes have equal likelihoods and probabilities. With phased SNVs, GRITIC evaluates their likelihoods and posteriors separately before applying the selected prior.

### Balanced WGD segments

When evaluating a possible WGD or pooling timing for a called WGD, GRITIC constrains the two homolog histories and timings of an original balanced `2+2` segment to be identical. It retains mutation `Phasing` labels but evaluates every SNV against one representative duplicated allele. The likelihood context retains the original `2+2` copy number, while timing uses a single pseudo-`2+0` route. If WGD is rejected, the ordinary independent-route `2+2` model uses mutation phasing.

See [timing archives](#timing-archives) for the pooled-WGD encoding.

### WGD timing estimation

GRITIC calculates the modal `Major_CN`, weighted by segment width, across the configured autosomes. With automatic WGD inference, mode 1 gives a WGD count of 0. Mode 2 triggers timing of autosomal major-copy-number-two segments with at least 10 retained SNVs; at least one must produce a finite timing interval.

`Best_Overlap_Timing` is the mutation-time point covered by the greatest total segment width across the candidate segments' internal WGD-overlap intervals. `Overlap_Proportion` is that covered width divided by the total width of eligible segments with finite intervals. An overlap of at least 60% gives an inferred WGD count of 1; a lower overlap gives 0 and emits a warning.

GRITIC pools the retained reads by minor copy number and fits one continuous WGD time shared by all contributing classes (`2+0`, `2+1`, and `2+2`). Each class has its own mutation-share vector with the configured Dirichlet prior. Each particle has a uniform prior on WGD time, and its log likelihood sums the grouped read log likelihoods of the classes at that time.

The pooled WGD fit starts with four independent SMC populations of 512 ancestors. Each chain contributes its last position at the posterior temperature. GRITIC rejuvenates all 512 endpoints per completed population and gives each endpoint equal weight in the precision check. It estimates the Monte Carlo standard error of the empirical tail probability at the pooled 1st, 2.5th, 5th, 50th, 95th, 97.5th and 99th percentiles by leaving out all draws from each source population in turn, scaling each probability $p$ by $\sqrt{0.025 \cdot 0.975 / (p(1-p))}$ so all seven checks enforce the same tail effective sample size. If the largest scaled standard error exceeds 0.008, GRITIC estimates the total number of populations needed as the current count times the squared ratio of that error to 0.008, rounded up. It adds at least one population, keeps all existing populations and rechecks precision, up to a total of 16. If four populations suffice, GRITIC saves all 2,048 rejuvenated endpoints. With more populations, it samples 2,048 uniformly without replacement from the full set for output.

For a called WGD, GRITIC writes the 2,048 selected WGD times to `SAMPLE_ID_timing_dicts/WGD_timing_draws.tsv` (a single-column TSV with header `WGD_Timing`). Each time comes from the same rejuvenated chain as its class-specific mutation shares. A separate 1,024-chain pilot selects a chain length of 8 to 256 posterior moves. The pilot monitors the correlation of starting and ending WGD times and indicators for the seven quantile cutoffs, with a target absolute correlation of at most 0.08. The saved chains each use the selected length. An unmet quantile-precision or final correlation target produces a warning and is recorded in the [diagnostics](#_gritic_diagnosticsjson).

`WGD_Timing` and its configured equal-tailed or shortest contiguous interval summarize the saved draws. Downstream gain fits use these same times, and PLOTIC can draw a shared time for a tumour history. Row indices match across the clock file and every pooled class archive, so MUTIC can use all 2,048 joint draws of time and class-specific multiplicity states.

### Multiplicity likelihoods

For a mutation read-count group, let $a$ be the alternate count and $n$ the total depth. Let $\rho$ be cellular purity, $M$ and $m$ the tumour major and minor copy numbers, and $C_N$ the normal total copy number. The expected variant allele fraction (VAF) for state $s$ is:

$$
p_s = \min\left(1,\frac{\rho s}{\rho(M+m)+(1-\rho)C_N}\right).
$$

Clonal states have $s=1,\ldots,M$. Each retained subclone adds a state with $s$ equal to its CCF, representing a single mutant copy in that fraction of cancer cells. GRITIC evaluates a binomial read likelihood and normalizes it across the candidate states:

$$
b_{gs}=\Pr(a_g\mid n_g,p_s),\qquad
L_{gs}=\frac{b_{gs}}{\sum_j b_{gj}}.
$$

The `Log_Prob_Mult_*` and `Log_Prob_Subclone_*` columns store natural logarithms of binomial read likelihoods normalized across the context's states. Route histories and mixture weights enter later during timing inference.

![Normalized read likelihoods for multiplicity one and two in a 2+1 segment](docs/figures/multiplicity_likelihood.png)

For the illustrated autosomal `2+1` segment at purity 0.6, expected VAF is approximately 0.231 for multiplicity one and 0.462 for multiplicity two. At depth 30, 7 alternate reads give normalized likelihoods of approximately 0.966 and 0.034; 14 alternate reads give 0.018 and 0.982. No subclones are included in this example.

Unphased and major-phased observations use clonal multiplicities `1..Major_CN`. Minor-phased observations select only `1..Minor_CN` and normalize in log space over their admissible states before exponentiating. This preserves relative evidence even when every allowed state is far less likely than a higher, disallowed multiplicity. If every admissible state has exactly zero likelihood, GRITIC reports the segment, phase and read counts. Subclone columns are included in each applicable phase category. The route model supplies mixture weights for each category, and their log-likelihood contributions are added. Shared count-group likelihoods therefore preserve both phasing information and mutation frequencies.

The calculation and phase-specific state selection are implemented in [`sampletools.py`](gritic/sampletools.py).

### Detection correction and mutation-share priors

Detection correction is enabled by default. Within each segment, GRITIC calculates the `--coverage-vaf-quantile` quantile of retained observed-SNV VAFs (default 0.9), then averages coverage over SNVs with VAF strictly greater than that quantile minus 0.01. Both operations account for the number of mutations represented by each count group.

Let $\overline{D}$ be that mean depth and $A_{\min}$ the configured minimum alternate-read count. Poisson thinning gives the detection probability for state $s$:

$$
d_s=\Pr\!\left[\operatorname{Poisson}(\overline{D}p_s)\geq A_{\min}\right].
$$

This corrects for the alternate-read threshold. The minimum-total-coverage threshold controls which observations are retained, but it is not an additional condition in this detection probability; the code does not explicitly model the joint selection event.

For underlying mixture weights $w_s$ proposed by a route/timing model, GRITIC uses detection-adjusted observation weights $w'_s$. Within each applicable phasing category, the grouped log likelihood is:

$$
w'_s=\frac{w_s d_s}{\sum_j w_j d_j},\qquad
\log\mathcal{L}=\sum_g N_g\log\left(\sum_s w'_s L_{gs}\right),
$$

where $N_g$ is the number of mutations represented by group $g$. This retains the likelihood contribution of every mutation while calculating repeated read evidence once. The Python API can disable reads correction with `apply_reads_correction=False`, which uses correction factors of one; the CLI uses the default enabled correction.

GRITIC fits clonal and subclonal mutation shares using these read likelihoods. The clonal input fraction is one minus the sum of the retained subclonal fractions. The supplied subclone CCFs determine expected VAFs; mutation fractions inform a weak Dirichlet prior rather than assigning individual mutations to clusters in advance.

With `--subclone-fraction-prior adjusted`, GRITIC divides the clonal and subclonal input fractions by their estimated detection probabilities separately for each segment, then renormalizes them. The clonal fraction uses the multiplicity-one detection probability. With `supplied`, it uses the fractions directly. Dirichlet parameters are one plus the resulting fractions. Both modes apply the segment-specific detection correction in the likelihood. The coverage quantile affects that likelihood correction in both modes and the prior adjustment only in `adjusted` mode.

The `supplied` prior follows [Baker et al. (2024)][publication], Supplementary Methods §8.3.4, equation 22. The publication's detection correction averages detection power over individual SNV depths (§8.3.5, equation 23); the current implementation uses the mean-coverage approach above.

### Posterior sampling

GRITIC fits all routes with uncertain gain times, informative WGD times or clone shares by likelihood-tempered waste-free SMC. Each route draws from the shared empirical WGD posterior and uses a uniform timing prior conditional on that draw. Fully specified states require one likelihood evaluation. A clonal uniform no-gain route has an analytic solution.

GRITIC assigns zero probability to a route when its fixed likelihood is zero, or when the route geometry proves that every available WGD slice lacks a detectable multiplicity for an observed phasing group. The remaining routes retain their relative evidence and priors. The run diagnostics list excluded route IDs under `Zero_Support`. Posterior tables and particle archives contain the supported routes. A segment whose routes are all impossible raises an error.

PLOTIC reconstructs WGD-positive copy-number histories from these saved joint particles and the pooled clock draws. At a shared WGD date it estimates route weights from nearby archived dates. When few particles lie near that date, posterior replay can use more distant particles and move their gains to the shared clock. The distance moved and the local support affect how closely the replay represents the fitted timing.

If the first half of an SMC population’s initial prior draws misses all finite likelihoods, the sampler expands the second half to eight times its original size. Both batches keep equal total weight in the evidence estimate. If the expanded batch also misses support, the fit stops with `Unresolved_Fit` and the route ID. A probability for the remaining routes would require the missing evidence.

Each SMC population starts with 16 independent prior draws per ancestor. The next likelihood power targets an incremental effective sample size of 80%. Each power contributes the mean incremental likelihood weight over the previous population. Multiplying these means estimates the route evidence. At each power, resampled ancestors start parallel chains. At intermediate powers, the next tempering step uses every visited state, including repeated states after a rejection. It checks chain lengths of 8, 16, 32 and 64 and extends the chains while the largest absolute start-to-current correlation exceeds 0.35. The monitored variables include gain times, clone-share log ratios, log likelihood, and variable WGD times when the route has a WGD marker. At the final power, each of the 512 chains contributes only its last position to the posterior.

For routes with independent gains, a WGD marker and an uncertain WGD time, GRITIC can move the gains and clone shares at fixed WGD, or move WGD while holding all gains and clone shares fixed. The WGD-only move proposes a jump along the sorted distinct tumour WGD draws. At each likelihood power the sampler sets the jump width from the spread of WGD ranks in the weighted population. It rejects dates that violate the route's event order. Among feasible dates, acceptance accounts for the tempered likelihood, the frequency of each WGD date in the saved draws, and the volume of gain times allowed at that date. Every fifth move proposes WGD and gains together from their prior, allowing access to endpoint dates that pin a gain. On a marked route with no independent gains, a timing proposal draws only WGD from the empirical distribution. On routes without a marker the empirical WGD time is independent, so GRITIC draws it directly for the archive.

GRITIC starts each sampled segment route with **four independent populations of 512 ancestors**. The route evidence is the arithmetic mean of all its population evidence estimates on the original scale.

After each round, GRITIC estimates Monte Carlo standard errors by leaving out one population index across all sampled fits in turn. It sums the prior weights of orientations sharing an inference before ranking the distinct fits. Each deletion recomputes the posterior probability of every fit and the conditional probability of the runner-up among the two full-fit leaders. This last comparison retains sensitivity to close competitors even when many routes share the posterior mass. For timing, GRITIC gives every completed chain endpoint within a route equal weight and evaluates inclusive tail probabilities at their pooled 2.5% and 97.5% endpoints. It checks the route-probability-weighted errors for labeled gains, the route-mixture earliest-gain distribution (conditional on a gain), and WGD timings on marked routes with a variable WGD time. The selected interval method controls the intervals published in the tables.

The segment diagnostic passes when both route probability standard errors are at most **0.01875** and any monitored timing standard error is at most **0.008**. At equal odds, probability changes by 0.25 per nat to first order, so the route threshold corresponds locally to a log-odds error of 0.075 nat. A competitor with negligible probability can have uncertain log odds while its absolute probability remains precise. When a check exceeds its target, GRITIC estimates the next population count from the largest error-to-target ratio using the same squared-ratio rule as the pooled WGD fit. It adds the same number of populations to each sampled route in the segment and retains every completed population. If precision is still unmet at 16 populations per route, GRITIC returns the fit, emits a warning and records `met: false`.

GRITIC stores all 2,048 chain endpoints for a route that finishes at four populations. With additional populations, it samples 2,048 endpoints uniformly without replacement from all completed populations. Each selected row keeps its gain times, WGD time and clone shares together. The saved rows have equal weight within the route for timing tables, preliminary WGD candidate intervals, event counts and downstream integration by MUTIC.

Each posterior-summary draw samples a route and its gain and WGD timings jointly, preserving dependence between events. The [gain timing table](#_gain_timing_tabletsv) supplies node identity and phasing metadata; the [timing archives](#timing-archives) contain the joint timing draws and route weights used for downstream inference.

## Downstream formats

`Count_Group_ID`, `Phase_Group_ID`, and `Likelihood_Context_ID` are sample-wide, zero-based, consecutive identifiers.

### _count_group_table.tsv

One row per distinct `(Tumor_Ref_Count, Tumor_Alt_Count)` pair in the retained sample, with columns `Sample_ID`, `Count_Group_ID`, `Tumor_Ref_Count`, and `Tumor_Alt_Count`.

### _phase_group_table.tsv

Count groups subdivided by mutation phasing, with columns `Sample_ID`, `Phase_Group_ID`, `Count_Group_ID`, and `Phasing`. Phasing values are `non_phased`, `major`, or `minor`; `Count_Group_ID` references [`_count_group_table.tsv`](#_count_group_tabletsv).

### _likelihood_context_table.tsv

One row per distinct read-count observation context, with columns `Sample_ID`, `Likelihood_Context_ID`, `Major_CN`, `Minor_CN`, and `Normal_Total_CN` (normal total copy number).

### _segment_context_table.tsv

Each final segment with retained mutations mapped to one observation context, with columns `Sample_ID`, `Segment_ID`, and `Likelihood_Context_ID`.

### _count_group_likelihood_table.tsv

One likelihood vector per `(Likelihood_Context_ID, Count_Group_ID)` pair used by at least one segment. The fixed leading columns are `Sample_ID`, `Likelihood_Context_ID`, and `Count_Group_ID`, followed by `Log_Prob_Mult_1`, `Log_Prob_Mult_2`, and so on through the largest sample-wide major copy number, then `Log_Prob_Subclone_0`, `Log_Prob_Subclone_1`, and so on. Multiplicity columns above the row context's `Major_CN` are blank. Applicable entries are nonpositive. Negative infinity denotes an impossible state, and the exponentials of the applicable entries sum to one per row.

### _segment_group_table.tsv

Columns `Sample_ID`, `Segment_ID`, `Phase_Group_ID`, and `N_Mutations`, keyed by (`Segment_ID`, `Phase_Group_ID`). `N_Mutations` counts retained mutations in the segment belonging to that phase group.

### Timing archives

The `_timing_dicts` directory contains compressed posterior archives for mutation timing.

`Route_Particles` segments store gain timing and multiplicity particles. A `Uniform_No_Gain` segment writes no store when it has no subclones; with subclones it writes only the fitted clone-share posterior. Each archive consists of two files:

- `SEGMENT_ID_timing_dict.npz`
- `SEGMENT_ID_timing_dict.manifest.json`

WGD-positive samples also save the tumour's equal-weight WGD posterior in `WGD_timing_draws.tsv` (a single-column TSV with header `WGD_Timing`). Read it with `gritic.timingio.load_wgd_timing_draws(directory)`.

Pooled WGD class stores use the same timing archive pair with a `WGD_minor_cn_N` identifier in place of `SEGMENT_ID`. See [Reading timing archives](#reading-timing-archives) for a Python example.

Use the same row index in `Timing`, `Timing_Rank`, `WGD_Timing`, `WGD_Rank` and `Mult` for one joint posterior draw. Rank 1 is the earliest event in that segment and route. For example, gain ranks `[3, 1]` and WGD rank `2` mean the second gain column occurred first, followed by WGD and then the first gain column.

Earlier times receive earlier ranks. For exact ties, ancestors precede their descendants. If the route allows a gain on either side of a tied WGD, GRITIC chooses its side with a fair coin. Tied parent and child gains whose side is free share that coin to preserve ancestry. GRITIC also randomizes the order of tied gain branches whose order the route leaves open. All choices use the seeded random generator. Gain summaries, event counts and PLOTIC replays use the order assigned to the joint draw.

A subclonal `Uniform_No_Gain` route contains only `Clone_Share`, whose columns contain fitted mutation shares for the clonal cluster followed by each subclone.

For an unphased mirror pair the NPZ contains one set of joint particles. The other orientation's JSON entry has type `unphased_mirror`. It names the fitted `source_route` and lists the `source_timing_nodes` in the same order as its own `Timing_Node_ID` array. Its fields record its own probabilities and interval topology. `load_timing_archive` uses this map to return gains with the requested route's node IDs, exchanges the major and minor multiplicity blocks, and preserves each particle's WGD time and subclone shares.

<details>
<summary>Archive schema</summary>

After loading the archive, each `Route_Particles` entry contains these numeric arrays.

- `Probability` and `Penalized_Probability` are one-element float64 arrays containing the route weights used for downstream inference.
- `Timing` is a float64 `N_Particles x N_Timing_Nodes` matrix. `Timing_Node_ID` is the aligned int64 identifier for each column, corresponding to `Node` in the [gain timing table](#_gain_timing_tabletsv).
- `Timing_Rank` is an int64 matrix with the same rows and gain columns as `Timing`. `WGD_Rank` is an int64 vector with one entry per row. With WGD, the gain ranks and WGD rank together run from 1 through the number of events. A fitted model without WGD assigns consecutive ranks to its gains and records `WGD_Rank = 0`.
- `WGD_Timing` is the aligned float64 WGD vector and `Mult` is the aligned float64 multiplicity matrix. Non-WGD models use an all-NaN `WGD_Timing` vector; WGD models use finite values.
- `Interval_Start_Source`, `Interval_End_Source`, `Interval_Multiplicity`, and `Interval_Phasing` describe every mutation-bearing route interval without requiring the consumer to reconstruct a route tree. Source 0 is constant zero, source 1 is constant one, source 2 is `WGD_Timing`, and source `3+j` is column `j` of `Timing`. Phasing is a bit mask: 1 is `non_phased`, 2 is `major`, and 4 is `minor`.
- `State_Column_Offsets` and `State_Columns` map phasings onto `Mult` columns. The four offsets delimit three slices in `non_phased`, `major`, `minor` order. `Mult` contains the corresponding unphased, major-phased, and minor-phased multiplicity blocks followed by shared subclone columns, which occur at the tail of every applicable slice.
- `Target_Major_CN`, `Target_Minor_CN`, and `Target_WGD_Status` describe the genomic segment to which inference applies. `Model_Major_CN`, `Model_Minor_CN`, and `Model_WGD_Status` describe the fitted particle geometry. `N_Subclones` gives the shared number of subclone columns.
- `Archive_Kind` is 0 for an ordinary segment store and 1 for a pooled-WGD store. For pooled `2+2` segments, target metadata describe `2+2` with WGD and model metadata describe `2+0` without WGD. Phasing masks and state slices address the representative major allele; see the [balanced WGD model](#balanced-wgd-segments).

</details>

## Python API

### Running GRITIC

Run this example from the repository root. It writes directly to `examples/output/TEST_ID`. Pass `overwrite=True` to `gritictimer.process_sample` to reuse an existing sample directory; files with matching names are overwritten and other files are preserved.

```python
from gritic import dataloader, gritictimer, sampletools

copy_number_table, mutation_table = dataloader.load_input_tables(
    'examples/cn_table_example.tsv',
    'examples/snv_table_example.tsv',
)
subclone_table = dataloader.load_subclone_table('examples/subclone_table_example.tsv')

sample = sampletools.Sample(
    mutation_table,
    copy_number_table,
    subclone_table,
    sample_id='TEST_ID',
    purity=0.5,
)
gritictimer.process_sample(
    sample,
    sample_dir='examples/output/TEST_ID',
    wgd_count=1,
    random_seed=20260828,
)
```

### Input handling

`dataloader.load_input_tables` reads the two input files while preserving identifier text and exact numeric values. `sampletools.Sample` performs the shared validation, filtering, mutation assignment, and segment merging for file and DataFrame inputs. Pass `drop_unmatched_snvs=True` to `sampletools.Sample` to drop unmatched mutations in either assignment mode.

To read a TSV in chunks, iterate inside the `open_csv_reader` context. The reader also supports `get_chunk(n)` for choosing the size of each chunk.

```python
from gritic.tableio import open_csv_reader

with open_csv_reader('examples/snv_table_example.tsv', sep='\t', chunksize=50_000) as chunks:
    row_count = sum(len(chunk) for chunk in chunks)
```

For [segment merging](#segment-merging), `sampletools.Sample` accepts `max_merge_gap` to limit gaps and `merge_cn=False` to keep retained input intervals separate. Both settings still remove zero-copy intervals, check sample NRPCC against `min_nrpcc` (default: 5; `0` disables the check), and apply `min_mutation_count` (default: 4) to source intervals after read filtering and before merging. Mutations assigned to source intervals below the threshold are removed with them.

`min_subclone_ccf` must be greater than 0.

### Timing intervals and WGD inference

Python callers configure intervals through the `interval_config` argument to `process_sample`, using `distributiontools.TimingIntervalConfig` and `distributiontools.IntervalSpec`.

Set the [WGD overlap threshold](#wgd-timing-estimation) with `process_sample(..., min_wgd_overlap=...)`; the default is 0.6.

### Writing route and gain timing tables

GRITIC opens both sample-wide TSVs once, writes their headers, and writes each segment's rows as the fit completes. A sample with no timeable segments produces two header-only tables.

The Python functions `gritictimer.write_route_table(rows, destination)` and `gritictimer.write_gain_timing_table(rows, destination)` accept `'-'` for standard output, a named pipe, or an open writable stream. To send several segments through one pipe, keep the stream open, write the first segment with its header, and pass `header=False` for each subsequent segment.

### Reading timing archives

From the sample output directory, load a store through GRITIC to validate the pair and reconstruct the dictionary hierarchy:

```python
from gritic.timingio import load_timing_archive

timing_dict = load_timing_archive(
    'SAMPLE_ID_timing_dicts/1-0-200_timing_dict.npz'
)
```

The reconstructed dictionary keys are route identifiers. See [Timing archives](#timing-archives) for the array definitions and alignment rules.

[publication]: https://aacrjournals.org/cancerdiscovery/article/14/10/1810/748591/The-History-of-Chromosomal-Instability-in-Genome
