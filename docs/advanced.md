# GRITIC advanced usage and methods

[Quick start](../README.md#quick-start) · [Input tables](#input-tables) · [Processing order](#input-processing) · [Run options](#run-options) · [Model](#model-details) · [Output reference](outputs.md) · [Python API](development.md#python-api)

Use this guide when preparing tables from a new caller, adjusting filters or comparing the fitted model with [Baker et al. (2024)][publication]. For an existing run, check its diagnostics for the settings actually used.

## Numba compilation and disk cache

On the first run, Numba compiles the kernels used for sequential Monte Carlo (SMC) and likelihood calculations. It caches compiled code on disk when a writable location is available. Set `NUMBA_CACHE_DIR` to a writable directory before launching GRITIC, for example on local scratch space on a compute node. Set `GRITIC_NUMBA_CACHE=0` to disable disk caching.

For parallel sample jobs, set `NUMBA_NUM_THREADS` before launching each GRITIC process to match its CPU allocation. The sampler uses the active Numba thread count for its worker pool. The pipeline sets the per-job thread budget for you.

## Input tables

Supply tab-separated copy-number and mutation tables, plus an optional subclone table. See the [example files](../examples/).

Pass `-` to one of `--mutation-table`, `--copy-number-table`, or `--subclone-table` to read that table from standard input. Each option also accepts a named pipe. Empty physical lines in a table raise an error with the line number. Each run writes its output bundle to `--sample-dir`.

Column names are case-sensitive. The mutation and copy-number tables can contain extra columns subject to the reserved names below. GRITIC preserves extra copy-number annotations as literal text in the validated source profile. Only the canonical mutation fields are retained after formatting. The subclone table must have exactly two columns. See [input processing](#input-processing) for the order of validation, filtering, segment assignment, and likelihood construction.

### Mutation table

Supply one row per SNV. Include `Position` for coordinate assignment. With `Segment_ID` in both tables you can use `Mutation_ID` alone for identity.

| Column | Requirement | Values |
| --- | --- | --- |
| `Chromosome` | Required | Labels following the [chromosome-handling rules](#chromosome-handling). |
| `Tumor_Ref_Count` | Required | Number of reads supporting the reference allele. |
| `Tumor_Alt_Count` | Required | Number of reads supporting the alternate allele. |
| `Mutation_ID` | Required unless `Position` is supplied | Literal text, preserving values such as `000123`, `NA`, and `NULL`. |
| `Position` | Required except in supplied-ID mode with `Mutation_ID` | Non-negative integer genomic position. |
| `Segment_ID` | Optional | Enables supplied-ID assignment when also present in the copy number table. |
| `Phasing` | Optional | `major` or `minor`, case-insensitive, ignoring surrounding whitespace. Missing values remain unphased. |
| `Context` | Optional | Optional annotation for downstream analysis. SIGTIC needs a usable substitution context. The gain likelihood uses read counts. |

Supplying `--drop-unrecognized-phasing` drops mutations with unrecognized phasing and reports the number dropped and the unrecognized values.

Input mutation columns named `Segment_Start`, `Segment_End`, `Major_CN`, or `Minor_CN` are ignored because GRITIC always annotates those values from the copy-number table. Do not use GRITIC's internal reserved mutation columns (`Count_Group_ID`, `Phase_Group_ID`, `Likelihood_Context_ID`, `GRITIC_Mutation_ID`, `Segment_Mutation_Index`) or columns prefixed with `Log_Prob_` or `Alt_Count_Correction_` as input column names.

GRITIC selects the segment-assignment mode from the columns present in the two tables.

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
(default 4), together with their mutations, before merging.

The selected `Mutation_ID` or canonical integer `Position` value must be nonblank and unique within the scope shown above. An explicit `Mutation_ID` column takes precedence for every row. GRITIC does not fall back to `Position` for blank values in that column. The same selected value may be reused in different source segments. With supplied segment IDs, this also applies to source segments that GRITIC subsequently merges. In coordinate mode, repeated identities in the same final merged segment are rejected.

### Copy number table

The rounded allele-specific copy-number profile for the sample requires `Chromosome`, `Segment_Start`, `Segment_End`, `Major_CN`, and `Minor_CN`. Chromosome labels follow the [rules below](#chromosome-handling). Segments use zero-based, half-open intervals. Intervals on the same chromosome must not overlap. Supplied `Segment_ID` values enable the assignment mode described under [Mutation table](#mutation-table).

#### Timing eligibility

Use this table to check whether an allele-specific copy-number state is supported.

| `Major_CN` | Permitted `Minor_CN` |
| --- | --- |
| 1–5 | 0 through `Major_CN` |
| 6 | 0–4 |
| 7 | 0–3 |
| 8 | 0–1 |

The `1+0` and `1+1` states use uniform no-gain timing. In WGD runs, major-copy-number-two segments are excluded from the ordinary per-segment fit. [WGD timing estimation](#wgd-timing-estimation) uses those on configured autosomes with at least 10 retained SNVs. Balanced `2+2` segments use a [WGD-specific allele model](#balanced-wgd-segments).

A valid positive-CN source segment meeting `--min-mutation-count` remains in the analysis profile even when its state is outside these fitting limits. The retention threshold defaults to 4 mutations and is applied before merging. We recommend 10 SNVs for interpreting gained segments. GRITIC enforces that minimum for WGD candidates only.

#### Segment merging

Before merging, GRITIC removes zero-copy `0+0` intervals and positive-CN source intervals with fewer than `--min-mutation-count` retained mutations (default 4) from the analysis profile. Mutations assigned to those removed source intervals are also dropped. Mutation support is counted after the configured read filters (by default, at least 4 alternate reads and 10 total reads). Supplied-ID mode counts mutations by original input segment ID. Coordinate mode counts mutations within each original half-open interval. A mutation in an uncovered gap does not establish support for either neighboring interval. The threshold applies to each source interval, so two adjacent intervals with fewer than four mutations each are removed before their counts could be combined by merging.

By default, GRITIC then merges consecutive retained segments on the same chromosome having identical `Major_CN` and `Minor_CN`. The merged interval runs from the first retained segment's start through the last retained segment's end, including intervening bases. Use `--max-merge-gap` to limit gaps or `--keep-adjacent-segments` to keep the retained input intervals separate. Disabling merging does not disable the mutation-count threshold or removal of zero-copy intervals. Final segment IDs are generated from `Chromosome`, `Segment_Start`, and `Segment_End` after merging.

Removing intervals can make equal-copy-number segments consecutive. For example, both `2+1 → 0+0 → 2+1` and `2+1 → 3+1 (fewer than four retained mutations) → 2+1` become one `2+1` segment by default when both flanks meet the retention threshold. The gap limit includes the removed intervals. Mutations assigned to removed zero-copy or low-count source intervals remain excluded even when a merged interval spans them. In coordinate mode, retained mutations in genuinely uncovered gaps can still be assigned to the final merged span. Removing source intervals at the edges can shorten an analysis span. GRITIC preserves the original validated copy-number profile for WGD copy-number-mode calculations.

![Coordinate assignment across a zero-copy interval, an uncovered gap, and a positive-CN interval with no retained mutations](figures/segment_assignment.png)

In these examples with `--min-mutation-count 1`, each flank contains one retained mutation and the final span is `1-0-300`. In A, the middle mutation is removed because the original profile assigns it to `0+0`. In B, the mutation in the uncovered gap joins the merged interval. In C, the middle mutation fails the alternate-read filter, leaving the `3+1` interval with no retained mutations, so that interval is removed before the `2+1` flanks merge. Setting `--max-merge-gap 0` keeps the flanking intervals separate in all three examples. A positive-CN interval with a different state remains a merge barrier only if it meets the mutation-count threshold. A retained interval remains a barrier even when its state is ineligible for timing.

#### Chromosome handling

Both input tables accept numbered chromosomes from 1 through `--autosome-count` and the sex chromosomes present under the selected karyotype. Chromosome labels are case-sensitive. One leading lowercase `chr` prefix is removed, without other spelling or case normalization.

| Karyotype | Present sex chromosomes | Normal X or Z copies | Normal Y or W copies |
| --- | --- | --- | --- |
| XX | X | 2 | 0 |
| XY | X, Y | 1 | 1 |
| ZZ | Z | 2 | 0 |
| ZW | Z, W | 1 | 1 |

When sample sex is not supplied, GRITIC infers it from the copy-number table. Y implies `XY` and W implies `ZW`. With neither Y nor W, X implies `XX` and Z implies `ZZ`. If no sex chromosome is represented, GRITIC defaults to `XX`, so callers using another system should supply `--sample-sex`. Mixing X/Y and Z/W labels prevents automatic sex inference. Inference happens before chromosome filtering. Chromosomes outside the configured set follow `--drop-unmatched-chromosomes` behavior.

### Subclone table

Supply exactly two columns in order, `Cluster` and `Subclone_CCF`. Each row must contain exactly two fields describing one preselected peak. IDs must be nonempty and unique. CCFs must be distinct finite values strictly between zero and one. Resolve exact ties upstream and retain the mapping to the caller IDs. GRITIC preserves row order and distinct nearby peaks. The clonal state at CCF 1 is implicit. An omitted or header-only table gives a clonal-only fit.

A CCF of 0.3 means that cells carrying that mutation represent 30% of the cancer population. The proportion of mutations belonging to that peak can differ between segments. GRITIC infers those shares from the reads. Keep caller assignment counts and peak selection decisions upstream.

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
    J --> K[Binomial likelihoods and detection probabilities by depth]
    K --> L[WGD assessment and eligible segment timing]
    W --> L
```

The original validated CN profile (`sample.cn_table`) retains original boundaries, zero-copy intervals, and low-count intervals for the width-weighted autosomal major-CN mode. The analysis profile (`sample.copy_number_table`) removes zero-copy source intervals and those below `--min-mutation-count` before merging the remaining intervals. Its final spans with retained mutations become model `Segment` objects with likelihood contexts. These mutations are grouped before timing eligibility is applied.

### Preparation order

GRITIC validates mutations before read filtering. A malformed row can therefore stop a run even if its read counts would later cause it to be discarded.

1. **Read and check the schemas.** The TSV reader preserves identifiers and integer-valued fields as text before numeric validation, avoiding loss of leading zeros in IDs or precision in large coordinates. The paired headers select supplied-ID or coordinate assignment. Mutation identity uses `Mutation_ID` whenever that column exists, otherwise `Position`.
2. **Resolve sex and chromosomes.** Infer or validate the karyotype, remove the optional `chr` prefix, then validate chromosome labels in both tables. With `--drop-unmatched-chromosomes`, unsupported rows are dropped with warnings. Empty inputs after chromosome filtering are errors.
3. **Normalize mutation phasing.** Strip surrounding whitespace and lowercase labels. Missing values remain unphased. Unrecognized non-missing labels cause an error unless `--drop-unrecognized-phasing` is enabled. A literal whitespace-only value is not a recognized label. An empty TSV field normally reads as missing.
4. **Validate CN intervals and values.** Coordinates must be finite nonnegative signed-64-bit integers with `Segment_End > Segment_Start`. Sort intervals in genomic order and reject overlaps, including overlapping equal-CN intervals. Touching intervals are allowed. Copy numbers must be finite integers with `0 <= Minor_CN <= Major_CN`. GRITIC does not round fractional estimates or swap inverted major/minor values.
5. **Validate mutation values and identity.** Read counts must be finite nonnegative signed-64-bit integers. Their sum must be positive and fit signed 64-bit. If `Position` is present, every value must be a finite nonnegative signed-64-bit integer, including in supplied-ID mode. The selected mutation identity must be nonblank.
6. **Validate supplied segment IDs, when used.** Check nonblank IDs, unique CN IDs, and chromosome agreement. Check mutation-identity uniqueness within each input segment before dropping unknown-ID or zero-copy mutations. Unknown IDs cause an error or are dropped with `--drop-unmatched-snvs`. Missing IDs and chromosome mismatches remain errors.
7. **Remove zero-copy regions from analysis.** Resolve mutation ownership against the original profile, using IDs in supplied-ID mode or original half-open intervals in coordinate mode. Drop these mutations with a warning, independently of `--drop-unmatched-snvs`, and remove `0+0` rows from the analysis CN profile.
8. **Check sample NRPCC.** Calculate the number of reads per chromosome copy ($\mathrm{NRPCC} = \rho \overline{D} / (\rho\psi_T + (1-\rho)\psi_N)$) using the original validated CN profile and the remaining pre-read-filter mutations. Here $\rho$ is cellular purity, $\overline{D}$ is mean depth over those mutations, and $\psi_T$ and $\psi_N$ are segment-width-weighted tumour and normal ploidy. Samples below `--min-nrpcc` (default 5) are excluded as biologically ineligible (exit code 3).
9. **Filter reads.** Keep mutations satisfying both `Tumor_Alt_Count >= 4` and `Tumor_Ref_Count + Tumor_Alt_Count >= 10` by default. Both thresholds are configurable and inclusive. If no mutations survive these filters, GRITIC reports an ineligible sample (exit code 3).
10. **Apply the source-segment mutation-count threshold.** Count retained mutations by original supplied segment IDs or by original half-open coordinates. Remove positive-CN intervals with fewer than `--min-mutation-count` mutations (default 4), together with mutations assigned to those intervals, even when merging is disabled. Mutations in uncovered gaps do not establish source-interval support, but can still match a merged span later. Preserve the original CN profile separately for genome-wide statistics.
11. **Apply the selected segment-merging behavior.** Merge consecutive equal-CN retained intervals unless disabled, respecting `--max-merge-gap` when supplied. The gap includes any removed intervals. Generate final `Chromosome-Start-End` segment IDs even when merging is disabled. Retain an input-to-final ID map in supplied-ID mode. See [segment merging](#segment-merging).
12. **Assign mutations and generate GRITIC IDs.** Map supplied IDs or match coordinates to final analysis spans, then attach CN annotations. Unmatched coordinates cause an error or are dropped with `--drop-unmatched-snvs`. In coordinate mode, check mutation-identity uniqueness within each final assigned segment. Form `GRITIC_Mutation_ID` from URL-escaped `Source_Segment_ID`, a colon, and the URL-escaped selected mutation identity.
13. **Validate phasing against assigned CN.** A retained mutation marked `minor` in a segment with `Minor_CN=0` is an error.
14. **Format the retained rows.** Fill absent optional canonical columns with missing values and assign dense zero-based `Segment_Mutation_Index` values by sorting `GRITIC_Mutation_ID` lexically within each final segment. These indices are not genomic-position ranks.

The read filter also warns when the minimum alternate-read count before filtering is greater than 10, because the upstream mutation caller's threshold may differ from GRITIC's detection assumption. The temporary total-read-count column is not retained in the canonical mutation table.

After paired-input preparation, `Sample` validates the [subclone table](#subclone-table) and constructs grouped read likelihoods and depth-specific detection probabilities.

### Grouping retained mutations

GRITIC retains each mutation's identity while sharing repeated likelihood calculations through sample-wide dictionaries.

| Table | One row represents |
| --- | --- |
| [Count group](outputs.md#_count_group_tabletsv) | A distinct `(Tumor_Ref_Count, Tumor_Alt_Count)` pair. |
| [Phase group](outputs.md#_phase_group_tabletsv) | A distinct `(Count_Group_ID, Phasing)` pair. Missing phasing becomes `non_phased` here. |
| [Segment group](outputs.md#_segment_group_tabletsv) | A `(Segment_ID, Phase_Group_ID)` pair and its `N_Mutations` weight. |
| [Likelihood context](outputs.md#_likelihood_context_tabletsv) | A distinct `(Major_CN, Minor_CN, Normal_Total_CN)` triple. |
| [Segment context](outputs.md#_segment_context_tabletsv) | A final segment's likelihood-context ID. |
| [Count-group likelihood](outputs.md#_count_group_likelihood_tabletsv) | A state-likelihood vector for each context/count-group pair actually observed. |

Dictionary IDs are zero-based, consecutive, and deterministic. Count groups sort by reference then alternate count. Phase groups sort by count group, then `non_phased`, `major`, `minor`. Contexts sort by the three CN fields. Four alternate reads out of 10 and 40 out of 100 provide different read evidence despite identical VAFs. Group counts retain every mutation's statistical weight.

`Normal_Total_CN` is 2 on autosomes and follows the [karyotype-specific rules](#chromosome-handling) on sex chromosomes. An autosome and a sex chromosome with one normal copy require different likelihood contexts even if their tumour CN states agree. Coordinates and mutation identifiers determine assignment and provenance. [Multiplicity likelihoods](#multiplicity-likelihoods) use read counts, purity, CN, and any retained subclone CCFs.

## Run options

### Required run arguments

- `--mutation-table` A path to the [mutation table](#mutation-table) for the sample.
- `--copy-number-table` A path to the [copy-number table](#copy-number-table) for the sample.
- `--purity` Estimated cellular purity in (0, 1].
- `--sample-id` Sample ID used for scheduler jobs and output filenames. Start with an ASCII letter, digit or underscore. Subsequent characters may also include dots and hyphens. Trailing dots and Windows device names are rejected. IDs are used exactly as supplied, including case and leading zeros.
- `--sample-dir` Sample output directory.

### Output handling

- `--details` Show individual segment and batch details on standard error.
- `--no-diagnostics` Do not write the run diagnostics JSON (written by default).
- `--overwrite` Reuse the existing `--sample-dir`, replace matching outputs and remove obsolete timing archives. GRITIC stops before writing if a target is also an input table, including through a link. Keep raw tables under distinct names. For example, `A_mutation_table.tsv` in sample A’s output directory is reserved for the processed mutations.

### Genome and input handling

- `--autosome-count` Number of numbered autosomes in the organism (default 22). This defines the accepted numbered chromosome labels and the chromosomes eligible for WGD inference.
- `--sample-sex` Override the inferred karyotype with `XX`, `XY`, `ZZ`, or `ZW`. See [chromosome handling](#chromosome-handling) for inference rules and normal copy numbers.
- `--drop-unmatched-chromosomes` Drop copy-number and mutation rows whose chromosome is not one of the configured autosomes or present sex chromosomes and report the number of rows dropped. By default, any such chromosome is an error.
- `--drop-unmatched-snvs` Drop mutation rows that cannot be associated with a copy-number segment by either supplied `Segment_ID` or genomic `Position` and report the number dropped. By default, unmatched mutations raise an error.
- `--drop-unrecognized-phasing` Drop mutation rows whose non-missing `Phasing` value is not `major` or `minor` and report the number dropped. By default, unrecognized phasing labels raise an error.
- `--keep-adjacent-segments` Keep retained input copy-number intervals separate. Zero-copy intervals and those below `--min-mutation-count` are still removed. See [segment merging](#segment-merging) for the default behavior.
- `--max-merge-gap N` Merge consecutive equal-copy-number segments only when the gap is at most `N` bases. If omitted, there is no maximum. Use `0` to merge only intervals that touch.

### Mutation filtering and detection correction

- `--min-mutation-count` Minimum retained mutations needed to keep each source copy-number segment (default 4). Counted after alternate-read and coverage filtering, before segment merging. Dropped segments' mutations are also removed. Accepts nonnegative integers. `0` disables this count threshold.
- `--min-mutation-alt-count` Inclusive minimum `Tumor_Alt_Count` (default 4). GRITIC also uses this value in its [detection correction](#detection-correction-and-mutation-share-priors) and records it as `Min_Alt` in the WGD calling report.
- `--min-mutation-coverage` Minimum `Tumor_Ref_Count + Tumor_Alt_Count` needed to retain a mutation (default 10).
- `--min-nrpcc` Minimum number of reads per chromosome copy (NRPCC) required to analyze the sample (default 5). Computed from the validated genome-wide copy-number profile and pre-read-filter mutations. Samples below this threshold exit with code 3 (`nrpcc_below_minimum`). Accepts finite nonnegative numbers. `0` disables this filter.

### Subclone handling

- `--subclone-table` Path to the [preselected peak locations](#subclone-table). Omitting real subclones can bias gain timing.

### Inference model and WGD calling

Every run requires configured autosomal segments with a segment-width-weighted modal `Major_CN` of 1 or 2, including runs with a supplied WGD count.

- `--wgd-count {0,1}` Override GRITIC's inferred WGD count. If omitted, GRITIC infers the count. GRITIC warns when the supplied count conflicts with modal major copy number. See [WGD timing estimation](#wgd-timing-estimation).
- `--random-seed` Seed stochastic inference with an unsigned 64-bit integer. If omitted, GRITIC generates a random seed using sources provided by the operating system.
- `--ess-fraction` Set the incremental effective sample size (ESS) target for route fits, WGD candidates and pooled WGD timing. Use a fraction strictly between 0 and 1 (default `0.8`). Higher values generally require more [tempering steps](#posterior-sampling).
- `--unordered-balanced-route-prior` Use a uniform prior over unordered allele-route pairs. See [balanced route priors](#balanced-route-priors) for the weighting of ordered routes.

### Timing and share priors

Each option accepts `uniform` (default) or `jeffreys`. The choices are independent.

| Option | Applies to |
| --- | --- |
| `--gain-timing-prior` | Each free gain date, conditional on route order and any WGD date |
| `--wgd-timing-prior` | The date in each WGD candidate fit and the one shared date in the pooled fit |
| `--subclonal-mass-prior` | The total pre-filter fraction of mutations assigned to all subclones in a segment or pooled WGD class |
| `--subclone-split-prior` | The division of that fraction among two or more selected peaks |

For example, `--subclonal-mass-prior jeffreys --subclone-split-prior jeffreys` selects the half-parameter Dirichlet tree and leaves both timing priors uniform. A uniform tree is uniform at each split. It gives the total subclonal share the same prior regardless of peak count.

For a single proportion or date, `uniform` means Beta(1, 1) and `jeffreys` means Beta(½, ½). For the split among peaks the corresponding symmetric Dirichlet parameters are 1 and ½. Compared with `uniform`, `jeffreys` places more prior mass near the endpoints for a date or proportion and favours more uneven splits among peaks. These are the Jeffreys choices for binomial and multinomial proportions. GRITIC does not compute a joint Jeffreys prior from the read likelihood.

Gain dates start independently and are conditioned on the route’s event order. The sampler enforces that order in prior CDF coordinates. For the half-parameter law, a date $t$ maps to $u=2\arcsin(\sqrt t)/\pi$. On a WGD-marked route, the WGD date drawn from the pooled fit bounds gains in the same coordinates. Each empirical WGD draw retains its original probability, and the likelihood uses dates on the original time scale.

PLOTIC’s optional `--cluster-gains` calculation assumes uniform gain timing. Use unclustered gain plots for fits with `--gain-timing-prior jeffreys`.

### Timing intervals

Intervals default to `equal-tailed`, with equal posterior probability in each tail. Choose `hpd` for the shortest contiguous credible interval. Interval widths specify probability mass.

| Interval family | Options | Default width | Controls |
| --- | --- | --- | --- |
| Route gain | `--route-gain-interval-width`, `--route-gain-interval-method` | 0.95 | Route-conditional gain bounds in both gain timing tables. |
| WGD overlap | `--wgd-overlap-interval-width`, `--wgd-overlap-interval-method` | 0.9 | Internal candidate-segment bounds that determine WGD overlap and can change WGD inference. |
| Sample WGD | `--wgd-timing-interval-width`, `--wgd-timing-interval-method` | 0.9 | Final sample-level WGD bounds shared by the calling-info JSON and route table. |
| Posterior summary | `--posterior-summary-interval-width`, `--posterior-summary-interval-method` | 0.95 | Gain and gain-conditioned WGD bounds in posterior summaries. |

## Model details

### Balanced route priors

For an allele-balanced `N+N` state, GRITIC defaults to a uniform prior over the ordered Cartesian product of single-allele histories, conditional on the copy-number and WGD setting.

With `--unordered-balanced-route-prior`, an `A/A` route retains weight 1 and each orientation of an `A/B` pair receives weight 0.5, so the pair carries the same total prior weight as `A/A`.

Without phased SNVs, reciprocal routes have equal likelihoods and probabilities. With phased SNVs, GRITIC evaluates their likelihoods and posteriors separately before applying the selected prior.

### Balanced WGD segments

When evaluating a possible WGD or pooling timing for a called WGD, GRITIC constrains the two homolog histories and timings of an original balanced `2+2` segment to be identical. It retains mutation `Phasing` labels but evaluates every SNV against one representative duplicated allele. The likelihood context retains the original `2+2` copy number, while timing uses a single pseudo-`2+0` route. If WGD is rejected, the ordinary independent-route `2+2` model uses mutation phasing.

See [timing archives](outputs.md#timing-archives) for the pooled-WGD encoding.

### WGD timing estimation

GRITIC calculates the modal `Major_CN`, weighted by segment width, across the configured autosomes. With automatic WGD inference, mode 1 gives a WGD count of 0. Mode 2 triggers timing of autosomal major-copy-number-two segments with at least 10 retained SNVs. At least one must produce a finite timing interval.

`Best_Overlap_Timing` is the mutation-time point covered by the greatest total segment width across the candidate segments' internal WGD-overlap intervals. `Overlap_Proportion` is that covered width divided by the total width of eligible segments with finite intervals. An overlap of at least 60% gives an inferred WGD count of 1. A lower overlap gives 0 and emits a warning.

With `--wgd-count 0` GRITIC skips candidate timing. With `--wgd-count 1` it still needs eligible candidates and computes their overlap, but accepts the supplied call even when overlap falls below 60%. Both overrides require the width-weighted autosomal mode to be 1 or 2. A mismatch between mode and the supplied call produces a warning.

For a positive call, only candidates whose internal intervals include `Best_Overlap_Timing` contribute to the pooled fit. GRITIC groups their reads by minor copy number and fits one continuous WGD time shared by all contributing classes (`2+0`, `2+1`, and `2+2`). Each class has its own mutation-share vector with an independent Dirichlet-tree prior. The pooled fit applies the selected WGD timing prior once and sums the grouped read log likelihoods of the classes at that time.

The pooled WGD fit starts with four independent SMC populations of 512 ancestors. Each chain contributes its last position at the posterior temperature. GRITIC rejuvenates all 512 endpoints per completed population and gives each endpoint equal weight in the precision check. It estimates the Monte Carlo standard error of the empirical tail probability at the pooled 1st, 2.5th, 5th, 50th, 95th, 97.5th and 99th percentiles by leaving out all draws from each source population in turn, scaling each probability $p$ by $\sqrt{0.025 \cdot 0.975 / (p(1-p))}$ so all seven checks enforce the same tail effective sample size. If the largest scaled standard error exceeds 0.008, GRITIC estimates the total number of populations needed as the current count times the squared ratio of that error to 0.008, rounded up. It adds at least one population, keeps all existing populations and rechecks precision, up to a total of 16. If four populations suffice, GRITIC saves all 2,048 rejuvenated endpoints. With more populations, it samples 2,048 uniformly without replacement from the full set for output.

For a called WGD, GRITIC writes the 2,048 selected WGD times to `SAMPLE_ID_timing_dicts/WGD_timing_draws.tsv` (a single-column TSV with header `WGD_Timing`). Each time comes from the same rejuvenated chain as its class-specific mutation shares. A separate 1,024-chain pilot selects a chain length of 8 to 256 posterior moves. The pilot monitors the correlation of starting and ending WGD times and indicators for the seven quantile cutoffs, with a target absolute correlation of at most 0.08. The saved chains each use the selected length. The scaled quantile error alone determines whether to add populations. Missing either the quantile-precision or final correlation target produces a warning and sets `met` to `false` in the [diagnostics](outputs.md#_gritic_diagnosticsjson).

`WGD_Timing` and its configured equal-tailed or shortest contiguous interval summarize the saved draws. Downstream gain fits use these same times, and PLOTIC can draw a shared time for a tumour history. Row indices match across the clock file and every pooled class archive, so MUTIC can use all 2,048 joint draws of time and class-specific multiplicity states.

### Multiplicity likelihoods

For a mutation read-count group, let $a$ be the alternate count and $n$ the total depth. Let $\rho$ be cellular purity, $M$ and $m$ the tumour major and minor copy numbers, and $C_N$ the normal total copy number. GRITIC computes the expected variant allele fraction (VAF) for state $s$ as follows.

$$
p_s = \min\left(1,\frac{\rho s}{\rho(M+m)+(1-\rho)C_N}\right).
$$

Clonal states have $s=1,\ldots,M$. Each retained subclone adds a state with $s$ equal to its CCF, representing a single mutant copy in that fraction of cancer cells. GRITIC evaluates a binomial read likelihood and normalizes it across the candidate states.

$$
b_{gs}=\Pr(a_g\mid n_g,p_s),\qquad
L_{gs}=\frac{b_{gs}}{\sum_j b_{gj}}.
$$

The `Log_Prob_Mult_*` and `Log_Prob_Subclone_*` columns store natural logarithms of binomial read likelihoods normalized across the context's states. Route histories and mixture weights enter later during timing inference.

![Normalized read likelihoods for multiplicity one and two in a 2+1 segment](figures/multiplicity_likelihood.png)

For the illustrated autosomal `2+1` segment at purity 0.6, expected VAF is approximately 0.231 for multiplicity one and 0.462 for multiplicity two. At depth 30, 7 alternate reads give normalized likelihoods of approximately 0.966 and 0.034. 14 alternate reads give 0.018 and 0.982. No subclones are included in this example.

Unphased and major-phased observations use clonal multiplicities `1..Major_CN`. Minor-phased observations select only `1..Minor_CN` and normalize in log space over their admissible states before exponentiating. This preserves relative evidence even when every allowed state is far less likely than a higher, disallowed multiplicity. If every admissible state has exactly zero likelihood, GRITIC reports the segment, phase and read counts. Subclone columns are included in each applicable phase category. The route model supplies mixture weights for each category, and their log-likelihood contributions are added. Shared count-group likelihoods therefore preserve both phasing information and mutation frequencies.

The calculation and phase-specific state selection are implemented in [`sampletools.py`](../gritic/sampletools.py).

### Detection correction and mutation-share priors

For each observed depth $n$, let $s_i(n)=\Pr[\mathrm{Binomial}(n,p_i)\ge k]$, where $k$ is the inclusive ALT threshold. A proposed route gives pre-filter mutation shares $w_i$ within each phase. The likelihood of a passing ALT count is

$$
\Pr(A=a\mid n,A\ge k,w)
=\frac{\sum_i w_i b_{ai}(n)}{\sum_i w_i s_i(n)}.
$$

The depth cutoff is already satisfied. Within a phase, GRITIC sums the log numerator over read groups and subtracts the log denominator over occupied depths, weighting each by its SNV count. The two sums use the same admissible states. A zero numerator or denominator gives the particle zero support. With $k=0$, the denominator is one. If $n=k$, the only possible passing count has probability one for every supported proposal.

The exported likelihoods divide each numerator by a fixed row constant. This leaves posterior weights and relative evidence unchanged for the same observations and admissible states. Restore those constants before comparing absolute likelihoods across different peak lists. For assignment of a particular observed SNV, MUTIC uses $w_i b_{ai}/\sum_j w_j b_{aj}$ within each particle. Conditioning on the reads already establishes that the SNV passed.

For $K>0$ peaks, draw an independent total subclonal mutation share $Q$ and a split $r$ in each segment or pooled WGD class,

$$
Q\sim\operatorname{Beta}(a,a),\quad
r\sim\operatorname{Dirichlet}_K(b,\ldots,b),\quad
\theta=(1-Q,Qr_1,\ldots,Qr_K).
$$

The [share options](#timing-and-share-priors) set $a$ for the total mass and $b$ for the split. Both default to 1. With one peak, its split is one. With no peaks, the clonal mass is one. Adding peaks leaves the prior on $Q$ unchanged.

GRITIC and MUTIC use the same pre-filter clonal and subclonal shares across major, minor and unphased groups. Within a group, phase and route lengths determine how the clonal share splits across multiplicities.

In a constant-clock simulation with isolated hits, clonal mutations follow accumulated copy durations and subclonal mutations follow terminal copy counts. For an allele with fraction $e$ of clonal exposure and fraction $p$ of terminal copies, a segment clonal share $c$ gives an expected clonal fraction of $ce/(ce+(1-c)p)$ on that allele when the denominator is positive.

For example, a `1+1` → `2+1` gain at 0.8 gives the major allele $0.8 + 2 × 0.2 = 1.2$ units of clonal exposure and the minor allele 1. Terminal copies are in a 2 to 1 ratio. With $c=0.5$, the expected clonal fractions before read filtering are **45.0% on major** and **57.7% on minor**. These fractions alone do not establish the effect on fitted gain times.

This model assumes a stable pre-filter composition across depths within a fitted group and binomial reads. Depth-dependent composition, additional upstream selection and peaks near the clonal VAF can affect inference.

### Posterior sampling

GRITIC fits all routes with uncertain gain times, informative WGD times or clone shares by likelihood-tempered waste-free SMC. In ordinary gain fits for WGD-positive samples, each route draws from the shared empirical WGD posterior. The selected gain timing prior respects the event order relative to any WGD marker. Fully specified states require one likelihood evaluation. A clonal uniform no-gain route has an analytic solution.

GRITIC assigns zero probability to a route when its fixed likelihood is zero, or when the route geometry proves that every available WGD slice lacks a detectable multiplicity for an observed phasing group. The remaining routes retain their relative evidence and priors. The run diagnostics list excluded route IDs under `Zero_Support`. Posterior tables and particle archives contain the supported routes. A segment whose routes are all impossible raises an error.

PLOTIC reconstructs WGD-positive copy-number histories from these saved joint particles and the pooled clock draws. At a shared WGD date it estimates route weights from nearby archived dates. When few particles lie near that date, posterior replay can use more distant particles and move their gains to the shared clock. The distance moved and the local support affect how closely the replay represents the fitted timing.

If the first half of an SMC population’s initial prior draws misses all finite likelihoods, the sampler expands the second half to eight times its original size. Both batches keep equal total weight in the evidence estimate. If the expanded batch also misses support, the fit stops with `Unresolved_Fit` and the route ID. A probability for the remaining routes would require the missing evidence.

Each SMC population starts with 16 independent prior draws per ancestor. GRITIC chooses the largest next likelihood power up to 1 that keeps the ESS of the incremental weights at or above `--ess-fraction` times the number of particles with finite log likelihood. For example, the default targets 800 effective particles when 1,000 have finite log likelihood. Each power contributes the mean incremental likelihood weight over the previous population. Multiplying these means estimates the route evidence.

Near 1, the ESS fraction can force very small steps. If a route or pooled WGD population fails to reach power 1 within 1,000 steps, the fit stops and reports the population or route and the requested fraction. At the other extreme, a target of at most one effective particle allows a single step to the posterior even when one particle carries nearly all the weight. For example, with 1,024 finite log likelihoods and a fraction of 0.0005, the target is 0.512. Equal weights give ESS 1,024, while one log likelihood of zero and 1,023 of −1,000 give ESS 1.

At each power, resampled ancestors start parallel chains. At intermediate powers, the next tempering step uses every visited state, including repeated states after a rejection. GRITIC checks chains at 8, 16, 32 and 64 positions, counting the resampled starting state. It extends the chains up to that limit while the largest absolute start-to-current correlation exceeds 0.35. The monitored variables include gain times, clone-share log ratios, log likelihood, and variable WGD times when the route has a WGD marker. At the final power, each of the 512 chains contributes only its last position to the posterior.

For routes with independent gains, a WGD marker and an uncertain WGD time, GRITIC can move the gains and clone shares at fixed WGD, or move WGD while holding all gains and clone shares fixed. The WGD-only move proposes a jump along the sorted distinct tumour WGD draws. At each likelihood power the sampler sets the jump width from the spread of WGD ranks in the weighted population. It rejects dates that violate the route's event order. Among feasible dates, acceptance accounts for the tempered likelihood, the frequency of each WGD date in the saved draws, and the prior probability of the allowed gain order and bounds at that date in gain-prior CDF coordinates. Every fifth move proposes WGD and gains together from their prior, allowing access to endpoint dates that pin a gain. On a marked route with no independent gains, a timing proposal draws only WGD from the empirical distribution. On routes without a marker the empirical WGD time is independent, so GRITIC draws it directly for the archive.

GRITIC starts each sampled segment route with **four independent populations of 512 ancestors**. The route evidence is the arithmetic mean of all its population evidence estimates on the original scale.

After each round, GRITIC estimates Monte Carlo standard errors by leaving out one population index across all sampled fits in turn. It sums the prior weights of orientations sharing an inference before ranking the distinct fits. Each deletion recomputes the posterior probability of every fit and the conditional probability of the runner-up among the two full-fit leaders. This last comparison retains sensitivity to close competitors even when many routes share the posterior mass. For timing, GRITIC gives every completed chain endpoint within a route equal weight and evaluates inclusive tail probabilities at their pooled 2.5% and 97.5% endpoints. It checks the route-probability-weighted errors for labeled gains, the route-mixture earliest-gain distribution (conditional on a gain), and WGD timings on marked routes with a variable WGD time. The selected interval method controls the intervals published in the tables.

The segment diagnostic passes when both route probability standard errors are at most **0.01875** and any monitored timing standard error is at most **0.008**. At equal odds, probability changes by 0.25 per nat to first order, so the route threshold corresponds locally to a log-odds error of 0.075 nat. A competitor with negligible probability can have uncertain log odds while its absolute probability remains precise. When a check exceeds its target, GRITIC estimates the next population count from the largest error-to-target ratio using the same squared-ratio rule as the pooled WGD fit. It adds the same number of populations to each sampled route in the segment and retains every completed population. If precision is still unmet at 16 populations per route, GRITIC returns the fit, emits a warning and records `met: false`.

GRITIC stores all 2,048 chain endpoints for a route that finishes at four populations. With additional populations, it samples 2,048 endpoints uniformly without replacement from all completed populations. Each selected row keeps its gain times, WGD time and clone shares together. The saved rows have equal weight within the route for timing tables, preliminary WGD candidate intervals, event counts and downstream integration by MUTIC.

Each posterior-summary draw samples a route and its gain and WGD timings jointly, preserving dependence between events. The [gain timing table](outputs.md#_gain_timing_tabletsv) supplies node identity and phasing metadata. The [timing archives](outputs.md#timing-archives) contain the joint timing draws and route weights used for downstream inference.

[publication]: https://aacrjournals.org/cancerdiscovery/article/14/10/1810/748591/The-History-of-Chromosomal-Instability-in-Genome
