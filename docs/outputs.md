# GRITIC output reference

[Quick start](../README.md#quick-start) · [All files](#outputs) · [Gain summaries](#posterior-timing-summaries) · [Processed tables](#processed-inputs-and-downstream-tables) · [Timing archives](#timing-archives) · [Methods](advanced.md) · [Python API](development.md#python-api)

Read the sample WGD call and the gain summaries first. Use the route and node tables to investigate competing explanations, then the diagnostics and precision table to check how accurately GRITIC sampled the posterior. The linked mutation tables and archives allow downstream tools to integrate over that posterior.

## Outputs

GRITIC writes floating-point values to TSV and JSON with enough digits to recover the original values. Use the posterior intervals and Monte Carlo errors to judge uncertainty. Round values for display after analysis.

Append each suffix below to `SAMPLE_ID`. We recommend only considering gained segments with 10 or more SNVs. `process_sample` writes the processed mutation, grouping, context, likelihood, and subclone tables before timing inference. Presence in a processed-input table does not imply that a segment received a timing fit. See [timing eligibility](advanced.md#timing-eligibility).

| File or directory suffix | Contents |
| --- | --- |
| [`_posterior_timing_table_summary_penalty_*.tsv`](#posterior-timing-summaries) | Main gain-timing summaries, with ordinary and penalized route weights. |
| [`_route_table.tsv`](#_route_tabletsv) | Route probabilities and segment metadata. |
| [`_gain_timing_table.tsv`](#_gain_timing_tabletsv) | Gain-node timing conditional on each route. |
| [`_gritic_precision.tsv`](#_gritic_precisiontsv) | Mandatory per-gain SMC precision, targets, route probabilities, and status for independently fitted routes. |
| [`_wgd_calling_info.json`](#_wgd_calling_infojson) | Sample WGD call, timing, purity, read model, priors and filtering thresholds. |
| `_timing_dicts/WGD_timing_draws.tsv` | Equal-weight SMC draws of the shared tumour WGD time for WGD-positive runs. |
| [`_gritic_diagnostics.json`](#_gritic_diagnosticsjson) | Run settings, seed, software, analysis summaries and execution measurements. Omitted with `--no-diagnostics`. |
| [`_gain_timing_table_wgd_segments.tsv`](#_gain_timing_table_wgd_segmentstsv) | Preliminary segment timings, written only when WGD candidates were evaluated. |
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

Gain and WGD statistics on a row use the same subset of draws in which that gain exists. WGD-related fields are blank in non-WGD runs. Segment coordinates, copy numbers, mutation count, and WGD status accompany these results.

Standard deviations describe the spread of the posterior draws, using the population definition (`ddof=0`, dividing by the number of draws). They are not standard errors of the mean. Means and standard deviations use all draws in the subset, regardless of the configured interval width or method.

`_penalty_False.tsv` uses `Probability`. `_penalty_True.tsv` uses a separate set of draws with `Penalized_Probability`. See [posterior sampling](advanced.md#posterior-sampling) for how these draws are constructed.

### `_route_table.tsv`

This table contains one row for each supported route of each ordinarily fitted segment, keyed by `(Sample_ID, Segment_ID, Route)`. Routes with no independently timeable gains are retained here. For a WGD-positive sample, major-copy-number-two segments use pooled archives and have no ordinary route rows. The `Zero_Support` entry in the segment diagnostics lists routes excluded by the detection model.

`Timing_Representation` is `Route_Particles` for ordinary gained routes and `Uniform_No_Gain` when every extant copy spans the `[0,1]` interval. The table stores ordinary `Probability` and post-hoc `Penalized_Probability`, their delete-one-population jackknife Monte Carlo standard errors (`Probability_SE` and `Penalized_Probability_SE`, which are `0.0` for non-SMC/single-route segments and blank when penalized route probabilities cannot be normalized), average event and loss counts, runtime (`Time`), and segment and WGD metadata. `Density` is 1 for the analytic uniform no-gain fit and empty for other fits. For sampled routes, use the segment's `analysis.route_inference` entry to assess route probability and timing precision. [Posterior sampling](advanced.md#posterior-sampling)

`Route` is the nine-character identifier of the complete allele route in GRITIC's bundled catalogue. The catalogue preserves ordered Major/Minor allele identity, parent–child edges, WGD labels, and the node identifiers used by gain timing tables and archives. GRITIC loads the precomputed topologies once per copy-number state and shares their structural data between segments. [Route catalogue](../tools/README.md)

`Inference_Route` identifies the ordered route that supplied the fit. When the copy numbers are balanced and the segment has no allele-phased observations, exchanging the two allele trees gives the same likelihood. Both ordered routes keep their probabilities, gain node IDs, and Major/Minor labels. They name the same `Inference_Route`. With allele-phased observations, each orientation has its own fit.

`Penalized_Probability` is calculated by multiplying each route's ordinary probability by `exp(-2.7 * Average_N_Events)` and renormalizing across routes within the segment. For sampled routes, GRITIC computes event counts on every archived joint draw and averages them. See [Baker et al. (2024)][publication] for details of the penalty.

### `_gain_timing_table.tsv`

This table contains one row per independently timeable gain node per route and has the key (`Sample`, `Segment`, `Route`, `Node`). `Inference_Route` identifies the ordered route that supplied the fit, matching `_route_table.tsv`. When two balanced unphased mirror orientations reuse a single fit, both name the same `Inference_Route`.

To join the gain table to the route table, match `(Sample, Segment, Route)` to `(Sample_ID, Segment_ID, Route)`. The node ID belongs to a particular route. Use `Gain_Index` only in the chronological posterior summaries.

For each gain, `Timing` is the median, `Timing_Mean` is the mean, `Timing_Std` is the posterior standard deviation (`ddof=0`), and `Timing_CI_Low` and `Timing_CI_High` give the configured route-gain interval. These timing summaries are conditional on the route.

`Interval_SE` gives the larger of the two Monte Carlo standard errors for that gain’s lower and upper tail probabilities. GRITIC fixes the cutoffs at the empirical 2.5th and 97.5th percentiles of all completed population endpoints for that gain and route. It then leaves out each population in turn and recalculates the fraction of draws in each tail. GRITIC saves the result at full precision, in probability units, and leaves it blank when fewer than two populations have draws to compare. The per-gain reference tolerance is 0.008. Changing the displayed interval width or method affects the reported timing bounds. The precision check always uses the same two tail probabilities.

Each route has its own rows, including mirror orientations that reuse a fit (which share the fitted route's `Inference_Route` and `Interval_SE` values). A route with no independent gains contributes no rows. The separate segment-level `timing_se` in the diagnostics JSON combines squared jackknife changes across gains and both tails weighted by each route's posterior probability for the stopping decision. Because of that weighting and averaging, a converged segment can still contain individual gain rows whose per-gain `Interval_SE` exceeds 0.008.

`Node_Phasing` is `Major` or `Minor`. A route with one extant allele component labels every node `Major`.

### `_gritic_precision.tsv`

Every successful run writes `SAMPLE_ID_gritic_precision.tsv`, including runs using `--no-diagnostics`. The table contains one row per independently timeable gain node in each independently fitted route (unphased mirror orientations that reuse another route's fit are omitted so each fitted gain appears once). Samples with no timeable gains write a header-only table.

Columns are `Sample_ID`, `Segment`, `Route`, `Node`, `Node_Phasing`, `Route_Probability`, `Penalized_Route_Probability`, `Route_Higher_Probability_Mass`, `Penalized_Route_Higher_Probability_Mass`, `Interval_SE`, `Interval_SE_Target`, `Status`, `Populations`, `Draws_Total`, and `Precision_Method`. `Route_Higher_Probability_Mass` and `Penalized_Route_Higher_Probability_Mass` give the normalized probability mass of all routes in the segment (including 0-gain and mirrored routes) with strictly higher probability than the row's route, allowing downstream consumers to filter by cumulative route probability mass without opening `_route_table.tsv`. `Status` is `met` when `Interval_SE <= Interval_SE_Target`, `unmet` when finite and above target, and `undefined` when `NaN` or `Infinity`. Use `gritic.precisionio.read_gritic_precision_table(path)` to read and validate the table without importing Numba.

### `_wgd_calling_info.json`

Every positive or negative call records the sample `Purity` used in the fit (a number greater than zero and at most one), `Read_Likelihood` (`depth_conditional_binomial`) and the four [prior choices](advanced.md#timing-and-share-priors) in `Gain_Timing_Prior`, `WGD_Timing_Prior`, `Subclonal_Mass_Prior` and `Subclone_Split_Prior`, even with diagnostics disabled. Each prior is `uniform` or `jeffreys`. The thresholds `Min_Alt`, `Min_Depth` and `Min_Mutations` apply to ALT reads, total reads and source-interval mutation counts, respectively.

The JSON contains `WGD_Status`, `Major_CN_Mode`, `Overlap_Proportion`, `Best_Overlap_Timing`, `WGD_Timing`, `WGD_Timing_CI_Low`, and `WGD_Timing_CI_High`. Missing numeric values are `null`. A positive call also records `WGD_Timing_CI_Width` and `WGD_Timing_CI_Method`, so consumers can reproduce the interval from the saved draws.

Use `gritic.timingio.load_wgd_calling_info(path)` to read and validate either call. It returns the JSON fields as a dictionary. A negative call has null timing and interval bounds, including when GRITIC evaluated candidate timings before rejecting the call.

For a positive call, `gritic.timingio.load_wgd_draws_and_median(directory, reported_median)` checks that `WGD_Timing` matches `numpy.quantile(draws, 0.5)` exactly. Pass the sample's timing archive directory and the median from the JSON report.

See [WGD timing estimation](advanced.md#wgd-timing-estimation) for eligibility, the overlap decision, and the final timing estimate.

### `_gritic_diagnostics.json`

A completed run writes `SAMPLE_ID_gritic_diagnostics.json` by default. Use
`--no-diagnostics` or `process_sample(..., write_diagnostics=False)` to omit
the report while retaining the scientific outputs. Use `--overwrite` to reuse an existing sample directory, even with diagnostics disabled. An overwrite invalidates any previous report even when diagnostics are
disabled.

Before returning successfully, GRITIC checks that the expected scientific files
exist and are nonempty, including when diagnostics are disabled. The route
representation, retained subclones, WGD call and intersecting WGD classes
determine which segment archives, WGD class archives, manifests and pooled clock draws are
required. Header-only tables are valid for results with no rows.

The report has format
`gritic_run_diagnostics`. The fields cover the following topics.

- Sample identity, completion status and output paths.
- For a called WGD, `analysis.wgd_inference` records the number of SMC populations and ancestors per population, the saved draw count (`draws`), the number of endpoints used for the precision check (`precision_draws`) and the largest leave-one-population-out tail-equivalent CDF standard error (`timing_se`) evaluated at quantiles of all rejuvenated endpoints before selecting the saved draws. `quantile_probabilities` gives the probabilities checked. `rejuvenation_steps` gives the number of posterior moves per saved draw. `max_start_correlation` measures the largest absolute correlation between starting and ending WGD times or their tail indicators. `met` records whether both precision checks passed.
- For each timed segment, `analysis.route_inference` lists its routes by fitting method. `Unphased_Mirror` identifies routes that reuse the fit named in `Inference_Route`. For SMC fits, `precision` records the ancestors per population (`ancestors`), independent populations per route (`populations`), and the representative IDs of the two highest-probability distinct fits (`leading_fit_ids`, highest first). An unphased mirror pair contributes its combined posterior mass to one fit. The decision uses the standard error of the runner-up's probability conditional on the leading pair (`leading_pair_probability_se`), the largest standard error of any distinct fit's posterior probability (`max_probability_se`), and the endpoint tail-probability standard error (`timing_se`) when the segment has a monitored time. `met` records whether the applicable checks pass. Supplementary values in nats give the log-odds standard error of the leading distinct pair (`odds_se`) and the root-mean-square log-odds standard error across all distinct pairs (`all_pairs_odds_se`). With one supported fit, the route probabilities are exact.
- In both diagnostics, `timing_quantities` names the times that contribute to `timing_se`. Segments can include `labeled_gain_times`, `earliest_gain_time` and `wgd_time`. The pooled clock checks `wgd_time`. A segment with only clone shares to fit has an empty list and a null `timing_se`. The field `clone_share_precision_assessed` is false because neither stopping rule estimates Monte Carlo error on clone shares.
- The resolved random seed (including an automatically generated seed), incremental
  ESS target (`settings.ess_fraction`), WGD settings, timing intervals, priors
  and sample-preprocessing settings.
- CLI input paths. Python API callers can supply these with the optional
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
**process-lifetime** peaks. The worker and its largest reaped child have separate peaks. These measurements cannot give the simultaneous memory use of the process tree. A reused Python
process may therefore report memory peaks from earlier calls. Unsupported
measurements are recorded as unavailable rather than zero.

`status: "completed"` and `outputs_written: true` describe completion, not
statistical convergence. The report is published atomically after analysis
finishes. GRITIC writes its scientific outputs incrementally. An overwrite
invalidates the previous completion report before replacing scientific files,
and a failed run does not publish a new completed report. Nonfinite diagnostic
numbers are represented as JSON strings `"NaN"`, `"Infinity"` and `"-Infinity"`.

### `_gain_timing_table_wgd_segments.tsv`

This table is produced while evaluating WGD timing. It gives the preliminary non-WGD node posterior for every eligible major-copy-number-two segment, including `Timing_Mean` and `Timing_Std` with the same definitions as the gain timing table. `Timing_CI_Low` and `Timing_CI_High` use the route-gain interval. `Intersecting`, `Best_Overlap_Timing`, and `Overlap_Proportion` use the WGD-overlap interval. Both intervals retain full precision. When their settings differ, the reported route-gain bounds alone cannot determine `Intersecting`. See [timing intervals](advanced.md#timing-intervals) for the settings.

### Processed inputs and downstream tables

#### `_mutation_table.tsv`

The processed mutation table, including identifiers used by downstream mutation timing. `Segment_ID` is GRITIC's final coordinate-derived segment ID after the selected merge behavior.

Every output row contains the following mutation identity, mapping and provenance columns.

- `Source_Segment_ID` is the input segment ID when both input tables supplied matching `Segment_ID` columns. For position-based copy-number assignment it is the final assigned segment ID.
- `Mutation_ID` contains the literal input `Mutation_ID` when supplied and is blank otherwise.
- `Position` contains the canonical input position when supplied and is blank otherwise.
- `GRITIC_Mutation_ID` is the canonical sample-unique identifier formed by joining the URL-escaped source segment and selected mutation identity with a colon. The identity is `Mutation_ID` when supplied, otherwise canonical `Position`.
- `Segment_Mutation_Index` is a zero-based, consecutive index within the final `Segment_ID`, assigned by lexical `GRITIC_Mutation_ID` order.
- `Phase_Group_ID` links the mutation to one row of [`_phase_group_table.tsv`](#_phase_group_tabletsv). Together with `Segment_ID`, it also links to the mutation count in [`_segment_group_table.tsv`](#_segment_group_tabletsv).

Use `GRITIC_Mutation_ID` within a sample for downstream mutation joins. Include the sample ID when combining samples.

Follow `Phase_Group_ID` through the [phase](#_phase_group_tabletsv) and [count](#_count_group_tabletsv) dictionaries to recover phasing and read counts. Follow `Segment_ID` through [`_segment_context_table.tsv`](#_segment_context_tabletsv) and [`_likelihood_context_table.tsv`](#_likelihood_context_tabletsv) to recover `Major_CN`, `Minor_CN`, and `Normal_Total_CN`. Add `Major_CN` and `Minor_CN` for tumour total copy number.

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

#### `_subclone_table.tsv`

The columns are `Cluster`, `Subclone_CCF` in input order. The first peak corresponds to `Log_Prob_Subclone_0`. A clonal-only fit writes the header alone. Fitted `Clone_Share` and `Mult` values in the [archives](#timing-archives) describe mutation shares before read filtering. The CCF is the fraction of cancer cells carrying a peak. Its value can differ from the fraction of mutations assigned to the peak.

## Downstream formats

`Count_Group_ID`, `Phase_Group_ID`, and `Likelihood_Context_ID` are sample-wide, zero-based, consecutive identifiers.

### `_count_group_table.tsv`

One row per distinct `(Tumor_Ref_Count, Tumor_Alt_Count)` pair in the retained sample, with columns `Sample_ID`, `Count_Group_ID`, `Tumor_Ref_Count`, and `Tumor_Alt_Count`.

### `_phase_group_table.tsv`

Count groups subdivided by mutation phasing, with columns `Sample_ID`, `Phase_Group_ID`, `Count_Group_ID`, and `Phasing`. Phasing values are `non_phased`, `major`, or `minor`. `Count_Group_ID` references [`_count_group_table.tsv`](#_count_group_tabletsv).

### `_likelihood_context_table.tsv`

One row per distinct read-count observation context, with columns `Sample_ID`, `Likelihood_Context_ID`, `Major_CN`, `Minor_CN`, and `Normal_Total_CN` (normal total copy number).

### `_segment_context_table.tsv`

Each final segment with retained mutations mapped to one observation context, with columns `Sample_ID`, `Segment_ID`, and `Likelihood_Context_ID`.

### `_count_group_likelihood_table.tsv`

One likelihood vector per `(Likelihood_Context_ID, Count_Group_ID)` pair used by at least one segment. The fixed leading columns are `Sample_ID`, `Likelihood_Context_ID`, and `Count_Group_ID`, followed by `Log_Prob_Mult_1`, `Log_Prob_Mult_2`, and so on through the largest sample-wide major copy number, then `Log_Prob_Subclone_0`, `Log_Prob_Subclone_1`, and so on. Multiplicity columns above the row context's `Major_CN` are blank. Applicable entries are nonpositive. Negative infinity denotes an impossible state, and the exponentials of the applicable entries sum to one per row. These are normalized **read likelihoods**. To obtain assignment probabilities, MUTIC weights them by the compatible state shares in each fitted draw, then normalizes within that draw. Do not apply a second detection correction. See the [conditional likelihood](advanced.md#detection-correction-and-mutation-share-priors).

### `_segment_group_table.tsv`

Columns `Sample_ID`, `Segment_ID`, `Phase_Group_ID`, and `N_Mutations`, keyed by (`Segment_ID`, `Phase_Group_ID`). `N_Mutations` counts retained mutations in the segment belonging to that phase group.

### Timing archives

The `_timing_dicts` directory contains compressed posterior archives for mutation timing.

`Route_Particles` segments store gain timing and multiplicity particles. A `Uniform_No_Gain` segment writes no store when it has no subclones. With subclones it writes only the fitted clone-share posterior. Each archive consists of two files.

- `SEGMENT_ID_timing_dict.npz`
- `SEGMENT_ID_timing_dict.manifest.json`

WGD-positive samples also save the tumour's equal-weight WGD posterior in `WGD_timing_draws.tsv` (a single-column TSV with header `WGD_Timing`). Read it with `gritic.timingio.load_wgd_timing_draws(directory)`.

Pooled WGD class stores use the same timing archive pair with a `WGD_minor_cn_N` identifier in place of `SEGMENT_ID`, where `N` is the minor copy number of a contributing class. The single gain in this model encodes the shared WGD time in `Timing`. Its fitted model has no separate WGD marker, so the `WGD_Timing` vector here is all NaN. See [Reading timing archives](development.md#reading-timing-archives) for a Python example.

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
- `WGD_Timing` is the aligned float64 WGD vector and `Mult` is the aligned float64 multiplicity matrix. Non-WGD models use an all-NaN `WGD_Timing` vector. WGD models use finite values.
- `Interval_Start_Source`, `Interval_End_Source`, `Interval_Multiplicity`, and `Interval_Phasing` describe every mutation-bearing route interval without requiring the consumer to reconstruct a route tree. Source 0 is constant zero, source 1 is constant one, source 2 is `WGD_Timing`, and source `3+j` is column `j` of `Timing`. The phasing mask uses bit values 1 for `non_phased`, 2 for `major` and 4 for `minor`.
- `State_Column_Offsets` and `State_Columns` map phasings onto `Mult` columns. The four offsets delimit three slices in `non_phased`, `major`, `minor` order. `Mult` contains the corresponding unphased, major-phased, and minor-phased multiplicity blocks followed by shared subclone columns, which occur at the tail of every applicable slice.
- `Target_Major_CN`, `Target_Minor_CN`, and `Target_WGD_Status` describe the genomic segment to which inference applies. `Model_Major_CN`, `Model_Minor_CN`, and `Model_WGD_Status` describe the fitted particle geometry. `N_Subclones` gives the shared number of subclone columns.
- `Archive_Kind` is 0 for an ordinary segment store and 1 for a pooled-WGD store. For pooled `2+2` segments, target metadata describe `2+2` with WGD and model metadata describe `2+0` without WGD. Phasing masks and state slices address the representative major allele. See the [balanced WGD model](advanced.md#balanced-wgd-segments).

</details>

[publication]: https://aacrjournals.org/cancerdiscovery/article/14/10/1810/748591/The-History-of-Chromosomal-Instability-in-Genome
