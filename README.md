<img src="docs/figures/gritic-logo.png" alt="GRITIC — Timing gains and whole-genome doubling" width="490">

# GRITIC

GRITIC estimates **when clonal copy-number gains occurred** and which sequences of gains and losses could explain a tumour's current genome. It takes single-sample bulk whole-genome sequencing data, supports complex allele-specific copy numbers and models up to one whole-genome duplication (WGD). The method is described in [Baker et al. (2024), *The History of Chromosomal Instability in Genome-Doubled Tumors*](https://aacrjournals.org/cancerdiscovery/article/14/10/1810/748591/The-History-of-Chromosomal-Instability-in-Genome).

[Installation](#installation) · [Quick start](#quick-start) · [Your own sample](#run-your-own-sample) · [Input tables](#input-tables) · [Run options](#run-options) · [Outputs](#outputs) · [Troubleshooting](#troubleshooting)

You need somatic SNV read counts, allele-specific copy-number segments and a purity estimate. Supply subclone peaks if available. For a cohort with PURPLE inputs, [gritic-pipeline](https://github.com/VanLoo-lab/gritic-pipeline) can prepare these tables and run the analysis for you.

## Installation

Use Python 3.13 or newer in an active virtual environment. The `release/v0.5.0` branch currently contains 0.4.28 and the [example data](examples/). If you already have this checkout, start with the install command.

```bash
git clone --branch release/v0.5.0 https://github.com/VanLoo-lab/gritic.git
cd gritic
python -m pip install .
gritic --version
gritic --help
```

The first run can take longer while Numba compiles the inference code. See [compilation and caching](docs/advanced.md#numba-compilation-and-disk-cache) for cluster settings.

## Quick start

From the same checkout, run the supplied example. Choose a new output directory. GRITIC writes directly into it and refuses an existing directory, even an empty one.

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

This example assumes one WGD and estimates its timing. Clonal mutation time runs from 0 at the start of the lineage to 1 at the most recent common ancestor of the sampled tumour cells. It measures relative mutation accumulation. Converting to years would require assumptions about mutation rates.

Open these two files in `examples/output/TEST_ID/`. With the supplied seed, expect approximately the following results.

- `TEST_ID_wgd_calling_info.json` gives a WGD median of **0.40** with a 90% credible interval of **0.38–0.41**.
- In `TEST_ID_posterior_timing_table_summary_penalty_False.tsv`, find `Segment_ID` `13-0-21112593` and `Gain_Index` 1. The first independent gain has a median of **0.80** and a 95% interval of **0.56–0.95**. The data place this gain after WGD but leave substantial uncertainty about its exact time.

## Run your own sample

Replace the paths, identifier and cellular purity (a fraction greater than 0 and at most 1). This command infers WGD and assumes all mutations are clonal. Add `--subclone-table peaks.tsv` if subclones are present. Keep the inputs, seed and software versions to reproduce the fit.

```bash
gritic --mutation-table snvs.tsv --copy-number-table segments.tsv \
    --purity 0.72 --sample-id T01 --sample-dir results/T01 --random-seed 42
```

When working with a new caller, check the coordinate convention and match the [read filters](docs/advanced.md#mutation-filtering-and-detection-correction) to the data. GRITIC accounts for the configured alternate-read cutoff at each observed depth. In gritic-pipeline, set `min_mutation_alt_count` under `[convert-inputs]` before conversion. The pipeline passes that same cutoff to GRITIC.

## Input tables

Use tab-separated text with a header, optionally compressed as `.tsv.gz`. Column names are case-sensitive. You can pipe one table through standard input using `-` in place of its path. Use a distinct stream for each named pipe. Remove blank lines.

| Table | Required columns | Example |
| --- | --- | --- |
| Somatic single-nucleotide variants (SNVs) | `Chromosome`, `Tumor_Ref_Count`, `Tumor_Alt_Count` and usually `Position` | [SNVs](examples/snv_table_example.tsv) |
| Allele-specific copy number | `Chromosome`, `Segment_Start`, `Segment_End`, `Major_CN`, `Minor_CN` | [Segments](examples/cn_table_example.tsv) |
| Subclones, optional | Exactly `Cluster`, `Subclone_CCF` in that order | [Subclones](examples/subclone_table_example.tsv) |

### Mutation table

Use nonnegative integer read counts with positive total depth. Optional `Phasing` values are `major` or `minor`. Leave the field empty for an unphased SNV. `Context` is retained as an annotation. If you plan to use [SIGTIC](https://github.com/VanLoo-lab/sigtic), include the pyrimidine-oriented context and alternate base (for example, `TCA>T`). The supplied example omits context and is suitable for GRITIC and MUTIC.

- **Assignment by coordinate** applies unless both tables include `Segment_ID`. Use zero-based integer `Position` values on the same reference assembly as the segments. Subtract one from one-based positions when converting inputs.
- **Assignment by ID** applies when both tables include `Segment_ID`. Use unique segment IDs in the copy-number table. Each mutation must name the matching segment and chromosome. In this mode, a supplied `Position` is recorded without checking that it falls in the interval.
- **Mutation identity** comes from `Mutation_ID` whenever that column exists, otherwise from `Position`. Provide a nonblank, unique identity within each source segment for ID assignment, or each final segment for coordinate assignment. Only ID assignment with `Mutation_ID` allows you to omit `Position`.

### Copy number table

Use non-overlapping, zero-based intervals with an inclusive start and exclusive end. A mutation at position 100 belongs to `[100, 200)` and falls outside `[0, 100)`. Supply integer copy numbers with `0 ≤ Minor_CN ≤ Major_CN`.

GRITIC accepts chromosomes 1–22 by default and sex chromosomes appropriate to the sample. It strips a leading lowercase `chr`. Set `--autosome-count` or `--sample-sex` if needed. See [chromosome handling](docs/advanced.md#chromosome-handling) for XX, XY, ZZ and ZW.

### Subclone handling

Supply one preselected peak per row, with a unique ID and a distinct cancer cell fraction strictly between 0 and 1. A peak at CCF 0.5 represents mutations carried by half the cancer cells. GRITIC estimates how many mutations belong to that peak separately for each segment or pooled WGD class. Omit the table or supply just its header for a clonal-only fit. See the [peak contract](docs/advanced.md#subclone-table) and [conditional read model](docs/advanced.md#detection-correction-and-mutation-share-priors).

### Timing eligibility

GRITIC removes zero-copy regions and checks sample coverage before read filtering. The default minimum is 5 reads per chromosome copy (NRPCC). By default, each SNV needs at least 4 alternate reads (`--min-mutation-alt-count`) and 10 total reads (`--min-mutation-coverage`). Each source segment must then have at least 4 retained SNVs **before merging**. Consecutive retained segments with the same chromosome and allele counts merge by default, even across gaps. [Worked examples of segment merging](docs/advanced.md#segment-merging)

For ordinary timing, major copy numbers 1–5 allow any minor count up to the major count. The maximum minor counts for major counts 6, 7 and 8 are 4, 3 and 1 respectively. States `1+0` and `1+1` have no gain to time. With WGD, segments with major count 2 contribute to the pooled WGD analysis when eligible and receive no separate ordinary gain fit. A retained segment can therefore appear in the processed inputs without a reported gain.

## Run options

| If you want to… | Use |
| --- | --- |
| Infer WGD | Omit `--wgd-count`. The width-weighted autosomal major-copy-number mode must be 1 or 2. Mode 1 gives no WGD. Mode 2 triggers an [overlap test](docs/advanced.md#wgd-timing-estimation). |
| Supply a known WGD state | `--wgd-count 0` or `--wgd-count 1`. The mode restriction still applies. Timing a WGD requires an autosomal segment with major copy number 2 and at least 10 retained SNVs. |
| Limit merging | `--max-merge-gap 0` merges only touching, equal-state intervals. `--keep-adjacent-segments` disables merging. |
| Review individual segments | `--details` adds progress and error details on standard error. On success, standard output identifies the sample and directory. |
| Rerun a sample | Prefer a fresh `--sample-dir`. `--overwrite` reuses a directory and can leave unrelated files from earlier runs. Regenerate downstream results after changing the fit. |

Gain time, WGD time, total subclonal mutation share and the split among peaks each default to a uniform prior. Choose `jeffreys` independently for any of the [four prior options](docs/advanced.md#timing-and-share-priors). For WGD-positive samples, individual segment fits use the sample’s empirical WGD time distribution.

See [all run options](docs/advanced.md#run-options) for read thresholds, intervals and input validation.

## Outputs

For each file below, replace `SAMPLE_ID` with your `--sample-id`.

| Question | Where to look |
| --- | --- |
| Was there a WGD, and when? | `SAMPLE_ID_wgd_calling_info.json` gives `WGD_Status` and, for a positive call, the median and 90% credible interval by default. |
| Which gains are supported? | `SAMPLE_ID_posterior_timing_table_summary_penalty_False.tsv` averages over possible histories. The `_True.tsv` counterpart gives less weight to histories with more events. |
| Which histories explain a segment? | `SAMPLE_ID_route_table.tsv` gives probabilities per route. `SAMPLE_ID_gain_timing_table.tsv` gives timings for individual gain nodes conditional on each route. |
| How precise is the computation? | `SAMPLE_ID_gritic_precision.tsv` reports Monte Carlo precision per independently fitted gain. `SAMPLE_ID_gritic_diagnostics.json` records the seed, settings and segment and WGD checks unless disabled with `--no-diagnostics`. |

Read `Gain_Index` in chronological order within each segment. `Proportion` is the fraction of draws containing that gain. Only gains present in at least 80% of draws appear. The median (`Timing_Median`), default 95% bounds (`Timing_Low_CI`, `Timing_High_CI`) and WGD comparisons use draws containing that gain. For the sample-wide WGD estimate, use the JSON. Treat segments with fewer than 10 SNVs cautiously.

Keep the **whole directory**, including the timing archives and grouped tables. [MUTIC](https://github.com/VanLoo-lab/mutic) uses it to time individual SNVs. [PLOTIC](https://github.com/VanLoo-lab/plotic) can display gain histories. See the [output reference](docs/outputs.md) for every file and join key.

## Troubleshooting

| Symptom | What to check |
| --- | --- |
| Unmatched mutations | Check the genome build, coordinate origin, chromosome labels and whether both files have `Segment_ID`. Review [assignment rules](docs/advanced.md#mutation-table) before using a drop option. |
| Exit code 3 | The sample is ineligible. Read the `reason` in the final JSON line on standard error. Common causes include insufficient coverage, too few surviving mutations and missing WGD candidates. |
| Other failures | Exit code 2 indicates a command-line usage error. For exit code 1, inspect the input, filesystem or numerical error on standard error. A failed run can leave partial files. |
| Empty summary | Check the retained counts, timing eligibility and 80% support threshold. A WGD can be the only event in a segment. |
| Precision warning | Inspect `Status` in the precision TSV and `met` in the diagnostics. A completed run can miss a Monte Carlo target. The credible intervals describe uncertainty in the fitted times, while the precision checks measure sampling error. |

## Further reading

- [Advanced usage and methods](docs/advanced.md) covers filtering order, route priors, WGD inference and posterior sampling.
- [Output reference](docs/outputs.md) explains tables, diagnostics and timing archives.
- [Python and development](docs/development.md) covers programmatic runs, archive access and tests. The [route catalogue](tools/README.md) describes tree lookup and regeneration.
- [Release notes and migration from the 2025 workflow](docs/release-notes.md) · [Licence](LICENSE)
