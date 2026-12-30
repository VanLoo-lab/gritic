# GRITIC in Python and development

[Command-line example](../README.md#quick-start) · [Python API](#python-api) · [Archive example](#reading-timing-archives) · [Development checks](#development-checks) · [Route catalogue](../tools/README.md)

## Python API

### Running GRITIC

Run this example from the repository root. It writes directly to `examples/output/PYTHON_EXAMPLE`. Pass `overwrite=True` to `gritictimer.process_sample` to reuse an existing sample directory. Supply `input_paths` so GRITIC can protect the source files during replacement and record them in the diagnostics. An in-memory sample alone carries no source paths.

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
    sample_id='PYTHON_EXAMPLE',
    purity=0.5,
)
gritictimer.process_sample(
    sample,
    sample_dir='examples/output/PYTHON_EXAMPLE',
    wgd_count=1,
    random_seed=20260828,
    input_paths={
        'copy_number_table': 'examples/cn_table_example.tsv',
        'mutation_table': 'examples/snv_table_example.tsv',
        'subclone_table': 'examples/subclone_table_example.tsv',
    },
)
```

For CLI-style progress, import `progress` from `gritic` and wrap the call in `with progress.command("gritic"):`. Catch `gritic.outcomes.IneligibleSampleError` around both sample construction and fitting to handle a valid but ineligible sample. Its `reason` identifies the exclusion. Other input and numerical errors should be handled separately.

### Input handling

`dataloader.load_input_tables` reads the two input files while preserving identifier text and exact numeric values. `sampletools.Sample` performs the shared validation, filtering, mutation assignment, and segment merging for file and DataFrame inputs. Pass `drop_unmatched_snvs=True` to `sampletools.Sample` to drop unmatched mutations in either assignment mode.

To read a TSV in chunks, iterate inside the `open_csv_reader` context. The reader also supports `get_chunk(n)` for choosing the size of each chunk.

```python
from gritic.tableio import open_csv_reader

with open_csv_reader('examples/snv_table_example.tsv', sep='\t', chunksize=50_000) as chunks:
    row_count = sum(len(chunk) for chunk in chunks)
```

For [segment merging](advanced.md#segment-merging), `sampletools.Sample` accepts `max_merge_gap` to limit gaps and `merge_cn=False` to keep retained input intervals separate. Both settings still remove zero-copy intervals, check sample NRPCC against `min_nrpcc` (default 5, disabled by `0`), and apply `min_mutation_count` (default 4) to source intervals after read filtering and before merging. Mutations assigned to source intervals below the threshold are removed with them.

Use the [two-column peak table](advanced.md#subclone-table) for preselected CCFs.

To set [priors](advanced.md#timing-and-share-priors) in Python, import `Priors` from `gritic.priors` and pass it to `process_sample`, for example `priors=Priors(subclonal_mass_prior="jeffreys")`. The fields `gain_timing_prior`, `wgd_timing_prior`, `subclonal_mass_prior` and `subclone_split_prior` default independently to `"uniform"`.

### Source intervals and observations

For replay, call `gritic.dataloader.prepare_sample_inputs` on the original
copy-number and mutation tables with the producing settings. Its
`segment_map` records the decisions from that preprocessing pass. Row
numbers start at zero for the first data row after the header, before sorting or dropping rows.

- `intervals` contains one row per source CN interval. `Source_Row` and
  `Source_Segment_ID` retain the input identity. `Segment_Start` and
  `Segment_End` are the original half-open bounds. `Support` counts owned
  mutations after read filtering wherever support was evaluated. A retained
  row has a final `Segment_ID`, `Final_Start`, `Final_End` and a missing
  `Reason`. Other rows name the exclusion.
- `observations` maps `Mutation_Row` to the original `Source_Row` and, where
  retained, the final `Segment_ID` and `GRITIC_Mutation_ID`. `Read_Passed`
  is missing when an earlier exclusion prevented that test.
- With `mode == "coordinate"`, `gaps` lists half-open intervals of genuinely
  uncovered positions assignable inside merged spans. They contribute no
  original support. A rejected or zero-copy interval never becomes a gap.
  With `mode == "supplied"`, `gaps` is empty and the input IDs govern ownership.

Use the same inputs and filtering settings as in the run. In the example above, the only required non-default preparation setting is purity.

```python
prepared = dataloader.prepare_sample_inputs(
    copy_number_table, mutation_table, purity=0.5,
)
mapping = prepared.segment_map
print(mapping.mode)
print(mapping.intervals["Reason"].value_counts(dropna=False))
print(mapping.observations["Reason"].value_counts(dropna=False))
```

### Timing intervals and WGD inference

Python callers configure intervals through the `interval_config` argument to `process_sample`, using `distributiontools.TimingIntervalConfig` and `distributiontools.IntervalSpec`.

Set the [WGD overlap threshold](advanced.md#wgd-timing-estimation) with `process_sample(..., min_wgd_overlap=...)`. The default is 0.6.

Pass `ess_fraction=0.9` to `gritictimer.process_sample` to raise the [incremental ESS target](advanced.md#posterior-sampling) from 80% to 90% for all route and WGD fits. The value must be strictly between 0 and 1. The same keyword is available on `RouteClassifier.fit_routes`, `route_smc.sample_population` and `wgd_posterior.fit_pooled_wgd`.

### Writing route and gain timing tables

GRITIC opens both sample-wide TSVs once, writes their headers, and writes each segment's rows as the fit completes. A sample with no timeable segments produces two header-only tables.

The Python functions `gritictimer.write_route_table(rows, destination)` and `gritictimer.write_gain_timing_table(rows, destination)` accept `'-'` for standard output, a named pipe, or an open writable stream. To send several segments through one pipe, keep the stream open, write the first segment with its header, and pass `header=False` for each subsequent segment.

### Reading timing archives

After the Python example above, read a segment archive from the same checkout. The loader checks the manifest alongside the NPZ and reconstructs shared route fits.

```python
from gritic.timingio import load_timing_archive

timing_dict = load_timing_archive(
    'examples/output/PYTHON_EXAMPLE/PYTHON_EXAMPLE_timing_dicts/13-0-21112593_timing_dict.npz'
)
```

The reconstructed dictionary keys are route identifiers. See [Timing archives](outputs.md#timing-archives) for the array definitions and alignment rules.

### Sampling joint gain and route draws

To obtain individual posterior draws for further analysis, pass the sample directory and both tables to `get_sample_posterior_tables`. Each row in the route table it returns represents a sampled history for a segment, including draws with no independent gains. Use that full set of draws as the denominator when estimating gain support.

```python
from pathlib import Path

import numpy as np
from gritic.posteriortablegen import get_sample_posterior_tables
from gritic.timingio import load_wgd_timing_draws

directory = Path("examples/output/PYTHON_EXAMPLE")
wgd_times = load_wgd_timing_draws(directory / "PYTHON_EXAMPLE_timing_dicts")
gain_draws, route_draws = get_sample_posterior_tables(
    directory / "PYTHON_EXAMPLE_route_table.tsv",
    directory / "PYTHON_EXAMPLE_gain_timing_table.tsv",
    directory,
    "PYTHON_EXAMPLE",
    apply_penalty=False,
    rng=np.random.default_rng(42),
)
```

This produces a new sample from the archived posterior. The WGD draw file exists only for WGD-positive runs. Its row indices align with the pooled class archives. Use the sampled gains and WGD dates together when analysing ordinary routes.

## Release numbering

Reserve `0.5.0` for the first external GRITIC Suite release. For each internal
change, increment the `0.4.x` patch version by `0.0.1` (for example, `0.4.25`
to `0.4.26`).

## Development checks

Through the 0.5.0 release, keep the [release notes](release-notes.md) as one comparison between the final 2025 revision (`d161c38`) and the current code. When behaviour changes again, replace the affected description and remove any advice that no longer applies.

From the GRITIC checkout, use the environment where you want to develop. Install the package in editable mode so that imports and the `gritic` command follow your changes.

```bash
python -m pip install -e . pytest
python -m pytest -q tests/test_example_data_integration.py tests/test_outcomes.py
python tools/build_route_catalogue.py --check
python -m pytest -q tests
```

The first test command exercises the supplied tables and structured eligibility outcomes. The catalogue check compares regenerated bytes to the bundled data. See [catalogue maintenance](../tools/README.md#identity-and-reproducibility) before regenerating it.

For changes to written fields, check the [table definitions](../gritic/tableschemas.py), [archive reader](../gritic/timingio.py) and [output reference](outputs.md) together. Run the example through MUTIC to check mutation joins. Changes to timing ranks, WGD draws or route identifiers also affect PLOTIC. Use the same input files and seed when comparing scientific outputs. Paths, timings and memory measurements can differ between runs.
