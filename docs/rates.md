# Optional segment SNV densities

Use `--site-depth-histogram PATH` with GRITIC, or pass
`site_depth_histogram=path` to `process_sample`, to obtain
`SAMPLE_segment_snv_rates.tsv`. GRITIC fits timing first. This analysis uses
the saved particles and consumes no random draws. Omit the histogram to
obtain timing and observed counts alone.

`SNVs_Per_Mb` estimates distinct underlying SNVs accumulated over the sampled
tumour history per eligible reference megabase before GRITIC's depth and ALT
filters. A mutation duplicated by a gain contributes once. This quantity
doesn't measure mutations per copy or per year. It assumes rare independent
SNVs, common intensity and composition across the represented sources of a
segment, and independent site coverage. Upstream calling losses, hidden
recurrent events and extinct branches are outside the model.

## Prepare a specimen's histogram

Supply a UTF-8 TSV, optionally gzip-compressed. Start with one line containing
`#` and a JSON object, then these five columns in order. For example, a
100-base interval surveyed at three different depths can be represented as

```text
# {"sample_id":"SYN","genome_build":"synthetic","mask":"all bases","depth_definition":"tumour REF + ALT, deduplicated reads","same_territory":true}
Chromosome	Segment_Start	Segment_End	Depth	N_Bases
1	0	100	0	12
1	0	100	8	20
1	0	100	35	68
```

- The four strings identify the sample, reference build, eligible-site mask
  and read-count definition. Record versions or content hashes for the mask
  and build where practical. Set `same_territory` to true only if conversion
  used the same reference coordinates, mask, and tumour REF + ALT definition
  for the mutation counts and the histogram. Otherwise use false to withhold
  estimates. A histogram cannot reconstruct a mask or verify membership base
  by base. This attestation is essential for inputs with segment IDs alone.
- Use original, disjoint half-open copy-number intervals, before support
  selection or merging. Chromosomes may have a `chr` prefix. Use one row
  per occupied depth per interval, with nonnegative integer depths and
  counts. Include eligible invariant and variant sites, zero-depth bases
  and bases below the read threshold. A list of called variants alone
  cannot supply this denominator.
- Counts may sum to less than the original interval width when a mask
  excludes sites. A missing interval is unknown. To describe an interval
  of 100 uncovered eligible bases, report depth 0 and 100 bases.
  GRITIC checks sample identity, interval membership, uniqueness, lengths,
  and whether each depth bin accommodates all its retained SNVs.

## Interpret the table

There is one row per mutation-bearing analysis segment. `N_Sources`,
`N_Bases` and `N_SNVs` refer to retained original intervals. Dropped sources
and interpolated gaps contribute neither bases nor SNVs. Consequently
`N_SNVs` may be smaller than the timing table's `N_Mutations`. A missing
source histogram withholds the whole merged estimate and leaves the total
number of represented bases blank.

`Fit_Source` identifies ordinary route particles, the no-gain model, the
final pooled WGD fit or an unavailable fit. Pooled estimates use contributing
segments' aligned class particles with their original copy numbers and
coverage. Other WGD candidates without their own fit receive no estimate.
The global multiplicity distribution includes subclones once. Phasing is
treated as an annotation.

`Median_Effective_Mb` is the posterior median detectable territory in Mb.
For each particle, weight each eligible depth bin at or above the depth
threshold by the probability of reaching the ALT threshold, averaged over
the particle's pre-filter mutation shares. Lower effective exposure gives
less information about the underlying density.

For each retained source the passing count follows a Poisson model with
mean equal to density times its own effective exposure. The likelihood
conditions separately on each count reaching `Min_Mutation_Count` before
merging. With the floor disabled, the posterior is Gamma with shape equal
to the total passing count plus one half and rate equal to total exposure
in Mb. With a positive floor GRITIC integrates on the log-density scale,
including the Jacobian. It refines the grid until successive log quantiles
agree within 0.000002. Every particle's posterior is normalized before
averaging CDFs with ordinary route probabilities and equal within-route
weights. Counts do not reweight histories.

For `Status=ok`, `SNVs_Per_Mb` and its `_CI_Low` and `_CI_High` fields give
the median and central 95% interval under a working prior proportional to
the inverse square root of density. Compare `SNVs_Per_Mb_Flat_Prior` for
sensitivity to the prior, especially near the support floor. The interval
includes count and fitted-mixture uncertainty conditional on the supplied
coverage, purity, peaks and selected fit. It does not correct for selection
of specimens, CN maps or WGD contributors. Avoid extrapolating the selected
segments to genome-wide burden.

| Status with blank density | What to inspect |
| --- | --- |
| `missing_histogram_interval` | Missing original source coverage |
| `unverified_territory` | Mask attestation or coordinates inconsistent with supplied ownership |
| `source_count_mismatch` | Final mutations differ from source admission counts or segment membership |
| `depth_mismatch` | Fewer eligible bases than retained SNVs at an observed depth |
| `unavailable_fit` | No independent or contributing pooled fit |
| `zero_exposure` | No effective surveyed territory for a particle |
| `unsupported_particle` | Positive counts at zero effective exposure |
| `exposure_underflow` | A positive exposure is too small to represent numerically |
| `integration_failed` | No stable finite numerical estimate |

The table records SHA-256 of the decompressed histogram bytes, its metadata,
the three selection thresholds, the rate model and the route-weight rule.
These fields remain available with diagnostics disabled.
