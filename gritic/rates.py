"""Optional absolute SNV density, conditional on the completed timing fit."""

import csv
import hashlib
import json
import math
import os
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import gammainc, gammaincinv, gammaln

from gritic import dataloader, tableio, timingio
from gritic.tableschemas import UNIFORM_NO_GAIN_REPRESENTATION
from gritic.tempfiles import make_temp_file


RATE_SUFFIX = '_segment_snv_rates.tsv'
RATE_COLUMNS = [
    'Sample_ID', 'Segment_ID', 'Fit_Source', 'N_Bases', 'N_SNVs', 'N_Sources',
    'Median_Effective_Mb', 'SNVs_Per_Mb', 'SNVs_Per_Mb_CI_Low', 'SNVs_Per_Mb_CI_High',
    'SNVs_Per_Mb_Flat_Prior', 'Status', 'Histogram_SHA256', 'Genome_Build', 'Mask',
    'Depth_Definition', 'Same_Territory', 'Min_Mutation_Coverage',
    'Min_Mutation_Alt_Count', 'Min_Mutation_Count', 'Rate_Model', 'Route_Weights',
]
_MODEL = 'Source_Truncated_Poisson_Half_Power_v1'
_HISTOGRAM_COLUMNS = ['Chromosome', 'Segment_Start', 'Segment_End', 'Depth', 'N_Bases']
_FITS = {'Route_Particles', 'Uniform_No_Gain', 'Pooled_WGD', 'Unavailable'}
_STATUSES = {
    'ok', 'missing_histogram_interval', 'unverified_territory', 'unavailable_fit',
    'source_count_mismatch', 'depth_mismatch', 'zero_exposure', 'unsupported_particle',
    'exposure_underflow',
    'integration_failed',
}


@dataclass(frozen=True)
class SiteDepthHistogram:
    metadata: dict
    sha256: str
    bases: dict[tuple[str, int, int], dict[int, int]]


def _integer(text):
    if not text.isascii() or not text.isdecimal() or int(text) > np.iinfo(np.int64).max:
        raise ValueError(f'Expected a nonnegative int64, received {text!r}')
    return int(text)


def _metadata(pairs):
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError('Duplicate site-depth histogram metadata key')
    return result


def read_histogram(path, sample_id, cn_table=None):
    """Validate the exact all-site TSV and fingerprint the decompressed input."""
    digest = hashlib.sha256()
    bases = {}
    with tableio.open_table_input(path) as raw, tableio.gzip_or_plain(raw) as stream:
        header = stream.readline()
        digest.update(header)
        if not header.startswith(b'#'):
            raise ValueError('Expected # JSON metadata before the site-depth histogram')
        meta = json.loads(header[1:].decode('utf-8'), object_pairs_hook=_metadata)
        texts = {'sample_id', 'genome_build', 'mask', 'depth_definition'}
        if (not isinstance(meta, dict) or set(meta) != texts | {'same_territory'}
                or not isinstance(meta['same_territory'], bool)
                or any(not isinstance(meta[k], str) or not meta[k].strip()
                       or not meta[k].isprintable() for k in texts)
                or meta['sample_id'] != sample_id):
            raise ValueError('Invalid site-depth histogram metadata or sample_id mismatch')
        header = stream.readline()
        digest.update(header)
        if header.decode('utf-8').rstrip('\r\n').split('\t') != _HISTOGRAM_COLUMNS:
            raise ValueError(f'Expected site-depth histogram columns {_HISTOGRAM_COLUMNS}')
        for line in stream:
            digest.update(line)
            chrom, start, end, depth, n = line.decode('utf-8').rstrip('\r\n').split('\t')
            chrom = chrom.removeprefix('chr')
            start, end, depth, n = map(_integer, (start, end, depth, n))
            if not chrom.strip() or end <= start:
                raise ValueError('Invalid site-depth histogram interval')
            counts = bases.setdefault((chrom, start, end), {})
            if depth in counts:
                raise ValueError('Duplicate site-depth histogram interval and depth')
            counts[depth] = n

    previous = {}
    for (chrom, start, end), counts in sorted(bases.items()):
        if start < previous.get(chrom, 0):
            raise ValueError('Overlapping site-depth histogram intervals')
        previous[chrom] = end
        if sum(counts.values()) > end - start:
            raise ValueError('Site-depth histogram N_Bases exceeds interval width')
    if cn_table is not None:
        keys = set(cn_table[_HISTOGRAM_COLUMNS[:3]].itertuples(index=False, name=None))
        if not bases.keys() <= keys:
            raise ValueError('Site-depth histogram must use the original CN intervals')
    return SiteDepthHistogram(meta, digest.hexdigest(), bases)


def _log_tail_factor(mu, cutoff):
    """log(sum_{r>=0} mu**r * c!/(c+r)!), including the finite limit at zero.

    Removing the Poisson mass at c from its survival probability avoids the
    log(0)-log(0) cancellation at extremely small means.
    """
    tail = gammainc(cutoff, mu)
    regular = tail > 1e-250
    result = np.empty_like(mu)
    values = mu[regular]
    result[regular] = (values + gammaln(cutoff + 1) + np.log(tail[regular])
                       - cutoff * np.log(values))
    if not regular.all():
        small = mu[~regular]
        term = total = np.ones_like(small)
        order = cutoff
        while True:
            order += 1
            term = term * (small / order)
            updated = total + term
            if np.array_equal(updated, total):
                break
            total = updated
        result[~regular] = np.log(total)
    return result


def _mixture_quantiles(cdf, log_exposure, weights, low, high, probabilities):
    """Evaluate normalized component CDFs at a common log density."""
    left = low - log_exposure.max()
    right = high - log_exposure.min()

    def mixture(x):
        return weights @ cdf(np.clip(x + log_exposure, low, high))

    return [brentq(lambda x: mixture(x) - p, left, right) for p in probabilities]


def _selected_quantiles(exposure, weights, excess, cutoff, low, high, steps):
    """Integrate over log density. Each particle keeps its timing weight."""
    totals = exposure.sum(axis=1)
    # If relative source exposures are fixed (always true for one source),
    # integrate once in log expected counts, then shift the CDF per particle.
    proportions = exposure[0] / totals[0]
    if exposure.shape[1] == 1 or np.allclose(
        exposure, totals[:, None] * proportions, rtol=1e-13, atol=0.,
    ):
        shifts = np.log(totals)
        exposure = proportions[None, :]
        integration_weights = np.ones(1)
    else:
        shifts = np.zeros(1)
        low -= np.log(totals.max())
        high -= np.log(totals.min())
        integration_weights = weights
        weights = np.ones(1)
    grid = np.linspace(low, high, steps + 1)
    density = np.zeros((2, steps + 1))
    # Bound temporary arrays for segments with many routes.
    batch = max(1, 131072 // (steps + 1))
    for start in range(0, len(exposure), batch):
        rows = slice(start, start + batch)
        components = exposure[rows]
        log_density = np.broadcast_to(
            (excess + 0.5) * grid, (len(components), len(grid))
        ).copy()
        for source in components.T:
            mu = np.exp(np.log(source[:, None]) + grid)
            log_density -= _log_tail_factor(mu, cutoff)
        # The log-density Jacobian is in the exponent above. Changing the
        # working prior from lambda^(-1/2) to flat adds log(lambda)/2.
        for prior in range(2):
            if prior:
                log_density += 0.5 * grid
            pdf = np.exp(log_density - log_density.max(axis=1, keepdims=True))
            # Composite Simpson normalizers on this evenly spaced grid.
            norm = (pdf[:, 0] + pdf[:, -1] + 4 * pdf[:, 1::2].sum(axis=1)
                    + 2 * pdf[:, 2:-1:2].sum(axis=1))
            density[prior] += (integration_weights[rows] / norm) @ pdf

    result = []
    for pdf, probs in zip(density, ((.025, .5, .975), (.5,)), strict=True):
        integral = CubicSpline(grid, pdf).antiderivative()
        norm = integral(high)
        if not np.isfinite(norm) or norm <= 0.:
            raise ArithmeticError('Nonpositive or nonfinite rate posterior integral')
        result.extend(_mixture_quantiles(
            lambda x: integral(x) / norm, shifts, weights, low, high, probs,
        ))
    return np.asarray(result)


def density_quantiles(counts, exposure, weights, cutoff):
    """Return central 95% endpoints and median, then the flat-prior median.

    Rows are timing particles and columns are the original source intervals.
    The Gamma bounds follow from monotone likelihood ratios. Dividing by
    the tails shifts a Gamma(N+a) down, while multiplying a Gamma(N-Jc+a)
    by prod(mu_j**c / tail_j) shifts it up. These also bound the omitted
    mass for the flat prior, with a=1 in place of a=1/2.
    """
    exposure = np.asarray(exposure, dtype=float)
    weights = np.asarray(weights, dtype=float)
    counts = np.asarray(counts)
    if (counts.ndim != 1 or not np.issubdtype(counts.dtype, np.integer)
            or not isinstance(cutoff, (int, np.integer)) or cutoff < 0 or np.any(counts < cutoff)
            or exposure.shape != (weights.size, counts.size)
            or weights.ndim != 1 or not np.all(np.isfinite(weights))
            or np.any(weights < 0) or not np.isclose(weights.sum(), 1., rtol=1e-10, atol=0.)
            or np.any(exposure < 0) or not np.all(np.isfinite(exposure))):
        raise ValueError('Invalid rate counts, exposures or particle weights')
    totals = exposure.sum(axis=1)
    if (totals <= 0).any() or ((exposure == 0) & (counts > 0)).any():
        raise ValueError('Zero effective exposure for a rate particle or observed source')
    n = sum(map(int, counts))
    excess = n - len(counts) * cutoff
    low = math.log(gammaincinv(excess + .5, 1e-12))
    high = math.log(gammaincinv(n + 1, 1. - 1e-12))
    with np.errstate(over='raise', invalid='raise', divide='raise'):
        if not cutoff:
            result = []
            for shape, probs in ((n + .5, (.025, .5, .975)), (n + 1, (.5,))):
                result.extend(_mixture_quantiles(
                    lambda x: gammainc(shape, np.exp(x)), np.log(totals),
                    weights, low, high, probs,
                ))
            return np.exp(result)
        previous = None
        for power in range(7, 16):
            result = _selected_quantiles(
                exposure, weights, excess, cutoff, low, high, 2**power,
            )
            if previous is not None and np.max(np.abs(result - previous)) < 2e-6:
                return np.exp(result)
            previous = result
    raise ArithmeticError('Selected-count rate quantiles did not converge')


def _state_exposure(histograms, vafs, min_depth, min_alt):
    """Effective megabases per source and state, including invariant sites."""
    from gritic.sampletools import log_binomial_tails

    depths = sorted({n for h in histograms for n in h if n >= min_depth})
    tails = np.exp(log_binomial_tails(depths, vafs, min_alt))
    frequencies = np.asarray([[h.get(n, 0) for n in depths] for h in histograms])
    return (frequencies @ tails) * 1e-6


def _particles(archive, segment, fit):
    """Use each route's unphased distribution once, inclusive of subclones."""
    states, weights = [], []
    for route in archive.values():
        if fit == UNIFORM_NO_GAIN_REPRESENTATION:
            if len(archive) != 1:
                raise ValueError('Expected one no-gain route')
            mass = route['Clone_Share']
            probability = 1.
        else:
            probability = float(route['Probability'].item())
            if probability == 0.:
                continue
            if (route['Target_Major_CN'].item() != segment.major_cn
                    or route['Target_Minor_CN'].item() != segment.minor_cn
                    or route['Archive_Kind'].item() != (fit == 'Pooled_WGD')):
                raise ValueError('Rate particle archive does not match its segment')
            # Mult starts with the global multiplicities, followed by two
            # phase-specific blocks and finally the common subclone shares.
            mult = route['Mult']
            k = segment.n_subclones
            mass = np.column_stack((mult[:, :segment.major_cn], mult[:, mult.shape[1] - k:]))
        if (not len(mass) or mass.shape[1] != len(segment.state_vafs)
                or np.any(mass < 0.) or not np.allclose(mass.sum(axis=1), 1., atol=1e-10, rtol=0.)
                or not math.isfinite(probability) or probability < 0.):
            raise ValueError('Invalid pre-filter rate particle weights')
        states.append(mass)
        weights.append(np.full(len(mass), probability / len(mass)))
    weights = np.concatenate(weights)
    if not math.isclose(float(weights.sum()), 1., abs_tol=1e-10):
        raise ValueError('Ordinary route probabilities do not sum to one')
    return np.vstack(states), weights / weights.sum()


def _source_status(mutations, sources, counts, segment_id):
    for source, hist in zip(sources, counts, strict=True):
        rows = mutations.iloc[source.Rows]
        if len(rows) != source.N_SNVs or not rows['Segment_ID'].eq(segment_id).all():
            return 'source_count_mismatch'
        pos = rows['Position'].dropna()
        if ((pos < source.Segment_Start) | (pos >= source.Segment_End)).any():
            return 'unverified_territory'
        observed = Counter(rows['Tumor_Ref_Count'] + rows['Tumor_Alt_Count'])
        if any(n > hist.get(depth, 0) for depth, n in observed.items()):
            return 'depth_mismatch'
    return 'ok'


def _segment_rate(sample, segment, fit, sources, histogram, directory, pooled):
    sid = segment.segment_id
    row = {'Segment_ID': sid, 'Fit_Source': fit, 'N_Sources': len(sources),
           'N_SNVs': sum(s.N_SNVs for s in sources)}
    histograms = [histogram.bases.get((s.Chromosome, s.Segment_Start, s.Segment_End))
                  for s in sources]
    if not sources or None in histograms:
        return dict(row, Status='missing_histogram_interval')
    row['N_Bases'] = sum(sum(h.values()) for h in histograms)
    if not histogram.metadata['same_territory']:
        return dict(row, Status='unverified_territory')
    status = _source_status(sample.mutation_table, sources, histograms, sid)
    if status != 'ok':
        return dict(row, Status=status)
    if fit == 'Unavailable':
        return dict(row, Status='unavailable_fit')
    if fit == UNIFORM_NO_GAIN_REPRESENTATION and not segment.n_subclones:
        mass, weights = np.ones((1, 1)), np.ones(1)
    elif fit == 'Pooled_WGD':
        key = f'WGD_minor_cn_{segment.minor_cn}'
        if key not in pooled:
            archive = timingio.load_timing_archive(*timingio.get_timing_archive_paths(directory, key))
            pooled[key] = _particles(archive, segment, fit)
        mass, weights = pooled[key]
    else:
        archive = timingio.load_timing_archive(*timingio.get_timing_archive_paths(directory, sid))
        mass, weights = _particles(archive, segment, fit)
    state_mb = _state_exposure(histograms, segment.state_vafs, sample.min_mutation_coverage,
                               sample.min_mutation_alt_count)
    exposure = mass @ state_mb.T
    counts = [s.N_SNVs for s in sources]
    zero = ((exposure == 0.) & (np.asarray(counts) > 0)).any(axis=1)
    if zero.any():
        # The matched histogram contains the passing depths. At such a
        # depth, any positive VAF has a strictly positive binomial tail.
        detectable = (segment.state_vafs > 0) | (sample.min_mutation_alt_count == 0)
        if (mass[zero][:, detectable] > 0).any(axis=1).all():
            return dict(row, Status='exposure_underflow')
        return dict(row, Status='unsupported_particle')
    totals = exposure.sum(axis=1)
    if (totals <= 0).any():
        return dict(row, Status='zero_exposure')
    order = np.argsort(totals)
    row['Median_Effective_Mb'] = totals[order[np.searchsorted(weights[order].cumsum(), .5)]]
    try:
        low, median, high, flat = density_quantiles(
            counts, exposure, weights, sample.min_mutation_count,
        )
    except (ArithmeticError, RuntimeError):
        return dict(row, Status='integration_failed')
    return dict(row, Status='ok', SNVs_Per_Mb=median, SNVs_Per_Mb_CI_Low=low,
                SNVs_Per_Mb_CI_High=high, SNVs_Per_Mb_Flat_Prior=flat)


def _provenance(histogram):
    meta = histogram.metadata
    return dict(Histogram_SHA256=histogram.sha256, Genome_Build=meta['genome_build'],
                Mask=meta['mask'], Depth_Definition=meta['depth_definition'],
                Same_Territory=meta['same_territory'])


def write_segment_rates(sample, output_dir, site_depth_histogram, route_table, wgd_status):
    """Postprocess completed archives. Neither the count model nor its data affect timing."""
    output_dir = Path(output_dir)
    path = output_dir / f'{sample.sample_id}{RATE_SUFFIX}'
    if site_depth_histogram is None:
        path.unlink(missing_ok=True)
        return None
    histogram = read_histogram(site_depth_histogram, sample.sample_id, sample.cn_table)
    common = dict(Sample_ID=sample.sample_id, **_provenance(histogram),
                  Min_Mutation_Coverage=sample.min_mutation_coverage,
                  Min_Mutation_Alt_Count=sample.min_mutation_alt_count,
                  Min_Mutation_Count=sample.min_mutation_count, Rate_Model=_MODEL,
                  Route_Weights='ordinary')
    fits = dict(zip(route_table['Segment_ID'], route_table['Timing_Representation']))
    if wgd_status:
        candidates = dataloader.read_tsv(
            output_dir / f'{sample.sample_id}_gain_timing_table_wgd_segments.tsv',
            text_columns=['Segment_ID'], usecols=['Segment_ID', 'Intersecting'],
        )
        for sid in candidates.loc[candidates['Intersecting'].eq(True), 'Segment_ID']:
            fits[sid] = 'Pooled_WGD'
    directory = output_dir / f'{sample.sample_id}_timing_dicts'
    by_segment = {}
    for source in sample.rate_sources.itertuples(index=False):
        by_segment.setdefault(source.Segment_ID, []).append(source)

    pooled = {}
    fd, temp = make_temp_file(dir=output_dir, prefix='.rates-')
    try:
        with os.fdopen(fd, 'w', newline='', encoding='utf-8') as out:
            writer = csv.DictWriter(out, fieldnames=RATE_COLUMNS, delimiter='\t', lineterminator='\n')
            writer.writeheader()
            for segment in sample.segments:
                sid = segment.segment_id
                row = _segment_rate(sample, segment, fits.get(sid, 'Unavailable'),
                                    by_segment.get(sid, []), histogram, directory, pooled)
                writer.writerow(common | row)
        validate_rate_table(temp, sample.sample_id, histogram=histogram,
                            segment_ids={s.segment_id for s in sample.segments})
        temp.replace(path)
    finally:
        temp.unlink(missing_ok=True)
    return path


def validate_rate_table(path, sample_id, *, histogram=None, segment_ids=None, model=None):
    """Check a completed rate product and, when supplied, its input identity."""
    seen = set()
    with open(path, encoding='utf-8', newline='') as stream:
        reader = csv.DictReader(stream, delimiter='\t', strict=True)
        if reader.fieldnames != RATE_COLUMNS:
            raise ValueError(f'{path}: invalid segment SNV rate columns')
        for row in reader:
            sid = row['Segment_ID']
            status = row['Status']
            if (None in row or None in row.values() or row['Sample_ID'] != sample_id
                    or not sid or sid in seen or status not in _STATUSES
                    or row['Fit_Source'] not in _FITS or row['Rate_Model'] != _MODEL
                    or row['Route_Weights'] != 'ordinary'):
                raise ValueError(f'{path}: invalid segment SNV rate row')
            seen.add(sid)
            if histogram is not None and any(row[k] != str(v) for k, v in _provenance(histogram).items()):
                raise ValueError(f'{path}: histogram provenance mismatch')
            if model is not None and (
                row['Min_Mutation_Coverage'] != str(model['Min_Depth'])
                or row['Min_Mutation_Alt_Count'] != str(model['Min_Alt'])
                or row['Min_Mutation_Count'] != str(model['Min_Mutations'])
            ):
                raise ValueError(f'{path}: rate filters disagree with the fitted model')
            for key in ('N_SNVs', 'N_Sources', 'Min_Mutation_Coverage',
                        'Min_Mutation_Alt_Count', 'Min_Mutation_Count'):
                _integer(row[key])
            if row['N_Bases'] or status != 'missing_histogram_interval':
                _integer(row['N_Bases'])
            numbers = [row[k] for k in RATE_COLUMNS if k.startswith('SNVs_Per_Mb')]
            if status == 'ok':
                median, low, high, flat = map(float, numbers)
                if (row['Fit_Source'] == 'Unavailable' or row['Same_Territory'] != 'True'
                        or not 0. < low <= median <= high < math.inf
                        or not 0. < flat < math.inf):
                    raise ValueError(f'{path}: invalid SNV density estimates')
            elif any(numbers):
                raise ValueError(f'{path}: unexpected SNV density on failed segment')
            if status == 'ok' or row['Median_Effective_Mb']:
                value = float(row['Median_Effective_Mb'])
                if not 0. < value <= int(row['N_Bases']) * 1e-6 * (1. + 1e-10):
                    raise ValueError(f'{path}: invalid effective exposure')
    if not seen or (segment_ids is not None and seen != set(segment_ids)):
        raise ValueError(f'{path}: unmatched segment SNV rate IDs')
