"""Synthetic source ownership, provenance and end-to-end rate publication."""

import csv
import hashlib
import json

import numpy as np
import pandas as pd
import pytest
from scipy.stats import binom

from gritic import gritictimer, rates, timingio
from gritic.sampletools import Sample


def histogram(tmp_path, rows, **metadata):
    path = tmp_path / 'depths.tsv'
    meta = dict(sample_id='SYN', genome_build='synthetic', mask='all',
                depth_definition='matching REF + ALT', same_territory=True)
    path.write_text('# ' + json.dumps(meta | metadata) + '\n'
                    'Chromosome\tSegment_Start\tSegment_End\tDepth\tN_Bases\n'
                    + ''.join('\t'.join(map(str, r)) + '\n' for r in rows))
    return path


def sample_input(*, ids=False, peaks=False, major=1, minor=1, minimum=2):
    cn = pd.DataFrame(dict(Chromosome='1', Segment_Start=[0, 100, 300],
                           Segment_End=[100, 200, 400], Major_CN=[major, 3, major],
                           Minor_CN=minor, Segment_ID=['A', 'B', 'C']))
    # A dropped original source and a genuinely unowned gap separate the flanks.
    snv = pd.DataFrame(dict(Chromosome='1', Position=[300, 0, 399, 100, 99, 250],
                            Tumor_Alt_Count=[4, 9, 7, 8, 12, 4],
                            Mutation_ID=list('abcdef')))
    snv['Tumor_Ref_Count'] = 30 - snv['Tumor_Alt_Count']
    if minor == 2:
        extra = pd.DataFrame(dict(Chromosome='1', Position=np.arange(10, 20),
                                  Tumor_Alt_Count=8, Tumor_Ref_Count=22,
                                  Mutation_ID=[f'x{i}' for i in range(10)],
                                  Phasing=['major', 'minor'] * 5))
        snv = pd.concat([snv, extra], ignore_index=True)
    if ids:
        snv = snv.iloc[:-1].drop(columns='Position')
        snv['Segment_ID'] = ['C', 'A', 'C', 'B', 'A']
    sub = pd.DataFrame(dict(Cluster=['low'], Subclone_CCF=[.32])) if peaks else None
    return Sample(snv, cn, sub, 'SYN', .7, 'XX', min_nrpcc=0, min_mutation_count=minimum)


DEPTHS = [('chr1', 0, 100, 0, 20), ('1', 0, 100, 30, 80), ('1', 300, 400, 30, 100)]


def read_row(path):
    with path.open() as table:
        row, = csv.DictReader(table, delimiter='\t')
    return row


def publish(sample, tmp_path, path):
    routes = pd.DataFrame({'Segment_ID': ['1-0-400'], 'Timing_Representation': ['Uniform_No_Gain']})
    return rates.write_segment_rates(sample, tmp_path, path, routes, False)


@pytest.mark.parametrize('ids', [True, False])
def test_original_territory_gaps_and_source_selection(tmp_path, ids):
    sample = sample_input(ids=ids)
    assert sample.segments[0].n_mutations == (4 if ids else 5)
    path = histogram(tmp_path, DEPTHS)
    result = publish(sample, tmp_path, path)
    row = read_row(result)
    assert row['N_SNVs'] == '4' and row['N_Bases'] == '200' and row['N_Sources'] == '2'
    assert row['Histogram_SHA256'] == hashlib.sha256(path.read_bytes()).hexdigest()
    assert row['Status'] == 'ok'
    exposure = 1e-6 * np.array([80, 100]) * binom.sf(2, 30, .35)
    expected = rates.density_quantiles([2, 2], exposure[None, :], [1.], 2)
    assert float(row['Median_Effective_Mb']) == pytest.approx(exposure.sum())
    assert float(row['SNVs_Per_Mb']) == pytest.approx(expected[1])
    with pytest.raises(ValueError, match='provenance'):
        changed = histogram(tmp_path, DEPTHS, mask='other')
        rates.validate_rate_table(result, 'SYN', histogram=rates.read_histogram(changed, 'SYN'))
    assert publish(sample, tmp_path, None) is None
    assert not result.exists()


@pytest.mark.parametrize('rows,metadata,status', [
    (DEPTHS[:2], {}, 'missing_histogram_interval'),
    (DEPTHS, {'same_territory': False}, 'unverified_territory'),
    (DEPTHS[:-1] + [('1', 300, 400, 0, 100)], {}, 'depth_mismatch'),
])
def test_withheld_rates_have_reasons(tmp_path, rows, metadata, status):
    result = publish(sample_input(), tmp_path, histogram(tmp_path, rows, **metadata))
    row = read_row(result)
    assert row['Status'] == status
    assert row['SNVs_Per_Mb'] == row['SNVs_Per_Mb_CI_High'] == ''


@pytest.mark.parametrize('rows', [
    DEPTHS + [DEPTHS[0]], [('1', 0, 100, 30, 101)], [('1', 0, 100, -1, 100)],
    [('1', 0, 100, 10, '1.0')], [('1', 0, 100, 10, 1), ('1', 90, 100, 10, 1)],
    [('1', 0, 400, 30, 150)],
])
def test_reject_invalid_histograms(tmp_path, rows):
    with pytest.raises(ValueError):
        rates.read_histogram(histogram(tmp_path, rows), 'SYN', sample_input().cn_table)


def test_reject_bad_provenance_and_changed_support(tmp_path):
    path = histogram(tmp_path, DEPTHS)
    with pytest.raises(ValueError, match='metadata'):
        rates.read_histogram(path, 'OTHER')
    sample = sample_input()
    sample.rate_sources.iloc[0, sample.rate_sources.columns.get_loc('N_SNVs')] += 1
    row = read_row(publish(sample, tmp_path, path))
    assert row['Status'] == 'source_count_mismatch'


def test_tiny_positive_exposure_is_distinguished_from_impossible_reads(tmp_path):
    # ALT = depth = cutoff gives conditional probability one. At this
    # purity the unconditional chance of seeing that outcome is < 1e-390.
    cn = pd.DataFrame(dict(Chromosome=['1'], Segment_Start=0, Segment_End=400,
                           Major_CN=1, Minor_CN=1))
    snvs = pd.DataFrame(dict(Chromosome='1', Position=[1, 2, 3, 4],
                             Tumor_Ref_Count=0, Tumor_Alt_Count=120))
    with pytest.warns(UserWarning, match='10 alt reads'):
        sample = Sample(snvs, cn, None, 'SYN', .001, min_nrpcc=0, min_mutation_alt_count=120)
    depths = histogram(tmp_path, [('1', 0, 400, 120, 400)])
    phase = sample.segments[0].multiplicity_probabilities.combined
    np.testing.assert_allclose(phase.log_tails[0, 0], 120 * np.log(.0005))
    row = read_row(publish(sample, tmp_path, depths))
    assert row['Status'] == 'exposure_underflow' and not row['SNVs_Per_Mb']


def test_ordinary_unphased_particle_weights():
    segment = sample_input(major=2, peaks=True).segments[0]

    def route(probability, n):
        return dict(Probability=np.array([probability]), Target_Major_CN=np.array([2]),
                    Target_Minor_CN=np.array([1]), Archive_Kind=np.array([0]),
                    Mult=np.tile([.6, .1, .1, .6, .7, .3], (n, 1)))

    mass, weights = rates._particles({'a': route(.2, 2), 'b': route(.8, 1)},
                                     segment, 'Route_Particles')
    np.testing.assert_allclose(mass, np.tile([.6, .1, .3], (3, 1)))
    np.testing.assert_allclose(weights, [.1, .1, .8])


@pytest.mark.parametrize('major,minor,wgd,fit', [
    (1, 1, 0, 'Uniform_No_Gain'), (2, 1, 0, 'Route_Particles'), (2, 2, 1, 'Pooled_WGD')
])
def test_optional_histogram_leaves_seeded_particles_unchanged(tmp_path, major, minor, wgd, fit):
    sample = sample_input(major=major, minor=minor, peaks=True)
    path = histogram(tmp_path, DEPTHS)
    with_rates, without = tmp_path / 'rates', tmp_path / 'timing'
    name = 'SYN' + rates.RATE_SUFFIX
    for folder, hist in ((with_rates, path), (without, None)):
        gritictimer.process_sample(sample, folder, wgd_count=wgd, site_depth_histogram=hist,
                                  random_seed=513, write_diagnostics=False)
    row = read_row(with_rates / name)
    assert row['Status'] == 'ok' and row['Fit_Source'] == fit
    assert not (without / name).exists()
    key = 'WGD_minor_cn_2' if wgd else '1-0-400'
    archives = [timingio.load_timing_archive(*timingio.get_timing_archive_paths(
        root / 'SYN_timing_dicts', key)) for root in (with_rates, without)]
    assert archives[0].keys() == archives[1].keys()
    for route, fields in archives[0].items():
        for field, values in fields.items():
            np.testing.assert_array_equal(values, archives[1][route][field])


def test_zero_count_source_and_unavailable_fit(tmp_path):
    cn = pd.DataFrame(dict(Chromosome='1', Segment_Start=[0, 300], Segment_End=[100, 400],
                           Major_CN=1, Minor_CN=1))
    snv = pd.DataFrame(dict(Chromosome='1', Position=[302, 303], Tumor_Alt_Count=5,
                            Tumor_Ref_Count=25))
    sample = Sample(snv, cn, None, 'SYN', .7, 'XX', min_nrpcc=0, min_mutation_count=0)
    path = histogram(tmp_path, DEPTHS)
    row = read_row(publish(sample, tmp_path, path))
    assert (row['N_Sources'], row['N_SNVs'], row['N_Bases']) == ('2', '2', '200')
    assert float(row['Median_Effective_Mb']) == pytest.approx(180e-6 * binom.sf(2, 30, .35))
    candidates = tmp_path / 'SYN_gain_timing_table_wgd_segments.tsv'
    candidates.write_text('Segment_ID\tIntersecting\n1-0-400\tFalse\n')
    no_routes = pd.DataFrame(columns=['Segment_ID', 'Timing_Representation'])
    result = rates.write_segment_rates(sample, tmp_path, path, no_routes, True)
    row = read_row(result)
    assert row['Status'] == 'unavailable_fit' and not row['SNVs_Per_Mb']
    with pytest.raises(ValueError, match='filters'):
        rates.validate_rate_table(result, 'SYN', model=timingio.model_settings(3, 10, 4))
