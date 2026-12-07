import numpy as np
import pandas as pd

from gritic.conditional import load_conditional_segment, write_conditional_segment
from gritic.gritictimer import RouteClassifier
from gritic.posteriortablegen import NON_PARSIMONY_PENALTY_COEFFICIENT
from gritic.sampletools import Segment


def test_fixed_clock_refit_reproduces_native_phased_subclonal_likelihood(tmp_path):
    # The three phasing groups have different read likelihoods and detection corrections.
    reads = pd.DataFrame({
        'Segment_ID': 's', 'Chromosome': '1', 'Segment_Start': 0, 'Segment_End': 1000,
        'Major_CN': 3, 'Minor_CN': 1, 'Tumor_Ref_Count': [12, 17, 31, 40, 27, 45],
        'Tumor_Alt_Count': [5, 8, 4, 6, 9, 3], 'Phasing': [None, 'minor', 'major'] * 2,
    })
    subclones = pd.DataFrame({'Cluster': [1], 'Subclone_CCF': [.5], 'Subclone_Fraction': [.17]})
    segment = Segment(reads, subclones, .7, sex='XX')
    time = .8739
    original = RouteClassifier(3, 1, True, 'Default', rng=np.random.default_rng(292))
    original.fit_routes(segment.multiplicity_probabilities, segment.subclone_table, [time])
    table = original.get_route_table()
    write_conditional_segment(tmp_path, segment, original, table)
    restored = load_conditional_segment(tmp_path, segment.segment_id)
    fits = restored.fit(time, np.random.default_rng(292))
    for route in original.routes.values():
        key = route.short_id
        assert restored.node_ids[key] == tuple(route.route_tree.timeable_nodes)
        assert restored.log_prior[key] == np.log(original.get_route_prior_weight(route))
        assert fits[key][0] == route.log_evidence
        assert fits[key][1].shape == (1000, len(restored.node_ids[key]))
        for column, node in enumerate(restored.node_ids[key]):
            np.testing.assert_array_equal(fits[key][1][:, column], route.get_node_timing(node))
        event_count = table.loc[table.Route == key, 'Average_N_Events'].item()
        assert restored.log_penalty[key] == -NON_PARSIMONY_PENALTY_COEFFICIENT * event_count
