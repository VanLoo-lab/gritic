"""Persist the fitted read model for posterior histories at a shared WGD time."""

from pathlib import Path

import numpy as np
import pandas as pd

from gritic import timingio
from gritic.posteriortablegen import NON_PARSIMONY_PENALTY_COEFFICIENT
from gritic.sampletools import MultProbabilityStore


_PHASES = {'All': 'combined', 'Non_Phased': 'non_phased', 'Major': 'major', 'Minor': 'minor'}


def conditional_model_path(directory, segment_id):
    if Path(segment_id).name != segment_id or segment_id in ('', '.', '..'):
        raise ValueError('Invalid conditional model segment identifier')
    return Path(directory) / f'{segment_id}_conditional_model.npz'


def write_conditional_segment(directory, segment, classifier, route_table):
    """Store grouped likelihoods, detection corrections and fitted prior settings once per segment."""
    path = conditional_model_path(directory, segment.segment_id)
    store = segment.multiplicity_probabilities
    table = segment.subclone_table
    fractions = table['Subclone_Fraction'].to_numpy(dtype=float) if table is not None else np.empty(0)
    arrays = dict(
        copy_number=np.array([classifier.major_cn, classifier.minor_cn]),
        fractions=fractions,
        prior_mode=np.asarray(classifier.subclone_fraction_prior),
        unordered=np.asarray(classifier.unordered_balanced_route_prior),
        route_ids=route_table.Route.to_numpy(dtype=str),
        log_penalty=-NON_PARSIMONY_PENALTY_COEFFICIENT * route_table.Average_N_Events.to_numpy(dtype=float),
    )
    for name, attribute in _PHASES.items():
        likelihood = getattr(store, f'{attribute}_array')
        if likelihood is not None and len(likelihood):
            arrays[name] = likelihood
            arrays[name + '_count'] = getattr(store, f'{attribute}_weights')
            arrays[name + '_correction'] = getattr(store, f'reads_correction_{attribute}_array')
    temporary = timingio._temporary_path(path)
    try:
        with temporary.open('wb') as stream:
            np.savez_compressed(stream, **arrays)
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


class ConditionalSegment:
    def __init__(self, store, fractions, prior_mode, unordered, log_penalty):
        from gritic.gritictimer import RouteClassifier

        self._store = store
        self._subclones = pd.DataFrame({'Subclone_Fraction': fractions}) if len(fractions) else None
        self._settings = dict(subclone_fraction_prior=prior_mode, unordered_balanced_route_prior=unordered)
        classifier = RouteClassifier(store.major_cn, store.minor_cn, True, 'Default', **self._settings)
        self._trees = {key: route.route_tree for key, route in classifier.routes.items()}
        self.node_ids = {r.short_id: tuple(r.route_tree.timeable_nodes) for r in classifier.routes.values()}
        self.log_prior = {r.short_id: np.log(classifier.get_route_prior_weight(r))
                          for r in classifier.routes.values()}
        if set(log_penalty) != self.node_ids.keys() or not np.isfinite(list(log_penalty.values())).all():
            raise ValueError('Conditional WGD model has invalid catalogue routes or event penalties')
        self.log_penalty = log_penalty

    def fit(self, wgd_time, rng):
        """Fit every route at this clock and return log evidence and aligned gain draws."""
        from gritic.gritictimer import RouteClassifier

        if not np.isfinite(wgd_time) or not 0 <= wgd_time <= 1:
            raise ValueError('The shared WGD time must be finite and in [0, 1]')
        classifier = RouteClassifier(self._store.major_cn, self._store.minor_cn, True, 'Default',
                                     route_trees=self._trees, rng=rng, **self._settings)
        classifier.fit_routes(self._store, self._subclones, np.array([wgd_time]))
        fits = {}
        for route in classifier.routes.values():
            nodes = self.node_ids[route.short_id]
            times = (np.column_stack([route.get_node_timing(node) for node in nodes]) if nodes
                     else np.empty((len(route.wgd_timing_store), 0)))
            fits[route.short_id] = (route.log_evidence, times)
        return fits


def load_conditional_segment(directory, segment_id):
    """Restore the same likelihood and route priors used in GRITIC's segment fit."""
    path = conditional_model_path(directory, segment_id)
    with np.load(path, allow_pickle=False) as archive:
        copy_number = archive['copy_number']
        if copy_number.shape != (2,) or copy_number.dtype.kind not in 'iu':
            raise ValueError(f'{path}: invalid copy-number state')
        major, minor = map(int, copy_number)
        fractions = archive['fractions']
        if (fractions.ndim != 1 or not np.isfinite(fractions).all() or np.any(fractions < 0)
                or fractions.sum() > 1 or minor < 0 or major < minor):
            raise ValueError(f'{path}: invalid copy-number state or clone fractions')
        probs, corrections, counts = {}, {}, {}
        for name in _PHASES:
            probs[name] = corrections[name] = counts[name] = None
            if name not in archive and name != 'All':
                continue
            array, correction, count = (archive[name + suffix] for suffix in ('', '_correction', '_count'))
            columns = (minor if name == 'Minor' else major) + len(fractions)
            if (array.ndim != 2 or array.shape[1] != columns or not len(array)
                    or correction.shape != (columns,) or count.shape != (len(array),)
                    or count.dtype.kind not in 'iu' or np.any(count <= 0)
                    or not np.isfinite(array).all() or np.any(array < 0)
                    or not np.isfinite(correction).all() or np.any(correction < 0)):
                raise ValueError(f'{path}: invalid {name} likelihood inputs')
            probs[name], corrections[name], counts[name] = array, correction, count
        store = MultProbabilityStore(probs, corrections, counts, major, minor, len(fractions))
        route_ids, penalties = archive['route_ids'], archive['log_penalty']
        if (route_ids.ndim != 1 or len(set(route_ids)) != len(route_ids)
                or penalties.shape != route_ids.shape):
            raise ValueError(f'{path}: invalid route penalties')
        return ConditionalSegment(store, fractions, archive['prior_mode'].item(), archive['unordered'].item(),
                                  dict(zip(route_ids, penalties, strict=True)))
