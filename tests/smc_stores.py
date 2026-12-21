"""Real grouped-read likelihoods with closed forms, for testing the compiled sampler."""
import numpy as np

from gritic.sampletools import MultProbabilityStore, PhaseData


def mult_store(rows, weights, major_cn, minor_cn, n_subclones=0, *, tails=None, depth_weights=None, major_allele=False,
               segment_id=None):
    """A store whose row g is P(read group g | multiplicity or subclone state).

    Rows are normalized, so the log likelihood of a particle is
    ``sum(weights * log(rows @ states))`` over the detectable states. Rows describe
    unphased reads, or reads on the major allele with ``major_allele``.
    """
    rows = np.atleast_2d(np.asarray(rows, dtype=float))
    rows = rows / rows.sum(axis=1, keepdims=True)
    weights = np.asarray(weights, dtype=np.int64)
    if tails is None:
        tails = np.ones(rows.shape[1])
    if depth_weights is None:
        depth_weights = [weights.sum()]
    with np.errstate(divide='ignore'):
        phase = PhaseData(np.log(rows), weights, np.log(np.atleast_2d(tails)), depth_weights)
    return MultProbabilityStore(None if major_allele else phase, phase if major_allele else None,
                                None, phase, major_cn, minor_cn, n_subclones, segment_id=segment_id)


def favouring(column, gain, major_cn, minor_cn, n_subclones=0, *, count=1, major_allele=False):
    """Log likelihood ``count * log((1 + gain * state[column]) / (width + gain))``.

    ``column`` indexes one phase block: multiplicities, then subclones (-1 is the
    last subclone). ``gain=0`` gives the constant ``count * log(1 / width)``.
    """
    row = np.ones(major_cn + n_subclones)
    row[column] += gain
    return mult_store(row, [count], major_cn, minor_cn, n_subclones, major_allele=major_allele)
