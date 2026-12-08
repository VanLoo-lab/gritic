"""Real grouped-read likelihoods with closed forms, for testing the compiled sampler."""
import numpy as np

from gritic.sampletools import MultProbabilityStore


def mult_store(rows, weights, major_cn, minor_cn, n_subclones=0, *, correction=None, major_allele=False,
               segment_id=None):
    """A store whose row g is P(read group g | multiplicity or subclone state).

    Rows are normalized, so the log likelihood of a particle is
    ``sum(weights * log(rows @ states))`` over the detectable states. Rows describe
    unphased reads, or reads on the major allele with ``major_allele``.
    """
    rows = np.atleast_2d(np.asarray(rows, dtype=float))
    rows = rows / rows.sum(axis=1, keepdims=True)
    correction = np.ones(rows.shape[1]) if correction is None else np.asarray(correction, dtype=float)
    weights = np.asarray(weights, dtype=np.int64)
    phase = 'Major' if major_allele else 'Non_Phased'

    def by_phase(value):
        return {'Non_Phased': None, 'Major': None, 'Minor': None, 'All': value, phase: value}

    return MultProbabilityStore(by_phase(rows), by_phase(correction), by_phase(weights),
                                major_cn, minor_cn, n_subclones, segment_id=segment_id)


def favouring(column, gain, major_cn, minor_cn, n_subclones=0, *, count=1, major_allele=False):
    """Log likelihood ``count * log((1 + gain * state[column]) / (width + gain))``.

    ``column`` indexes one phase block: multiplicities, then subclones (-1 is the
    last subclone). ``gain=0`` gives the constant ``count * log(1 / width)``.
    """
    row = np.ones(major_cn + n_subclones)
    row[column] += gain
    return mult_store(row, [count], major_cn, minor_cn, n_subclones, major_allele=major_allele)
