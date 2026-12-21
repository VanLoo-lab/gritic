"""One likelihood-tempered, waste-free SMC population for a GRITIC route.

The sampler itself is compiled; see ``gritic.route_smc_numba``. Its behaviour is
checked against brute-force integration and quadrature in the tests.
"""
import numpy as np

from gritic import route_smc_numba
from gritic.precisionio import DEFAULT_ESS_FRACTION
from gritic.route_geometry import RouteProblem


class UnresolvedRouteFitError(ValueError):
    """Finite work failed to locate support; the route evidence is unknown."""

    status = 'Unresolved_Fit'

    def __init__(self, problem, prior_draws):
        self.route = getattr(problem, 'route', None)
        label = f'route {self.route.short_id}' if self.route is not None else 'SMC fit'
        segment = getattr(getattr(problem, 'mult_probabilities', None), 'segment_id', None)
        if segment is not None:
            label += f' in segment {segment}'
        clocks = getattr(problem, 'wgd_values', ())
        if len(clocks) == 1 and np.isfinite(clocks[0]):
            label += f' at WGD time {clocks[0]:g}'
        super().__init__(f'{self.status} for {label}: {prior_draws} initial prior particles '
                         'including the retry had zero likelihood. Support remains unresolved.')


def compiled_target(problem):
    """The arrays the kernels use for a RouteProblem or a pooled-WGD problem, built once."""
    target = getattr(problem, '_numba_target', None)
    if target is None:
        build = (route_smc_numba.build_route_target if isinstance(problem, RouteProblem)
                 else route_smc_numba.build_pooled_wgd_target)
        target = problem._numba_target = build(problem)
    return target


def sample_population(problem, ancestors, rng, *, ess_fraction=DEFAULT_ESS_FRACTION):
    """Return (log evidence, gain times, WGD times, clone shares) for one run.

    Each row of the three posterior arrays is one equally weighted joint draw.
    Each of the M final chains contributes its endpoint. Intermediate temperatures
    retain parents and every accepted or rejected step for the next SMC stage.
    """
    ancestors = route_smc_numba.validate_ancestors(ancestors)
    sample = (route_smc_numba.sample_route_population_compiled if isinstance(problem, RouteProblem)
              else route_smc_numba.sample_pooled_wgd_population_compiled)
    return sample(problem, compiled_target(problem), ancestors, rng, UnresolvedRouteFitError,
                  ess_fraction=ess_fraction)
