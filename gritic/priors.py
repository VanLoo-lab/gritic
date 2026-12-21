"""Independent prior choices shared by inference and model provenance."""

from dataclasses import dataclass, fields


PRIOR_CHOICES = ('uniform', 'jeffreys')


@dataclass(frozen=True, kw_only=True)
class Priors:
    """Timing priors apply to free dates. Segment WGD dates remain empirical."""

    gain_timing_prior: str = 'uniform'
    wgd_timing_prior: str = 'uniform'
    subclonal_mass_prior: str = 'uniform'
    subclone_split_prior: str = 'uniform'

    def __post_init__(self):
        for field in fields(self):
            value = getattr(self, field.name)
            if not isinstance(value, str) or value not in PRIOR_CHOICES:
                raise ValueError(f'{field.name} must be one of {PRIOR_CHOICES}')
