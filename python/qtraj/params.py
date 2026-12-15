"""Parameter sets for the ALR driven-measured qubit. See CLAUDE.md units table."""
from dataclasses import dataclass, replace


@dataclass(frozen=True)
class Params:
    eps: float    # sigma_z coefficient
    g: float      # drive amplitude, lambda_t = g*sech(nu*(1 - t/tau))
    nu: float
    tau: float    # protocol duration
    dt: float
    Gamma: float  # L = sqrt(Gamma) sigma_z
    beta: float

    @property
    def n_steps(self) -> int:
        return round(self.tau / self.dt)

    @property
    def Gamma_d(self) -> float:  # Korotkov's off-diagonal decay rate dI^2/(4 S0)
        return 2 * self.Gamma

    @property
    def tau_M(self) -> float:    # measurement time 2 S0/dI^2
        return 1 / (4 * self.Gamma)


def paper_units(**over) -> Params:
    """ALR units with dt = 0.01: eps = 0.1, energies ~1e-3 as in their Fig. 1a."""
    return replace(Params(eps=0.1, g=0.625, nu=8.0, tau=30.0, dt=0.01,
                          Gamma=5e-5, beta=10.0), **over)


def eps1_units(**over) -> Params:
    """Same physics with eps = 1 (beta*eps invariant: beta = 1)."""
    return replace(Params(eps=1.0, g=6.25, nu=8.0, tau=3.0, dt=1e-3,
                          Gamma=5e-4, beta=1.0), **over)
