"""Exact-unitary transition probabilities, Jarzynski (TPM) estimate, analytic dF."""
import numpy as np

from .model import H, h_vec, exact_U, energy_projectors, sigmaz_projectors


def unitary_propagator(p, dt=None):
    """Product of exact per-step unitaries with the ALR ordering (H at t_{k+1})."""
    dt = dt or p.dt
    N = round(p.tau / dt)
    U = np.eye(2, dtype=complex)
    for k in range(N):
        U = exact_U(h_vec((k + 1) * dt, p), dt) @ U
    return U


def unitary_Pmn(p, basis="energy", dt=None):
    """P[m, n] = P(m at tau | n at 0) under the exact unitary protocol.
    n labels eigenstates of H(0) (ground first); m labels the chosen basis at tau."""
    U = unitary_propagator(p, dt)
    _, v0 = np.linalg.eigh(H(0.0, p))
    Pis = energy_projectors(H(p.tau, p)) if basis == "energy" else sigmaz_projectors()
    P = np.zeros((2, 2))
    for n in range(2):
        psi = U @ v0[:, n]
        for m, Pi in enumerate(Pis):
            P[m, n] = (psi.conj() @ Pi @ psi).real
    return P


def free_energy_difference(p):
    """Analytic dF between thermal states of H(0) and H(tau)."""
    E0 = np.linalg.eigvalsh(H(0.0, p))
    Et = np.linalg.eigvalsh(H(p.tau, p))
    lnZ = lambda E: np.log(np.exp(-p.beta * E).sum())
    return -(lnZ(Et) - lnZ(E0)) / p.beta


def jarzynski_tpm(p, Pmn=None):
    """-(1/beta) ln <e^{-beta W}> for the two-point-measurement scheme with the
    given P[m, n] (default: exact unitary, energy basis). Equals dF exactly
    whenever sum_n P_mn = 1 (doubly stochastic)."""
    if Pmn is None:
        Pmn = unitary_Pmn(p, "energy")
    E0 = np.linalg.eigvalsh(H(0.0, p))
    Et = np.linalg.eigvalsh(H(p.tau, p))
    p0 = np.exp(-p.beta * E0)
    p0 /= p0.sum()
    mean = sum(p0[n] * Pmn[m, n] * np.exp(-p.beta * (Et[m] - E0[n]))
               for m in range(2) for n in range(2))
    return -np.log(mean) / p.beta
