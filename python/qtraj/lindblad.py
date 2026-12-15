"""Unconditional (ensemble) dynamics for comparison with trajectory averages.

Uses the same split as the trajectories — exact unitary of H(t_{k+1}), then exact
dephasing exp(-2 Gamma dt) on the off-diagonals — so it is the exact Lindblad
solution of the split-step dynamics (L = sqrt(Gamma) sigma_z).
"""
import numpy as np

from .model import H, h_vec, exact_U
from .trajectory import GROUND


def mean_bloch(p, psi0=GROUND):
    """(N, 3) Bloch vector of the master-equation solution after each step."""
    psi0 = np.asarray(psi0, complex)
    rho = np.outer(psi0, psi0.conj()) / (psi0.conj() @ psi0).real
    N = p.n_steps
    out = np.zeros((N, 3))
    decay = np.exp(-2 * p.Gamma * p.dt)
    for k in range(N):
        U = exact_U(h_vec((k + 1) * p.dt, p), p.dt)
        rho = U @ rho @ U.conj().T
        rho[0, 1] *= decay
        rho[1, 0] *= decay
        out[k] = [2 * rho[0, 1].real, -2 * rho[0, 1].imag, (rho[0, 0] - rho[1, 1]).real]
    return out
