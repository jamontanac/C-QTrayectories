"""Vectorised trajectory runner with ALR step ordering and exact first-law bookkeeping.

Per step k (CLAUDE.md conventions):
  W_k  = <psi0|dH|psi0>,          dH = H(t_{k+1}) - H(t_k)
  psi0 -> psi1 with exact U of H(t_{k+1})      (work sub-step)
  psi1 -> psi2 with the measurement scheme      (heat sub-step)
  Q_k  = <psi2|H_new|psi2> - <psi1|H_new|psi1>
  dU_k = <psi2|H_new|psi2> - <psi0|H_old|psi0>
  => dU_k - W_k - Q_k = 0 to machine precision.

dP^W_m / dP^Q_m: telescoping sums tr(Pi_m (rho_odd - rho_even)) with Pi_m FIXED,
accumulated for both bases (eigenprojectors of H_tau; sigma_z projectors).
"""
import numpy as np

from . import schemes
from .model import H, bloch, energy_projectors, h_vec, exact_U, sigmaz_projectors

GROUND = np.array([0.0, 1.0], complex)  # ground state of eps*sigma_z, eps > 0


def _exp(psi, A):
    """<psi|A|psi> batched, real part."""
    return np.einsum("ni,ij,nj->n", psi.conj(), A, psi).real


def run(p, scheme="rouchon_kraus", n_traj=300, psi0=GROUND, seed=0,
        store_steps=False):
    """Returns dict with final state, Bloch mean/std per step, total W/Q/dU per
    trajectory (and per step if store_steps), record dY, first-law residual,
    and dP^W/dP^Q accumulators for both projector bases."""
    rng = np.random.default_rng(seed)
    step = getattr(schemes, scheme) if isinstance(scheme, str) else scheme
    N = p.n_steps
    psi = np.tile(np.asarray(psi0, complex), (n_traj, 1))
    psi = psi / np.linalg.norm(psi, axis=1, keepdims=True)

    bases = {
        "energy": energy_projectors(H(p.tau, p)),
        "sigmaz": sigmaz_projectors(),
    }
    accW = {b: np.zeros((n_traj, 2)) for b in bases}
    accQ = {b: np.zeros((n_traj, 2)) for b in bases}
    P0 = {b: np.stack([_exp(psi, Pi) for Pi in bases[b]], 1) for b in bases}

    W_tot = np.zeros(n_traj)
    Q_tot = np.zeros(n_traj)
    U0 = _exp(psi, H(0.0, p))
    resid = 0.0
    mean_r = np.zeros((N, 3))
    std_r = np.zeros((N, 3))
    steps = {k: np.zeros((n_traj, N)) for k in ("W", "Q", "dU", "dY")} if store_steps else None

    H_old = H(0.0, p)
    E_old = U0.copy()
    for k in range(N):
        t_new = (k + 1) * p.dt
        H_new = H(t_new, p)
        Wk = _exp(psi, H_new - H_old)
        psi1 = psi @ exact_U(h_vec(t_new, p), p.dt).T
        psi2, dY = step(psi1, p.Gamma, p.dt, rng)
        E1 = _exp(psi1, H_new)
        E2 = _exp(psi2, H_new)
        Qk = E2 - E1
        resid = max(resid, np.abs(E2 - E_old - Wk - Qk).max())
        for b, Pis in bases.items():
            for m, Pi in enumerate(Pis):
                accW[b][:, m] += _exp(psi1, Pi) - _exp(psi, Pi)
                accQ[b][:, m] += _exp(psi2, Pi) - _exp(psi1, Pi)
        W_tot += Wk
        Q_tot += Qk
        if store_steps:
            steps["W"][:, k], steps["Q"][:, k] = Wk, Qk
            steps["dU"][:, k], steps["dY"][:, k] = E2 - E_old, dY
        r = bloch(psi2)
        mean_r[k] = r.mean(0)
        std_r[k] = r.std(0)
        psi, H_old, E_old = psi2, H_new, E2

    Ptau = {b: np.stack([_exp(psi, Pi) for Pi in bases[b]], 1) for b in bases}
    return dict(psi=psi, mean_r=mean_r, std_r=std_r, W=W_tot, Q=Q_tot,
                dU=_exp(psi, H_old) - U0, first_law_resid=resid,
                P0=P0, Ptau=Ptau, dPW=accW, dPQ=accQ, steps=steps)
