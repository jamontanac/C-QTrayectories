"""Non-unitary (measurement) sub-steps for L = sqrt(Gamma) sigma_z on batched kets.

Every scheme: step(psi, Gamma, dt, rng) -> (psi_new normalised, dY) with psi (n, 2).
Physical record: dY = 2 sqrt(Gamma) <sigma_z> dt + dW; (I - I0) dt = sqrt(S0/2) dY.

`linear_ostensible` is the bug in the old C++ (linear SSE fed ostensible-measure
noise, then renormalised): kept only to demonstrate the Born-rule violation.
"""
import numpy as np

SZ_DIAG = np.array([1.0, -1.0])


def _z(psi):
    return np.abs(psi) ** 2 @ SZ_DIAG


def _norm(psi):
    return psi / np.linalg.norm(psi, axis=1, keepdims=True)


def linear_ostensible(psi, Gamma, dt, rng):
    dW = rng.normal(0.0, np.sqrt(dt), (len(psi), 1))
    psi = psi - 0.5 * Gamma * dt * psi + np.sqrt(Gamma) * SZ_DIAG * psi * dW
    return _norm(psi), dW[:, 0]  # old code's "record" carries no state information


def linear_record(psi, Gamma, dt, rng):
    """Linear SSE driven by the physical record dY (innovation form)."""
    z = _z(psi)[:, None]
    dY = 2 * np.sqrt(Gamma) * z * dt + rng.normal(0.0, np.sqrt(dt), (len(psi), 1))
    psi = psi - 0.5 * Gamma * dt * psi + np.sqrt(Gamma) * SZ_DIAG * psi * dY
    return _norm(psi), dY[:, 0]


def nonlinear_sse(psi, Gamma, dt, rng):
    """Ito nonlinear SSE: dpsi = -Gamma/2 (sz - <sz>)^2 psi dt + sqrt(Gamma)(sz - <sz>) psi dW."""
    z = _z(psi)[:, None]
    dW = rng.normal(0.0, np.sqrt(dt), (len(psi), 1))
    dev = SZ_DIAG - z
    psi = psi - 0.5 * Gamma * dev ** 2 * dt * psi + np.sqrt(Gamma) * dev * psi * dW
    return _norm(psi), (2 * np.sqrt(Gamma) * z * dt + dW)[:, 0]


def rouchon_kraus(psi, Gamma, dt, rng):
    """Rouchon-Ralph Kraus update M = 1 - Gamma/2 dt + L dY + Gamma/2 (dY^2 - dt)
    (sigma_z^2 = 1; H applied in the unitary sub-step). Positivity-preserving."""
    z = _z(psi)[:, None]
    dY = 2 * np.sqrt(Gamma) * z * dt + rng.normal(0.0, np.sqrt(dt), (len(psi), 1))
    scal = 1.0 - 0.5 * Gamma * dt + 0.5 * Gamma * (dY ** 2 - dt)
    psi = scal * psi + np.sqrt(Gamma) * dY * SZ_DIAG * psi
    return _norm(psi), dY[:, 0]


def korotkov_bayes(psi, Gamma, dt, rng):
    """Korotkov's Bayesian update, ideal detector. Scaled readout x = dY/(2 sqrt(Gamma) dt)
    ~ mixture of N(+-1, 1/(4 Gamma dt)); Bayes on populations, phases preserved.
    Exact for H = 0 at any dt."""
    if Gamma == 0.0:
        return psi, np.zeros(len(psi))
    n = len(psi)
    p_up = np.abs(psi[:, 0]) ** 2
    sig = np.sqrt(1.0 / (4 * Gamma * dt))
    center = np.where(rng.random(n) < p_up, 1.0, -1.0)
    x = center + sig * rng.normal(0.0, 1.0, n)
    w_up = p_up * np.exp(-2 * Gamma * dt * (x - 1) ** 2)
    w_dn = (1 - p_up) * np.exp(-2 * Gamma * dt * (x + 1) ** 2)
    p_up_new = w_up / (w_up + w_dn)
    ra = np.sqrt(p_up_new / np.maximum(p_up, 1e-300))
    rb = np.sqrt((1 - p_up_new) / np.maximum(1 - p_up, 1e-300))
    psi = np.stack([psi[:, 0] * ra, psi[:, 1] * rb], axis=1)
    return _norm(psi), 2 * np.sqrt(Gamma) * x * dt


CORRECT = ["linear_record", "nonlinear_sse", "rouchon_kraus", "korotkov_bayes"]
ALL = ["linear_ostensible"] + CORRECT
