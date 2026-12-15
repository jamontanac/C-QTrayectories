"""Machine verification of the Ito-calculus equations in foundations/ (ch. 4-5).

Every symbolic test re-derives one equation of the lecture notes from scratch
with sympy; every Monte Carlo test checks a stochastic-limit claim numerically.
Test names cite the LaTeX labels in foundations/ch4-trajectories.tex and
foundations/ch5-numerical-sde.tex.

Literature anchors (verified against the published sources):
  - Jacobs & Steck, Contemp. Phys. 47, 279 (2006), Eqs. (30)-(32): SSE/SME
    with k = Gamma/2 (test_jacobs_steck_dictionary).
  - Rouchon & Ralph, PRA 91, 012118 (2015), Eqs. (10)-(13): Kraus step
    (test_rouchon_dictionary).
  - Korotkov, PRB 60, 5737 (1999), Eqs. (2),(5),(8)-(10): Gamma_d = dI^2/4S,
    Bayes update, Stratonovich convention (test_korotkov_stratonovich_drift).
  - Higham, SIAM Rev. 43, 525 (2001): Euler-Maruyama strong 1/2 / Milstein
    strong 1 (test_strong_orders_gbm), int W dW (test_WdW_both_conventions).
"""

import numpy as np
import sympy as sp

# ---------------------------------------------------------------- symbols ---
th, ph = sp.symbols("theta phi", real=True)
G = sp.symbols("Gamma", positive=True)
s = sp.symbols("s", positive=True)  # s = sqrt(dt)
u = sp.symbols("u", real=True)      # standard normal, dW = s*u
zs, xs, ys = sp.symbols("z x y", real=True)

I2 = sp.eye(2)
sz = sp.Matrix([[1, 0], [0, -1]])
sx = sp.Matrix([[0, 1], [1, 0]])
sy = sp.Matrix([[0, -sp.I], [sp.I, 0]])

psi = sp.Matrix([sp.cos(th / 2), sp.sin(th / 2) * sp.exp(sp.I * ph)])
z0 = sp.cos(th)
x0 = sp.sin(th) * sp.cos(ph)


def expval(op, v):
    """<v|op|v>, simplified to a real expression."""
    e = (v.H @ op @ v)[0, 0]
    return sp.simplify(sp.expand_complex(sp.expand(e)))


def gauss_E(expr):
    """Expectation over u ~ N(0,1) of a polynomial in u."""
    moments = {0: 1, 1: 0, 2: 1, 3: 0, 4: 3, 5: 0, 6: 15}
    poly = sp.Poly(sp.expand(expr), u)
    return sp.simplify(sum(c * moments[m[0]] for m, c in poly.terms()))


def series_coeffs(expr, order=3):
    """Expand expr(s, u) in s around 0; return dict order -> coefficient."""
    ser = sp.series(expr, s, 0, order).removeO()
    return {k: sp.expand(ser.coeff(s, k)) for k in range(order)}


def is_zero(expr):
    return sp.simplify(sp.expand_complex(sp.expand(expr))) == 0


# =====================================================================
# Ch. 4, eq:Mstep -> eq:nonlinearSSE -> eq:dzmartingale / eq:blochSME
# End-to-end: normalize the Kraus step symbolically, expand in sqrt(dt),
# and read off the Ito SDE coefficients of z = <sz> and x = <sx>.
# =====================================================================
def _kraus_step(record=True):
    """One normalized Kraus step; record=False feeds ostensible noise."""
    dY = (2 * sp.sqrt(G) * z0 * s**2 + s * u) if record else s * u
    M = (1 + G / 2 * (dY**2 - 2 * s**2)) * I2 + sp.sqrt(G) * dY * sz
    Mpsi = M @ psi
    norm2 = expval(I2, Mpsi)
    return Mpsi, norm2


def test_dz_martingale_from_kraus_step():
    """eq:dzmartingale: dz = 2 sqrt(G) (1-z^2) dW, zero drift (ch4 steps 1-4)."""
    Mpsi, norm2 = _kraus_step(record=True)
    zprime = expval(sz, Mpsi) / norm2
    c = series_coeffs(zprime - z0)
    assert is_zero(c[0])
    # diffusion: coefficient of s is b(z)*u with b = 2 sqrt(G)(1-z^2)
    assert is_zero(c[1] - 2 * sp.sqrt(G) * (1 - z0**2) * u)
    # drift: E_u[coefficient of s^2] = 0  (the martingale property)
    assert is_zero(gauss_E(c[2]))


def test_dx_from_kraus_step():
    """eq:blochSME: dx = -2G x dt - 2 sqrt(G) x z dW, from the same step."""
    Mpsi, norm2 = _kraus_step(record=True)
    xprime = expval(sx, Mpsi) / norm2
    c = series_coeffs(xprime - x0)
    assert is_zero(c[0])
    assert is_zero(c[1] + 2 * sp.sqrt(G) * x0 * z0 * u)
    assert is_zero(gauss_E(c[2]) + 2 * G * x0)


def test_buggy_drift_from_ostensible_step():
    """eq:buggydz: ostensible noise + renormalization adds -4G z(1-z^2) dt."""
    Kpsi = ((1 - G / 2 * s**2) * I2 + sp.sqrt(G) * s * u * sz) @ psi
    zprime = expval(sz, Kpsi) / expval(I2, Kpsi)
    c = series_coeffs(zprime - z0)
    assert is_zero(c[1] - 2 * sp.sqrt(G) * (1 - z0**2) * u)  # same diffusion
    assert is_zero(gauss_E(c[2]) + 4 * G * z0 * (1 - z0**2))  # spurious drift


# =====================================================================
# Ch. 4, eq:abdef -> eq:SME: operator identities behind the SME
# =====================================================================
rho_bloch = (I2 + xs * sx + ys * sy + zs * sz) / 2
a_hat = -G / 2 * (sz - zs * I2) @ (sz - zs * I2)
b_hat = sp.sqrt(G) * (sz - zs * I2)


def test_sse_to_sme_identities():
    """eq:SME: a rho + rho a + b rho b = G(sz rho sz - rho);
    b rho + rho b = sqrt(G)(sz rho + rho sz - 2z rho).  Pure matrix algebra."""
    det = a_hat @ rho_bloch + rho_bloch @ a_hat + b_hat @ rho_bloch @ b_hat
    assert sp.simplify(det - G * (sz @ rho_bloch @ sz - rho_bloch)) == sp.zeros(2)
    sto = b_hat @ rho_bloch + rho_bloch @ b_hat
    target = sp.sqrt(G) * (sz @ rho_bloch + rho_bloch @ sz - 2 * zs * rho_bloch)
    assert sp.simplify(sto - target) == sp.zeros(2)


def test_sme_noise_term_traceless_and_bloch_components():
    """G3 logic + eq:dzmartingale/eq:blochSME read from the SME by traces."""
    det = G * (sz @ rho_bloch @ sz - rho_bloch)
    sto = sp.sqrt(G) * (sz @ rho_bloch + rho_bloch @ sz - 2 * zs * rho_bloch)
    assert sp.simplify(sp.trace(sto)) == 0          # E[d rho] = Lindblad
    assert sp.simplify(sp.trace(sz @ det)) == 0     # dz: no drift
    assert sp.simplify(sp.trace(sz @ sto) - 2 * sp.sqrt(G) * (1 - zs**2)) == 0
    assert sp.simplify(sp.trace(sx @ det) + 2 * G * xs) == 0
    assert sp.simplify(sp.trace(sx @ sto) + 2 * sp.sqrt(G) * xs * zs) == 0
    assert sp.simplify(sp.trace(sy @ det) + 2 * G * ys) == 0
    assert sp.simplify(sp.trace(sy @ sto) + 2 * sp.sqrt(G) * ys * zs) == 0


def test_purity_conservation():
    """ch4: d|r|^2 drift and noise both proportional to (1 - |r|^2)."""
    dz_W = 2 * sp.sqrt(G) * (1 - zs**2)
    dx_t, dx_W = -2 * G * xs, -2 * sp.sqrt(G) * xs * zs
    dy_t, dy_W = -2 * G * ys, -2 * sp.sqrt(G) * ys * zs
    r2 = xs**2 + ys**2 + zs**2
    drift = 2 * xs * dx_t + 2 * ys * dy_t + dx_W**2 + dy_W**2 + dz_W**2
    noise = 2 * xs * dx_W + 2 * ys * dy_W + 2 * zs * dz_W
    assert sp.simplify(drift - 4 * G * (1 - zs**2) * (1 - r2)) == 0
    assert sp.simplify(noise - 4 * sp.sqrt(G) * zs * (1 - zs**2 - xs**2 - ys**2)) == 0


def test_z_squared_drift():
    """ch4 collapse argument: d(z^2) drift = 4G (1-z^2)^2 >= 0."""
    dz_W = 2 * sp.sqrt(G) * (1 - zs**2)
    assert sp.simplify(dz_W**2 - 4 * G * (1 - zs**2) ** 2) == 0


def test_norm_martingale():
    """eq:girsanov two-line proof: A + A^dag + B^dag B = 0 for any Hermitian H."""
    e0, hx, hy, hz = sp.symbols("e0 hx hy hz", real=True)
    H = e0 * I2 + hx * sx + hy * sy + hz * sz
    A = -sp.I * H - G / 2 * sz @ sz
    B = sp.sqrt(G) * sz
    assert sp.simplify(A + A.H + B.H @ B) == sp.zeros(2)


# =====================================================================
# Ch. 5: Ito vs Stratonovich and the numerical schemes
# =====================================================================
def test_stratonovich_misreading_is_buggy_drift():
    """ch5 sec:stratbug: (1/2) b b' = -4G z (1-z^2) for b = 2 sqrt(G)(1-z^2);
    also the Korotkov check: his Stratonovich drift +4G z(1-z^2) [PRB 60,
    5737, Eqs. (9)-(10) with Gamma = dI^2/8S] converts to zero Ito drift."""
    b = 2 * sp.sqrt(G) * (1 - zs**2)
    half_bbp = sp.Rational(1, 2) * b * sp.diff(b, zs)
    assert sp.simplify(half_bbp + 4 * G * zs * (1 - zs**2)) == 0
    # Stratonovich -> Ito: a_I = a_S + (1/2) b b'
    a_strat = 4 * G * zs * (1 - zs**2)
    assert sp.simplify(a_strat + half_bbp) == 0


def test_em_norm_drift():
    """ch5 sec:integratephysics: Euler step norm = 1 + G(1-z^2)(dW^2 - dt)."""
    dpsi = a_hat @ psi * s**2 + b_hat @ psi * s * u
    # substitute z -> cos(theta) so a_hat/b_hat match the state
    dpsi = dpsi.subs(zs, z0)
    new = psi + dpsi
    norm2 = expval(I2, new)
    c = series_coeffs(norm2 - 1)
    assert is_zero(c[0]) and is_zero(c[1])
    assert is_zero(c[2] - G * (1 - z0**2) * (u**2 - 1))


def test_detector_dictionary():
    """ch3 dictionary vs Korotkov PRB 60, 5737: Gamma_d = dI^2/4S (his Eq. 2)
    and tau_loc = 2S/dI^2 follow from Gamma = dI^2/8S."""
    dI, S = sp.symbols("dI S", positive=True)
    Gam = dI**2 / (8 * S)
    assert sp.simplify(2 * Gam - dI**2 / (4 * S)) == 0        # Gamma_d
    assert sp.simplify(1 / (4 * Gam) - 2 * S / dI**2) == 0    # tau_M = tau_loc


def test_jacobs_steck_dictionary():
    """Jacobs-Steck Eqs. (30)-(33) with k = Gamma/2, X = sz reproduce ours."""
    k = G / 2
    # SSE drift/diffusion, their Eq. (30) vs our eq:nonlinearSSE
    assert sp.simplify(-k - (-G / 2)) == 0
    assert sp.simplify(sp.sqrt(2 * k) - sp.sqrt(G)) == 0
    # SME: -k[X,[X,rho]] = Gamma (sz rho sz - rho) for X^2 = 1
    dblcomm = sz @ (sz @ rho_bloch) - 2 * sz @ rho_bloch @ sz + (rho_bloch @ sz) @ sz
    assert sp.simplify(-k * dblcomm - G * (sz @ rho_bloch @ sz - rho_bloch)) == sp.zeros(2)
    # record: their dy = <X>dt + dW/sqrt(8k); ours dY = 2 sqrt(G) <sz> dt + dW
    # scale: dY = sqrt(8k) dy
    assert sp.simplify(sp.sqrt(8 * k) - 2 * sp.sqrt(G)) == 0


def test_rouchon_dictionary():
    """Rouchon-Ralph Eq. (11)/(13) (eta=1, single L = sqrt(G) sz, H=0)
    equals our eq:Mstep Kraus operator."""
    dY = sp.symbols("dY", real=True)
    L = sp.sqrt(G) * sz
    M_RR = (I2 - sp.Rational(1, 2) * (L.H @ L) * s**2 + L * dY
            + sp.Rational(1, 2) * (L @ L) * (dY**2 - s**2))
    M_ours = (1 + G / 2 * (dY**2 - 2 * s**2)) * I2 + sp.sqrt(G) * dY * sz
    assert sp.simplify(M_RR - M_ours) == sp.zeros(2)


# =====================================================================
# Monte Carlo checks of the stochastic-limit claims
# =====================================================================
def test_WdW_both_conventions():
    """ch5 ex:WdW: left sums -> (W^2 - T)/2, midpoint sums -> W^2/2."""
    rng = np.random.default_rng(7)
    T, n_paths, N = 1.0, 400, 4096
    dt_half = T / (2 * N)
    dW = rng.normal(0.0, np.sqrt(dt_half), (n_paths, 2 * N))
    W = np.concatenate([np.zeros((n_paths, 1)), dW.cumsum(axis=1)], axis=1)
    grid, mid, nxt = W[:, 0:-2:2], W[:, 1:-1:2], W[:, 2::2]
    WT = W[:, -1]
    left = (grid * (nxt - grid)).sum(axis=1)
    midp = (mid * (nxt - grid)).sum(axis=1)
    assert np.max(np.abs(left - (WT**2 - T) / 2)) < 0.1   # pathwise
    assert np.max(np.abs(midp - WT**2 / 2)) < 0.1          # pathwise
    gap = midp - left
    assert abs(gap.mean() - T / 2) < 5 * gap.std(ddof=1) / np.sqrt(n_paths)


def test_strong_orders_gbm():
    """ch5 sec:itotaylor: EM strong order ~1/2, Milstein ~1 (Higham's GBM:
    dX = lam X dt + mu X dW, lam=2, mu=1, X0=1, T=1, exact solution known)."""
    rng = np.random.default_rng(11)
    lam, mu, X0, T = 2.0, 1.0, 1.0, 1.0
    N, n_paths = 2**11, 2000
    dt = T / N
    dW = rng.normal(0.0, np.sqrt(dt), (n_paths, N))
    Xtrue = X0 * np.exp((lam - 0.5 * mu**2) * T + mu * dW.sum(axis=1))
    Rs = [2, 4, 8, 16, 32]
    err_em, err_mil = [], []
    for R in Rs:
        Dt = R * dt
        dWc = dW.reshape(n_paths, N // R, R).sum(axis=2)
        Xe = np.full(n_paths, X0)
        Xm = np.full(n_paths, X0)
        for j in range(N // R):
            w = dWc[:, j]
            Xe = Xe + lam * Xe * Dt + mu * Xe * w
            Xm = Xm + lam * Xm * Dt + mu * Xm * w + 0.5 * mu**2 * Xm * (w**2 - Dt)
        err_em.append(np.mean(np.abs(Xe - Xtrue)))
        err_mil.append(np.mean(np.abs(Xm - Xtrue)))
    q_em = np.polyfit(np.log([R * dt for R in Rs]), np.log(err_em), 1)[0]
    q_mil = np.polyfit(np.log([R * dt for R in Rs]), np.log(err_mil), 1)[0]
    assert 0.35 < q_em < 0.7, q_em
    assert 0.8 < q_mil < 1.2, q_mil


def test_heun_breaks_martingale_em_keeps_it():
    """ch5 sec:stratbug numerically: a Stratonovich-converging scheme (Heun)
    applied to the Ito coefficients of dz = b(z) dW destroys E[z] = z0;
    Euler-Maruyama preserves it."""
    rng = np.random.default_rng(3)
    Gam, z_init, dt, T, n_paths = 0.5, 0.8, 1e-3, 2.0, 4000
    b = lambda z: 2 * np.sqrt(Gam) * (1 - z * z)
    steps = int(T / dt)
    z_em = np.full(n_paths, z_init)
    z_heun = np.full(n_paths, z_init)
    for _ in range(steps):
        dW = rng.normal(0.0, np.sqrt(dt), n_paths)
        z_em = np.clip(z_em + b(z_em) * dW, -1.0, 1.0)
        zp = z_heun + b(z_heun) * dW
        z_heun = np.clip(z_heun + 0.5 * (b(z_heun) + b(zp)) * dW, -1.0, 1.0)
    assert abs(z_em.mean() - z_init) < 0.03          # martingale (gate G2)
    assert z_heun.mean() < 0.65                      # drift toward 0
