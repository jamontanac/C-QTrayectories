"""Validation gates G1-G8 from docs/04-plan.md. Each gate < ~15 s."""
import numpy as np
import pytest

from qtraj import eps1_units, paper_units, lindblad, schemes, thermo, trajectory

# ---------------------------------------------------------------- H = 0 runs
# Pure sigma_z monitoring from sqrt(0.9)|up> + sqrt(0.1)|down>: z0 = 0.8.
PSI0 = np.array([np.sqrt(0.9), np.sqrt(0.1)], complex)
P_H0 = paper_units(eps=0.0, g=0.0, tau=20.0, dt=0.01, Gamma=0.5)  # Gamma*T = 10
NTRAJ = 4000


@pytest.fixture(scope="module")
def h0_runs():
    return {s: trajectory.run(P_H0, s, n_traj=NTRAJ, psi0=PSI0, seed=1)
            for s in schemes.ALL}


def test_g1_born(h0_runs):
    """Correct schemes collapse to |up> in 90% of trajectories; the old
    linear+renormalise scheme does not (-> ~50%)."""
    for s in schemes.CORRECT:
        frac = (np.abs(h0_runs[s]["psi"][:, 0]) ** 2 > 0.5).mean()
        assert abs(frac - 0.9) < 0.02, (s, frac)
    frac = (np.abs(h0_runs["linear_ostensible"]["psi"][:, 0]) ** 2 > 0.5).mean()
    assert frac < 0.75, frac


def test_g2_martingale(h0_runs):
    """<sigma_z> is a martingale under pure sigma_z monitoring (stays at 0.8)."""
    N = P_H0.n_steps
    for s in schemes.CORRECT:
        r = h0_runs[s]
        for k in (N // 10, N // 2, N - 1):
            se = max(r["std_r"][k, 2] / np.sqrt(NTRAJ), 1e-4)
            assert abs(r["mean_r"][k, 2] - 0.8) < 4 * se, (s, k)
    assert abs(h0_runs["linear_ostensible"]["mean_r"][-1, 2]) < 0.5  # decays to 0


# ------------------------------------------------------- driven, paper units
@pytest.fixture(scope="module")
def driven_runs():
    p = paper_units()
    return p, {s: trajectory.run(p, s, n_traj=2000, seed=2)
               for s in ("rouchon_kraus", "nonlinear_sse")}


def test_g3_ensemble_vs_lindblad(driven_runs):
    p, runs = driven_runs
    lind = lindblad.mean_bloch(p)
    for s, r in runs.items():
        se = np.maximum(r["std_r"] / np.sqrt(2000), 1e-4)
        excess = np.abs(r["mean_r"] - lind) - 5 * se
        assert excess.max() < 2e-3, (s, excess.max())


def test_g4_first_law(driven_runs, h0_runs):
    for r in list(driven_runs[1].values()) + [h0_runs[s] for s in schemes.CORRECT]:
        assert r["first_law_resid"] < 1e-13
    # and totals telescope: dU_total = W_total + Q_total
    for r in driven_runs[1].values():
        assert np.abs(r["dU"] - r["W"] - r["Q"]).max() < 1e-12


def test_g5_pmn_normalisation(driven_runs):
    _, runs = driven_runs
    for r in runs.values():
        for b in ("energy", "sigmaz"):
            assert np.abs(r["Ptau"][b].sum(1) - 1).max() < 1e-12
            closure = r["P0"][b] + r["dPW"][b] + r["dPQ"][b] - r["Ptau"][b]
            assert np.abs(closure).max() < 1e-12


def test_g6_unitary_limit():
    """Gamma -> 0 recovers the exact unitary P_mn (tau1 = 1.4, eps = 1 units)."""
    p = eps1_units(tau=1.4, Gamma=0.0)
    r = trajectory.run(p, "nonlinear_sse", n_traj=1, seed=3)
    ref = {b: thermo.unitary_Pmn(p, b, dt=1e-4) for b in ("energy", "sigmaz")}
    for b in ("energy", "sigmaz"):
        assert np.abs(r["Ptau"][b][0] - ref[b][:, 0]).max() < 5e-3, b
    # numbers cited in docs/02-diagnosis.md (H1 evidence)
    assert abs(ref["energy"][0, 0] - 0.742) < 0.02
    assert abs(ref["sigmaz"][0, 0] - 0.124) < 0.02
    # tiny Gamma behaves like Gamma = 0
    r2 = trajectory.run(eps1_units(tau=1.4, Gamma=1e-9), "rouchon_kraus",
                        n_traj=8, seed=4)
    assert np.abs(r2["Ptau"]["energy"].mean(0) - r["Ptau"]["energy"][0]).max() < 1e-3


def test_g7_jarzynski_unitary():
    p = paper_units()
    dF = thermo.free_energy_difference(p)
    assert abs(dF - (-0.520)) < 0.003, dF  # CLAUDE.md: -0.520 (ALR say -0.495)
    # TPM identity: exact for any doubly stochastic P_mn, machine precision
    assert abs(thermo.jarzynski_tpm(p) - dF) < 1e-10
    # Note on H1: the identity does NOT distinguish the bases — it only needs
    # sum_n P_mn = 1, true for ANY complete final basis. So ALR's Jarzynski
    # check cannot detect whether their P_mn are sigma_z or energy-basis.
    mixed = thermo.jarzynski_tpm(p, thermo.unitary_Pmn(p, "sigmaz"))
    assert abs(mixed - dF) < 1e-10


def test_g8_dt_convergence():
    p1, p2 = paper_units(), paper_units(dt=0.005)
    assert np.abs(thermo.unitary_Pmn(p1) - thermo.unitary_Pmn(p2)).max() < 5e-3
    assert np.abs(lindblad.mean_bloch(p1)[-1] - lindblad.mean_bloch(p2)[-1]).max() < 5e-3
