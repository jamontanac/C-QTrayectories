"""E4: P_11 (ground-state survival, no feedback) vs measurement strength, both
projector bases, tau in {14, 25, 30} paper units. Tests H1 (basis) and H2
(effective strength). ALR Fig. 3 'without feedback' bars: ~0.37 at tau1 = 14,
~0.57 at tau2 = 25 and tau = 30. Quoted strength: Gamma_d*tau = 2*Gamma*tau."""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from qtraj import paper_units, trajectory
from qtraj.model import H

TAUS = [14.0, 25.0, 30.0]
ALR_BARS = {14.0: 0.37, 25.0: 0.57, 30.0: 0.57}
GD_TAU = np.array([2.8e-3, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0])
NTRAJ = 600

theta = np.arctan(6.25)
print(f"dephased-adiabatic reference cos^2(theta/2) = {np.cos(theta / 2) ** 2:.3f}\n")
print(f"{'tau':>5} {'Gd*tau':>8} {'Gamma':>9} {'P11 energy':>11} {'P11 sigmaz':>11}")

fig, axes = plt.subplots(1, len(TAUS), figsize=(13, 4), sharey=True)
rows = []
for ax, tau in zip(axes, TAUS):
    quoted = 2 * 5e-5 * tau
    res = {"energy": [], "sigmaz": []}
    for gd_tau in GD_TAU:
        p = paper_units(tau=tau, Gamma=gd_tau / (2 * tau))
        psi0 = np.linalg.eigh(H(0.0, p))[1][:, 0]  # ground state of H(0)
        r = trajectory.run(p, "rouchon_kraus", n_traj=NTRAJ, psi0=psi0, seed=7)
        for b in res:
            res[b].append(r["Ptau"][b].mean(0)[0])
        rows.append((tau, gd_tau, p.Gamma, res["energy"][-1], res["sigmaz"][-1]))
        print(f"{tau:5.0f} {gd_tau:8.3g} {p.Gamma:9.3g} "
              f"{res['energy'][-1]:11.3f} {res['sigmaz'][-1]:11.3f}")
    ax.semilogx(GD_TAU, res["energy"], "o-", label="energy basis (H_tau)")
    ax.semilogx(GD_TAU, res["sigmaz"], "s-", label=r"$\sigma_z$ basis")
    ax.axhline(ALR_BARS[tau], color="r", ls="--", lw=1,
               label=f"ALR bar {ALR_BARS[tau]}")
    ax.axhline(np.cos(theta / 2) ** 2, color="gray", ls=":", lw=1,
               label=r"dephased-adiabatic $\cos^2(\theta/2)$")
    ax.axvline(quoted, color="g", ls="-.", lw=1, label="quoted strength")
    ax.set(xlabel=r"$\Gamma_d\,\tau$", title=rf"$\tau = {tau:.0f}$ (paper units)")
axes[0].set_ylabel(r"$P_{11}$ (ground-state survival)")
axes[0].legend(fontsize=7)
fig.tight_layout()
out = Path(__file__).resolve().parents[1] / "figures" / "e4_strength_scan.png"
fig.savefig(out, dpi=150)
np.savetxt(out.with_suffix(".csv"), rows, header="tau gd_tau Gamma P11_energy P11_sigmaz")
print("\nsaved", out)
