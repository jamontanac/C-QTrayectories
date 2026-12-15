"""E1: Born/martingale demo. H = 0, sigma_z monitoring, z0 = 0.8.
Correct schemes keep <z> = 0.8 and collapse 90/10; the old repo scheme
(linear SSE + renormalise) decays to 0 and collapses 50/50."""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from qtraj import paper_units, trajectory

PSI0 = np.array([np.sqrt(0.9), np.sqrt(0.1)], complex)
P = paper_units(eps=0.0, g=0.0, tau=20.0, dt=0.01, Gamma=0.5)
SCHEMES = ["linear_ostensible", "linear_record", "nonlinear_sse", "rouchon_kraus"]
LABELS = {"linear_ostensible": "old code (linear + renormalise)",
          "linear_record": "linear SSE driven by record dY",
          "nonlinear_sse": "nonlinear SSE",
          "rouchon_kraus": "Rouchon-Ralph Kraus"}

t = np.arange(1, P.n_steps + 1) * P.dt
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4))
for s in SCHEMES:
    r = trajectory.run(P, s, n_traj=4000, psi0=PSI0, seed=1)
    frac = (np.abs(r["psi"][:, 0]) ** 2 > 0.5).mean()
    ax1.plot(t, r["mean_r"][:, 2], label=LABELS[s])
    final_z = trajectory.bloch(r["psi"])[:, 2]
    ax2.hist(final_z, bins=60, histtype="step",
             label=f"{LABELS[s]}  (P(|0>) = {frac:.3f})")
ax1.axhline(0.8, color="k", ls=":", lw=1)
ax1.set(xlabel="t", ylabel=r"$\langle\sigma_z\rangle$ ensemble mean",
        title=r"martingale test: $\langle z\rangle$ must stay at 0.8")
ax1.legend(fontsize=8)
ax2.set(xlabel="final z", ylabel="trajectories", title="Born rule: 90/10 split expected")
ax2.legend(fontsize=8)
fig.tight_layout()
out = Path(__file__).resolve().parents[1] / "figures" / "e1_martingale.png"
out.parent.mkdir(exist_ok=True)
fig.savefig(out, dpi=150)
print("saved", out)
