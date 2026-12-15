import numpy as np
# Pure sigma_z measurement, H = 0, start in sqrt(0.9)|0> + sqrt(0.1)|1>.
# Born rule: 90% of trajectories must end in |0>.
rng = np.random.default_rng(0)
Gamma, dt, nsteps, ntraj = 5e-3, 0.01, 200000, 2000
sz = np.array([1.0, -1.0])
psi0 = np.array([np.sqrt(0.9), np.sqrt(0.1)], dtype=complex)

def run(scheme):
    psi = np.tile(psi0, (ntraj, 1))
    for _ in range(nsteps):
        dW = rng.normal(0, np.sqrt(dt), ntraj)[:, None]
        s = (np.abs(psi)**2 * sz).sum(1)[:, None]          # <sigma_z>
        if scheme == "linear+normalise":   # as in the repo
            psi = psi + (-0.5*Gamma*dt)*psi + np.sqrt(Gamma)*sz*psi*dW
        else:                               # nonlinear SSE (innovation noise)
            psi = psi + (-0.5*Gamma*(sz - s)**2*dt)*psi + np.sqrt(Gamma)*(sz - s)*psi*dW
        psi /= np.linalg.norm(psi, axis=1)[:, None]
    return (np.abs(psi[:, 0])**2 > 0.5).mean()

for sch in ["linear+normalise", "nonlinear SSE"]:
    print(f"{sch:18s}: fraction collapsed to |0> = {run(sch):.3f}  (Born rule: 0.900)")
