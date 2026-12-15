import numpy as np
from scipy.linalg import expm
eps, g, nu = 1.0, 6.25, 8.0
sx = np.array([[0,1],[1,0]],complex); sz = np.array([[1,0],[0,-1]],complex)
def H(t,tau): return eps*sz + g/np.cosh(nu*(1-t/tau))*sx
def run(tau, dt=1e-4):
    psi = np.array([0,1],complex)            # ground state of eps*sz
    t=0.0
    while t < tau-1e-12:
        psi = expm(-1j*H(t+dt/2,tau)*dt) @ psi; t += dt
    w,v = np.linalg.eigh(H(tau,tau))         # v[:,0] = ground state of H_tau
    Pgg = abs(v[:,0].conj()@psi)**2          # energy-basis survival probability
    p_down = abs(psi[1])**2                  # sigma_z-basis population of |down>
    return Pgg, p_down, w
theta = np.arctan(g/eps)
print(f"adiabatic reference: cos^2(theta/2) = {np.cos(theta/2)**2:.3f}")
for tau in (1.4, 2.5, 3.0):
    Pgg, pd, w = run(tau)
    print(f"tau={tau:4.1f}  energy-basis P_gg = {Pgg:.3f}   sigma_z pop |down> = {pd:.3f}   E_tau = {w}")
