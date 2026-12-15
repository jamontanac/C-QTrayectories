"""Hamiltonian, exact 2x2 unitary, projectors. Standard Pauli convention:
sigma_z = diag(1, -1); ground state of eps*sigma_z (eps > 0) is |down> = (0, 1)."""
import numpy as np

SX = np.array([[0, 1], [1, 0]], complex)
SY = np.array([[0, -1j], [1j, 0]], complex)
SZ = np.array([[1, 0], [0, -1]], complex)
ID = np.eye(2, dtype=complex)


def lam(t, p):
    return p.g / np.cosh(p.nu * (1 - t / p.tau))


def H(t, p, g_scale=1.0):
    return p.eps * SZ + g_scale * lam(t, p) * SX


def h_vec(t, p, g_scale=1.0):
    """Field vector h with H = h . sigma (Bloch eq. dr/dt = 2 h x r)."""
    return np.array([g_scale * lam(t, p), 0.0, p.eps])


def exact_U(h, dt):
    """U = exp(-i (h.sigma) dt) = cos(|h|dt) - i sin(|h|dt) (h/|h|).sigma, exact."""
    hn = np.sqrt(h @ h)
    if hn == 0.0:
        return ID.copy()
    n = h / hn
    return np.cos(hn * dt) * ID - 1j * np.sin(hn * dt) * (n[0] * SX + n[1] * SY + n[2] * SZ)


def energy_projectors(Hmat):
    """Eigenprojectors of Hmat, ground state first ("state 1" in ALR)."""
    w, v = np.linalg.eigh(Hmat)
    return [np.outer(v[:, m], v[:, m].conj()) for m in range(2)]


def sigmaz_projectors():
    """sigma_z projectors, ground of eps*sigma_z first: |down> = (0,1)."""
    return [np.diag([0.0, 1.0]).astype(complex), np.diag([1.0, 0.0]).astype(complex)]


def bloch(psi):
    """(n,2) kets -> (n,3) Bloch vectors."""
    a, b = psi[:, 0], psi[:, 1]
    ab = a.conj() * b
    return np.stack([2 * ab.real, 2 * ab.imag, np.abs(a) ** 2 - np.abs(b) ** 2], axis=1)
