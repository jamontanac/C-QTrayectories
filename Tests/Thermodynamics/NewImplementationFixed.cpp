// Corrected reimplementation of NewImplementation.cpp (see Readme.md and docs/*.pdf).
// Fixes vs the old file:
//   1. Non-unitary step: Rouchon-Ralph Kraus update driven by the physical record
//      dY = 2 sqrt(Gamma) <sigma_z> dt + dW (Born rule preserved). The old file fed
//      ostensible-measure noise dW into the linear SSE and renormalised.
//   2. Unitary step: exact 2x2 exponential of H(t+dt) (ALR ordering), not Euler with H(t).
//   3. Parameters: eps = 1 units imply dt = 1e-3 (3000 steps) and Gamma = 5e-4; the old
//      file had dt = 0.01, Gamma = 5e-3 (both 10x off).
//   4. Standard Pauli convention: sigma_z = diag(1, -1), ground state |down> = (0, 1).
//   5. Bookkeeping: W = tr(rho0 dH); Q = tr(H_new (rho2 - rho1)); dU = tr(H_new rho2)
//      - tr(H_old rho0); first law dU - W - Q = 0 to machine precision (asserted).
//   6. No Armadillo: plain std::complex 2x2 arithmetic, no dependencies.
// Output: same columns as the old file (t/Tau  dU  Q  W per step, all trajectories),
// mean totals on stderr. "./a.out --born" runs the Born-rule self-check instead.
// Validated against the Python reference in python/qtraj/ (gates G1-G8).
#include <array>
#include <cassert>
#include <cmath>
#include <complex>
#include <cstring>
#include <iostream>
#include <random>

using C = std::complex<double>;
using Ket = std::array<C, 2>;
using Mat = std::array<C, 4>; // row-major 2x2

const double Epsilon = 1.0, Nu = 8.0, Tau = 3.0, G = 6.25;
const double dt = 1e-3, Gamma = 5e-4; // eps = 1 units (CLAUDE.md table)
const int N = int(Tau / dt + 0.5);

double Lambda(double t) { return G / cosh(Nu * (1.0 - t / Tau)); }

// H = eps sigma_z + lambda sigma_x = [[eps, lam], [lam, -eps]]
Mat Hamiltonian(double t) {
  double lam = Lambda(t);
  return {C(Epsilon), C(lam), C(lam), C(-Epsilon)};
}

Ket matvec(const Mat &M, const Ket &v) {
  return {M[0] * v[0] + M[1] * v[1], M[2] * v[0] + M[3] * v[1]};
}

double expval(const Ket &v, const Mat &M) { // <v|M|v>, M Hermitian
  Ket w = matvec(M, v);
  return (std::conj(v[0]) * w[0] + std::conj(v[1]) * w[1]).real();
}

void normalise(Ket &v) {
  double n = sqrt(std::norm(v[0]) + std::norm(v[1]));
  v[0] /= n;
  v[1] /= n;
}

// exact U = exp(-i H dt), H = h.sigma with h = (lam, 0, eps)
Mat exactU(double t_new) {
  double lam = Lambda(t_new);
  double h = sqrt(Epsilon * Epsilon + lam * lam);
  double c = cos(h * dt), s = sin(h * dt) / h;
  const C i(0.0, 1.0);
  return {c - i * s * Epsilon, -i * s * lam, -i * s * lam, c + i * s * Epsilon};
}

// Rouchon-Ralph Kraus step for L = sqrt(Gamma) sigma_z (sigma_z^2 = 1):
// M = (1 - Gamma dt/2 + Gamma (dY^2 - dt)/2) I + sqrt(Gamma) dY sigma_z
double nonUnitary(Ket &v, double dW) { // returns the record dY
  double z = std::norm(v[0]) - std::norm(v[1]);
  double dY = 2.0 * sqrt(Gamma) * z * dt + dW;
  double scal = 1.0 - 0.5 * Gamma * dt + 0.5 * Gamma * (dY * dY - dt);
  v[0] = (scal + sqrt(Gamma) * dY) * v[0];
  v[1] = (scal - sqrt(Gamma) * dY) * v[1];
  normalise(v);
  return dY;
}

// Born-rule self-check (gate G1): H = 0, start sqrt(0.9)|up> + sqrt(0.1)|down>;
// 90% of trajectories must collapse to |up>.
int bornCheck() {
  std::mt19937 gen(1);
  const double Gb = 0.5, T = 20.0;
  std::normal_distribution<double> noise(0.0, sqrt(dt));
  int nup = 0, ntraj = 4000;
  for (int tr = 0; tr < ntraj; tr++) {
    Ket v = {sqrt(0.9), sqrt(0.1)};
    for (int k = 0; k < int(T / dt); k++) {
      double z = std::norm(v[0]) - std::norm(v[1]);
      double dY = 2.0 * sqrt(Gb) * z * dt + noise(gen);
      double scal = 1.0 - 0.5 * Gb * dt + 0.5 * Gb * (dY * dY - dt);
      v[0] = (scal + sqrt(Gb) * dY) * v[0];
      v[1] = (scal - sqrt(Gb) * dY) * v[1];
      normalise(v);
    }
    if (std::norm(v[0]) > 0.5) nup++;
  }
  double frac = double(nup) / ntraj;
  std::cout << "Born check: fraction collapsed to |up> = " << frac
            << "  (expected 0.900)" << std::endl;
  return fabs(frac - 0.9) < 0.02 ? 0 : 1;
}

int main(int argc, char **argv) {
  if (argc > 1 && !strcmp(argv[1], "--born")) return bornCheck();
  int Trajectories = argc > 1 ? atoi(argv[1]) : 300;
  std::cout.precision(16);
  std::cout.setf(std::ios::scientific);
  std::mt19937 generator(1);
  std::normal_distribution<double> Noise(0.0, sqrt(dt));

  double Wmean = 0.0, Qmean = 0.0, Umean = 0.0;
  for (int trajectory = 0; trajectory < Trajectories; trajectory++) {
    Ket v = {C(0.0), C(1.0)}; // ground state of eps sigma_z
    double t = 0.0, Wtot = 0.0, Qtot = 0.0, Utot = 0.0;
    for (int step = 0; step < N; step++) {
      double tn = t + dt;
      Mat Hold = Hamiltonian(t), Hnew = Hamiltonian(tn);
      double E0 = expval(v, Hold);
      double Work = expval(v, Hnew) - E0; // tr(rho0 dH)
      v = matvec(exactU(tn), v);           // unitary sub-step (exact)
      double E1 = expval(v, Hnew);
      nonUnitary(v, Noise(generator));    // measurement sub-step
      double E2 = expval(v, Hnew);
      double Heat = E2 - E1;
      double Energy = E2 - E0; // dU
      assert(fabs(Energy - Work - Heat) < 1e-12);
      Wtot += Work; Qtot += Heat; Utot += Energy;
      std::cout << t / Tau << "  " << Energy << "  " << Heat << "  " << Work
                << std::endl;
      t = tn;
    }
    Wmean += Wtot / Trajectories;
    Qmean += Qtot / Trajectories;
    Umean += Utot / Trajectories;
  }
  std::cerr << "mean totals over " << Trajectories << " trajectories:  W = "
            << Wmean << "  Q = " << Qmean << "  dU = " << Umean << std::endl;
  return 0;
}
