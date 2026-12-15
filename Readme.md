# Quantum Trajectories in C++

Quantum-trajectory simulation of a driven, continuously and weakly measured qubit, written to reproduce
**Alonso, Lutz & Romito, "Thermodynamics of weakly measured quantum systems", PRL 116, 080403 (2016)**
([arXiv:1508.00438](https://arxiv.org/abs/1508.00438)): $H_t = \epsilon\sigma_z + \lambda_t\sigma_x$,
$\lambda_t = g\,\mathrm{sech}(\nu(1 - t/\tau))$, with $\sigma_z$ monitored by a diffusive (homodyne/QPC-type) detector.

## 2026 revision: what changed and why

The 2017 code (and the BSc thesis built on it) had errors that make its results unreliable. This revision
finds each error, measures how large it is, and fixes it. Each fix is checked with a test that the old code fails.

| # | Problem in the 2017 code | Fix |
|---|---|---|
| 1 | **Born rule violated.** It integrated the *linear* SSE with plain $\mathcal N(0,dt)$ noise and then renormalised. That noise belongs to the reference measure, not to the physical measurement record. A $\sigma_z$ measurement on $\sqrt{0.9}\lvert\uparrow\rangle+\sqrt{0.1}\lvert\downarrow\rangle$ collapses to $\lvert\uparrow\rangle$ **57%** of the time instead of **90%**. | Rouchon–Ralph Kraus step driven by the physical record $dY = 2\sqrt\Gamma\langle\sigma_z\rangle dt + dW$, which is equivalent to the nonlinear (innovation) SSE. The collapse fraction is now **0.9005**. |
| 2 | **dt and Γ both 10× off.** ALR give every parameter in units of the time step ($\tau = 3000\,dt$, $\hbar/\epsilon = 1000\,dt$, $S_0/\Delta I^2 = 2.5\times10^5\,dt$). The old code used $\epsilon=1,\ \tau=3$ but $dt = 0.01$ (300 steps instead of 3000) and $\Gamma = 5\times10^{-3}$ instead of $5\times10^{-4}$. | $dt = 10^{-3}$, $\Gamma = 5\times10^{-4}$ (in $\epsilon = 1$ units), with $L=\sqrt\Gamma\sigma_z$ and dephasing rate $\Gamma_d = 2\Gamma = \Delta I^2/4S_0$. |
| 3 | The unitary sub-step was an Euler step with $H(t)$, and the root `NewImplementation.cpp` was a stale copy: no `dt` in `Unitary()`, and `Work` computed with the wrong state. | Exact $2\times2$ propagator $U = \cos(\lvert h\rvert dt) - i\sin(\lvert h\rvert dt)\,\hat h\cdot\vec\sigma$ with $H(t+dt)$ (the ALR ordering). |
| 4 | The first law held only to $O(dt^{3/2})$ per step. | $W = \mathrm{tr}(\rho_0\,dH)$, $Q = \mathrm{tr}(H_{t+dt}(\rho_2-\rho_1))$, so $dU - W - Q = 0$ to machine precision; the code `assert`s this every step. |
| 5 | The thesis says "Platen weak order 2.0 on the SME", but the code is Euler–Maruyama on the linear SSE, with a spurious $+\psi\,dt$ drift. That drift is what you get by reading the correct Itô equation as if it were Stratonovich. | Itô vs Stratonovich worked out explicitly (chapter 5 of the notes). The scheme now matches its description. |

The corrected program is [`Tests/Thermodynamics/NewImplementationFixed.cpp`](Tests/Thermodynamics/NewImplementationFixed.cpp).
It has no dependencies (plain `std::complex`, Armadillo is no longer needed). The old files are left untouched as a record.

### Why this is now the correct answer

The correctness claim rests on physics checks that the simulation must pass, each run as an automated test:

| Gate | Check | Result |
|---|---|---|
| G1 | Born rule, four independent schemes (record-driven linear SSE, nonlinear SSE, Rouchon–Ralph, Korotkov Bayes) | 0.901–0.902 (old scheme: 0.572) |
| G2 | $\langle\sigma_z\rangle$ is a martingale under pure $\sigma_z$ monitoring | conserved |
| G3 | The ensemble average of the trajectories equals the Lindblad master equation | agrees |
| G4 | First law $dU - W - Q$ per step | $< 10^{-13}$ |
| G5 | $\sum_m P_{mn} = 1$ | $< 10^{-12}$ |
| G6 | $\Gamma\to0$ recovers the exact unitary $P_{mn}$ | 0.742 / 0.124 |
| G7 | Unitary Jarzynski free energy | $\Delta F = -0.5203$ |
| G8 | Convergence in $dt$ | converged |

There are also 16 symbolic (SymPy) and Monte-Carlo checks of every Itô equation used, each compared against
its source in the literature (Jacobs–Steck, Rouchon–Ralph, Korotkov, Higham, Adler et al.).

The C++ program reproduces the Python reference. With $\epsilon = 1$ units, starting in the ground state:
total work **W = −4.2505** (C++, 2000 trajectories) vs **W = −4.2490 ± 0.0007** (Python, 4000 trajectories),
which is within statistical error. The C++ Born self-check gives 0.9005.

![Born rule / martingale test](python/figures/e1_martingale.png)

*Left: $\langle\sigma_z\rangle$ must stay at 0.8 under pure monitoring. The old scheme decays to 0, the correct ones do not.
Right: final states collapse 90/10 (correct) vs 50/50 (old).*

### What it tells us about the paper (and what is still open)

- **H1 (confirmed):** ALR's plotted $P_{mn}$ behave like $\sigma_z$-basis populations, not projections onto eigenstates of $H_\tau$.
  In the energy basis the survival probability at $\tau_1$ never drops below about 0.5 at any measurement strength.
  Only the $\sigma_z$ basis goes down to the 0.37 bar in the paper.
- **H2 (confirmed):** reproducing the "without feedback" bars takes a measurement **3000–6000× stronger** than the quoted
  $S_0/\Delta I^2$, and **no single Γ fits all three bars**. We report this as is rather than tuning it away.
- The TPM Jarzynski identity holds for *any* complete final basis, so agreeing with Jarzynski cannot tell the two readings apart.
- **Not done yet:** the feedback protocol (Fig. 3) and its variants, and a full reproduction of Figs. 1–3.

![Basis and strength scan](python/figures/e4_strength_scan.png)

## From the Python prototype to C++

The physics was first prototyped in Python/NumPy, pinned down with tests, and then ported to C++:

1. **Prototype** ([`python/qtraj/`](python/qtraj)). Vectorised over trajectories, with five interchangeable
   measurement steps in `schemes.py`. One of them, `linear_ostensible`, is the old buggy scheme, kept on purpose so
   the error can be reproduced. `trajectory.py` does the exact work/heat bookkeeping and splits $P_{mn}$ into
   work and heat parts in both bases.
2. **Gates** ([`python/tests/`](python/tests)). G1–G8 plus the equation checks, about 25 s with `pytest`.
3. **Port.** Only the chosen scheme moves to C++, one function per piece:

   | Python (`python/qtraj/`) | C++ (`NewImplementationFixed.cpp`) |
   |---|---|
   | `params.eps1_units()` | `Epsilon, G, Nu, Tau, dt, Gamma` constants |
   | `model.H`, `model.exact_U` | `Hamiltonian`, `exactU` |
   | `schemes.rouchon_kraus` | `nonUnitary` |
   | bookkeeping in `trajectory.run` | main loop with the first-law `assert` |
   | `tests/test_gates.py::test_g1_born` | `./fixed --born` |

4. **Cross-check.** The C++ totals are compared against the Python totals (above).

### Running it

```bash
# C++
cd Tests/Thermodynamics
g++ -std=c++17 -O2 NewImplementationFixed.cpp -o fixed
./fixed --born               # Born-rule self-check, expect 0.900
./fixed 300 > thermo.txt     # columns: t/tau  dU  Q  W  (per step); mean totals on stderr

# Python
cd python
python -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python -m pytest tests/                 # 24 checks
.venv/bin/python experiments/e1_martingale.py     # -> figures/e1_martingale.png
.venv/bin/python experiments/e4_strength_scan.py  # -> figures/e4_strength_scan.png
```

## Notes

[`docs/Foundations-of-Continuous-Quantum-Measurement.pdf`](docs/Foundations-of-Continuous-Quantum-Measurement.pdf) (43 pp.)
are self-contained lecture notes behind every equation in the code. The chapters cover the Born rule and density matrices,
Kraus operators from a meter model, the Lindblad equation, trajectories and the martingale proof of the Born rule
(including where the 2017 drift came from), Itô vs Stratonovich and numerical SDEs, and thermodynamics along a single
trajectory. Appendix A maps each equation to its literature source and to its machine check.
Paths such as `qtraj/` and `tests/` in the notes refer to `python/qtraj/` and `python/tests/` here.

---

## Original 2017 notes (kept for the record)
In the present repository I present an implementation of a quantum trajectory in the case of diffusive measurements.
The library used here are:
* ### **Complex** [Info](http://www.cplusplus.com/reference/complex/)
* ### **Armadillo** [Info](http://arma.sourceforge.net/)
* ### **Openmp** [Info](https://www.openmp.org/)
And the way of compiling is simply g++ -std=c++11 "Code.cpp" -larmadillo
To configure the GitHub i used the help of [Don't be afraid to commit](http://dont-be-afraid-to-commit.readthedocs.io/en/latest/git/commandlinegit.html)
To make this repository.

Here there is a todo list showng the general content of this repository:

- [X] Implement as constants the part of the operators such as the Pauli matrix operators (![equation](https://latex.codecogs.com/gif.latex?$\sigma_i$)) and the operators of the bath (![equation](https://latex.codecogs.com/gif.latex?J)) and (![equation](https://latex.codecogs.com/gif.latex?J^{\dag})).

- [X] Implement the functions of the problem such as the driving ![equation](https://latex.codecogs.com/gif.latex?\lambda(t)), the Hamiltonian, the Ket and Bra operators as well as the State function which returns the product of Ket and Bra to generate the density matrix ![equation](https://latex.codecogs.com/gif.latex?\rho(t)).

- [X] Implement the Stochastic  Euler method to solve the stochastic differential equation. 

- [X] Implement the noise with normal distribution with parameters given by ![equation](https://latex.codecogs.com/gif.latex?\mu=0) and ![equation](https://latex.codecogs.com/gif.latex?\sigma=\sqrt{dt}). [Generate Normal noise](https://en.wikipedia.org/wiki/Box%E2%80%93Muller_transform)

- [X] Make use of the Mersenne twister engine by Matsumoto and Nishimura to generate the numbers, it's useful due to its period. the way to use it is for the case of a uniform distribution
	* the way to use it is for the case of a uniform distribution is
	```c++
	seed=std::random_device{}(); //Here we define the time as the seed
	std::mt19937 generator(seed);
	std::uniform_int_distribution<int> distribution(-100,100);// this produce a uniform distribution between -100 and 100
	```
	* And for the case of a normal distribution
	```c++
	seed=1;
	Mu=0.0;
	Sigma=1.0;
	std::mt19937 generator(seed);
  	std::normal_distribution<double> Noise(Mu, Sigma);//set a normal distribution to call it we do Noise(generator)
	```
	* if we want to improve the generator to 64 bit all we need is to call it as "mt19937_64"
	```c++
	seed=std::random_device{}();
	std::mt19937_64 generator(seed);
	```

- [X] Implement the normalisation function to normalise at every step of the method.

	* Up to this point everything is implemented in the [code](Proofs/ProofThermo) called:
	``` c++
	Secondpart.cpp
	```
	And the way I am compiling until now is:
	``` c++
	g++-8 -std=c++11 Secondpart.cpp -fsanitize=address -fsanitize=leak -fvisibility=hidden -larmadillo
	```

- [X] Implement the code for a single trajectory in the range of ![equation](https://latex.codecogs.com/gif.latex?N=t_{max}/dt) with ![equation](https://latex.codecogs.com/gif.latex?t_{max}) the time of the experiment.

- [X] At the level of a single trajectory compute the coordinates ![equation](https://latex.codecogs.com/gif.latex?x(t),y(t),z(t)) of the block sphere as ![equation](https://latex.codecogs.com/gif.latex?\mathrm{tr}(\sigma_{i}\rho(t))).

- [X] For a single trajectory compute the thermodynamic quantities such as heat ![equation](https://latex.codecogs.com/gif.latex?\mathcal{Q}[\rho(t)]) and work ![equation](https://latex.codecogs.com/gif.latex?\mathcal{W}[\rho(t)]) at every time.

- [ ] Change the method to a method that makes the Unitary and non-unitary evolution of a state in order to calculate separate things like heat, work and energy.

- [X] Make a program that computes the averages of all computed quantities in the latter program over trajectories.:+1: :+1: :+1: :beers: :beer: :beer: :astonished:

- [ ] Generate correlated noise to change the unravelings.[General Theory](https://es.wikipedia.org/wiki/Distribuci%C3%B3n_normal_multivariante)
> To generate a multivariable normal distribution it is possible to take a random vector of independent variables ![equation](https://latex.codecogs.com/gif.latex?X_1,X_2\dots,X_n) with normal distribution ![equation](https://latex.codecogs.com/gif.latex?X_{j}\stackrel{d}{=}\mathcal{N}(\mu_{j},\sigma_{j}^{2})) for ![equation](https://latex.codecogs.com/gif.latex?j=1,\dots,n) and then consider the next linear combination ![equation](https://latex.codecogs.com/gif.latex?Y=\sum_{j=1}^{n}\alpha_{j}X_j) we get that the random variable ![equation](https://latex.codecogs.com/gif.latex?Y) has a multivariate normal distribution with parameters ![equation](https://latex.codecogs.com/gif.latex?\mu:=\sum_{j=1}^n\mu_j\alpha_j) and ![equation](https://latex.codecogs.com/gif.latex?\sigma^2:=\sum_{j=1}^n\sigma_j^2\alpha_j^2). This for the case of independent variables the general case is presented in the section 5 o this [Book](http://bdigital.unal.edu.co/48054/2/9587014499.PDF). Here there's a way to generate the correlated noise [Way to generate it](http://www.aishack.in/tutorials/generating-multivariate-gaussian-random/)

- [X] Change the implementation of the function Euler and the functions that evolve Unitarlily and Non-Unitarily.

- [ ] Implement the fact that the initial state must be an eigenvector of the hamiltonian at time ![equation](https://latex.codecogs.com/gif.latex?t).
> This is also necessary to compute the transition probability at every time ![equation](https://latex.codecogs.com/gif.latex?P_{m,n}(t)), here is necessary that ![equation](https://latex.codecogs.com/gif.latex?m,&space;n) are both eigenstates of the Hamiltonian.

- [ ] Implement a code that computes the transition probability ![equation](https://latex.codecogs.com/gif.latex?P_{m,n}(t)) and study the behaviour of this transition probability in function of time.  

[Help building the readme](https://help.github.com/articles/basic-writing-and-formatting-syntax/#using-emoji) :+1:

In The next section i present the content of every folder in this repository.
## Thermodynamics
To see details about this folder check [Content of the folder Thermodynamics](Tests/Thermodynamics/ReadmeThermo.md)
