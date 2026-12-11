# 02 Mathematical Foundations

## State vector and node‑major layout

The engine integrates systems of $N$ oscillators $k \in \{0,\dots,N-1\}$.  
Phase models evolve a single angle $\theta_k(t) \in [0,2\pi)$ per oscillator; amplitude, neuron, and chaotic models evolve $d=2$ or $d=3$ real state components.  
The complete state is stored as a **flat, node‑major vector** of length $N \times d$:

$$
\mathbf{x} = \big(x_{0,0},\dots,x_{0,d-1}, x_{1,0},\dots,x_{1,d-1},\;\dots,\; x_{N-1,0},\dots,x_{N-1,d-1}\big).
$$

- $d=1$ for Kuramoto, ALZ, Sakaguchi‑Kuramoto, Winfree, theta‑neuron.  
- $d=2$ for Stuart‑Landau, FitzHugh‑Nagumo, Van der Pol.  
- $d=3$ for Rossler, Lorenz.

The ODE right‑hand side function `rhs()` (legacy scalar) or `model_rhs()` (new model) receives this vector and returns the derivatives.

## General coupled‑ODE form

For each oscillator $k$:

$$
\frac{d\mathbf{x}_k}{dt} = \mathbf{f}_k\big(\mathbf{x}_k\big) + \underbrace{K_k \sum_{l \in \mathcal{N}_k} A_{kl}\; \mathbf{g}\big(\mathbf{x}_l,\mathbf{x}_k\big)}_{\text{coupling term}},
$$

where $\mathcal{N}_k$ is the set of neighbours of oscillator $k$, $A_{kl}$ is the edge weight (typically $1.0$), and $K_k$ is the coupling constant (alternating $(-1)^k K$ for Kuramoto/ALZ, uniform $K$ otherwise).  
The local dynamics $\mathbf{f}_k$ depend on the model (phase rotation, Stuart‑Landau complex amplitude, FHN relaxation, Rossler/Lorenz chaos).

## Adjacency and neighbour operator

The **neighbour set** $\mathcal{N}_k$ is determined by the topology flag:

| Topology | Neighbour set $\mathcal{N}_k$ | Weight $A_{kl}$ |
|---|---|---|
| `ring` (range $r$) | $\{(k+\delta)\bmod N \mid \delta\in[-r,r],\;\delta\neq0\}$ | $1.0$ for every link |
| `graph` (adjacency file) | nodes $l$ with $A_{kl}=1$ in the $N\times N$ binary matrix | $1.0$ per link |
| `ErdosRenyi` (`-Er p`) | each ordered pair $k\neq l$ included independently with probability $p$ | $1.0$ |
| `WattsStrogatz` (`-Ws k p`) | start from $k$‑nearest‑neighbor ring ($k$ even), then rewire each edge with probability $p$; undirected → both directions added | $1.0$ |
| `BarabasiAlbert` (`-Ba m`) | seed with complete graph of $m_0=\max(2,m)$ nodes; add $N-m$ nodes each attaching $m$ edges via preferential attachment; undirected → both directions added | $1.0$ |
| `RingRewire` (`-Gr λ`) | start from the $-r$ nearest‑neighbor ring; rewire each edge with probability $\lambda$; edge count $N\cdot r$ conserved | $1.0$ |

The **coupling gating** for independent control units is applied in `neighbor_allowed()` (`src/solver.cpp:33‑46`). The four modes affect which neighbours contribute to the sum:

- `none`: always allowed.
- `influential`: allowed only if node $k$ is **not** a CU.
- `absorbant‑controls`: allowed only if neighbour $l$ **is** a CU.
- `absorbant‑others`: allowed only if neighbour $l$ is **not** a CU.

## Order parameter (Kuramoto‑type synchronisation)

For phase models, the complex order parameter is

$$
r(t)\,e^{i\psi(t)} = \frac{1}{N}\sum_{k=0}^{N-1} e^{i\theta_k(t)}.
$$

- $r\in[0,1]$ measures the degree of synchrony ($r\approx1$ → full synchrony).  
- $\psi$ is the average phase.  

For the ALZ model the order parameter uses cosine driving:

$$
r(t)\,e^{i\psi(t)} = \frac{1}{N}\sum_{k=0}^{N-1} e^{i\theta_k(t)} \quad\text{but the coupling term is } \cos(\theta_l).
$$

## Binarization and the `comparative` function

At each timestep the spatial mean is

$$
\langle A \rangle = \frac{1}{N'}\sum_{k\notin\text{CUs (if exclusive)}} A_k,
$$

where $N' = N$ (or $N-n_c$ if `exclusive`).  
Node $k$ becomes `1` if $A_k \ge \langle A \rangle - 10^{-6}$, otherwise `0`.  

The helper `comparative(value, pattern)` (`src/analysis.cpp:16‑21`) returns:

- `0` if $|value - pattern| < 10^{-6}$ (tie rounds to `1`),  
- `+1` if $value > pattern$,  
- `-1$ if $value < pattern$.

This $-10^{-6}$ tolerance ensures ties at exactly the mean are classified as `1`, matching legacy behaviour.

## GSL RKF45 adaptive integration

The engine uses `gsl_odeiv2_step_rkf45` with:

- Absolute tolerance `absTol = 1e‑6` (configurable via `--tol`).
- Initial step `hstart = 1e‑6`.
- Loop over `timeSteps = T / \Delta t` steps, calling the model RHS each step.
- The driver `gsl_odeiv2_driver_alloc_y_new` adapts the step size to keep the estimated error below `absTol`.

## Reproducibility and RNG

- A **nonzero** `--seed` (`-S`) seeds `std::mt19937_64` deterministically; seed `0` uses `std::time(nullptr)` + `random_device` (legacy, non‑reproducible).
- All random graph generators (`-Er`, `-Ws`, `-Ba`, `-Gr`) use the same RNG and seed, guaranteeing deterministic outputs for fixed seed.
- The `--param-file` route loads heterogeneous $W_k,\Gamma_k,K_k,\theta_k(0)$ from a text file; the RNG state is *not* saved by default; use cumulative wrappers (`*_control_units_cumulative`) together with `-i file -f starting.txt -u file -v control_units.txt` to replay exact initial conditions across parameter sweeps.

## Numerical quirks preserved for legacy fidelity

- **Integer‑accumulator mean** in `bit_flip`: `int suma` / $N$ (lossy but preserved exactly).
- **Unwrapped neighbour indexing** in control units: `IsInList(l-N)` on the unwrapped ring index $k+\delta$, not the modular label $(k+\delta)\bmod N$.
- **Positional binarization** for legacy `alz` / `closed_kuramoto`: $\arcsin(\sin(\theta_k))$ instead of raw $\theta_k$.
- **Transposed boundary memory**: the original `solverK` allocated `TimeSteps` rows but indexed up to `TimeSteps` inclusive; `nco` allocates $TimeSteps+1$ elements while preserving output format.

## References & further reading

- Acebrón, E. et al. *The Kuramoto model: A simple paradigm for synchronization phenomena*. Rev. Mod. Phys. 77, 137 (2005).
- Watanabe, S. & Sasai, Y. *Self‑consistent field approach to the Kuramoto model with complex coupling*. Phys. Rev. E 81, 036213 (2010).
- Watts, D. J. & Strogatz, S. H. *Collective dynamics of 'small‑world' networks*. Nature 393, 440–442 (1998).
- Barabási, A. L. & Albert, R. *Emergence of scaling in random networks*. Science 286, 509–512 (1999).
- Ott, E. & Antonsen, T. M. *Low dimensionality of chaotic dynamics in systems of globally coupled phase oscillators*. Chaos 18, 037113 (2008).
- Krischer, K. & Pérez‑Marcus, M. *The Adler‑Alonso‑Zanette model*. arXiv:nlin/0403027.