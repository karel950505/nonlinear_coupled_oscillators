# Nonlinear Coupled Oscillators (`nco`)

A modernized, high-performance, and mathematically verified C++17 simulation framework for studying collective dynamics, chimera states, synchronization, and Lempel-Ziv complexity in nonlinearly coupled oscillator systems.

This library replaces and unifies the legacy master's thesis research code (`original_implementations/`) into a single, cohesive engine (`nco`) while providing drop-in compatibility executables that maintain 100% bit-for-bit numerical parity with existing scripts and downstream analysis pipelines.

---

## Table of Contents

1. [Physical Models & Governing Equations](#physical-models--governing-equations)
   - [Adler-Kuramoto Model](#adler-kuramoto-model)
   - [Adler-Alonso-Zanette (ALZ) Model](#adler-alonso-zanette-alz-model)
   - [Additional Classical Models](#additional-classical-models)
     - [Sakaguchi-Kuramoto Model](#sakaguchi-kuramoto-model)
     - [Winfree Model](#winfree-model)
     - [Theta-Neuron Model](#theta-neuron-model)
     - [Stuart-Landau Model](#stuart-landau-model)
     - [FitzHugh-Nagumo Model](#fitzhugh-nagumo-model)
     - [Van der Pol Model](#van-der-pol-model)
     - [Rossler Model](#rossler-model)
     - [Lorenz Model](#lorenz-model)
   - [Topologies: Ring vs. Graph](#topologies-ring-vs-graph)
   - [Independent Control Units](#independent-control-units)
   - [Perturbation & Bit-Flip Protocol](#perturbation--bit-flip-protocol)
2. [Building & Prerequisites](#building--prerequisites)
   - [Prerequisites](#prerequisites)
   - [Compilation](#compilation)
   - [Running the Test Suite](#running-the-test-suite)
3. [Unified CLI Manual (`nco`)](#unified-cli-manual-nco)
   - [Quick Start](#quick-start)
   - [Complete CLI Options](#complete-cli-options)
   - [Practical Recipes](#practical-recipes)
4. [Legacy Drop-in Wrappers](#legacy-drop-in-wrappers)
   - [Wrapper Mapping Table](#wrapper-mapping-table)
   - [CLI Families](#cli-families)
5. [Data Formats & Filename Layouts](#data-formats--filename-layouts)
   - [Input File Formats](#input-file-formats)
   - [Output Filename Conventions](#output-filename-conventions)
   - [Matrix Orientations & Binarization](#matrix-orientations--binarization)
6. [Historical Fidelity & Numerical Quirks](#historical-fidelity--numerical-quirks)
7. [Downstream Analysis Workflows](#downstream-analysis-workflows)
8. [Code Structure & Dependencies](#code-structure--dependencies)
9. [Flag & Case Reference](#flag--case-reference)
10. [Citation & License](#citation--license)

---

## Physical Models & Governing Equations

The engine integrates systems of $N$ coupled oscillators $k \in \{0, \dots, N-1\}$ using the adaptive Runge-Kutta-Fehlberg 4(5) solver (`gsl_odeiv2_step_rkf45`) provided by the GNU Scientific Library (GSL). Phase models evolve a single angle $\theta_k(t) \in [0, 2\pi)$ per oscillator; amplitude, neuron, and chaotic models evolve $d=2$ or $d=3$ real state components. The complete state is stored as a flat, node-major vector of length $N \times d$.

### Adler-Kuramoto Model

$$\frac{d\theta_k}{dt} = W_k + \Gamma_k \cos(\theta_k) + K_k \sum_{l \in \mathcal{N}_k} A_{kl} \sin(\theta_l - \theta_k)$$

- $W_k$: Natural frequency parameter of oscillator $k$.
- $\Gamma_k$: Self-feedback strength parameter.
- $K_k$: Coupling interaction constant. By default, the sign alternates with oscillator index: $K_k = (-1)^k K$.
- $\mathcal{N}_k$: Set of neighbours connected to oscillator $k$.
- $A_{kl}$: Weight of the edge from node $l$ to node $k$.

### Adler-Alonso-Zanette (ALZ) Model

$$\frac{d\theta_k}{dt} = W_k + \Gamma_k \cos(\theta_k) + K_k \sum_{l \in \mathcal{N}_k} A_{kl} \cos(\theta_l)$$

In contrast to Kuramoto coupling which depends on phase differences $\sin(\theta_l - \theta_k)$, the ALZ model features mean-field cosine driving $\cos(\theta_l)$.

### Additional Classical Models

All additional models use the same ring/graph topology, control-unit gating, output layout, binarization, seeding, and perturbation workflow as Kuramoto/ALZ. Multi-dimensional models use a flat, node-major state vector of length $N \times d$.

| Model (`-M`) | State | Default observable |
|---|---|---|
| `sakaguchi-kuramoto` / `sk` | 1 phase | `phase` |
| `winfree` | 1 phase | `phase` |
| `theta-neuron` / `theta` / `qif` | 1 phase | `phase` |
| `stuart-landau` / `sl` | 2 real | `amplitude` |
| `fitzhugh-nagumo` / `fhn` | 2 real | `v` |
| `van-der-pol` / `vdp` | 2 real | `x` |
| `rossler` | 3 real | `x` |
| `lorenz` | 3 real | `x` |

Common conventions:

- For these models $K_k = K$ for every node. The alternating sign $K_k=(-1)^kK$ is used only by Kuramoto and ALZ.
- $\Gamma$ is valid only for Kuramoto, ALZ, and Sakaguchi-Kuramoto. A nonzero `-g` is rejected for the other models.
- `-w / --W` supplies $W_k$ for Sakaguchi-Kuramoto, Winfree, Stuart-Landau, and $\eta_k$ for the theta neuron. It is ignored by FitzHugh-Nagumo, Van der Pol, Rossler, and Lorenz.
- $\mathcal{N}_k$ and $A_{kl}$ are the same active-neighbour set and edge weights described under [Topologies](#topologies-ring-vs-graph) and [Independent Control Units](#independent-control-units).
- `--model-param key=value` accepts the same keys as the dedicated flags listed below.

#### Sakaguchi-Kuramoto Model

$$\frac{d\theta_k}{dt} = W_k + \Gamma_k\cos(\theta_k) + K\sum_{l\in\mathcal{N}_k} A_{kl}\sin(\theta_l-\theta_k-\alpha)$$

- $\alpha$ is the phase lag (`--phase-lag`, default `0`).
- `-w` sets the natural frequency $W_k$; `-g` sets the self-feedback $\Gamma_k$; `-k` sets the uniform coupling $K$.
- Valid observables: `phase`, `sin`, `cos`. Default: `phase`.

#### Winfree Model

$$\frac{d\theta_k}{dt} = W_k + \frac{K}{N}\left[\sum_{l\in\mathcal{N}_k} A_{kl}\left(1+\cos\theta_l\right)\right]\left(-\sin\theta_k\right)$$

- `-w` sets the natural frequency $W_k$; `-k` sets the pulse coupling $K$.
- The neighbour pulse is $1+\cos\theta_l$, while the response function is $-\sin\theta_k$.
- Valid observables: `phase`, `sin`, `cos`. Default: `phase`.

#### Theta-Neuron Model

$$\frac{d\theta_k}{dt} = 1-\cos\theta_k + \left(1+\cos\theta_k\right)\left[\eta_k + K\sum_{l\in\mathcal{N}_k} A_{kl}P_n(\theta_l)\right]$$

$$P_n(\theta)=a_n(1-\cos\theta)^n,\qquad a_n=\frac{2^n(n!)^2}{(2n)!}$$

- $\eta_k$ is the excitability and is supplied by `-w` (`--theta-eta` is an alias for setting it).
- $n$ is the integer pulse power (`--theta-pulse-power`, default `2`, valid range `1..20`). The default normalization is $a_2=2/3$.
- Valid observables: `phase`, `sin`, `cos`. Default: `phase`.

#### Stuart-Landau Model

Writing $z_k=x_k+iy_k$, $r_k^2=x_k^2+y_k^2$, and $\omega_k=W_k$:

$$\frac{dz_k}{dt} = \left(\mu+i\omega_k\right)z_k - |z_k|^2z_k + K\sum_{l\in\mathcal{N}_k} A_{kl}\left(z_l-z_k\right)$$

Equivalently:

$$\dot x_k = \mu x_k-\omega_k y_k-r_k^2x_k+K\sum_l A_{kl}(x_l-x_k)$$
$$\dot y_k = \omega_k x_k+\mu y_k-r_k^2y_k+K\sum_l A_{kl}(y_l-y_k)$$

- $\mu$ is the bifurcation parameter (`--mu`, default `1`, must be non-negative); `-w` sets $\omega_k$; `-k` sets the diffusive coupling $K$.
- Valid observables: `phase` ($\operatorname{atan2}(y_k,x_k)$), `sin`, `cos`, `real`/`re` ($x_k$), `imag`/`im` ($y_k$), `amplitude` ($\sqrt{x_k^2+y_k^2}$). Default: `amplitude`.

#### FitzHugh-Nagumo Model

$$\dot v_k = v_k-\frac{v_k^3}{3}-w_k+I+K\sum_{l\in\mathcal{N}_k}A_{kl}(v_l-v_k)$$
$$\dot w_k = \epsilon\left(v_k+a-bw_k\right)$$

- $\epsilon$ (`--fhn-epsilon`, default `0.08`, must be positive) is the recovery time-scale; $a$ (`--fhn-a`, default `0.7`), $b$ (`--fhn-b`, default `0.8`), and $I$ (`--fhn-current`, default `0.5`) are the standard model parameters.
- Coupling is diffusive on $v_k$ only; `-k` sets $K$. `-w` is ignored.
- Valid observables: `v` (membrane variable) and `w`/`recovery`. Default: `v`.

#### Van der Pol Model

$$\dot x_k = y_k$$
$$\dot y_k = \mu\left(1-x_k^2\right)y_k-x_k+K\sum_{l\in\mathcal{N}_k}A_{kl}(x_l-x_k)$$

- $\mu$ (`--vdp-mu`, default `1`) is the nonlinear damping; `-k` sets the diffusive coupling $K$ on $x_k$. `-w` is ignored.
- Valid observables: `x`, `y`. Default: `x`.

#### Rossler Model

$$\dot x_k = -y_k-z_k+K\sum_{l\in\mathcal{N}_k}A_{kl}(x_l-x_k)$$
$$\dot y_k = x_k+ay_k$$
$$\dot z_k = b+z_k\left(x_k-c\right)$$

- $a$ (`--rossler-a`, default `0.2`), $b$ (`--rossler-b`, default `0.2`), and $c$ (`--rossler-c`, default `5.7`) are the Rossler parameters.
- Coupling is diffusive on $x_k$ only; `-k` sets $K$. `-w` is ignored. The default parameters produce chaotic single-oscillator dynamics.
- Valid observables: `x`, `y`, `z`. Default: `x`.

#### Lorenz Model

$$\dot x_k = \sigma\left(y_k-x_k\right)+K\sum_{l\in\mathcal{N}_k}A_{kl}(x_l-x_k)$$
$$\dot y_k = x_k\left(\rho-z_k\right)-y_k$$
$$\dot z_k = x_ky_k-\beta z_k$$

- $\sigma$ (`--lorenz-sigma`, default `10`), $\rho$ (`--lorenz-rho`, default `28`), and $\beta$ (`--lorenz-beta`, default `8/3`) are the Lorenz parameters.
- Coupling is diffusive on $x_k$ only; `-k` sets $K$. `-w` is ignored. The default parameters produce chaotic single-oscillator dynamics.
- Valid observables: `x`, `y`, `z`. Default: `x`.

Model-specific flags:

| Flag | Model | Default |
|---|---|---|
| `--phase-lag` | Sakaguchi-Kuramoto | 0 |
| `--theta-eta` | Theta neuron | 0 |
| `--theta-pulse-power` | Theta neuron | 2 |
| `--mu` | Stuart-Landau | 1 |
| `--fhn-epsilon`, `--fhn-a`, `--fhn-b`, `--fhn-current` | FitzHugh-Nagumo | 0.08, 0.7, 0.8, 0.5 |
| `--vdp-mu` | Van der Pol | 1 |
| `--rossler-a`, `--rossler-b`, `--rossler-c` | Rossler | 0.2, 0.2, 5.7 |
| `--lorenz-sigma`, `--lorenz-rho`, `--lorenz-beta` | Lorenz | 10, 28, 8/3 |

Generic override keys are `alpha`, `pulse`/`pulse-power`, `mu`, `epsilon`, `a`, `b`, `I`/`current`, `c`, `sigma`, `rho`, and `beta`, as appropriate for the selected model. New-model output files include the model name and active parameters, e.g. `x_model=rossler_N=4_T=1_deltaT=0.050000_range=1_a=0.200000_b=0.200000_c=5.700000.dat`. Legacy Kuramoto/ALZ filenames are unchanged.

### Topologies: Ring vs. Graph

1. **1D Periodic Ring (`--topology ring`)**:
Oscillators are arranged on a regular periodic 1D lattice of size $N$. Oscillator $k$ couples to all neighbours within a symmetric range $r \ge 1$:
$$\mathcal{N}_k = \{(k + \delta) \pmod N \mid \delta \in [-r, r], \delta \neq 0\}$$
Each edge has unit weight $A_{kl} = 1.0$.

2. **Complex Network / Graph (`--topology graph`)**:
Connectivity is defined by an explicit adjacency matrix loaded via `-A / --adjacency`. For modern graph solvers, each row is a sequence of `0` and `1` characters representing directed/undirected links. For legacy `kuramoto_random_graph`, arbitrary floating-point weights $A_{kl}$ are supported.

3. **Built-in random graph generation**:
The unified CLI supports three random graph generators (implies `-Z graph`, incompatible with `-A`):
* **`-Er p`** — Erdős-Rényi directed graph $G(N,p)$: each ordered pair $k \neq l$ is connected independently with probability $p \in [0,1]$. No self-loops.
* **`-Ws k p`** — Watts-Strogatz small-world: start from a $k$-nearest-neighbor ring ($k$ even, $k < N$), then rewire each edge with probability $p$. Undirected; both adjacency directions are added. $k > 0$ even and $k < N$; $0 \le p \le 1$.
* **`-Ba m`** — Barabási-Albert scale-free: seed with a complete graph of $m_0 = \max(2,m)$ nodes, then add $N-m$ nodes each attaching $m$ edges via preferential attachment. Undirected; both directions added. $1 \le m < N$.

All three use a dedicated $std::mt19937_64$ RNG seeded from `--seed` ($0$ uses clock + `random_device$); results are deterministic for fixed seed. The coupling range `-r` is automatically set to $1$ for generated graphs.

### Independent Control Units

A subset of $n_c$ oscillators can be designated as **independent control units** (pinned nodes):

- **`influential`**: Control units exert coupling onto the network, but only non-control units receive coupling:
  $$\frac{d\theta_k}{dt} = W_k + \Gamma_k \cos(\theta_k) + \begin{cases} K_k \sum_l A_{kl} \mathcal{F}(\theta_k, \theta_l) & \text{if } k \notin \mathcal{CU} \\ 0 & \text{if } k \in \mathcal{CU} \end{cases}$$
- **`absorbant-controls`** (Adler-Kuramoto Absorbant): Oscillators only receive coupling from neighbours that are control units:
  $$\mathcal{N}_k^{\text{active}} = \{l \in \mathcal{N}_k \mid l \in \mathcal{CU}\}$$
- **`absorbant-others`** (ALZ Absorbant): Oscillators only receive coupling from neighbours that are *not* control units:
  $$\mathcal{N}_k^{\text{active}} = \{l \in \mathcal{N}_k \mid l \notin \mathcal{CU}\}$$
- **`exclusive` (`-e True`)**: Excludes control unit oscillators from the output files and from the spatial mean calculation during binarization.

The same `neighbor_allowed()` gating applies to every model. The phase equation above illustrates the rule; for multi-dimensional models only the coupling term of the relevant state component is gated, while the local dynamics remain unchanged.

### Perturbation & Bit-Flip Protocol

When perturbation testing is enabled (`-s / --perturb True`), the engine solves the unperturbed system, perturbs oscillator $k_{\text{pert}} = \lfloor N/2 \rfloor$, and integrates the perturbed trajectory to output matching `pert_*` files for sensitivity and complexity comparison.

For Kuramoto and ALZ, the perturbation is the legacy activity-based bit flip:
$$\theta_{k_{\text{pert}}}^{\text{pert}} = \begin{cases} \arcsin(0) & \text{if } \sin(\theta_{k_{\text{pert}}}) \ge \frac{1}{N}\sum_j \sin(\theta_j) \\ \arcsin(1) & \text{otherwise} \end{cases}$$

For all additional models, the selected observable is evaluated at every node and the component backing that observable at node $N/2$ is set to the spatial minimum when the node is at or above the spatial mean, otherwise to the spatial maximum. See §9.7 for the exact component mapping.

---

## Building & Prerequisites

### Prerequisites

- **C++ Compiler**: GCC $\ge 9.0$ or Clang $\ge 10.0$ supporting C++17.
- **Build System**: CMake $\ge 3.16$.
- **Libraries**: GNU Scientific Library (GSL) development headers (`libgsl-dev` / `gsl-devel`).
- **Python**: Python $\ge 3.8$ (required for running golden regression tests).

On Ubuntu / Debian:
```bash
sudo apt update
sudo apt install -y build-essential cmake libgsl-dev python3
```

### Compilation

```bash
# Clone or navigate to the repository
cd nonlinear_coupled_oscillators

# Configure out-of-source build
cmake -B build -DCMAKE_BUILD_TYPE=Release -DNCO_BUILD_TESTS=ON

# Compile with all CPU cores
cmake --build build -j
```

Compiled artifacts generated in `build/`:
- `nco`: The unified simulator executable.
- `libnco_core.a`: Reusable static library containing all physics and solver modules.
- `11 legacy wrappers`: Compatibility executables matching legacy research names.
- `8 model wrappers`: Flag-style presets for the additional classical models.
- `nco_unit_tests`: Unit test runner.

### Running the Test Suite

```bash
ctest --test-dir build --output-on-failure
```

The test suite runs:
- `unit_tests`: Validates mathematical helpers, filenames, graph construction, bit-flip arithmetic, parsers, model RHS/observables, and validation.
- `golden_*`: 22 end-to-end integration tests. Legacy cases are bit-exact; chaotic cases use a tight relative/absolute tolerance.

---

## Unified CLI Manual (`nco`)

Running `./build/nco` without arguments or with `-h / --help` displays the full usage manual.

### Quick Start

```bash
# Run a 500-oscillator Kuramoto ring simulation for T=1000 timesteps
./build/nco -M kuramoto -Z ring -N 500 -T 1000 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -p ./out/
```

### Complete CLI Options

| Option | Long Option | Type | Default | Description |
| :--- | :--- | :--- | :--- | :--- |
| **Model & Topology** | | | | |
| `-M` | `--model` | string | `kuramoto` | Oscillator model: `kuramoto`, `alz`, `sakaguchi-kuramoto`/`sk`, `winfree`, `theta-neuron`/`theta`/`qif`, `stuart-landau`/`sl`, `fitzhugh-nagumo`/`fhn`, `van-der-pol`/`vdp`, `rossler`, or `lorenz`. |
| `-Z` | `--topology` | string | `ring` | Interaction topology: `ring` or `graph`. |
| `-A` | `--adjacency` | path | `""` | Adjacency matrix file ($N$ rows of binary digits; required unless a random graph generator is selected). |
| `-Er` | | double | `0.0` | Erdős-Rényi directed graph probability $p \in [0,1]$ (implies `-Z graph`, incompatible with `-A`). |
| `-Ws` | | int,double | $k$ even, $0 < k < N$; $p \in [0,1]$ | Watts-Strogatz small-world (implies `-Z graph`, incompatible with `-A`). |
| `-Ba` | | int | $1 \le m < N` | Barabási-Albert scale-free (implies `-Z graph`, incompatible with `-A`). |
| **Integration Parameters** | | | | |
| `-N` | `--oscillators` | int | required | Total number of oscillators ($N > 0$). |
| `-T` | `--time` | int | required | Total simulation time ($T > 0$). |
| `-d` | `--delta` | double | required | Timestep $\Delta t$ ($steps = T / \Delta t$). |
| `-r` | `--range` | int | required | Nearest-neighbour coupling range ($r \neq 0$). |
| `-w` | `--W` | double | `0.0` | Natural frequency/drive $W$; for the theta neuron this is the excitability $\eta$. Ignored by FitzHugh-Nagumo, Van der Pol, Rossler, and Lorenz. |
| `-g` | `--gamma` | double | `0.0` | Self-feedback parameter $\Gamma$; valid only for Kuramoto, ALZ, and Sakaguchi-Kuramoto. |
| `-k` | `--K` | double | `0.0` | Coupling constant $K$. Alternates as $(-1)^k K$ for Kuramoto/ALZ; uniform for all other models. |
| | `--tol` | double | `1e-6` | GSL adaptive RKF45 absolute tolerance. |
| | `--param-file` | path | `""` | Legacy parameter file containing heterogeneous $W_k, \Gamma_k, K_k, \theta_k(0)$. |
| **Observables & Formatting** | | | | |
| `-p` | `--path` | path | `./` | Directory where output files are written. |
| `-a` | `--activity` | string | model-specific | Observable: phase models `phase`/`sin`/`cos`; Stuart-Landau adds `amplitude`/`real`/`imag`; FitzHugh-Nagumo `v`/`w`; Van der Pol `x`/`y`; Rossler/Lorenz `x`/`y`/`z`. |
| `-b` | `--binarize` | bool | `False` | Binarize values against spatial mean: $1$ if $A_k \ge \langle A \rangle$, else $0$. |
| `-t` | `--transposed` | tristate | `False` | Transpose layout: `False` (standard), `True` (both), `Only` (only transposed). |
| `-x` | `--transient` | int | `0` | Number of initial timesteps dropped from transposed files. |
| `-s` | `--perturb` | bool | `False` | Run single-site perturbation test and write matching `pert_*` files. |
| **Control Units** | | | | |
| `-c` | `--control-units` | int | `0` | Number of independent control units $n_c$. |
| `-m` | `--control-mode` | string | `none` | `none`, `influential`, `absorbant-controls`, or `absorbant-others`. |
| `-e` | `--exclusive` | bool | `False` | Exclude control units from outputs and binarization averages. |
| `-u` | `--cu-source` | string | `random` | Selection source: `random` or `file`. |
| `-v` | `--cu-file` | path | `""` | Path to control unit indices file. |
| **Initial Conditions & Seeding** | | | | |
| `-i` | `--ic-source` | string | `random` | Initial-state source: `random` or `file`. |
| `-f` | `--ic-file` | path | `""` | Initial-state file with $N \times d$ node-major floats. |
| `-S` | `--seed` | uint64 | `0` | Deterministic RNG seed ($0 = \text{system clock}$). |
| **Model Parameters** | | | | |
| | `--phase-lag` | double | `0` | Sakaguchi-Kuramoto phase lag. |
| | `--theta-eta` | double | `0` | Theta-neuron excitability (alias for setting `-w`). |
| | `--theta-pulse-power` | double | `2` | Theta-neuron pulse power, integer `1..20`. |
| | `--mu` | double | `1` | Stuart-Landau bifurcation parameter. |
| | `--fhn-epsilon`, `--fhn-a`, `--fhn-b`, `--fhn-current` | double | `0.08`, `0.7`, `0.8`, `0.5` | FitzHugh-Nagumo parameters. |
| | `--vdp-mu` | double | `1` | Van der Pol damping. |
| | `--rossler-a`, `--rossler-b`, `--rossler-c` | double | `0.2`, `0.2`, `5.7` | Rossler parameters. |
| | `--lorenz-sigma`, `--lorenz-rho`, `--lorenz-beta` | double | `10`, `28`, `8/3` | Lorenz parameters. |
| | `--model-param` | key=value | `""` | Generic model-parameter override; repeatable. |
| **Informational** | | | | |
| `-h` | `--help` | flag | | Display full help manual and exit ($0$). |
| `-V` | `--version` | flag | | Display program version and exit ($0$). |

### Practical Recipes

#### 1. Generate Binarized Space-Time Matrices for Lempel-Ziv Analysis
```bash
./build/nco -M alz -Z ring -N 200 -T 500 -d 0.1 -r 2 \
    -w 0.4 -g 0.3 -k 0.6 \
    -a sin -b True -t Only -x 100 \
    -p ./results/
```
Produces `transposed_binarized_activity_sin_...dat` ready for `LempelZiv`.

#### 2. Network Simulation with Perturbation Testing
```bash
./build/nco -M kuramoto -Z graph -A ./graphs/watts_strogatz_N100.dat \
    -N 100 -T 300 -d 0.05 \
    -w 1.0 -g 0.5 -k 0.8 \
    -a sin -b True -s True \
    -p ./results/
```
Produces both `binarized_activity_sin_...` and `pert_binarized_activity_sin_...`.

#### 3. Deterministic Pinned Control Units Run
```bash
./build/nco -M kuramoto -Z ring -N 300 -T 400 -d 0.1 -r 2 \
    -w 1.5 -g 1.0 -k 0.8 \
    -c 5 -m influential -e True -b True \
    -S 424242 \
    -p ./results/
```

#### 4. Chaotic 3D Oscillator Run
```bash
./build/nco -M rossler -Z ring -N 20 -T 20 -d 0.01 -r 1 \
    -k 0.1 -a x \
    -S 424242 \
    -p ./results/
```
The same run can use the preset wrapper: `./build/rossler -Z ring -N 20 -T 20 -d 0.01 -r 1 -k 0.1 -a x -S 424242 -p ./results/`. Use a smaller timestep for Rossler/Lorenz than for phase models; chaotic trajectories are sensitive to the integrator and initial state.

#### 5. Generated Random Graph
```bash
./build/nco -M kuramoto -Er 0.3 -N 50 -T 1 -d 0.1 -S 12345 -p ./results/
```
Produces `activity_phase_W=0.000000_Gamma=0.000000_K=0.000000_N=50_T=1_deltaT=0.100000_range=1_er=0.300000.dat` (deterministic for the given seed). The `-Er` flag implies `-Z graph`; `-A` is not needed. Same pattern works for `-Ws 4 0.3` and `-Ba 3`.

```bash
./build/nco -M rossler -Er 0.3 -N 4 -T 1 -d 0.05 -k 0.1 -a x -S 12345 -p ./results/
```
Works with all 10 models; the generator suffix `_er=0.300000` appears in output filenames.
```

---

## Legacy Drop-in Wrappers

For complete backward compatibility with existing SLURM, bash, and Wolfram/Mathematica scripts, 11 dedicated wrapper executables are built alongside `nco`.

### Wrapper Mapping Table

| Legacy Script / Binary | New Wrapper Executable | CLI Style | Default Activity |
| :--- | :--- | :--- | :--- |
| `alz` | `alz` | Positional | User-specified |
| `closed_kuramoto` | `closed_kuramoto` | Positional | User-specified |
| `kuramoto_random_graph` | `kuramoto_random_graph` | Positional | `sin` |
| `alz_no_input_needed` | `alz_no_input_needed` | Flags (`getopt`) | `phase` |
| `closed_kuramoto_no_input_needed` | `closed_kuramoto_no_input_needed` | Flags (`getopt`) | `phase` |
| `alz_graph` | `alz_graph` | Flags (`getopt`) | `sin` |
| `closed_kuramoto_graph` | `closed_kuramoto_graph` | Flags (`getopt`) | `sin` |
| `alz_control_units` | `alz_control_units` | Flags (`getopt`) | `phase` |
| `closed_kuramoto_control_units` | `closed_kuramoto_control_units` | Flags (`getopt`) | `phase` |
| `alz_control_units_cumulative` | `alz_control_units_cumulative` | Flags (`getopt`) | `phase` |
| `closed_kuramoto_control_units_cumulative` | `closed_kuramoto_control_units_cumulative` | Flags (`getopt`) | `phase` |

The eight new classical models also have flag-style wrapper presets:

| Wrapper | Model | Default observable |
|---|---|---|
| `sakaguchi_kuramoto` | `sakaguchi-kuramoto` | `phase` |
| `winfree` | `winfree` | `phase` |
| `theta_neuron` | `theta-neuron` | `phase` |
| `stuart_landau` | `stuart-landau` | `amplitude` |
| `fitzhugh_nagumo` | `fitzhugh-nagumo` | `v` |
| `van_der_pol` | `van-der-pol` | `x` |
| `rossler` | `rossler` | `x` |
| `lorenz` | `lorenz` | `x` |

These wrappers accept the full modern flag set, including `-Z ring|graph`, `-A`, `-c`, `-m`, `-e`, `-s`, `-i`, `-f`, `-u`, `-v`, `-p`, and `-S`. They are presets over the unified CLI, so model-specific flags such as `--phase-lag` and `--fhn-current` also work.

### CLI Families

#### Family 1: Modern Flag Wrappers (`*_no_input_needed`, `*_graph`, `*_control_units`)
Invoked with flags:
```bash
./build/closed_kuramoto_no_input_needed \
    -N 500 -T 1000 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 \
    -p ./out/ -a sin -b True -t True -s True -x 50
```
- Network wrappers add mandatory `-A <adjacency_file>`.
- Control unit wrappers add `-c <n> -m Influential|Absorbant -e True|False`.
- Cumulative variants add `-i random|file [-f <file>] -u random|file [-v <file>]` and export `starting.txt` / `control_units.txt`.

#### Family 2: Legacy Positional Wrappers
```bash
# alz / closed_kuramoto
./build/closed_kuramoto <input_file> <output_dir/> <sin|cos|phase>

# kuramoto_random_graph
./build/kuramoto_random_graph <graph_input_file> <output_dir/>
```
*Note*: Legacy positional executables concatenate the relative input filename directly into the output filename. Always run them from the directory where the input file resides or use a relative filename.

---

## Data Formats & Filename Layouts

### Input File Formats

#### 1. Graph Adjacency Matrix (`-A FILE`)
Text file containing $N$ lines, each containing exactly $N$ characters (`0` or `1`):
```text
01001
10100
01010
00101
10010
```

#### 2. Legacy Parameter File (`--param-file FILE` or positional input)
Whitespace-separated text containing:
```text
<N> <T> <deltaT> <range>
<W_0> <W_1> ... <W_{N-1}>
<Gamma_0> <Gamma_1> ... <Gamma_{N-1}>
<K_0> <K_1> ... <K_{N-1}>
<theta_0(0)> <theta_1(0)> ... <theta_{N-1}(0)>
```

#### 3. Legacy Graph File (`kuramoto_random_graph` input)
Whitespace-separated text containing:
```text
<N> <T> <transientT> <deltaT>
<W_0> ... <W_{N-1}>
<K_0> ... <K_{N-1}>
<A_{0,0}> <A_{0,1}> ... <A_{N-1,N-1}>   (N x N matrix of weights)
<theta_0(0)> ... <theta_{N-1}(0)>
```

#### 4. Modern Initial-State File (`-f FILE`)
Whitespace-separated text containing exactly $N \times d$ values in node-major order:
```text
<node_0_component_0> <node_0_component_1> ... <node_{N-1}_component_{d-1}>
```
For a phase model $d=1$; for Stuart-Landau/FitzHugh-Nagumo/Van der Pol $d=2$; for Rossler/Lorenz $d=3$. The order is oscillator by oscillator, not component by component.

### Output Filename Conventions

The simulator preserves exact legacy naming templates consumed by downstream WolframScript and Python scripts:

- **No Control Units**:
  `[pert_][binarized_]activity_<a>_W=.._Gamma=.._K=.._N=.._T=.._deltaT=.._range=...dat`
- **Control Units**:
  `..._range=.._IndependentControlUnits=<c>.dat`
- **Transposed Files**:
  `transposed_[pert_][binarized_]activity_...dat`
  *(Note: Graph solvers use `[pert_]transposed_binarized_activity_...dat`)*
- **Positional Solvers**:
  `<outdir>[pert_][transposed_]binarized_activity_<a>_<input_filename>` (no `.dat` suffix)

For all additional models the filename is generated by `model_filename()`:

- **Model Files**:
  `[transposed_][pert_][binarized_]<observable>_model=<model>_N=.._T=.._deltaT=.._range=..[params].dat`
- **Model Files With Control Units**:
  Same as above plus `_IndependentControlUnits=<c>` before `.dat`.
- **Parameter suffixes**:
  Sakaguchi-Kuramoto `_alpha=..`; theta neuron `_pulse=..`; Stuart-Landau `_mu=..`; FitzHugh-Nagumo `_epsilon=.._a=.._b=.._I=..`; Van der Pol `_mu=..`; Rossler `_a=.._b=.._c=..`; Lorenz `_sigma=.._rho=.._beta=..`. Winfree has no extra suffix.

### Matrix Orientations & Binarization

1. **Standard Activity File**:
   - Each row represents one time step ($i \in \{0, \dots, T/\Delta t\}$).
   - Columns contain the values for oscillators $0 \le k < N$.
   - Delimiter: Space-separated floats (or unseparated `01011` string if binarized).
2. **Transposed Activity File**:
   - Each row represents one oscillator ($k \in \{0, \dots, N-1\}$).
   - Columns contain timesteps along the horizontal axis, suitable for spatiotemporal plotting.
   - Leading transient steps specified by `-x` are dropped from the beginning.
3. **Binarization Rule**:
   - At each timestep, the spatial mean $\langle A \rangle = \frac{1}{N} \sum_{k} A_k$ is computed.
   - Node value becomes `1` if $A_k \ge \langle A \rangle - 10^{-6}$, and `0` otherwise.

---

## Historical Fidelity & Numerical Quirks

To ensure 100% bitwise reproducibility against the author's original prebuilt research binaries, several specific legacy implementation details are accurately preserved:

1. **Integer Arithmetic in Bit-Flip**:
   In legacy `BitFlipper`, the spatial average accumulation used an integer accumulator `int suma` and integer division `suma / N`. This arithmetic behavior is preserved in `nco::bit_flip`.
2. **Unwrapped Neighbor Indexing in Control Units**:
   In legacy `odefuncCKControlUnits` and `odefuncCAControlUnits`, membership in control units was tested using `IsInList(l - N)` on the unwrapped ring index $k + \delta$, rather than the modular-wrapped node label $(k + \delta) \pmod N$. This exact behavior is maintained via `Neighbor::controlIndex`.
3. **Positional Parameter Binarization**:
   The original positional binaries `alz` and `closed_kuramoto` binarize $\arcsin(\sin(\theta_k))$ instead of raw $\theta_k$ when `phase` activity is requested.
4. **Boundary Memory in Transposed Output**:
   The original `solverK` allocated `TimeSteps` rows but indexed up to `TimeSteps` inclusive. `nco` correctly allocates $TimeSteps + 1$ elements to prevent heap corruption while preserving output format.

---

## Downstream Analysis Workflows

Once simulation outputs are generated, standard research analysis proceeds as follows:

```bash
# 1. Run simulation and produce transposed binarized matrix
./build/nco -M kuramoto -Z ring -N 500 -T 1000 -d 1.0 -r 1 \
    -w 2.0 -g 2.0 -k 1.0 -a sin -b True -t Only -x 200 -p ./data/

# 2. Compute Lempel-Ziv Complexity
./original_implementations/LempelZivDev/LempelZiv \
    -u ./data/transposed_binarized_activity_sin_W=2.000000_...dat \
    -o ./data/complexity.lz76

# 3. Export Space-Time Matrix Visualization (via WolframScript)
wolframscript -file ./original_implementations/Scripts/wolframscript/space_time_matrix_builder.wls \
    ./data/transposed_binarized_activity_sin_W=2.000000_...dat
```

---

## 8. Code Structure & Dependencies

This section gives a complete, auditable breakdown of every source file, its role, its dependencies, and how they fit together. It is intended for anyone who needs to understand, modify, or verify the `nco` engine.

### 8.1 Repository layout

```
nonlinear_coupled_oscillators/
├── CMakeLists.txt              # Root build manifest: GSL (REQUIRED), libnco_core,
│                               # nco CLI, 19 wrappers, tests (optional)
├── README.md
├── AGENTS.md                   # Compact build/test/architecture guidance for agents
├── include/nco/
│   ├── cli.hpp                 # run_unified_cli() declaration
│   ├── config.hpp              # SimConfig, Neighbor, enums (Model, Activity, ...), ModelParameters
│   ├── models.hpp              # model registry, state dimension, RHS, observables, validation
│   ├── analysis.hpp            # comparative(), order_parameter(), mean_phase()
│   ├── filenames.hpp           # modern_filename(), graph_filename(), legacy_filename(), model_filename()
│   ├── initial_conditions.hpp  # seed_rng(), random states/phases, bit_flip(), readers/writers
│   ├── legacy.hpp              # read_legacy_param_file(), read_legacy_graph_file()
│   ├── solver.hpp              # run(SimConfig) declaration
│   └── topology.hpp            # build_ring_neighbors(), read_adjacency(),
│                                 generate_er_graph(), generate_ws_graph(),
│                                 generate_ba_graph(), build_random_graph(),
│                                 validate_random_graph()
├── src/
│   ├── main.cpp                # nco entry: main() -> run_unified_cli()
│   ├── cli.cpp                 # getopt_long parsing, validation, builds SimConfig, calls run()
│   ├── config.cpp              # enum stringifiers + flag parsers (bool/tristate/activity/model)
│   ├── models.cpp              # new-model RHS, state initialization, parameter validation/naming
│   ├── solver.cpp              # rhs() ODE, transform_activity(), solve_once(), run():
│   │                           # topology/CU/IC setup, GSL RKF45 integration, output writing
│   ├── analysis.cpp            # comparative, order_parameter, mean_phase implementations
│   ├── filenames.cpp           # filename template builders (six-decimal std::to_string)
│   ├── initial_conditions.cpp  # RNG, random phases/CUs, file readers/writers, bit_flip
│   ├── legacy.cpp              # legacy parameter/graph file parsers
│   └── wrappers/
│       ├── common.hpp          # run_legacy_cli(): shared getopt for all 11 legacy wrappers
│       ├── model_cli.hpp       # injects -M <model> preset into the unified CLI
│       ├── alz.cpp
│       ├── closed_kuramoto.cpp
│       ├── kuramoto_random_graph.cpp
│       ├── alz_no_input_needed.cpp
│       ├── closed_kuramoto_no_input_needed.cpp
│       ├── alz_graph.cpp
│       ├── closed_kuramoto_graph.cpp
│       ├── alz_control_units.cpp
│       ├── closed_kuramoto_control_units.cpp
│       ├── alz_control_units_cumulative.cpp
│       ├── closed_kuramoto_control_units_cumulative.cpp
│       ├── sakaguchi_kuramoto.cpp
│       ├── winfree.cpp
│       ├── theta_neuron.cpp
│       ├── stuart_landau.cpp
│       ├── fitzhugh_nagumo.cpp
│       ├── van_der_pol.cpp
│       ├── rossler.cpp
│       └── lorenz.cpp
├── tests/
│   ├── CMakeLists.txt          # nco_unit_tests + 22 golden_* ctest targets
│   ├── unit_tests.cpp          # C++ unit tests (helpers, filenames, graph, bit-flip, parsers, models)
│   ├── run_golden_tests.py     # Python driver: runs wrappers, exact or tolerance golden compare
│   └── golden/
│       ├── param_input.dat, graph_input.dat, adj.dat
│       └── ref/{alz_sin,alz_cos,alz_phase,ck_sin,ck_cos,ck_phase,krg,
│                alz_noinput,ck_noinput,alz_graph,ck_graph,alz_cu,ck_cu}/
└── build/                      # CMake out-of-source (gitignored): nco, libnco_core.a,
                                # 19 wrappers, nco_unit_tests, generated Makefiles
```

### 8.2 Build dependency schematic

There is **no hand-written Makefile** at the repository root. `build/Makefile` and `build/tests/Makefile` are generated by CMake during `cmake -B build ...`; the two-step configure/build (`cmake -B build` then `cmake --build build`) is the canonical build, not `make`.

```
External (required):  CMake >= 3.16, C++17 compiler (GCC >= 9 / Clang >= 10),
                      GSL development headers (find_package(GSL) REQUIRED ->
                      GSL::gsl, GSL::gslcblas), libm
External (tests only): Python >= 3.8

                         CMakeLists.txt (root)
                              |
        ┌───────────┬─────────┼─────────┬─────────────┐
        ▼           ▼         ▼         ▼             ▼
   libnco_core.a   nco     (entry)   19 wrappers   tests/CMakeLists.txt
   (static lib)    (CLI)   src/main  (build/<name>)  |
   src/*.cpp       src/main cli.cpp   src/wrappers/*.  add_executable(nco_unit_tests)
   ├─ include/nco/*.hpp  └─ include/nco/cli.hpp  cpp  add_test(unit_tests ...)
   │                                                 └─ add_test(golden_* ...)
   │                                                   |
   GSL, m                                              ▼
                                                      build/tests/nco_unit_tests
                                                      tests/run_golden_tests.py
                                                      ├─ build/<wrapper> binaries
                                                      └─ tests/golden/ref/* (exact/tolerance)
```

Link summary:
- `libnco_core.a` links `GSL::gsl GSL::gslcblas m` and exposes `include/nco` as a public include dir.
- `nco` links `nco_core` privately.
- Each of the 19 wrappers links `nco_core` privately and adds `src/wrappers` to its include path (`common.hpp` for legacy wrappers, `model_cli.hpp` for model presets).
- `nco_unit_tests` links `nco_core` privately.

### 8.3 Per-file role table

| File | Role | Key symbols | Depends on | Used by |
|------|------|-------------|------------|---------|
| `CMakeLists.txt` | Root build manifest; requires GSL; builds lib + 20 executables + optional tests | `nco_core`, `nco`, `NCO_WRAPPERS`, `NCO_BUILD_TESTS` | GSL | CMake |
| `include/nco/config.hpp` | Central data model: `SimConfig`, `Neighbor`, all enums, `ModelParameters` | `SimConfig`, `Model`, `ModelParameters`, `Topology`, `ControlMode`, `Activity`, `TriState`, `OutputNaming`, `Neighbor` | `<cstdint>`, `<string>`, `<vector>` | All `src/` + all wrappers |
| `include/nco/models.hpp` | New-model registry and RHS/observable declarations | `state_dimension()`, `model_rhs()`, `model_observable()`, `model_filename()` params, `validate_model_config()` | `config.hpp` | `src/solver.cpp`, `src/filenames.cpp`, tests |
| `include/nco/cli.hpp` | Unified CLI entry declaration | `run_unified_cli()` | — | `src/main.cpp` |
| `include/nco/solver.hpp` | Solver entry declaration | `run(SimConfig)` | `config.hpp` | `src/cli.cpp`, wrappers via `common.hpp` |
| `include/nco/topology.hpp` | Neighbor graph builders | `build_ring_neighbors()`, `read_adjacency()` | `config.hpp` | `src/solver.cpp` |
| `include/nco/analysis.hpp` | Observables | `comparative()`, `order_parameter()`, `mean_phase()` | — | `src/solver.cpp`, `src/initial_conditions.cpp` |
| `include/nco/filenames.hpp` | Output filename templates | `modern_filename()`, `graph_filename()`, `legacy_filename()`, `model_filename()`, `format_double()` | `config.hpp` | `src/solver.cpp`, `src/models.cpp` |
| `include/nco/initial_conditions.hpp` | RNG, ICs, control units, bit-flip | `seed_rng()`, `random_phases()`, `random_model_state()`, `bit_flip()`, readers/writers | `config.hpp` | `src/solver.cpp` |
| `include/nco/legacy.hpp` | Legacy file parsers | `read_legacy_param_file()`, `read_legacy_graph_file()` | `config.hpp` | `src/legacy.cpp`, wrappers (`alz.cpp`, `closed_kuramoto.cpp`, `kuramoto_random_graph.cpp`) |
| `src/main.cpp` | `nco` executable entry point | `main()` | `cli.hpp` | CMake (`nco` target) |
| `src/cli.cpp` | `getopt_long` parser → `SimConfig` → `run()` | `run_unified_cli()`, `print_usage()` | `cli.hpp`, `config.hpp`, `legacy.hpp`, `solver.hpp`, `<getopt.h>` | `src/main.cpp` |
| `src/config.cpp` | Enum stringifiers + flag parsers | `to_string()`, `parse_bool()`, `parse_tristate()`, `parse_activity()`, `parse_model()`, `parse_control_mode()` | `config.hpp` | `src/cli.cpp`, wrappers |
| `src/models.cpp` | RHS/observable dispatch, random and perturbed state creation, per-model validation and filename params | `state_dimension()`, `model_rhs()`, `model_observable()`, `random_model_state()`, `perturb_model_state()`, `validate_model_config()` | `models.hpp`, `filenames.hpp`, `initial_conditions.hpp` | `src/solver.cpp`, `src/filenames.cpp`, `src/cli.cpp`, tests |
| `src/solver.cpp` | Core integration: ODE `rhs`, activity transform, binarization, output writers, control-unit gating | `run()`, `solve_once()`, `rhs()`, `transform_activity()`, `activity_path()`, `transposed_path()` | `solver.hpp`, `analysis.hpp`, `filenames.hpp`, `models.hpp`, `initial_conditions.hpp`, `topology.hpp`, GSL | `src/cli.cpp`, wrappers |
| `src/analysis.cpp` | `comparative`, `order_parameter`, `mean_phase` implementations | — | `analysis.hpp` | `src/solver.cpp`, `src/initial_conditions.cpp` |
| `src/filenames.cpp` | Filename string builders (six-decimal `std::to_string` for bit-identical names) | `format_double()`, `modern_filename()`, `graph_filename()`, `legacy_filename()` | `filenames.hpp` | `src/solver.cpp` |
| `src/initial_conditions.cpp` | RNG seed, random phases/CUs, file readers/writers, legacy bit-flip perturbation | `seed_rng()`, `random_phases()`, `random_control_units()`, `bit_flip()`, readers/writers | `initial_conditions.hpp`, `analysis.hpp` | `src/solver.cpp` |
| `src/legacy.cpp` | Legacy `alz`/`closed_kuramoto` param file and `kuramoto_random_graph` graph file parsers | `read_legacy_param_file()`, `read_legacy_graph_file()` | `legacy.hpp` | Wrappers (`alz.cpp`, `closed_kuramoto.cpp`, `kuramoto_random_graph.cpp`) |
| `src/wrappers/common.hpp` | Shared `getopt` CLI for all 11 legacy wrappers; builds `SimConfig` → `run()` | `run_legacy_cli()` | `config.hpp`, `solver.hpp`, `<unistd.h>` | All 11 legacy wrapper `.cpp` files |
| `src/wrappers/alz.cpp` | Legacy positional `alz` wrapper | `main()` | `config.hpp`, `legacy.hpp`, `solver.hpp` | CMake |
| `src/wrappers/closed_kuramoto.cpp` | Legacy positional `closed_kuramoto` wrapper | `main()` | `config.hpp`, `legacy.hpp`, `solver.hpp` | CMake |
| `src/wrappers/kuramoto_random_graph.cpp` | Legacy positional graph wrapper | `main()` | `config.hpp`, `legacy.hpp`, `solver.hpp` | CMake |
| `src/wrappers/alz_no_input_needed.cpp` | Flag-style ALZ ring wrapper | `main()` | `common.hpp` | CMake |
| `src/wrappers/closed_kuramoto_no_input_needed.cpp` | Flag-style CK ring wrapper | `main()` | `common.hpp` | CMake |
| `src/wrappers/alz_graph.cpp` | Flag-style ALZ graph wrapper | `main()` | `common.hpp` | CMake |
| `src/wrappers/closed_kuramoto_graph.cpp` | Flag-style CK graph wrapper | `main()` | `common.hpp` | CMake |
| `src/wrappers/alz_control_units.cpp` | Flag-style ALZ + control units wrapper | `main()` | `common.hpp` | CMake |
| `src/wrappers/closed_kuramoto_control_units.cpp` | Flag-style CK + control units wrapper | `main()` | `common.hpp` | CMake |
| `src/wrappers/alz_control_units_cumulative.cpp` | Cumulative ALZ + IC/CU file output wrapper | `main()` | `common.hpp` | CMake |
| `src/wrappers/closed_kuramoto_control_units_cumulative.cpp` | Cumulative CK + IC/CU file output wrapper | `main()` | `common.hpp` | CMake |
| `src/wrappers/model_cli.hpp` | Preset helper: injects `-M <model>` and forwards all arguments to `run_unified_cli()` | `run_model_cli()` | `cli.hpp` | Eight model wrapper `.cpp` files |
| `src/wrappers/{sakaguchi_kuramoto,winfree,theta_neuron,stuart_landau,fitzhugh_nagumo,van_der_pol,rossler,lorenz}.cpp` | Flag-style model wrappers | `main()` | `model_cli.hpp` | CMake |
| `tests/CMakeLists.txt` | Test build: `nco_unit_tests` + 22 `golden_*` ctest targets | `nco_unit_tests`, `GOLDEN_CASES` | Python3 | CMake root |
| `tests/unit_tests.cpp` | C++ unit tests (helpers, filenames, graph, bit-flip, parsers, model RHS/filenames) | `nco_unit_tests` binary | `nco_core` | `tests/CMakeLists.txt` |
| `tests/run_golden_tests.py` | Python golden driver: runs wrappers, exact or tolerance comparison to `tests/golden/ref/*` | `run_case()`, `compare_tolerance()`, `main()` | build/<wrapper> binaries | `tests/CMakeLists.txt`, `ctest` |
| `tests/golden/ref/*` | 22 verified golden output directories (legacy bit-exact, chaotic tolerance) | — | — | `run_golden_tests.py` |
| `build/Makefile` | CMake-generated Make (not hand-written; regenerated on `cmake -B build`) | — | CMake | `cmake --build` |

### 8.4 Data flow through a single `nco` run

1. **CLI parse** — `src/cli.cpp:run_unified_cli()` uses `getopt_long` to fill `SimConfig` (`include/nco/config.hpp`); parses `-M/--model`, observables, and model-specific parameters; validates model/topology/activity/control-mode; loads `--param-file` via `src/legacy.cpp` if given; selects `OutputNaming` (ModernNoControl / ModernControl / ModernGraph / LegacyParam / LegacyGraph).
2. **Validation & defaults** — `src/solver.cpp:run()` checks `N, T, deltaT > 0`, `range != 0`; fills `Wk/Gammak/Kk` if empty; calls `validate_model_config()`; sets `stateDim = state_dimension(model)` and `timeSteps = T / deltaT`.
3. **Topology build** — ring: `src/topology.cpp:build_ring_neighbors()` (offset order `-range..-1, +1..+range`, unwrapped `controlIndex = k + offset` preserved for legacy membership tests); graph: `read_adjacency()` (N lines of `0`/`1`) or legacy graph matrix from `src/legacy.cpp`.
4. **Control units** — select `n_c` indices (random via `random_control_units()` or file); build `isControl` mask; gate coupling in `rhs()` via `neighbor_allowed()` per `ControlMode` (Influential / AbsorbantControls / AbsorbantOthers).
5. **Initial conditions** — phase models use random phases or `N` file values; multi-dimensional models use `random_model_state()` or `N * stateDim` node-major values. `std::rand` is seeded by clock or `--seed`; optional `starting.txt` / `control_units.txt` writes remain for cumulative wrappers.
6. **Integration** — GSL `gsl_odeiv2_driver_alloc_y_new` with `gsl_odeiv2_step_rkf45`, `absTol = 1e-6`, `hstart = 1e-6`; loop `i = 0 .. timeSteps`, calling the legacy scalar `rhs()` for Kuramoto/ALZ or `model_rhs()` for all other models over the flat `N * stateDim` state vector.
7. **Per-step output** — `model_observable()`/`transform_activity()` (phase / sin / cos, amplitude, real/imag, v/w, x/y/z; legacy positional folds via `asin(sin(θ))`); optional binarization against spatial mean (`comparative(value, mean) >= 0` → 1 else 0); write activity rows and/or transposed buffer.
8. **Transposed write** — after integration, write transposed matrix (oscillators × time), dropping `transient` leading steps (+1 if nonzero, legacy boundary behavior).
9. **Perturbation** (if `-s True`) — `bit_flip(N/2, ...)` on a copy of initial state (legacy integer-accumulator mean); second `solve_once(..., pert = true)` writing `pert_*` files.
10. **Return** — exit code 0 on success, non-zero on validation/IO/GSL failure.

### 8.5 Audit notes

- **Output filenames are preserved exactly** for legacy downstream scripts (WolframScript/Python consumers in `Developement/analysis/` and the Manuscripts); do not rename outputs or change `format_double()` six-decimal formatting without checking consumers.
- **GSL is a hard dependency** (`find_package(GSL REQUIRED)`); the build fails if `libgsl-dev` is missing.
- **`build/` is gitignored and CMake-generated** — commit only source; run `cmake -B build` fresh on each clone.
- **Numerical quirks are intentionally preserved** (integer bit-flip mean, unwrapped control-index at ring boundaries, legacy `asin(sin(θ))` binarization, `TimeSteps + 1` allocation) — see §7 "Historical Fidelity & Numerical Quirks"; do not "fix" them without regenerating the golden references in `tests/golden/ref/`.
- **No root-level Makefile** — `build/Makefile` is emitted by CMake; document the two-step configure/build instead of `make`.

---

## 9. Flag & Case Reference

This section explains, in plain terms, what every flag, mode, and case in `nco` (and its 11 legacy + 8 model wrappers) actually does. It is written for audit: if you need to know *exactly* what a flag changes in the simulation, start here.

### 9.1 Models (`-M / --model`)

The model selects the state dimension and the right-hand side used by `rhs()` for Kuramoto/ALZ or `model_rhs()` for all other models. Full equations are in [Physical Models & Governing Equations](#physical-models--governing-equations).

| Flag value | Aliases | Model | State | Default observable |
|------------|---------|-------|-------|-------------------|
| `kuramoto` | `ck`, `adler-kuramoto` | Adler-Kuramoto phase model | 1 phase | `phase` |
| `alz` | `adler-alonso`, `alonso` | Adler-Alonso-Zanette phase model | 1 phase | `phase` |
| `sakaguchi-kuramoto` | `sakaguchi`, `sk` | Sakaguchi-Kuramoto phase model | 1 phase | `phase` |
| `winfree` | — | Winfree pulse-coupled phase model | 1 phase | `phase` |
| `theta-neuron` | `theta`, `qif` | Ermentrout-Kopell theta neuron | 1 phase | `phase` |
| `stuart-landau` | `stuart_landau`, `sl` | Stuart-Landau amplitude oscillator | 2 real | `amplitude` |
| `fitzhugh-nagumo` | `fitzhugh_nagumo`, `fhn` | FitzHugh-Nagumo neuron | 2 real | `v` |
| `van-der-pol` | `van_der_pol`, `vdp` | Van der Pol relaxation oscillator | 2 real | `x` |
| `rossler` | — | Rossler chaotic oscillator | 3 real | `x` |
| `lorenz` | — | Lorenz chaotic oscillator | 3 real | `x` |

Coupling and parameter rules:

- Kuramoto and ALZ use the legacy self-feedback/natural-frequency form and alternating $K_k=(-1)^kK$.
- Sakaguchi-Kuramoto also accepts $\Gamma$; its coupling is the Kuramoto sine with phase lag $\alpha$.
- All other models use a uniform $K_k=K$ and reject nonzero `-g`.
- `-w` means natural frequency for Sakaguchi-Kuramoto, Winfree, and Stuart-Landau, and excitability $\eta$ for the theta neuron. It is ignored by FitzHugh-Nagumo, Van der Pol, Rossler, and Lorenz.
- Valid observables follow the state: phase models `phase`/`sin`/`cos`; Stuart-Landau adds `amplitude`/`real`/`imag`; FitzHugh-Nagumo `v`/`w`; Van der Pol `x`/`y`; Rossler/Lorenz `x`/`y`/`z`.

**What this means:** Kuramoto coupling is relative — it pulls oscillators toward their neighbours' phases. ALZ coupling is absolute-ish — each neighbour exerts a fixed push $\cos(\theta_l)$ that does not depend on the target's phase. The additional models extend the same neighbour/control-unit framework to phase pulses, complex amplitudes, neuron variables, and three-dimensional chaotic state vectors.

### 9.2 Topologies (`-Z / --topology`)

| Flag value | What it builds | File | Neighbour weight |
|------------|---------------|------|------------------|
| `ring` | 1D periodic lattice. Node $k$ couples to offsets $-r,\dots,-1,+1,\dots,+r$ (self excluded), wrapping modulo $N$. | `src/topology.cpp:build_ring_neighbors()` | Unit weight $1.0$ for every link. |
| `graph` | Explicit network read from `-A FILE`: $N$ lines of `0`/`1` characters. Each `1` at row $k$, column $l$ is a link $k \leftarrow l$. | `src/topology.cpp:read_adjacency()` | Unit weight $1.0$ per link (modern graph). |
| *(legacy)* `kuramoto_random_graph` wrapper | Explicit weighted matrix read from a positional input file: arbitrary floating-point weights $A_{kl}$. | `src/legacy.cpp:read_legacy_graph_file()` | Arbitrary float weights from the file. |

**Range `-r`:** Only meaningful for `ring`. It is the coupling radius; must be non-zero. For `graph` generated via an adjacency file (`-A`), range is ignored (set to 1 internally for legacy naming). For graphs generated with `-Er`/`-Ws`/`-Ba`, range is automatically set to $1$ and has no effect on the coupling.

### 9.3 Activity transform (`-a / --activity`)

Selects the observable $A_k$ written to output at each timestep (`transform_activity()` for Kuramoto/ALZ, `model_observable()` for all other models):

| Flag value | Computed as | Valid models | Use case |
|------------|-------------|--------------|----------|
| `phase` | Raw phase $\theta_k$; for Stuart-Landau, $\operatorname{atan2}(y_k,x_k)$ | Phase models, Stuart-Landau | General phase dynamics; legacy positional solvers fold via $\asin(\sin(\theta_k))$ for bit-identical output. |
| `sin` | $\sin(\theta_k)$ (or sine of the Stuart-Landau phase) | Phase models, Stuart-Landau | Binarized activity for Lempel-Ziv complexity; common in chimera/spacetime plots. |
| `cos` | $\cos(\theta_k)$ (or cosine of the Stuart-Landau phase) | Phase models, Stuart-Landau | Alternative activity; used by some ALZ analyses. |
| `amplitude` / `amp` / `abs` | $\sqrt{x_k^2+y_k^2}$ | Stuart-Landau | Oscillation envelope. |
| `real` / `re` | $x_k$ | Stuart-Landau | Real part of the complex amplitude. |
| `imag` / `im` | $y_k$ | Stuart-Landau | Imaginary part of the complex amplitude. |
| `v` / `voltage` | $v_k$ | FitzHugh-Nagumo | Membrane variable. |
| `w` / `recovery` | $w_k$ | FitzHugh-Nagumo | Recovery variable. |
| `x` | $x_k$ | Van der Pol, Rossler, Lorenz | First state component. |
| `y` | $y_k$ | Van der Pol, Rossler, Lorenz | Second state component. |
| `z` | $z_k$ | Rossler, Lorenz | Third state component. |

Defaults are model-specific: `phase` for Kuramoto, ALZ, Sakaguchi-Kuramoto, Winfree, and theta neuron; `amplitude` for Stuart-Landau; `v` for FitzHugh-Nagumo; `x` for Van der Pol, Rossler, and Lorenz. This choice also feeds into the perturbation protocol (§9.7), because the perturbation compares the *activity* mean, not the raw state.

### 9.4 Control units (`-c`, `-m`, `-e`, `-u`, `-v`)

Independent control units (pinned nodes) are a subset of $n_c$ oscillators whose coupling behavior differs from the rest. They are selected once at startup (`random_control_units()` or from file) and fixed for the whole run.

#### 9.4.1 What a control unit is

- `n_c` (`-c / --control-units`): number of pinned nodes. Must satisfy $0 \le n_c \le N$. Default 0 (no CUs).
- Selection source (`-u / --cu-source`): `random` (default) picks $n_c$ distinct node indices uniformly; `file` reads indices from `-v / --cu-file`.
- The CU mask `isControl[k]` is built in `src/solver.cpp:348-378`.
- If `n_c > 0` but no `-m` is given, the CLI defaults to `influential` (`cli.cpp:331-333`).

#### 9.4.2 Control modes (`-m / --control-mode`)

The mode determines which neighbours contribute to each node's coupling sum. It is enforced in `neighbor_allowed()` (`src/solver.cpp:33-46`):

| Mode | Flag value | Rule for node $k$ receiving from neighbour $l$ | Intuition |
|------|-----------|-------------------------------------------------|-----------|
| `none` | `ControlMode::None` | Always allowed. | No CUs; standard all-to-neighbour coupling. |
| `influential` | `ControlMode::Influential` | Allowed only if node $k$ is **not** a CU: `!is_control(k)`. | CUs are *leaders*: they broadcast to others but receive nothing themselves. Non-CUs receive from all neighbours (including CUs). |
| `absorbant-controls` | `ControlMode::AbsorbantControls` | Allowed only if neighbour $l$ **is** a CU: `is_control(neighbor.controlIndex)`. | Nodes listen *only* to the pinned set. A node coupled to no CU neighbour gets zero coupling input. |
| `absorbant-others` | `ControlMode::AbsorbantOthers` | Allowed only if neighbour $l$ is **not** a CU: `!is_control(neighbor.controlIndex)`. | Nodes are insulated from CUs; they only hear from non-pinned neighbours. |

**Model-specific default:** In `src/wrappers/common.hpp:154-158`, the legacy flag `Absorbant` maps to `AbsorbantControls` for Kuramoto and `AbsorbantOthers` for ALZ — this preserves the original authors' convention that Kuramoto "absorbant" means absorbing from controls, while ALZ "absorbant" means absorbing from non-controls.

#### 9.4.3 Exclusive output (`-e / --exclusive`)

When `True`:
- CUs are omitted from activity output rows (`write_activity_row`, `src/solver.cpp:133-136`).
- CUs are excluded from the spatial mean $\langle A \rangle$ used in binarization (`src/solver.cpp:235-239`).
- CUs are excluded from transposed output rows (`src/solver.cpp:269-271`).
- Output filenames gain the suffix `_IndependentControlUnits=<n_c>` (§9.10).

**What this means:** Use `-e True` when you want to analyse only the "free" oscillators, treating CUs as external drivers that should not appear in your data matrices.

#### 9.4.4 Legacy boundary quirk

CU membership is tested against the **unwrapped** neighbour label $k+\text{offset}$, not the wrapped ring index $(k+\text{offset}) \bmod N$ (`topology.cpp:21-24`, stored in `Neighbor::controlIndex`). This is a deliberate reproduction of a legacy indexing bug at ring boundaries; do not "fix" it without regenerating golden references (§8.5).

### 9.5 Cumulative mode (`*_control_units_cumulative`)

The two wrappers `alz_control_units_cumulative` and `closed_kuramoto_control_units_cumulative` are flag-style wrappers that additionally persist the run's initial state and CU selection to disk:

| Behavior | What happens | Files written |
|----------|--------------|---------------|
| `writeInitialConditions` | The N initial phases are written after generation. | `starting.txt` (one phase per line) |
| `writeControlUnits` | The selected CU indices are written after selection. | `control_units.txt` (one index per line) |

These are enabled automatically for cumulative wrappers (`common.hpp:171-173`); they set `cfg.writeInitialConditions = true` and `cfg.writeControlUnits = true`.

**What cumulative is for:** Reproducibility and chaining. You run once with `-i random -u random` to generate a random initial state and CU set, which are saved to `starting.txt` and `control_units.txt`. Subsequent runs use `-i file -f starting.txt -u file -v control_units.txt` to replay the *exact* same initial conditions and pinned nodes across a parameter sweep. This eliminates RNG variability when comparing, e.g., different $K$ values on identical starting configurations.

Note: these files are written to the **current working directory**, not to `-p / --path`.

### 9.6 Binarization (`-b / --binarize`)

When `True`, at every timestep the activity values are converted to bits:

1. Compute the spatial mean $\langle A \rangle = \frac{1}{N'} \sum_{k \notin \text{CUs (if exclusive)}} A_k$ over the $N'$ included nodes.
2. Node $k$ becomes `1` if `comparative(A_k, ⟨A⟩) >= 0`, i.e. $A_k \ge \langle A \rangle - 10^{-6}$; otherwise `0`.
3. Output writes `0`/`1` characters with no separator (`write_activity_row`, `src/solver.cpp:128-144`).

`comparative()` (`src/analysis.cpp:16-21`) returns 0 if $|value - pattern| < 10^{-6}$, +1 if greater, -1 if smaller — so values within $10^{-6}$ of the mean round up to 1.

**What this means:** Binarization turns continuous phase activity into a binary spacetime matrix, the standard input for Lempel-Ziv complexity and spacetime plotting. The $-10^{-6}$ tolerance ensures ties at exactly the mean are classified as 1, matching legacy behavior.

### 9.7 Perturbation & bit-flip (`-s / --perturb`)

When `True`, the engine performs a sensitivity test:

1. Integrate the unperturbed system from the initial state, writing the normal output files.
2. Copy the initial state and perturb the single site $k_{\text{pert}} = \lfloor N/2 \rfloor$.
3. Re-integrate from the perturbed state and write matching `pert_*` output files.

For Kuramoto and ALZ, the engine applies the legacy `bit_flip(N/2, ...)` (`src/initial_conditions.cpp`):

- Accumulate the activity mean over all nodes using **integer accumulation** (`int suma`) and integer division by $N$ — this lossy arithmetic is preserved exactly from the legacy BitFlipper.
- Compare the perturbed node's activity to the mean via `comparative()`.
- If activity ≥ mean: set the phase to the "low" value ($\acos(0)=\pi/2$ for cos, $\asin(0)=0$ for sin, $0.0$ for phase).
- If activity < mean: set the phase to the "high" value ($\acos(1)=0$ for cos, $\asin(1)=\pi/2$ for sin, $2/\pi$ for phase — note $kM2Pi = 2/\pi$, preserved from a legacy `M_2_PI` misuse).

For all other models, `perturb_model_state()` evaluates the selected observable for every node, computes the spatial mean, and replaces the state component backing that observable at node $N/2$ with the spatial minimum when its current value is at or above the mean, otherwise with the spatial maximum. The affected component is `0` for `phase`/`sin`/`cos`/`real`/`amplitude`/`v`/`x`, `1` for `imag`/`w`/`y`, and `2` for `z`.

**What this means:** The perturbation creates a minimally different initial condition (one node set to an extreme of the activity distribution) and measures how the trajectory diverges. The pair of outputs (normal + `pert_*`) supports sensitivity/complexity analysis. The node is always $N/2$ (integer division), not randomly chosen.

### 9.8 Transposed layout & transient (`-t / --transposed`, `-x / --transient`)

`-t` is tristate (parsed by `parse_tristate()`, `src/config.cpp:61-76`):

| Value | What is written |
|-------|-----------------|
| `False` | Standard activity file only: rows = timesteps, columns = oscillators. |
| `True` | Both standard and transposed files. |
| `Only` | Transposed file only: rows = oscillators, columns = timesteps (suitable for spacetime plots). |

`-x / --transient <int>`: number of leading timesteps dropped from the **transposed** file before writing. The legacy behavior adds `+1` when `transient != 0` (`src/solver.cpp:267`), so effective drop is `transient + (transient != 0 ? 1 : 0)`. This preserves an off-by-one from the original `solverK` allocation.

### 9.9 Initial conditions & seeding (`-i`, `-f`, `-S`/`--seed`)

| Flag | Values | Meaning |
|------|--------|---------|
| `-i / --ic-source` | `random` (default), `file` | Source of the initial state. |
| `-f / --ic-file` | path | Required when `-i file`. Contains $N \times d$ whitespace-separated node-major floats, where $d$ is the model state dimension. |
| `-S / --seed` | uint64, default 0 | RNG seed. `0` seeds from `std::time(nullptr)` (legacy, non-reproducible); any nonzero value gives a deterministic, reproducible run. |

Random initial-state distributions:

| Model(s) | State dimension $d$ | Random initialization |
|----------|---------------------|-----------------------|
| Kuramoto, ALZ, Sakaguchi-Kuramoto, Winfree, theta neuron | 1 | Phase $\theta_k(0) \in [0,2\pi)$. |
| Stuart-Landau | 2 | $x_k,y_k \in [-1,1]$. |
| FitzHugh-Nagumo | 2 | $v_k \in [-2,2]$, $w_k \in [-1,1]$. |
| Van der Pol | 2 | $x_k,y_k \in [-2,2]$. |
| Rossler | 3 | $x_k,y_k \in [-1,1]$, $z_k \in [0,2]$. |
| Lorenz | 3 | $x_k,y_k,z_k \in [-1,1]$. |

The legacy phase generator uses `std::rand() % 1000000000 / 1000000000.0 * 2π` (`random_phases`, `src/initial_conditions.cpp`); multi-dimensional models use `random_model_state()` in `src/models.cpp`. Cumulative wrappers write the result to `starting.txt`.

### 9.10 Output filename conventions

The layout is chosen by `OutputNaming` (`include/nco/config.hpp:39-45`) and set in `src/cli.cpp:371-381` and `src/wrappers/common.hpp:198-204`. `format_double()` uses `std::to_string` (six decimals, e.g. `2.000000`) to keep names bit-identical to legacy binaries.

| Naming | When selected | Template |
|--------|--------------|----------|
| `ModernNoControl` | Ring/graph, no CUs, non-legacy wrapper | `[pert_][binarized_]activity_<a>_W=.._Gamma=.._K=.._N=.._T=.._deltaT=.._range=..dat` |
| `ModernControl` | Ring/graph with CUs, non-legacy wrapper | Same as above + `_IndependentControlUnits=<n_c>` |
| `ModernGraph` | Graph topology (`-Z graph`) | `[pert_][transposed_]binarized_activity_<a>_W=.._Gamma=.._K=.._N=.._T=.._deltaT=.._range=..dat` (pert before transposed) |
| `LegacyParam` | Positional `alz` / `closed_kuramoto` | `<path>binarized_activity_<a><input_filename>` (no `.dat`) |
| `LegacyGraph` | Positional `kuramoto_random_graph` | `<path>{binarized_activity_,transposed_binarized_activity_,phase_}<input_filename>` |
| Model naming | Any additional model (`sakaguchi-kuramoto` through `lorenz`) | `[transposed_][pert_][binarized_]<observable>_model=<model>_N=.._T=.._deltaT=.._range=..[params][_IndependentControlUnits=<n_c>].dat` |

For additional models, `model_filename()` bypasses the legacy `OutputNaming` templates above; control units add the `_IndependentControlUnits` suffix when the modern control naming is active. In model filenames the prefix order is `transposed_`, then `pert_`, then `binarized_`.

The `transposed_` prefix is inserted just before the basename (`src/filenames.cpp:42-47`), so `transposed_` comes before `pert_` in modern naming but `pert_` comes before `transposed_` in graph naming (`graph_filename`, `src/filenames.cpp:51-73`) — another legacy-preserved ordering.

### 9.11 Wrapper families (when to use which)

| Family | Wrappers | CLI style | Default activity | When to use |
|--------|----------|-----------|------------------|-------------|
| Unified CLI | `nco` | `getopt_long` flags | model-specific | New work; single entry point for all models/topologies. |
| Modern flag | `*_no_input_needed`, `*_graph`, `*_control_units` | `getopt` flags | varies (`phase` or `sin`) | Drop-in replacement for legacy flag-based scripts. |
| Model preset | `sakaguchi_kuramoto`, `winfree`, `theta_neuron`, `stuart_landau`, `fitzhugh_nagumo`, `van_der_pol`, `rossler`, `lorenz` | unified flags | model-specific | Convenience entry points that inject `-M <model>` and otherwise use the unified CLI. |
| Legacy positional | `alz`, `closed_kuramoto` | `<input> <outdir/> <sin\|cos\|phase>` | user-specified | Reproducing legacy SLURM/Wolfram scripts that pass a parameter file positionally. |
| Legacy graph positional | `kuramoto_random_graph` | `<graph_input> <outdir/>` | `sin` | Legacy random-graph simulations with weighted adjacency matrices. |
| Cumulative | `*_control_units_cumulative` | flags | `phase` | When you need to save and reuse `starting.txt` / `control_units.txt` across runs. |

### 9.12 Definitive flag list (unified `nco` CLI)

Parsed by `getopt_long` in `src/cli.cpp:151-181`:

| Flag | Long | Type | Default | What it does |
|------|------|------|---------|--------------|
| `-M` | `--model` | string | `kuramoto` | Selects one of the ten models in §9.1. |
| `-Z` | `--topology` | string | `ring` | Selects ring or graph topology (§9.2). |
| `-A` | `--adjacency` | path | `""` | Path to N×N `0`/`1` adjacency file (required for graph). |
| `-N` | `--oscillators` | int | required | Number of oscillators $N$. |
| `-T` | `--time` | int | required | Total integration time $T$; steps = $T/\Delta t$. |
| `-d` | `--delta` | double | required | Timestep $\Delta t$. |
| `-r` | `--range` | int | required | Ring coupling radius $r$ (ignored for graph). |
| `-w` | `--W` | double | `0.0` | Natural frequency $W_k$; theta-neuron excitability $\eta$; ignored by FHN/VdP/Rossler/Lorenz. |
| `-g` | `--gamma` | double | `0.0` | Self-feedback $\Gamma_k$; valid only for Kuramoto/ALZ/Sakaguchi-Kuramoto. |
| `-k` | `--K` | double | `0.0` | Coupling $K$; alternates $(-1)^k K$ for Kuramoto/ALZ, uniform otherwise. |
| `--param-file` | | path | `""` | Legacy parameter file with per-node $W,\Gamma,K,\theta(0)$. |
| `--tol` | | double | `1e-6` | GSL RKF45 absolute tolerance. |
| `-p` | `--path` | path | `./` | Output directory (must end with `/`). |
| `-a` | `--activity` | string | model-specific | Observable: phase/sin/cos, amplitude/real/imag, v/w, x/y, or x/y/z (§9.3). |
| `-b` | `--binarize` | bool | `False` | Binarize activity against spatial mean (§9.6). |
| `-t` | `--transposed` | tristate | `False` | Standard / both / transposed-only layout (§9.8). |
| `-x` | `--transient` | int | `0` | Leading timesteps dropped from transposed files. |
| `-s` | `--perturb` | bool | `False` | Single-site perturbation sensitivity test (§9.7). |
| `-c` | `--control-units` | int | `0` | Number of pinned control units $n_c$. |
| `-m` | `--control-mode` | string | `none` | CU coupling rule: none/influential/absorbant-controls/absorbant-others (§9.4.2). |
| `-e` | `--exclusive` | bool | `False` | Exclude CUs from outputs and binarization mean (§9.4.3). |
| `-u` | `--cu-source` | string | `random` | CU index source: random or file. |
| `-v` | `--cu-file` | path | `""` | CU indices file (required if `-u file`). |
| `-i` | `--ic-source` | string | `random` | Initial-state source: random or file. |
| `-f` | `--ic-file` | path | `""` | Initial-state file with $N \times d$ node-major floats (required if `-i file`). |
| `-S` | `--seed` | uint64 | `0` | RNG seed; 0 = clock (legacy), nonzero = reproducible (§9.9). |
| `--phase-lag` | | double | `0` | Sakaguchi-Kuramoto phase lag $\alpha$. |
| `--theta-eta` | | double | `0` | Theta-neuron excitability $\eta$ (alias for setting `-w`). |
| `--theta-pulse-power` | | double | `2` | Theta-neuron pulse power, integer `1..20`. |
| `--mu` | | double | `1` | Stuart-Landau bifurcation parameter. |
| `--fhn-epsilon` | | double | `0.08` | FitzHugh-Nagumo time-scale $\epsilon$. |
| `--fhn-a` | | double | `0.7` | FitzHugh-Nagumo parameter $a$. |
| `--fhn-b` | | double | `0.8` | FitzHugh-Nagumo parameter $b$. |
| `--fhn-current` | | double | `0.5` | FitzHugh-Nagumo input current $I$. |
| `--vdp-mu` | | double | `1` | Van der Pol damping $\mu$. |
| `--rossler-a` | | double | `0.2` | Rossler parameter $a$. |
| `--rossler-b` | | double | `0.2` | Rossler parameter $b$. |
| `--rossler-c` | | double | `5.7` | Rossler parameter $c$. |
| `--lorenz-sigma` | | double | `10` | Lorenz parameter $\sigma$. |
| `--lorenz-rho` | | double | `28` | Lorenz parameter $\rho$. |
| `--lorenz-beta` | | double | `8/3` | Lorenz parameter $\beta$. |
| `--model-param` | | key=value | | Generic model-parameter override; repeatable. |
| `-h` | `--help` | flag | — | Print full manual and exit. |
| `-V` | `--version` | flag | — | Print version and exit. |

`-S / --seed` is accepted by both the unified CLI and all wrappers. Model-preset wrappers accept the same flag set as `nco`; the 11 legacy wrappers also expose the same modern flags through `src/wrappers/common.hpp`.

### 9.13 Quick decision tree

```
Need bit-identical legacy output?
├─ Yes → Use the matching legacy wrapper (§4, §9.11)
└─ No → Use `nco` (unified CLI)

Which model?
├─ Legacy phase dynamics → -M kuramoto | alz
├─ Other phase dynamics → -M sakaguchi-kuramoto | winfree | theta-neuron
├─ Amplitude oscillator → -M stuart-landau
├─ Neuron / relaxation oscillator → -M fitzhugh-nagumo | van-der-pol
└─ Chaotic 3D oscillator → -M rossler | lorenz

Which topology?
├─ Periodic ring → -Z ring -r <range>
└─ Explicit graph → -Z graph -A <adjacency file>

Any control units?
├─ No → omit -c
└─ Yes → -c <n> -m <mode> [-e True]
   ├─ Leaders that broadcast but don't listen → -m influential
   ├─ Nodes that listen only to controls → -m absorbant-controls
   └─ Nodes insulated from controls → -m absorbant-others

Need binarized spacetime matrix?
├─ Yes → -b True -a <model-valid observable, often sin/amplitude/v/x> -t Only -x <transient>
└─ No → -b False

Need sensitivity test?
├─ Yes → -s True (writes pert_* files)
└─ No → omit -s

Need reproducible runs?
├─ Yes → -S <nonzero> [-i file -f starting.txt -u file -v control_units.txt]
└─ No → --seed 0 (clock)
```

---

## 10. Citation & License

### Citation

If you use `nco` in scientific research, please cite this repository and the associated works:

```bibtex
@software{garcia2026nco,
  author       = {Karel García-Gutiérrez},
  title        = {{Nonlinear Coupled Oscillators (nco): High-performance C++17 simulation engine}},
  year         = {2026},
  version      = {1.0.0},
  url          = {https://github.com/karel950505/nonlinear_coupled_oscillators}
}
```

Metadata is also provided in [`CITATION.cff`](CITATION.cff) format for GitHub and Zenodo integration.

### License

This project is licensed under the **GNU General Public License v3.0 or later** ([GPL-3.0-or-later](LICENSE)).

The GNU Scientific Library (GSL), which `nco` links against for ODE integration, is licensed under GPL-3.0; consequently, any distributed binaries of `nco` inherit the requirements of the GPL-3.0 license.


