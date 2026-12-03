# Nonlinear Coupled Oscillators (`nco`)

A modernized, high-performance, and mathematically verified C++17 simulation framework for studying collective dynamics, chimera states, synchronization, and Lempel-Ziv complexity in nonlinearly coupled oscillator systems.

This library replaces and unifies the legacy master's thesis research code (`original_implementations/`) into a single, cohesive engine (`nco`) while providing drop-in compatibility executables that maintain 100% bit-for-bit numerical parity with existing scripts and downstream analysis pipelines.

---

## Table of Contents

1. [Physical Models & Governing Equations](#physical-models--governing-equations)
   - [Adler-Kuramoto Model](#adler-kuramoto-model)
   - [Adler-Alonso-Zanette (ALZ) Model](#adler-alonso-zanette-alz-model)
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

---

## Physical Models & Governing Equations

The engine integrates systems of $N$ coupled phase oscillators $\theta_k(t) \in [0, 2\pi)$ for $k \in \{0, \dots, N-1\}$ using the adaptive Runge-Kutta-Fehlberg 4(5) solver (`gsl_odeiv2_step_rkf45`) provided by the GNU Scientific Library (GSL).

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

### Topologies: Ring vs. Graph

1. **1D Periodic Ring (`--topology ring`)**:
   Oscillators are arranged on a regular periodic 1D lattice of size $N$. Oscillator $k$ couples to all neighbours within a symmetric range $r \ge 1$:
   $$\mathcal{N}_k = \{(k + \delta) \pmod N \mid \delta \in [-r, r], \delta \neq 0\}$$
   Each edge has unit weight $A_{kl} = 1.0$.

2. **Complex Network / Graph (`--topology graph`)**:
   Connectivity is defined by an explicit adjacency matrix loaded via `-A / --adjacency`. For modern graph solvers, each row is a sequence of `0` and `1` characters representing directed/undirected links. For legacy `kuramoto_random_graph`, arbitrary floating-point weights $A_{kl}$ are supported.

### Independent Control Units

A subset of $n_c$ oscillators can be designated as **independent control units** (pinned nodes):

- **`influential`**: Control units exert coupling onto the network, but only non-control units receive coupling:
  $$\frac{d\theta_k}{dt} = W_k + \Gamma_k \cos(\theta_k) + \begin{cases} K_k \sum_l A_{kl} \mathcal{F}(\theta_k, \theta_l) & \text{if } k \notin \mathcal{CU} \\ 0 & \text{if } k \in \mathcal{CU} \end{cases}$$
- **`absorbant-controls`** (Adler-Kuramoto Absorbant): Oscillators only receive coupling from neighbours that are control units:
  $$\mathcal{N}_k^{\text{active}} = \{l \in \mathcal{N}_k \mid l \in \mathcal{CU}\}$$
- **`absorbant-others`** (ALZ Absorbant): Oscillators only receive coupling from neighbours that are *not* control units:
  $$\mathcal{N}_k^{\text{active}} = \{l \in \mathcal{N}_k \mid l \notin \mathcal{CU}\}$$
- **`exclusive` (`-e True`)**: Excludes control unit oscillators from the output files and from the spatial mean calculation during binarization.

### Perturbation & Bit-Flip Protocol

When perturbation testing is enabled (`-s / --perturb True`), the engine solves the unperturbed system, then applies a single-site bit-flip perturbation to oscillator $k_{\text{pert}} = \lfloor N/2 \rfloor$:
$$\theta_{k_{\text{pert}}}^{\text{pert}} = \begin{cases} \arcsin(0) & \text{if } \sin(\theta_{k_{\text{pert}}}) \ge \frac{1}{N}\sum_j \sin(\theta_j) \\ \arcsin(1) & \text{otherwise} \end{cases}$$
and integrates the perturbed trajectory to output matching `pert_*` files for sensitivity and complexity comparison.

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
- `nco_unit_tests`: Unit test runner.

### Running the Test Suite

```bash
ctest --test-dir build --output-on-failure
```

The test suite runs:
- `unit_tests`: Validates mathematical helper functions, filenames, graph construction, bit-flip arithmetic, and parsers.
- `golden_*`: 13 end-to-end integration tests that compare wrapper outputs bit-for-bit against verified golden references.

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
| `-M` | `--model` | string | `kuramoto` | Nonlinearity model: `kuramoto` or `alz`. |
| `-Z` | `--topology` | string | `ring` | Interaction topology: `ring` or `graph`. |
| `-A` | `--adjacency` | path | `""` | Adjacency matrix file ($N$ rows of binary digits, required for `graph`). |
| **Integration Parameters** | | | | |
| `-N` | `--oscillators` | int | required | Total number of oscillators ($N > 0$). |
| `-T` | `--time` | int | required | Total simulation time ($T > 0$). |
| `-d` | `--delta` | double | required | Timestep $\Delta t$ ($steps = T / \Delta t$). |
| `-r` | `--range` | int | required | Nearest-neighbour coupling range ($r \neq 0$). |
| `-w` | `--W` | double | `0.0` | Natural frequency parameter $W$. |
| `-g` | `--gamma` | double | `0.0` | Self-feedback parameter $\Gamma$. |
| `-k` | `--K` | double | `0.0` | Interaction coupling constant $K$ (alternating $(-1)^k K$). |
| | `--tol` | double | `1e-6` | GSL adaptive RKF45 absolute tolerance. |
| | `--param-file` | path | `""` | Legacy parameter file containing heterogeneous $W_k, \Gamma_k, K_k, \theta_k(0)$. |
| **Observables & Formatting** | | | | |
| `-p` | `--path` | path | `./` | Directory where output files are written. |
| `-a` | `--activity` | string | `phase` | Activity transform: `phase` (angle), `sin`, or `cos`. |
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
| `-i` | `--ic-source` | string | `random` | Phase source: `random` or `file`. |
| `-f` | `--ic-file` | path | `""` | Path to initial conditions file ($N$ phase floats). |
| | `--seed` | uint64 | `0` | Deterministic RNG seed ($0 = \text{system clock}$). |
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
    --seed 424242 \
    -p ./results/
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
