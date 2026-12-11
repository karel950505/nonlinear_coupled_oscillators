# 05 CLI Reference (unified `nco`)

Parsed by `getopt_long` in `src/cli.cpp:151‑181`.  
All flags are accepted by the unified `nco` executable and by the 8 model‑preset wrappers (`sakaguchi_kuramoto`, `winfree`, `theta_neuron`, `stuart_landau`, `fitzhugh_nagumo`, `van_der_pol`, `rossler`, `lorenz`).  
The 11 legacy wrappers also expose these flags through `src/wrappers/common.hpp`.

## Model & topology

| Flag | Long | Type | Default | Description |
|---|---|---|---|---|
| `-M` | `--model` | string | `kuramoto` | Oscillator model: `kuramoto`, `alz`, `sakaguchi-kuramoto`/`sk`, `winfree`, `theta-neuron`/`theta`/`qif`, `stuart-landau`/`sl`, `fitzhugh-nagumo`/`fhn`, `van-der-pol`/`vdp`, `rossler`, or `lorenz`. |
| `-Z` | `--topology` | string | `ring` | Interaction topology: `ring` or `graph`. |
| `-A` | `--adjacency` | path | `""` | Adjacency matrix file ($N$ rows of binary digits). Required unless a random graph generator is selected. |
| `-Er` | — | double | `0.0` | Erdős‑Rényi directed graph probability $p \in [0,1]$ (implies `-Z graph`, incompatible with `-A`). |
| `-Ws` | — | int, double | $k$ even, $0 < k < N$; $p \in [0,1]$ | Watts‑Strogatz small‑world (implies `-Z graph`, incompatible with `-A`). |
| `-Ba` | — | int | $1 \le m < N$ | Barabási‑Albert scale‑free (implies `-Z graph`, incompatible with `-A`). |
| `-Gr` | — | double | `0.0` | **Gradual ring reconnection**: start from the `-r` nearest‑neighbor ring and rewire each edge with probability $\lambda \in [0,1]$ (implies `-Z graph`; incompatible with `-A$). $\lambda=0$ is the pure ring; $\lambda=1$ is a randomized graph with the same edge count. Uses `-r` as the base ring range (default `1`). |

## Integration parameters

| Flag | Long | Type | Default | Description |
|---|---|---|---|---|
| `-N` | `--oscillators` | int | required | Total number of oscillators $N$ ($N > 0$). |
| `-T` | `--time` | int | required | Total simulation time $T$; integration steps $= T / \Delta t$. |
| `-d` | `--delta` | double | required | Timestep $\Delta t$ ($steps = T / \Delta t$). |
| `-r` | `--range` | int | required | Ring coupling radius $r \neq 0$. Ignored for graph topologies (default `1` for generated graphs). |
| `-w` | `--W` | double | `0.0$ | Natural frequency / drive $W_k$; for the theta‑neuron this is the excitability $\eta$. Ignored by FHN, VdP, Rossler, Lorenz. |
| `-g` | `--gamma` | double | `0.0$ | Self‑feedback $\Gamma_k$; valid only for Kuramoto, ALZ, and Sakaguchi‑Kuramoto. |
| `-k$ | `--K` | double | `0.0$ | Coupling constant $K$. Alternates as $(-1)^k K$ for Kuramoto/ALZ; uniform for all other models. |
| `--tol` | — | double | `1e-6` | GSL adaptive RKF45 absolute tolerance. |
| `--param-file` | — | path | `""$ | Legacy parameter file with per‑node $W_k, \Gamma_k, K_k, \theta_k(0)$. |
| `--model-param` | — | key=value | `""$ | Generic model‑parameter override; repeatable (e.g. `--model-param alpha=0.5`). |

## Observables & formatting

| Flag | Long | Type | Default | Description |
|---|---|---|---|---|
| `-p$ | `--path` | path | `.//` | Output directory (must end with `/`). |
| `-a$ | `--activity$ | string | model-specific | Observable: phase models `phase`/`sin`/`cos`; Stuart‑Landau adds `amplitude`/`real`/`imag`; FHN `v`/`w`; VdP `x`/`y`; Rossler/Lorenz `x`/`y`/`z$. |
| `-b$ | `--binarize$ | bool | `False$ | Binarize activity against spatial mean: $1$ if $A_k \ge \langle A \rangle - 10^{-6}$, else $0$. |
| `-t$ | `--transposed$ | tristate | `False$ | Layout: `False` (standard), `True` (both), `Only` (transposed only). |
| `-x$ | `--transient$ | int | `0$ | Leading timesteps dropped from transposed files. |
| `-s$ | `--perturb$ | bool | `False$ | Single‑site perturbation test; writes matching `pert_*` files. |
| `-c$ | `--control-units$ | int | `0$ | Number of independent control units $n_c$ ($0 \le n_c \le N$). |
| `-m$ | `--control-mode$ | string | `none$ | CU coupling rule: `none`, `influential`, `absorbant-controls`, `absorbant-others`. |
| `-e$ | `--exclusive$ | bool | `False$ | Exclude control units from outputs and binarization mean. |
| `-u$ | --cu-source$ | string | `random$ | CU index source: `random` or `file`. |
| `-v$ | --cu-file$ | path | `""$ | Path to CU indices file (required if `-u file`). |
| `-i$ | --ic-source$ | string | `random$ | Initial‑state source: `random` or `file`. |
| `-f$ | --ic-file$ | path | `""$ | Initial‑state file with $N \times d$ node‑major floats (required if `-i file`). |
| `-S$ | --seed$ | uint64 | `0$ | RNG seed; `0` seeds from system time (legacy), nonzero = deterministic. |

## Model‑specific parameters

| Flag | Model | Default |
|---|---|---|
| `--phase-lag` | Sakaguchi‑Kuramoto | `0$ |
| `--theta-eta$ | Theta‑neuron | `0$ (alias for setting `-w$) |
| `--theta-pulse-power$ | Theta‑neuron | `2$ (integer `1..20$) |
| `--mu$ | Stuart‑Landau | `1$ |
| `--fhn-epsilon`, `--fhn-a`, `--fhn-b`, `--fhn-current$ | FitzHugh‑Nagumo | `0.08`, `0.7`, `0.8`, `0.5$ |
| `--vdp-mu$ | Van der Pol | `1$ |
| `--rossler-a`, `--rossler-b`, `--rossler-c$ | Rossler | `0.2`, `0.2`, `5.7$ |
| `--lorenz-sigma`, `--lorenz-rho`, `--lorenz-beta$ | Lorenz | `10`, `28`, `8/3$ |

## Generator mutual exclusion

Only **one** graph‑generation flag may be active per run. The following pairs are mutually exclusive and will produce an error if combined (order‑independent):

- `-Er` / `--er` with `-Ws`, `-Ba`, `-Gr`, or `--ws`, `--ba`.
- `-Ws` with `-Ba`, `-Gr`, `-Er`.
- `-Ba` with `-Gr`, `-Ws`, `-Er`.
- `-Gr` with `-Ws`, `-Ba`, `-Er`.

(All other flag combinations are independent; e.g. `-c -m influential -s True` may be used with any generator.)

## Output filename conventions

Generated by `modern_filename()` (`src/filenames.cpp`). Six‑decimal formatting via `format_double()` (e.g. `2.000000$).

- **No control units**: `[pert_][binarized_]activity_<a>_W=.._Gamma=.._K=.._N=.._T=.._deltaT=.._range=..[generator=..].dat`
- **With control units**: Same as above + `_IndependentControlUnits=<n_c>`.
- **Transposed**: `transposed_[pert_][binarized_]activity_…` (note: graph solvers use `[pert_]transposed_binarized_activity_…`).
- **Model additional models** (`sakaguchi-kuramoto` through `lorenz`): `[transposed_][pert_][binarized_]<observable>_model=<model>_N=.._T=.._deltaT=.._range=..[params][_IndependentControlUnits=<n_c>].dat$.

The prefix order is `transposed_`, then `pert_`, then `binarized_$ (modern naming). For graph naming the order is `pert_` then `transposed_` (legacy‑preserved ordering).

## Informational

| Flag | Long | Description |
|---|---|---|
| `-h$ | `--help$ | Display full manual and exit. |
| `-V$ | --version$ | Print version and exit. |

## Usage notes

- `-p` **must** end with `/`.
- If `-Z graph` is selected without a random generator flag, `-A <file>` **must** be provided.
- `-Gr` cannot be combined with `-A`, `-Er`, `-Ws`, or `-Ba`; any such combination errors out (order‑independent).
- `-r` defaults to `1` if omitted for ring/topology that requires it.
- `--seed 0` uses the system clock; any nonzero value gives a reproducible run.
- Model‑specific flags (`--phase-lag`, `--mu`, etc.) are only valid for the corresponding model; passing them to other models may be ignored or error.
- The `--model-param` flag can be repeated to override several parameters in a single run.