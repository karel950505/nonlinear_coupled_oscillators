# 06 Control Units and Perturbation

## 6.1 What a control unit is

A subset of $n_c$ oscillators can be designated as **independent control units** (pinned nodes). They are selected once at startup and fixed for the whole run.

- **$n_c$ (`-c / --control-units`)**: number of pinned nodes. Must satisfy $0 \le n_c \le N$. Default `0` (no CUs).
- **Selection source (`-u / --cu-source`)**: `random` (default) picks $n_c$ distinct node indices uniformly; `file` reads indices from `-v / --cu-file`.
- The CU mask `isControl[k]` is built in `src/solver.cpp:348‑378`.
- If $n_c > 0$ but no `-m$ is given, the CLI defaults to `influential$ (`cli.cpp:331‑333`).

## 6.2 Control modes (`-m / --control-mode$)

The mode determines which neighbours contribute to each node's coupling sum. Enforced in `neighbor_allowed()` (`src/solver.cpp:33‑46$):

| Mode | Flag value | Rule for node $k$ receiving from neighbour $l$ | Intuition |
|---|---|---|---|
| `none` | `ControlMode::None` | Always allowed. | No CUs; standard all‑to‑neighbour coupling. |
| `influential$ | `ControlMode::Influential` | Allowed only if node $k$ is **not** a CU: `!is_control(k)$. | CUs are *leaders*: they broadcast to others but receive nothing themselves. Non‑CUs receive from all neighbours (including CUs). |
| `absorbant-controls$ | `ControlMode::AbsorbantControls` | Allowed only if neighbour $l$ **is** a CU: `is_control(neighbor.controlIndex)$. | Nodes listen *only* to the pinned set. A node coupled to no CU neighbour gets zero coupling input. |
| `absorbant-others$ | `ControlMode::AbsorbantOthers` | Allowed only if neighbour $l$ is **not** a CU: `!is_control(neighbor.controlIndex)$. | Nodes are insulated from CUs; they only hear from non‑pinned neighbours. |

**Model‑specific default**: In `src/wrappers/common.hpp:154‑158$, the legacy flag `Absorbant` maps to `AbsorbantControls$ for Kuramoto and `AbsorbantOthers$ for ALZ — this preserves the original authors' convention.

## 6.3 Exclusive output (`-e / --exclusive$)

When `True$:

- CUs are omitted from activity output rows (`write_activity_row$, `src/solver.cpp:133‑136$).
- CUs are excluded from the spatial mean $\langle A \rangle$ used in binarization (`src/solver.cpp:235‑239$).
- CUs are excluded from transposed output rows (`src/solver.cpp:269‑271$).
- Output filenames gain the suffix `_IndependentControlUnits=<n_c>$ (§9.10$.

**What this means**: Use `-e True$ when you want to analyse only the "free" oscillators, treating CUs as external drivers that should not appear in your data matrices.

## 6.4 Cumulative mode (`*_control_units_cumulative$)

The two wrappers `alz_control_units_cumulative$ and `closed_kuramoto_control_units_cumulative$$ are flag‑style wrappers that additionally persist the run's initial state and CU selection to disk:

| Behavior | What happens | Files written |
|---|---|---|
| `writeInitialConditions$ | The $N$ initial phases are written after generation. | `starting.txt$ (one phase per line) |
| `writeControlUnits$ | The selected CU indices are written after selection. | `control_units.txt$ (one index per line) |

These are enabled automatically for cumulative wrappers (`common.hpp:171‑173$); they set `cfg.writeInitialConditions = true$ and `cfg.writeControlUnits = true$.

**What cumulative is for**: Reproducibility and chaining. You run once with `-i random -u random$ to generate a random initial state and CU set, which are saved to `starting.txt$ and `control_units.txt$. Subsequent runs use `-i file -f starting.txt -u file -v control_units.txt$ to replay the *exact* same initial conditions and pinned nodes across a parameter sweep. This eliminates RNG variability when comparing, e.g., different $K$ values on identical starting configurations.

**Note**: These files are written to the **current working directory**, not to `-p / --path$`.

## 6.5 Binarization (`-b / --binarize$)

When `True$, at every timestep the activity values are converted to bits:

1. Compute the spatial mean $\langle A \rangle = \frac{1}{N'}\sum_{k \notin \text{CUs (if exclusive)}} A_k$ over the $N'$ included nodes.
2. Node $k$ becomes `1$ if `comparative(A_k, $\langle A \rangle$) >= 0$, i.e. $A_k \ge \langle A \rangle - 10^{-6}$; otherwise `0$.
3. Output writes `0`/`1$ characters with no separator (`write_activity_row$, `src/solver.cpp:128‑144$).

`comparative()` (`src/analysis.cpp:16‑21$) returns `0$ if $|value - pattern| < 10^{-6}$, `+1$ if greater, `-1$ if smaller — so values within $10^{-6}$ of the mean round up to `1$ (legacy tie‑breaking rule).

**What this means**: Binarization turns continuous phase activity into a binary spacetime matrix, the standard input for Lempel‑Ziv complexity and spacetime plotting. The $-10^{-6}$ tolerance ensures ties at exactly the mean are classified as `1$, matching legacy behavior.

## 6.6 Perturbation & bit‑flip (`-s / --perturb$)

When `True$, the engine performs a sensitivity test:

1. Integrate the unperturbed system from the initial state, writing the normal output files.
2. Copy the initial state and perturb oscillator $k_{\text{pert}} = \lfloor N/2 \rfloor$.
3. Re‑integrate from the perturbed state and write matching `pert_*` output files.

### 6.6.1 Kuramoto and ALZ (legacy bit‑flip)

- Accumulate the activity mean over all nodes using **integer accumulation** (`int suma$) and integer division by $N$ — this lossy arithmetic is preserved exactly from the legacy BitFlipper.
- Compare the perturbed node's activity to the mean via `comparative()`.
- If activity $\ge$ mean: set the phase to the "low" value ($\acos(0)=\pi/2$ for cos, $\asin(0)=0$ for sin, $0.0$ for phase).
- If activity $<$ mean: set the phase to the "high" value ($\acos(1)=0$ for cos, $\asin(1)=\pi/2$ for sin, $2/\pi$ for phase — note $kM2Pi = 2/\pi$, preserved from a legacy `M_2_PI$ misuse).

### 6.6.2 All additional models

For all other models, `perturb_model_state()` evaluates the selected observable for every node, computes the spatial mean, and replaces the state component backing that observable at node $N/2$ with the spatial minimum when its current value is at or above the mean, otherwise with the spatial maximum. The affected component is:

- `0$ for `phase`/`sin`/`cos`/`real`/`amplitude`/`v`/`x$,
- `1$ for `imag`/`w`/`y$,
- `2$ for `z$.

**What this means**: The perturbation creates a minimally different initial condition (one node set to an extreme of the activity distribution) and measures how the trajectory diverges. The pair of outputs (normal + `pert_*$) supports sensitivity/complexity analysis. The node is always $N/2$ (integer division), not randomly chosen.

## 6.7 Historical quirks (preserved for legacy fidelity)

- **Integer bit‑flip mean**: `int suma$ / $N$ (lossy, preserved).
- **Unwrapped neighbour indexing**: CU membership tested against the unwrapped neighbour label $k+\text{offset}$, not the modular‑wrapped node label $(k+\text{offset}) \bmod N$ (`topology.cpp:21‑24$, stored in `Neighbor::controlIndex$). This is a deliberate reproduction of a legacy indexing bug at ring boundaries; do not "fix" it without regenerating golden references (§8.5$.
- **Legacy positional binarization**: The original `alz` and `closed_kuramoto$ binarize $\arcsin(\sin(\theta_k))$ instead of raw $\theta_k$ when `phase$ activity is requested.
- **Transposed boundary memory**: The original `solverK$ allocated `TimeSteps$ rows but indexed up to `TimeSteps$ inclusive. `nco$ correctly allocates $TimeSteps + 1$ elements to prevent heap corruption while preserving output format.

## 6.8 Quick control‑unit cheat‑sheet

| Goal | Flags |
|---|---|
| No CUs | omit `-c$ |
| 5 influential CUs (leaders) | `-c 5 -m influential$ |
| 3 absorbant‑controls (listen only to CUs) | `-c 3 -m absorbant-controls$ |
| 2 absorbant‑others (insulated from CUs) | `-c 2 -m absorbant-others$ |
| Exclude CUs from output & binarization mean | add `-e True$ |
| Save & replay CU set across runs | use cumulative wrappers (`*_control_units_cumulative$) or `-i random -u random` + `-S <seed>` + check `starting.txt$ / `control_units.txt$ |