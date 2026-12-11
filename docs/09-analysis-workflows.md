# 09 Analysis Workflows

Once simulation outputs are generated, standard research analysis proceeds as follows.

## 9.1 Lempel‑Ziv complexity

```bash
# 1. Run simulation and produce transposed binarized matrix
./build/nco -M alz -Z ring -N 200 -T 500 -d 0.1 -r 2 \
    -w 0.4 -g 0.3 -k 0.6 \
    -a sin -b True -t Only -x 100 \
    -p ./results/

# 2. Compute Lempel‑Ziv complexity (external tool)
./original_implementations/LempelZivDev/LempelZiv \
    -u ./results/transposed_binarized_activity_sin_...dat \
    -o ./results/complexity.lz76
```

## 9.2 Spacetime matrix (WolframScript)

```bash
wolframscript -file ./original_implementations/Scripts/wolframscript/space_time_matrix_builder.wls \
    ./results/transposed_binarized_activity_sin_...dat
```

## 9.3 Order parameter & mean phase (Python)

```python
import numpy as np

# Load transposed activity (oscillators × time)
A = np.loadtxt('./results/transposed_binarized_activity_sin_...dat')
# Order parameter
r = np.abs(np.mean(np.exp(1j * np.loadtxt('./results/activity_phase_...dat')), axis=1))
mean_phase = np.angle(np.mean(np.exp(1j * np.loadtxt('./results/activity_phase_...dat')), axis=1))
# Time‑averaged order parameter
r_bar = np.mean(r)
```

## 9.4 Comparative / mean‑phase (built‑in)

The engine provides `comparative()`, `order_parameter()`, and `mean_phase()` in `src/analysis.cpp` (wrapped for Python via optional bindings; currently C++ only).  Use the golden test outputs as input for custom scripts.

## 9.5 Typical analysis pipeline

```bash
# 1. Determine parameter sweep (e.g. λ or K)
for lam in 0.0 0.2 0.4 0.6 0.8 1.0; do
  ./build/nco -M kuramoto -Gr $lam -N 100 -T 50 -d 1.0 -r 1 -k 1.0 -p ./sweep_$lam/
done

# 2. Extract order parameter (custom script or Python)
# 3. Plot r vs λ (gnuplot/Matplotlib)
# 4. Identify small‑window regime (λ ≈ [log N/(Nr), 0.5])
```

## 9.6 Output file conventions (quick reference)

| File type | Naming pattern |
|---|---|
| Standard activity | `activity_phase_W=2.000000_Gamma=0.000000_K=1.000000_N=30_T=10_deltaT=1.000000_range=1.dat` |
| Transposed | `transposed_activity_phase_...` |
| Binarized | `binarized_activity_phase_...` |
| Perturbed | `pert_activity_phase_...` |
| Cumulative IC | `starting.txt$ |
| Cumulative CUs | `control_units.txt$ |

## 9.7 Transitions map — spatial LZ h/E (massive runs)

For systematic `(ω, γ)` sweeps over many ring-reconnection probabilities `λ`, use `scripts/transitions_map.py`. It runs `nco` on each grid point, writes per-λ CSV checkpoints (`runs/run_<sig>/checkpoint_lambda_<λ>.csv`), estimates spatial **h** (LZ entropy density) and **E** (effective-measure complexity) on the binarised sin-activity, and emits prefixed PNG/PDF maps in `--plots-dir`.

**Minimal example** (one Kuramoto point):

```bash
python3 scripts/transitions_map.py \
    --model kuramoto \
    --N 500 --T 2000 --last 100 \
    --grid-size 1 --lambdas 0 \
    --e-mode final \
    --runs-dir /tmp/test_runs \
    --lempel-dir /tmp/test_lempel \
    --plots-dir /tmp/test_plots \
    --jobs 1 --no-progress --dpi 80
```

Key behaviors:

- Supported models: `kuramoto` (aliases `ck`, `adler-kuramoto`), `alz` (`alonso`, `adler-alonso`), `sakaguchi-kuramoto` (`sakaguchi`, `sk`).
- `--grid-size N` builds an N × N `(ω, γ)` grid **per λ**; total points = `n_omega × n_gamma × len(lambdas)`.
- `--last` must satisfy `0 < last < T/dt`.
- Checkpoints allow **resuming** interrupted runs (re-run without `--fresh`; only missing points are recomputed).
- `KeyboardInterrupt` keeps written checkpoints; exit status `130`.
- LZ scratch is removed on success unless `--keep-intermediate`; CSV checkpoints are always retained.
- **Remote machines:** missing `numpy`/`matplotlib` are installed automatically into a private venv under `$XDG_CACHE_HOME/transitions_map/`; if venv creation is unavailable (e.g. Debian without `python3-venv`, no root), the script falls back to a user-site pip install unless `--no-user-install` is given. On non‑TTY hosts use `--auto-install-deps` to proceed without prompting. Full details: [transitions-map §6](scripts/transitions-map.md#6-dependency-management).

Full reference: [transitions-map](scripts/transitions-map.md).

---
*For detailed Python/Mathematica scripts, see the external implementations directory and the WolframScript examples.*