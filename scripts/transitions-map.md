# transitions_map.py – Spatial LZ h/E maps for Adler‑Kuramoto‑family models

## 1. Overview

`transitions_map.py` sweeps a (`ω`, `γ`) grid for each ring‑reconnection probability **λ**,
runs the bundled `nco` simulator, writes the final binarised **sin‑activity**, and
estimates spatial **h** (LZ entropy density) and **E** (effective‑measure complexity) for
the last `last` snapshots.

* **h** – mean of `lz76EntropyDensity` over the non‑constant snapshots.  
* **E** – taken from either the *final* snapshot (`--e‑mode final`, the default) or
  averaged over the last `--last` snapshots (`--e‑mode mean`).  
* Checkpoint CSVs are retained under `runs/run_<signature>/` after a successful run;
  raw LZ scratch files are removed unless `--keep‑intermediate` is given.  
* Checkpoints allow **resuming** interrupted runs.

The script is the new portable workflow that replaces the older `phase_map.py` and
`entropy.py` tools while preserving the same scientific definitions.

---

## 2. Quick‑Start (single‑point example)

```bash
# one Kuramoto point, ω=2, γ=2, λ=0, N=500, T=2000, last=100
python3 transitions_map.py \
    --model kuramoto \
    --N 500 --T 2000 --last 100 \
    --grid-size 1 \
    --lambdas 0 \
    --e-mode final \
    --runs-dir /tmp/test_runs \
    --lempel-dir /tmp/test_lempel \
    --plots-dir /tmp/test_plots \
    --jobs 1 --no-progress --dpi 80
```

*Result*: checkpoints appear in `/tmp/test_runs/run_<hash>/checkpoint_lambda_0.000000.csv`,
LZ scratch is removed, plots `h_kuramoto_lambda_0.000000.png` and
`E_kuramoto_lambda_0.000000.png` appear in `/tmp/test_plots`.

---

## 2. Supported Models

| Model (`-M`) | Aliases | Description |
|--------------|---------|-------------|
| `kuramoto` | `ck`, `adler-kuramoto` | Adler‑Kuramoto phase model |
| `alz` | `alonso`, `adler-alonso` | Adler‑Alonso‑Zanette phase model |
| `sakaguchi-kuramoto` | `sakaguchi`, `sk` | Kuramoto with phase‑lag α |

Other `nco` models are **not** compatible with this `h(ω,γ)` workflow.

---

## 3. CLI Reference (full flag list)

All flags are documented by `python3 transitions_map.py --help`.  
Below are the most important ones, grouped by topic.

### 3.1 Core parameters

| Flag | Default | Description |
|------|---------|-------------|
| `--model` | `kuramoto` | Oscillator model (see table 2.1). |
| `--phase‑lag` | `0.0` | Sakaguchi‑Kuramoto phase‑lag α; only valid with `--model sakaguchi‑kuramoto`. |
| `--grid-size` | `None` → `100` | N × N (`ω`, `γ`) grid **per λ**. |
| `--n‑omega` / `--n‑gamma` | `None` → derived from `--grid-size` | Override the two axes independently. |
| `--omega‑min / --omega‑max` | `0.0` / `2π` | ω‑range (radians). |
| `--gamma‑min / --gamma‑max` | `0.0` / `2π` | γ‑range. |
| `--lambdas` | `(0, 0.005, 0.01, 0.02, 0.05, 0.1, 0.25, 0.5, 1.0)` | λ‑reconnection probabilities (deduplicated). |
| `--last` | `100` | Number of final timesteps used for spatial h/E. **Must satisfy** `0 < last < T/dt`. |
| `--emc‑max‑block` | `8` | Maximum block size for the Chao‑Shen estimator. |
| `--log‑base` | `2` | Logarithm base for LZ. |
| `--emc‑method` | `chao‑shen` | Effective‑measure estimator: `chao‑shen` or `shuffle`. |
| `--e‑mode` | `final` | `final` → only the **last** spatial snapshot; `mean` → average over the last `--last` snapshots. |
| `--jobs` | `max(1, min(32, cpu_count or 1))` | Number of concurrent parameter points (default 12). |
| `--timeout` | `600.0 s` | Per‑command timeout for nco/lz. |
| `--dpi` | `300` | PNG resolution. |

### 3.2 Files & Checkpoints

| Flag | Default | Description |
|------|---------|-------------|
| `--runs‑dir` | `./runs` | Directory that receives `run_<sig>/checkpoint_lambda_*.csv`. |
| `--lempel‑dir` | `./lempel` | Temporary LZ input/output directory (scratch). |
| `--plots‑dir` | `./plots` | Destination of all PNG/PDF figures (model‑prefixed). |
| `--keep‑intermediate` | *off* | If **on**, the LZ scratch directory (`lempel/lz_<sig>/`) **is** kept after success; CSV checkpoints are **always** retained. |
| `--fresh` | *off* | Discard an existing checkpoint for the current configuration. |
| `--check‑deps` | *off* | Report Python/executable dependencies and exit. |
| `--install‑deps / --auto‑install‑deps` | *off* | Install missing `numpy`, `matplotlib` into a private venv. Falls back to a user-site pip install when venv creation is unavailable (e.g. Debian without `python3-venv` and no root access). |
| `--deps‑dir` | `None` | Custom location for the auto‑installed venv. |
| `--no-user-install` | *off* | Disable the automatic user-site pip install fallback. |

### 3.3 Progress & Interrupt

* `--progress‑interval` (default `0.1 s` on TTY, `10 s` otherwise).  
* `--no‑progress` disables the live TTY display.  
* **KeyboardInterrupt** (`Ctrl‑C`) terminates the run **and keeps** the checkpoints that have already been written; exit status `130`.  
* Any other exception prints the error and exits with `1`.

### 3.4 Signature & Resume

* A **signature** (first 12 hex digits of a SHA‑1 hash) encodes all run parameters **except** the `λ` values themselves (they are part of the payload).  
* The signature is used for the directory name `run_<sig>` and the CSV files `checkpoint_lambda_<λ>.csv`.  
* `--fresh` removes the whole `run_<sig>/` and `lz_<sig>/` directories before the run starts.  
* On resume, `load_checkpoint` reads the CSV and **only** recomputes points that are still missing; the script then appends new rows to the same CSV.

---

## 4. What the script actually computes (scientific background)

| Quantity | How it is obtained | Remarks |
|----------|-------------------|---------|
| **h** (entropy density) | `lz76EntropyDensity` from the **last** `last` spatial snapshots, averaged (or only the final snapshot if `--e‑mode final`). | The spatial snapshots are built from the **binarised** sin‑activity: at each timestep `t` each oscillator `k` becomes `1` if `sin θ_k(t) ≥ ⟨sin θ⟩ − 10⁻⁶`, else `0`. |
| **E** (effective‑measure complexity) | `emc.value` from the LZ JSON output (`--emc‑method chao‑shen` or `shuffle`). Averaged over the same snapshots as **h** unless `--e‑mode final`. | The Chao‑Shen estimator can be **zero** for constant or IID‑random patterns; the `shuffle` estimator generally yields non‑zero values for such patterns. |
| **Zero‑constant handling** | `--no‑zero‑constant` flag forces the raw LZ values even for spatially constant snapshots. | By default constant snapshots are set to `h = E = 0`. |
| **Reference lines** | Only for `kuramoto`: γ = ω (solid) and γ = √(ω² + 4K²) (dashed). | Skipped for `alz` and `sakaguchi‑kuramoto` with a warning message. |

---

## 5. Output Naming Conventions

| File type | Prefix / Stem | Example |
|-----------|---------------|---------|
| **h‑map** | `h_<modeltag>_lambda_<λ>` | `h_kuramoto_lambda_0.000000.png` |
| **E‑map** | `E_<modeltag>_lambda_<λ>` | `E_kuramoto_lambda_0.000000.png` |
| **Combined h‑maps** | `h_maps_<modeltag>_by_lambda` | `h_maps_kuramoto_by_lambda.png` |
| **Combined E‑maps** | `E_maps_<modeltag>_by_lambda` | `E_maps_kuramoto_by_lambda.png` |
| **CSV checkpoint** | `checkpoint_lambda_<λ>.csv` | `checkpoint_lambda_0.000000.csv` |
| **LZ scratch** | `lz_<sig>/l<λidx>_o<ωidx>_g<γidx>.txt/json` (removed on success unless `--keep‑intermediate`). |  |

* `<modeltag>` = `kuramoto`, `alz`, or `sakaguchi_kuramoto_α<α>` if α ≠ 0.  
* `<λ>` is the 6‑decimal lambda tag (`lambda_tag`).  

All files are written relative to `--plots‑dir`; the `runs/` directory is **always** under the script’s working directory (or the value of `--runs‑dir`).

---

## 5. Example Use‑Cases

| Goal | Command (isolated dirs) | What you get |
|------|------------------------|--------------|
| **Quick sanity check** – one λ, small grid | `python3 transitions_map.py --model kuramoto --grid-size 1 --omega‑min 2 --omega‑max 2 --gamma‑min 2 --gamma‑max 2 --lambdas 0 --N 500 --T 2000 --last 100 --e‑mode final --runs‑dir /tmp/x/runs --lempel‑dir /tmp/x/lempel --plots‑dir /tmp/x/plots --jobs 1` | One CSV, two PNGs (`h_…`, `E_…`). |
| **Mean‑E mode** (average over the last *last* snapshots) | `… --e‑mode mean` | Same structure but `e‑mode` tag in the CSV and plot label (`E (mean of last N)`). |
| **Shuffle estimator** (often nonzero for random patterns) | `… --emc‑method shuffle --e‑mode mean` | Uses `lz76RandomShuffleComplexity.value`. |
| **Production 30 × 30 map** (default λ‑set) | `python3 transitions_map.py --model kuramoto --grid-size 30 --jobs 12 --progress‑interval 30 --e‑mode final` | 8100 points → ~1 h on 12 cores; checkpoints in `runs/run_<sig>/`; plots prefixed `h_kuramoto_…`, `E_kuramoto_…`. |
| **Resume after interruption** | Run the same command again (without `--fresh`). The script reads the existing CSV and only launches the still‑missing points. | Checkpoints are **preserved**; new plots overwrite only the missing λ‑panels. |
| **Run with robust colour limits** | `… --robust‑scale` | `vmin/vmax` computed from the 1 % and 99 % percentiles of the stacked maps. |
| **Background long‑run** | `nohup python3 -u transitions_map.py … > log.txt 2>&1 &` | All output (including progress) goes to `log.txt`; you can `kill -INT <pid>` to stop gracefully and keep checkpoints. |

---

## 6. Dependency Management

* **Python** ≥ 3.9.  
* **Packages**: `numpy ≥ 1.23`, `matplotlib ≥ 3.6`.  
* **Bundled executables** (Linux x86‑64): `nco` (build via `cmake --build build -j` → `build/nco`), `lzcomplexity v3.0.0` (<https://github.com/pleros-ai/lzcomplexity>; make it available on PATH).  
* `--check‑deps` prints a status table; `--install‑deps` / `--auto‑install‑deps` create a venv under `$XDG_CACHE_HOME/transitions_map/venv‑pyXY` (or under `--deps‑dir`).  
* The first run automatically **bootstraps** the venv if the packages are missing; after that the script uses the installed environment.  
* **Robust fallback chain for remote machines:** if venv creation is unavailable (e.g. Debian without `python3-venv`, no root access), the script falls back to a **user-site pip install** (`pip install --user`), controlled by `--no-user-install` (enabled by default). If `pip` itself is missing, it bootstraps pip via `get-pip.py` before the user-site install. On non-TTY/remote machines, use `--install-deps` or `--auto-install-deps` to proceed without prompting.

---

## 5. Scientific Caveats (what the script does **not** do)

* **Only gamma‑using models** (kuramoto, alz, sakaguchi‑kuramoto) are supported; other `nco` models will error out.  
* **h/E are spatial LZ estimates** on binarised *sin* activity; they are **not** the temporal E used in the manuscript’s `plot_temporal_E.py`.  
* **E = 0** is physically meaningful for constant or random spatial patterns; it does **not** necessarily indicate a bug.  
* **λ** is a *reconnection probability*, **not** a coupling strength.  
* **Checkpoints** are per‑configuration; if you change any parameter (λ, grid, model, etc.) the signature changes and a new run directory is created.  
* The script **does not** save raw nco output files; only the CSV checkpoints and the final PNG/PDF plots are retained (unless `--keep‑intermediate` is used).  

---

## 8. Scientific Caveats (what the script does **not** do)

* **Only gamma‑using models** (kuramoto, alz, sakaguchi‑kuramoto) are supported; other `nco` models will error out.  
* **h/E are spatial LZ estimates** on binarised *sin* activity; they are **not** the temporal E used in the manuscript’s `plot_temporal_E.py`.  
* **E = 0** is physically meaningful for constant or random spatial patterns; it does **not** necessarily indicate a bug.  
* **λ** is a *reconnection probability*, **not** a coupling strength.  
* **Checkpoints** are per‑configuration; if you change any parameter (λ, grid, model, etc.) the signature changes and a new run directory is created.  
* The script **does not** save raw nco output files; only the CSV checkpoints and the final PNG/PDF plots are retained (unless `--keep‑intermediate` is used).  

---

## 9. Scientific Caveats (what the script does **not** do)

* **Only gamma‑using models** (kuramoto, alz, sakaguchi‑kuramoto) are supported; other `nco` models will error out.  
* **h/E are spatial LZ estimates** on binarised *sin* activity; they are **not** the temporal E used in the manuscript’s `plot_temporal_E.py`.  
* **E = 0** is physically meaningful for constant or random spatial patterns; it does **not** necessarily indicate a bug.  
* **λ** is a *reconnection probability*, **not** a coupling strength.  
* **Checkpoints** are per‑configuration; if you change any parameter (λ, grid, model, etc.) the signature changes and a new run directory is created.  
* The script **does not** save raw nco output files; only the CSV checkpoints and the final PNG/PDF plots are retained (unless `--keep‑intermediate` is used).  

---

## 9. Scientific Caveats (what the script does **not** do)

* **Only gamma‑using models** (kuramoto, alz, sakaguchi‑kuramoto) are supported; other `nco` models will error out.  
* **h/E are spatial LZ estimates** on binarised *sin* activity; they are **not** the temporal E used in the manuscript’s `plot_temporal_E.py`.  
* **E = 0** is physically meaningful for constant or random spatial patterns; it does **not** necessarily indicate a bug.  
* **λ** is a *reconnection probability*, **not** a coupling strength.  
* **Checkpoints** are per‑configuration; if you change any parameter (λ, grid, model, etc.) the signature changes and a new run directory is created.  
* The script **does not** save raw nco output files; only the CSV checkpoints and the final PNG/PDF plots are retained (unless `--keep‑intermediate` is used).  

---

## 10. How to Verify the Documentation

1. **Run the help** and confirm every flag listed matches the script’s `argparse` code:  

   ```bash
   python3 transitions_map.py --help > /dev/null
   ```

2. **Run a one‑point test** with `--e‑mode mean` and `--emc‑method shuffle`; the CSV should contain non‑zero `E` values for random patterns.  

3. **Compare signatures**: run the same command twice; the first time the signature will be, e.g., `1aeb305aeae1` (mean‑only). Running with `--e‑mode final` will produce a *different* signature; old checkpoints are **not** reused.  

4. **Inspect the CSV** with pandas or a text editor: columns are `i,j,omega,gamma,h,E`.  

5. **Run the production 30 × 30 map** (see the “Quick‑Start” section) and verify that the new prefixed plots appear while the old unprefixed black `E_lambda_*.png` files remain untouched.

---

## 5. How to paste this into `README.md`

```bash
cat > README.md <<'EOF'
<paste the entire block above>
EOF
```

(Or open `README.md` in your favourite editor and paste the content.)

--- 

**End of README content**.