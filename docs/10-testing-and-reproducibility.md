# 10 Testing and Reproducibility

## 10.1 Build and test suite

```bash
# Configure (out‑of‑source)
cmake -B build -DCMAKE_BUILD_TYPE=Release -DNCO_BUILD_TESTS=ON

# Compile
cmake --build build -j

# Run all tests
ctest --test-dir build --output-on-failure
```

### Test breakdown

| Category | Tests | Description |
|---|---|---|
| `unit_tests` | 1 | C++ unit tests: helpers, filenames, graph construction, bit‑flip arithmetic, parsers, model RHS/observables, validation. |
| `golden_*` | 26 | End‑to‑end integration tests.  Legacy cases are bit‑exact; chaotic cases (rossler, lorenz) use tight relative/absolute tolerances (`rtol=1e‑6`, `atol=1e‑8$ for rossler_gr). |

**Total**: 27 ctest targets (23 original + 4 new `-Gr$ cases).

## 10.2 Golden test cases

| Case | Wrapper | Flags (example) | Tolerance |
|---|---|---|---|
| `alz_sin` | `alz` (positional) | `- sin` | bit‑exact |
| `alz_cos` | `alz` | `- cos` | bit‑exact |
| `alz_phase` | `alz` | `- phase` | bit‑exact |
| `ck_sin` | `closed_kuramoto` | `- sin` | bit‑exact |
| `ck_cos` | `closed_kuramoto` | `- cos` | bit‑exact |
| `ck_phase` | `closed_kuramoto` | `- phase` | bit‑exact |
| `krg` | `kuramoto_random_graph` | (adjacency input) | bit‑exact |
| `alz_noinput` | `alz_no_input_needed` | (flags) | bit‑exact |
| `ck_noinput` | `closed_kuramoto_no_input_needed` | (flags) | bit‑exact |
| `alz_graph` | `alz_graph` | (flags, `-A$ or generator) | bit‑exact |
| `ck_graph` | `closed_kuramoto_graph` | (flags, generator) | bit‑exact |
| `alz_cu` | `alz_control_units` | `-c 3 -m influential` | bit‑exact |
| `ck_cu` | `closed_kuramoto_control_units` | `-c 3 -m influential` | bit‑exact |
| `sk_sin` | `sakaguchi_kuramoto` | `- sin` | tolerance `rtol=1e‑6, atol=1e‑8$ |
| `winfree_sin` | `winfree` | `- sin` | tolerance |
| `theta_sin` | `theta_neuron` | `- sin` | tolerance |
| `sl_amp` | `stuart_landau` | `- amplitude` | tolerance |
| `fhn_v` | `fitzhugh-nagumo` | `- v` | tolerance |
| `vdp_x` | `van-der-pol` | `- x` | tolerance |
| `sl_graph_cu` | `stuart_landau` | `-Z graph -A adj.dat -c 2 -m influential` | tolerance |
| `rossler_x` | `rossler` | `-Z ring -k 0.1 -a x` | `rtol=1e‑6, atol=1e‑8$ |
| `lorenz_x` | `lorenz` | `-Z ring -k 0.1 -a x` | `rtol=1e‑6, atol=1e‑8$ |
| `gr_lambda0` | unified `nco` | `-Gr 0.0` | tolerance |
| `gr_lambda05` | unified `nco` | `-Gr 0.05` | tolerance |
| `gr_lambda1` | unified `nco` | `-Gr 1.0` | tolerance |
| `rossler_gr` | unified `nco` | `-Gr 0.3 -M rossler` | `rtol=1e‑6, atol=1e‑8$ |

*All golden cases are stored in `tests/golden/ref/<case>/$` and compared by `tests/run_golden_tests.py$`.

## 10.3 Reproducibility

- A **nonzero** `--seed` (`-S`) gives a deterministic, reproducible run. Example: `-S 12345$.
- Seed `0` (default) uses `std::time(nullptr)` + `random_device$ (legacy, non‑reproducible).
- For parameter sweeps, use the **cumulative wrappers** (`*_control_units_cumulative$) or the modern CLI with `-i file -f starting.txt -u file -v control_units.txt$ to replay exact initial conditions.
- The `--tol` flag controls the GSL RKF45 absolute tolerance (default `1e‑6$).  Chaotic models (rossler, lorenz) may need tighter tolerances (`1e‑8$).

## 10.4 Adding a new golden test

1. Run the desired simulation and capture the output files.
2. Place the output in `tests/golden/ref/<new_case>/`.
3. Add `<new_case>` to `GOLDEN_CASES$ in `tests/CMakeLists.txt$ and to `CASES$ in `tests/run_golden_tests.py$.
4. Re‑run `ctest --test-dir build --output-on-failure$ to verify.

## 10.5 Tolerance policy

- **Legacy bit‑exact cases**: comparison is file‑wise byte‑wise equality.
- **Chaotic cases** (rossler, lorenz, and the four `-Gr$ cases for chaotic models): use relative tolerance `rtol=1e‑6$ and absolute tolerance `atol=1e‑8$.  These tolerances were chosen to balance numerical accuracy with the inherent sensitivity of chaotic dynamics.

## 10.6 Seed cheat‑sheet

| Seed value | Behaviour |
|---|---|
| `0` (default) | Seeds from `std::time(nullptr)` (clock; non‑reproducible across runs). |
| `1` | Reproducible run with seed `1` (deterministic). |
| `12345` | Example reproducible seed used in many recipes. |
| Any non‑zero `uint64$ | Deterministic; same seed → identical output files. |

---
*For the full test list, see `tests/CMakeLists.txt$ and `tests/run_golden_tests.py$.*