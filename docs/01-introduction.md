# 01 Introduction

## What is `nco`?

`nco` (Nonlinear Coupled Oscillators) is a C++17 simulation engine for studying collective dynamics in ensembles of coupled oscillators. It replaces and unifies the legacy research code (`original_implementations/`) while providing **100 % bit‑for‑bit numerical parity** with the original binaries. This means any downstream analysis (e.g. Lempel‑Ziv complexity, WolframScript spacetime plots) produces identical results.

## Capabilities catalog

| Category | What `nco` can do |
|---|---|
| **Models** | 10 oscillator models: Kuramoto, ALZ, Sakaguchi‑Kuramoto, Winfree, theta‑neuron, Stuart‑Landau, FitzHugh‑Nagumo, Van der Pol, Rossler, Lorenz |
| **Topologies** | 1D periodic ring (`-r`), explicit adjacency (`-A`), Erdős‑Rényi (`-Er p`), Watts‑Strogatz (`-Ws k p`), Barabási‑Albert (`-Ba m`), **gradual ring reconnection** (`-Gr λ`) |
| **Control units** | 4 gating modes (`none`, `influential`, `absorbant‑controls`, `absorbant‑others`), `exclusive` output, cumulative replay via `starting.txt` / `control_units.txt` |
| **Perturbation** | Single‑site bit‑flip sensitivity test (`-s`), legacy integer‑mean arithmetic preserved |
| **Observables** | `phase` / `sin` / `cos` (phase models), `amplitude` / `real` / `imag` (Stuart‑Landau), `v` / `w` (FHN), `x` / `y` (VdP), `x` / `y` / `z` (Rossler/Lorenz) |
| **Output formats** | Standard, transposed, binarized, transient drop, perturbation (`pert_*`), cumulative replays |
| **Wrappers** | 19 executable binaries: 11 legacy (positional) + 8 model‑preset flag‑style + unified `nco` CLI |
| **Analysis** | Lempel‑Ziv complexity, spacetime matrix building, order parameter, mean phase |

## Repo layout (relevant top level)

```
nonlinear_coupled_oscillators/
├── CMakeLists.txt                # build manifest (GSL, 20 executables, optional tests)
├── README.md                     # thin landing page (see docs/README.md)
├── AGENTS.md                     # agent‑focused build/test guidance
├── include/nco/                  # public headers (config, models, topology, solver, analysis, filenames)
├── src/                          # 20+ source files: CLI, solver, models, topology, initial conditions, analysis, wrappers
├── tests/                        # unit tests + 26 golden‑output ctest targets
├── docs/                         # **this documentation book** (created for the study guide)
│   ├── README.md                 # book index (this file)
│   ├── 01‑introduction.md
│   ├── 02‑mathematical‑foundations.md
│   ├── 03‑models.md
│   ├── 04‑topologies.md
│   ├── 05‑cli-reference.md
│   ├── 06‑control-and-perturbation.md
│   ├── 07‑examples.md
│   ├── 08‑legacy-wrappers.md
│   ├── 09-analysis-workflows.md
│   ├── 10-testing-and-reproducibility.md
│   └── 11-references-and-glossary.md
├── build/                        # CMake out‑of‑source (gitignored)
└── examples/                     # runnable scripts & small fixtures (see 07‑examples)
```

## Design philosophy

- **Bit‑exact legacy compatibility** is preserved intentionally (integer‑mean bit‑flip, unwrapped control‑index at ring boundaries, `asin(sin(θ))` binarization). Do not “fix” these without regenerating the golden references in `tests/golden/ref/`.
- **Modern unified CLI** (`nco`) is the primary entry point; all 19 wrappers are thin fronts that inject `-M <model>` and forward flags.
- **Reproducibility**: a deterministic, nonzero `--seed` (`-S`) gives identical outputs; seed `0` uses the system clock (legacy behaviour).
- **Numerical method**: adaptive Runge‑Kutta‑Fehlberg 4(5) (`gsl_odeiv2_step_rkf45`) with absolute tolerance `--tol 1e‑6` (default).

## Study paths

| Role | Suggested reading order |
|---|---|
| **Student / newcomer** | 01‑introduction → 02‑mathematical‑foundations → 03‑models (pick one) → 04‑topologies (start with ring) → 05‑cli‑reference → run examples |
| **Theoretician** | 02‑mathematical‑foundations → 03‑models (full derivations) → 04‑topologies (small‑window math) → 06‑control‑and‑perturbation |
| **Experimentalist** | 01‑introduction → 05‑cli‑reference → 07‑examples (run all recipes) → 09‑analysis‑workflows |
| **Legacy user** | 08‑legacy‑wrappers → 01‑introduction (parity notes) → run matching wrapper binary |

---

*This documentation is generated from the source code and is kept up‑to‑date alongside it. See the `CITATION.cff` file for citation metadata.*