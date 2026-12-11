# Nonlinear Coupled Oscillators (`nco`) — Documentation

This is a self-contained study guide for the `nco` simulation framework. It covers all 10 oscillator models, 5 graph generators (including gradual ring reconnection `-Gr`), control units, perturbation, output formats, and runnable examples.

## How to read this guide

- **Beginner?** Start with [01‑introduction](01-introduction.md) and [02‑mathematical‑foundations](02-mathematical-foundations.md).
- **Want to run every model?** See the [examples](07-examples.md) chapter for curated recipes.
- **Need the math?** [02‑mathematical‑foundations](02-mathematical-foundations.md) and [03‑models](03-models.md) give derivations and parameter ranges.
- **Studying topology transitions?** [04‑topologies](04-topologies.md) covers rings, ER/WS/BA, and the `-Gr λ` gradual reconnection.
- **Looking for a specific flag?** [05‑cli‑reference](05-cli-reference.md) is the complete flag table.
- **Legacy compatibility?** [08‑legacy‑wrappers](08-legacy-wrappers.md) maps the 19 wrappers.
- **Massive `(ω, γ)` sweeps over `λ`?** [transitions-map](transitions-map.md) documents `scripts/transitions_map.py`, the spatial LZ h/E workflow with checkpoint/resume.

## Chapter map

| Chapter | Key topics |
|---|---|
| [01‑introduction](01-introduction.md) | Software purpose, capabilities catalog, repo layout, design philosophy |
| [02‑mathematical‑foundations](02-mathematical-foundations.md) | State vector, ODE form, adjacency/neighbour operator, coupling gating, order parameters, binarization, RKF45 integration, reproducibility |
| [03‑models](03-models.md) | All 10 models: Adler‑Kuramoto, ALZ, Sakaguchi‑Kuramoto, Winfree, theta‑neuron, Stuart‑Landau, FitzHugh‑Nagumo, Van der Pol, Rossler, Lorenz — equations, parameters, invariants, observables |
| [04‑topologies](04-topologies.md) | Ring (`-r`), explicit graph (`-A`), ER (`-Er p`), WS (`-Ws k p`), BA (`-Ba m`), **`-Gr λ`** gradual ring reconnection, small‑window λ regime |
| [05‑cli‑reference](05-cli-reference.md) | Complete flag table (incl. `-Er/-Ws/-Ba/-Gr`), defaults, validation, `--param-file`, model params, output naming, data formats |
| [06‑control‑and‑perturbation](06-control-and-perturbation.md) | Control units (4 modes, exclusive, cumulative), perturbation/bit‑flip protocol, historical quirks |
| [07‑examples](07-examples.md) | Coverage matrix + curated recipes; λ sweep; K/W/Γ/N/Δt guidance; every model, generator, observable, control mode, output mode, input source, wrapper |
| [08‑legacy‑wrappers](08-legacy-wrappers.md) | All 19 wrappers (11 legacy + 8 presets), CLI families, positional formats, parity policy |
| [09‑analysis‑workflows](09-analysis-workflows.md) | Output → Lempel‑Ziv, spacetime plots, order parameter, Python/Mathematica stubs |
| [10‑testing‑and‑reproducibility](10-testing-and-reproducibility.md) | Build, ctest, 26 golden + 1 unit cases, tolerance policy, adding cases |
| [11‑references‑and‑glossary](11-references-and-glossary.md) | Model/topology citations, symbol table, glossary, further reading |
| [transitions-map](scripts/transitions-map.md) | Spatial LZ h/E maps: `scripts/transitions_map.py`, `(ω, γ)` sweeps per `λ`, checkpoint/resume |

## Quick start (60‑second)

```bash
# Run a 500‑oscillator Kuramoto ring for T=1000 timesteps
./build/nco -M kuramoto -Z ring -N 500 -T 1000 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -p ./out/
```

## Installation

```bash
sudo apt update && sudo apt install -y build-essential cmake libgsl-dev python3
cd nonlinear_coupled_oscillators
cmake -B build -DCMAKE_BUILD_TYPE=Release -DNCO_BUILD_TESTS=ON
cmake --build build -j
```

All 27 ctest targets pass (23 original + 4 new `-Gr` cases). See [10‑testing‑and‑reproducibility](10-testing-and-reproducibility.md) for details.

---

Generated from the `nco` C++17 simulation engine. © 2026 Kárel García Medina.