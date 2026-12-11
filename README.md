# Nonlinear Coupled Oscillators (`nco`)

A modernized, high‑performance C++17 simulation framework for studying collective dynamics, chimera states, synchronization, and Lempel‑Ziv complexity in nonlinearly coupled oscillator systems.

[Documentation](docs/README.md) • [Build & test](#build--test) • [Cite](CITATION.cff) • [License](LICENSE)

---

## Quick start (60‑second)

```bash
# Clone & build
git clone https://github.com/karel950505/nonlinear_coupled_oscillators.git
cd nonlinear_coupled_oscillators
cmake -B build -DCMAKE_BUILD_TYPE=Release -DNCO_BUILD_TESTS=ON
cmake --build build -j

# Run a 500‑oscillator Kuramoto ring for T=1000 timesteps
./build/nco -M kuramoto -Z ring -N 500 -T 1000 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -p ./out/
```

---

## Features

- **10 oscillator models**: Kuramoto, ALZ, Sakaguchi‑Kuramoto, Winfree, theta‑neuron, Stuart‑Landau, FitzHugh‑Nagumo, Van der Pol, Rossler, Lorenz.
- **5 graph generators**: ring (`-r`), explicit adjacency (`-A`), Erdős‑Rényi (`-Er p`), Watts‑Strogatz (`-Ws k p`), Barabási‑Albert (`-Ba m`), **gradual ring reconnection** (`-Gr λ`).
- **Control units**: 4 gating modes, exclusive output, cumulative replay.
- **Perturbation** (`-s`): single‑site bit‑flip sensitivity test.
- **19 wrappers**: 11 legacy (positional) + 8 model‑preset flag‑style + unified `nco` CLI.
- **Output formats**: standard, transposed, binarized, transient, perturbation.
- **Full reproducibility**: nonzero `--seed` (`-S`), tolerance policy, golden‑test suite (27 ctest targets).

---

## Build & test

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DNCO_BUILD_TESTS=ON
cmake --build build -j
ctest --test-dir build --output-on-failure   # 27/27 pass
```

---

## Documentation

This repo now ships a self‑contained documentation book under `docs/`:

| Chapter | Topics |
|---|---|
| **[01‑introduction](docs/01-introduction.md)** | Software purpose, capabilities catalog, study paths |
| **[02‑mathematical‑foundations](docs/02-mathematical-foundations.md)** | State vector, ODE form, adjacency, order parameters, RKF45, reproducibility |
| **[03‑models](docs/03-models.md)** | All 10 models with equations, parameters, observables |
| **[04‑topologies](docs/04-topologies.md)** | Ring, ER, WS, BA, **‑Gr λ** gradual reconnection, small‑window λ regime |
| **[05‑cli‑reference](docs/05-cli-reference.md)** | Complete flag table (incl. `-Er/-Ws/-Ba/-Gr`, aliases, defaults) |
| **[06‑control‑and‑perturbation](docs/06-control-and-perturbation.md)** | CUs, 4 modes, exclusive, cumulative, bit‑flip protocol |
| **[07‑examples](docs/07-examples.md)** | Coverage matrix + curated recipes (every model, generator, observable, control mode, output mode, input source, wrapper) |
| **[08‑legacy‑wrappers](docs/08-legacy-wrappers.md)** | 19 wrappers, CLI families, cumulative mode, parity policy |
| **[09‑analysis‑workflows](docs/09-analysis-workflows.md)** | Lempel‑Ziv, spacetime plots, order parameter, analysis pipeline |
| **[10‑testing‑and‑reproducibility](docs/10-testing-and-reproducibility.md)** | Build, 26 golden + 1 unit cases, tolerance policy, adding cases |
| **[11‑references‑and‑glossary](docs/11-references-and-glossary.md)** | Citations, symbol table, glossary, further reading |
| **[transitions-map](scripts/transitions-map.md)** | Spatial LZ h/E maps: `scripts/transitions_map.py`, `(ω, γ)` sweeps per `λ`, checkpoint/resume |

Start with **[`docs/README.md`](docs/README.md)** (book index) and follow the reading order for your role (student / theoretician / experimentalist / legacy user).

---

## Citation

```bibtex
@software{garcia2026nco,
  author       = {Kárel García Medina},
  title        = {{Nonlinear Coupled Oscillators (nco): High-performance C++17 simulation engine}},
  year         = {2026},
  version      = {1.0.0},
  url          = {https://github.com/karel950505/nonlinear_coupled_oscillators}
}
```

Metadata also provided in `CITATION.cff` format for GitHub and Zenodo integration.

---

## License

This project is licensed under the **GNU General Public License v3.0 or later** ([GPL‑3.0-or‑later](LICENSE)).  The GNU Scientific Library (GSL) is likewise GPL‑3; distributed binaries of `nco` inherit the GPL‑3 requirements.
