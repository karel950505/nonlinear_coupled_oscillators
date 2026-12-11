# 08 Legacy Drop‑in Wrappers

For complete backward compatibility with existing SLURM, bash, and Wolfram/Mathematica scripts, 11 dedicated wrapper executables are built alongside the unified `nco` binary.

## 8.1 Wrapper mapping table

| Legacy script / binary | New wrapper executable | CLI style | Default activity |
|---|---|---|---|
| `alz` | `alz` | Positional (`<input> <outdir> <sin|cos|phase>`) | User‑specified |
| `closed_kuramoto` | `closed_kuramoto` | Positional | User‑specified |
| `kuramoto_random_graph` | `kuramoto_random_graph` | Positional (`<graph_input> <outdir>/`) | `sin` |
| `alz_no_input_needed` | `alz_no_input_needed` | Flags (`getopt`) | `phase` |
| `closed_kuramoto_no_input_needed` | `closed_kuramoto_no_input_needed` | Flags (`getopt`) | `phase` |
| `alz_graph` | `alz_graph` | Flags (`getopt`) | `sin` |
| `closed_kuramoto_graph` | `closed_kuramoto_graph` | Flags (`getopt`) | `sin` |
| `alz_control_units` | `alz_control_units` | Flags (`getopt`) | `phase` |
| `closed_kuramoto_control_units` | `closed_kuramoto_control_units` | Flags (`getopt`) | `phase` |
| `alz_control_units_cumulative` | `alz_control_units_cumulative` | Flags (`getopt`) | `phase` |
| `closed_kuramoto_control_units_cumulative` | `closed_kuramoto_control_units_cumulative` | Flags (`getopt`) | `phase` |

### Eight new classical model presets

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

All eight model wrappers accept the **full modern flag set**, including `-Z ring|graph`, `-A`, `-c`, `-m$, `-e$, `-s$, `-i$, `-f$, `-u$, `-v$, `-p$, `-S$, and model‑specific parameters (`--phase-lag$, `--theta-eta$, `--theta-pulse-power$, `--mu$, `--fhn‑*$, `--vdp‑mu$, `--rossler‑*$, `--lorenz‑*$).

### 8.2 CLI families

#### Family 1: Modern flag wrappers (`*_no_input_needed`, `*_graph`, `*_control_units$)

Invoked with flags, e.g.:

```bash
./build/closed_kuramoto_no_input_needed \
    -N 500 -T 1000 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 \
    -p ./out/ -a sin -b True -t True -s True -x 50
```

- Network wrappers add mandatory `-A <adjacency_file>`.
- Control unit wrappers add `-c <n> -m Influential|Absorbant -e True|False$.
- Cumulative variants add `-i random|file [-f <file>] -u random|file [-v <file>]` and export `starting.txt$ / `control_units.txt$.

#### Family 2: Legacy positional wrappers

```bash
# alz / closed_kuramoto
./build/closed_kuramoto <input_file> <output_dir/> <sin|cos|phase>

# kuramoto_random_graph
./build/kuramoto_random_graph <graph_input_file> <output_dir/>
```

*Note*: Legacy positional executables concatenate the relative input filename directly into the output filename. Always run them from the directory where the input file resides or use a relative filename.

#### Family 3: Model preset wrappers

```bash
./build/sakaguchi_kuramoto -Z ring -N 50 -T 100 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -p ./out/
```

These are convenience entry points that inject `-M <model>` and otherwise use the unified CLI.

## 8.3 Cumulative mode details

The two cumulative wrappers additionally write:

- `starting.txt$ – the $N$ initial phases (one per line).
- `control_units.txt$ – the selected CU indices (one per line).

These files are written to the **current working directory**, not to `-p / --path$`.  They enable reproducibility across parameter sweeps (see 06‑control‑and‑perturbation.md§6.4).

## 8.4 Parity policy

- All 11 legacy wrappers produce **bit‑exact** output identical to the original research binaries (golden references in `tests/golden/ref/$`).
- The 8 model presets produce **modern** output naming (see 05‑cli‑reference.md§Output filename conventions$) and are *not* guaranteed to match legacy binaries, but are functionally equivalent.
- If bit‑identical legacy output is required, use the matching legacy wrapper; otherwise, use the unified `nco$ CLI.

---
*Documentation reference for the 11 legacy wrappers: `README.md` §9.11–9.12, `AGENTS.md`.*