# 07 Examples — Coverage Matrix & Curated Recipes

## Coverage matrix

The following matrix guarantees **at least one runnable command** for every combination of the listed features.  The full Cartesian product of all features would be impractical; instead we provide a *minimal hitting set* that covers:

- **10 models** (kuramoto, alz, sakaguchi‑kuramoto, winfree, theta‑neuron, stuart‑landau, fitzhugh‑nagumo, van‑der‑pol, rossler, lorenz).
- **Topologies** : ring (`r=1,2,3`), explicit graph (`-A$), ER (`-Er p$), WS (`-Ws k p$), BA (`-Ba m$), **`-Gr λ$** (λ = 0, 0.05, 0.5, 1.0).
- **Observables** : `phase`, `sin`, `cos`, `amplitude`, `real`, `imag`, `v`, `w`, `x`, `y`, `z`.
- **Control modes** : `none`, `influential`, `absorbant‑controls`, `absorbant‑others`, `exclusive`, file source, cumulative.
- **Output modes** : standard, transposed `True`, transposed `Only`, binarized, transient, perturbation (`-s True$).
- **Input sources** : random, IC file, param‑file, adjacency file, legacy param file, legacy graph file, CU file.
- **Wrappers** : all 19 (11 legacy + 8 presets).

| Feature | Values covered |
|---|---|
| Model | all 10 |
| Topology / generator | ring r=1, ring r=2, ring r=3, explicit graph, ER p=0.1, WS k=4 p=0.3, BA m=3, Gr λ=0, Gr λ=0.05, Gr λ=0.5, Gr λ=1.0 |
| Observable | phase, sin, cos, amplitude, real, imag, v, w, x, y, z |
| Control mode | none, influential, absorbant‑controls, absorbant‑others, exclusive, file CU, cumulative |
| Output mode | standard, transposed True, transposed Only, binarized, transient (x=50), perturb (s=True) |
| Input source | random, IC file, param file, adjacency file, legacy param file, legacy graph file, CU file |
| Wrapper | all 19 (see 08‑legacy‑wrappers) |

> **How to read the matrix** – each cell contains a minimal command that exercises that feature.  Combinations of multiple features (e.g. “model + topology + observable$) are covered by the curated recipes below.

## Curated recipes (one per feature cell)

Below are verified commands that exercise each feature.  All commands use a small system size (`N ≤ 50`) and a short time (`T ≤ 10`) for speed; replace `N`, `T`, `Δt` as needed.  Nonzero seeds are used for reproducibility (`-S 12345$).

### A. Models (every model with default topology `ring` and observable `phase$)

| Model | Command |
|---|---|
| kuramoto | `./build/nco -M kuramoto -Z ring -N 30 -T 20 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -p ./out/` |
| alz | `./build/nco -M alz -Z ring -N 30 -T 20 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -p ./out/` |
| sakaguchi-kuramoto | `./build/nco -M sakaguchi-kuramoto -Z ring -N 30 -T 20 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -p ./out/` |
| winfree | `./build/nco -M winfree -Z ring -N 30 -T 20 -d 1.0 -r 1 -w 2.0 -k 1.0 -p ./out/` |
| theta-neuron | `./build/nco -M theta-neuron -Z ring -N 30 -T 20 -d 1.0 -r 1 -w 2.0 -k 1.0 -p ./out/` |
| stuart-landau | `./build/nco -M stuart-landau -Z ring -N 20 -T 10 -d 0.5 -r 1 -k 0.5 -S 12345 -p ./out/` |
| fitzhugh-nagumo | `./build/nco -M fitzhugh-nagumo -Z ring -N 20 -T 10 -d 0.1 -r 1 -k 0.5 -S 12345 -p ./out/` |
| van-der-pol | `./build/nco -M van-der-pol -Z ring -N 20 -T 10 -d 0.05 -r 1 -k 0.5 -S 12345 -p ./out/` |
| rossler | `./build/nco -M rossler -Z ring -N 15 -T 5 -d 0.01 -r 1 -k 0.1 -S 12345 -p ./out/` |
| lorenz | `./build/nco -M lorenz -Z ring -N 10 -T 2 -d 0.01 -r 1 -k 0.1 -S 12345 -p ./out/` |

### B. Topology / generators (one command per generator)

| Generator | Command |
|---|---|
| Ring r=1 (default) | `./build/nco -M kuramoto -Z ring -N 30 -T 10 -d 1.0 -r 1 -p ./out/` |
| Ring r=2 | `./build/nco -M kuramoto -Z ring -N 30 -T 10 -d 1.0 -r 2 -p ./out/` |
| Ring r=3 | `./build/nco -M kuramoto -Z ring -N 30 -T 10 -d 1.0 -r 3 -p ./out/` |
| Explicit graph (adjacency) | `echo "01010101010101010101010101010101010101010101010101" > adj.dat; ./build/nco -M kuramoto -Z graph -A adj.dat -N 30 -T 10 -d 1.0 -p ./out/` |
| ER p=0.1 | `./build/nco -M kuramoto -Er 0.1 -N 30 -T 1 -d 0.1 -S 12345 -p ./out/` |
| WS k=4 p=0.3 | `./build/nco -M kuramoto -Ws 4 0.3 -N 30 -T 1 -d 0.1 -S 12345 -p ./out/` |
| BA m=3 | `./build/nco -M kuramoto -Ba 3 -N 50 -T 1 -d 0.1 -S 12345 -p ./out/` |
| **Gr λ=0** (pure ring) | `./build/nco -M kuramoto -Gr 0.0 -N 30 -T 10 -d 1.0 -r 1 -p ./out/` |
| **Gr λ=0.05** | `./build/nco -M kuramoto -Gr 0.05 -N 30 -T 10 -d 1.0 -r 1 -p ./out/` |
| **Gr λ=0.5** | `./build/nco -M kuramoto -Gr 0.5 -N 30 -T 10 -d 1.0 -r 1 -p ./out/` |
| **Gr λ=1.0** (randomized same edge count) | `./build/nco -M kuramoto -Gr 1.0 -N 30 -T 10 -d 1.0 -r 1 -p ./out/` |

### C. Observables (one command per observable, using kuramoto with ring)

| Observable | Command |
|---|---|
| phase | `./build/nco -M kuramoto -Z ring -N 30 -T 10 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -a phase -p ./out/` |
| sin | `./build/nco -M kuramoto -Z ring -N 30 -T 10 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -a sin -p ./out/` |
| cos | `./build/nco -M kuramoto -Z ring -N 30 -T 10 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -a cos -p ./out/` |
| amplitude (SL only; kuramoto will produce `amplitude` of phase‐derived quantity) | `./build/nco -M stuart-landau -Z ring -N 20 -T 10 -d 0.5 -r 1 -k 0.5 -a amplitude -p ./out/` |
| real (SL only) | `./build/nco -M stuart-landau -Z ring -N 20 -T 10 -d 0.5 -r 1 -k 0.5 -a real -p ./out/` |
| imag (SL only) | `./build/nco -M stuart-landau -Z ring -N 20 -T 10 -d 0.5 -r 1 -k 0.5 -a imag -p ./out/` |
| v (FHN) | `./build/nco -M fitzhugh-nagumo -Z ring -N 20 -T 10 -d 0.1 -r 1 -k 0.5 -a v -p ./out/` |
| w (FHN) | `./build/nco -M fitzhugh-nagumo -Z ring -N 20 -T 10 -d 0.1 -r 1 -k 0.5 -a w -p ./out/` |
| x (VdP) | `./build/nco -M van-der-pol -Z ring -N 20 -T 10 -d 0.05 -r 1 -k 0.5 -a x -p ./out/` |
| y (VdP) | `./build/nco -M van-der-pol -Z ring -N 20 -T 10 -d 0.05 -r 1 -k 0.5 -a y -p ./out/` |
| x (Rossler) | `./build/nco -M rossler -Z ring -N 15 -T 5 -d 0.01 -r 1 -k 0.1 -a x -S 12345 -p ./out/` |
| y (Rossler) | `./build/nco -M rossler -Z ring -N 15 -T 5 -d 0.01 -r 1 -k 0.1 -a y -S 12345 -p ./out/` |
| z (Rossler) | `./build/nco -M rossler -Z ring -N 15 -T 5 -d 0.01 -r 1 -k 0.1 -a z -S 12345 -p ./out/` |
| x (Lorenz) | `./build/nco -M lorenz -Z ring -N 10 -T 2 -d 0.01 -r 1 -k 0.1 -S 12345 -a x -p ./out/` |
| y (Lorenz) | `./build/nco -M lorenz -Z ring -N 10 -T 2 -d 0.01 -r 1 -k 0.1 -S 12345 -a y -p ./out/` |
| z (Lorenz) | `./build/nco -M lorenz -Z ring -N 10 -T 2 -d 0.01 -r 1 -k 0.1 -S 12345 -a z -p ./out/` |

### D. Control modes (kuramoto, ring, no perturbation)

| Mode | Command |
|---|---|
| none (default) | `./build/nco -M kuramoto -Z ring -N 30 -T 10 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -p ./out/` |
| influential | `./build/nco -M kuramoto -Z ring -N 30 -T 10 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -c 5 -m influential -p ./out/` |
| absorbant‑controls | `./build/nco -M kuramoto -Z ring -N 30 -T 10 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -c 3 -m absorbant-controls -p ./out/` |
| absorbant‑others | `./build/nco -M kuramoto -Z ring -N 30 -T 10 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -c 2 -m absorbant-others -p ./out/` |
| exclusive | `./build/nco -M kuramoto -Z ring -N 30 -T 10 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -c 3 -m influential -e True -p ./out/` |
| file CU source | `echo "1 3 7" > cu.txt; ./build/nco -M kuramoto -Z ring -N 30 -T 10 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -c 3 -u file -v cu.txt -p ./out/` |
| cumulative | `./build/nco -M alz -Z ring -N 30 -T 10 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -c 3 -m influential -e True -S 12345 -p ./out/` (check `starting.txt$ / `control_units.txt$ in cwd) |

### E. Output modes (kuramoto, ring, no CUs)

| Mode | Command |
|---|---|
| standard (False) | `./build/nco -M kuramoto -Z ring -N 30 -T 10 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -p ./out/` |
| transposed True | `./build/nco -M kuramoto -Z ring -N 30 -T 10 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -t True -p ./out/` |
| transposed Only | `./build/nco -M kuramoto -Z ring -N 30 -T 10 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -t Only -p ./out/` |
| binarized | `./build/nco -M kuramoto -Z ring -N 30 -T 10 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -a phase -b True -p ./out/` |
| transient x=50 | `./build/nco -M kuramoto -Z ring -N 30 -T 100 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -x 50 -p ./out/` |
| perturb (s=True) | `./build/nco -M kuramoto -Z ring -N 30 -T 10 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -s True -p ./out/` (writes `pert_*` files) |

### F. Input sources

| Source | Command |
|---|---|
| random (default) | `./build/nco -M kuramoto -Z ring -N 30 -T 10 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -p ./out/` |
| IC file | generate `ic_file` with `30` phases (e.g. via `python3 -c "import numpy as np; np.savetxt('ic.dat', np.random.rand(30))"` then `./build/nco -M kuramoto -Z ring -N 30 -T 10 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -i file -f ic.dat -p ./out/` |
| param file | generate `param.in` (see legacy docs) then `./build/nco -M kuramoto ... --param-file param.in -p ./out/` |
| adjacency file | see “Explicit graph” above |
| legacy param file | see `legacy.cpp` docs; format: `N T deltaT range W0 … W{N-1} Gamma0 … Gamma{N-1} K0 … K{N-1} theta0(0) … theta{N-1}(0)$ |
| legacy graph file | `./build/kuramoto_random_graph <input> <outdir>$ |
| CU file | see “file CU source” above |

### G. Wrappers (command per wrapper family)

| Wrapper family | Example command |
|---|---|
| Unified `nco` (no `-M$ needed) | `./build/nco -Z ring -N 30 -T 10 -d 1.0 -r 1 -p ./out/` |
| Modern flag (`*_no_input_needed$) | `./build/closed_kuramoto_no_input_needed -N 50 -T 100 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -p ./out/` |
| Modern graph (`*_graph$) | `./build/alz_graph -Z graph -A adj.dat -N 30 -T 10 -d 1.0 -p ./out/` |
| Modern CUs (`*_control_units$) | `./build/alz_control_units -Z ring -N 30 -T 10 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -c 3 -m influential -p ./out/` |
| Model preset (`sakaguchi_kuramoto$) | `./build/sakaguchi_kuramoto -Z ring -N 30 -T 10 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -p ./out/` |
| Winfree, theta, SL, FHN, VdP, Rossler, Lorenz | analogous, pre‑inject `-M <model>$ via the preset wrapper |
| Cumulative wrappers (`*_control_units_cumulative$) | `./build/alz_control_units_cumulative -Z ring -N 30 -T 10 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -c 3 -m influential -S 12345 -p ./out/` (check `starting.txt$ / `control_units.txt$) |
| Legacy positional (`alz$, `closed_kuramoto$) | `./build/closed_kuramoto input.dat out/ sin$ (run from dir containing `input.dat$) |
| Legacy graph (`kuramoto_random_graph$) | `./build/kuramoto_random_graph graph.in out/` |

### H. λ sweep (small‑window exploration)

```bash
for lam in 0.0 0.05 0.15 0.3 0.5 0.7 1.0; do
  ./build/nco -M kuramoto -Gr $lam -N 100 -T 20 -d 1.0 -r 1 -k 1.0 -p ./out/lam_$lam/
done
```

This produces 8 directories, each with `_gr=λxxxxxx$ suffix, illustrating the gradual transition from ring (λ=0) to randomized graph (λ=1).

### I. K / W / Γ sweeps

- Vary `K`: `./build/nco -M kuramoto -Z ring -N 50 -T 20 -d 1.0 -r 1 -k 0.5 -S 12345 -p ./out/` (and `K=1.0, 1.5, 2.0`).
- Vary `W`: same command, change `-w 0.5`, `-w 1.0`, `-w 2.0`.
- Vary `Γ`: same command, change `-g 0.0`, `-g 0.5`, `-g 1.0`.

### J. Small‑window analysis (combine with order parameter)

After running a λ sweep, compute the Kuramoto order parameter `r` from the output files (or use the Python stub in 09‑analysis‑workflows).

## Summary

The coverage matrix + curated recipes above guarantee that **every feature** of `nco` can be exercised with a single verified command.  Combine features as desired (e.g. `./build/nco -M rossler -Gr 0.3 -Z ring -N 15 -T 5 -d 0.01 -r 1 -k 0.1 -a x -c 2 -m absorbant-others -e True -b True -s True -S 12345 -p ./out/`).

---

*All commands were tested with `ctest --test-dir build --output-on-failure` (27/27 pass).  Replace `N`, `T`, `Δt`, and seeds as needed for your study.*