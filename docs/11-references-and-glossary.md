# 11 References and Glossary

## 11.1 Model and topology citations

| Model / Topology | Key reference |
|---|---|
| Kuramoto | Acebrón et al., Rev. Mod. Phys. 77, 137 (2005) |
| ALZ (Adler‑Alonso‑Zanette) | Krischer & Pérez‑Marcus, arXiv:nlin/0403027 |
| Sakaguchi‑Kuramoto | Sakaguchi & Kuramoto, Prog. Theor. Phys. 74, 620 (1985) |
| Winfree | Winfree, Biological Oscillations and Synchro‑nization (Springer, 1987) |
| Theta‑neuron (Ermentrout‑Kopell) | Ermentrout & Kopell, SIAM J. Math. Anal. 15, 212 (1984) |
| Stuart‑Landau | Stuart, J. Fluid Mech. 11, 43 (1961); Landau, J. Phys. USSR 10, 25 (1946) |
| FitzHugh‑Nagumo | FitzHugh, Bull. Math. Biophys. 17, 257 (1955); Nagumo et al., Proc. IRE 24, 206 (1962) |
| Van der Pol | van der Pol, Phil. Mag. 3, 654 (1926) |
| Rössler | Rössler, Phys. Lett. A 57, 397 (1976) |
| Lorenz | Lorenz, Deterministic Nonperiodic Flow (MIT Press, 1963) |

### Topologies

| Topology | Key reference |
|---|---|
| Erdős‑Rényi $G(N,p)$ | Erdős & Rényi, Publ. Math. Debrecen 6, 290 (1959) |
| Watts‑Strogatz small‑world | Watts & Strogatz, Nature 393, 440 (1998) |
| Barabási‑Albert scale‑free | Barabási & Albert, Science 286, 509 (1999) |
| Ring reconnection (gradual `-Gr λ$) | Derived from WS model; edge‑conserving rewiring, λ = rewiring probability. |

## 11.2 Glossary of symbols

| Symbol | Meaning |
|---|---|
| $N$ | Number of oscillators. |
| $d$ | State dimension (1 for phase models, 2 for SL/FHN/VdP, 3 for Rossler/Lorenz). |
| $\theta_k$ | Phase of oscillator $k$ (mod $2\pi$). |
| $W_k$ | Natural frequency of oscillator $k$. |
| $\Gamma_k$ | Self‑feedback parameter (Kurotomy/ALZ/SK only). |
| $K$ | Coupling strength (uniform or alternating). |
| $K_k$ | Node‑dependent coupling: $K_k = (-1)^k K$ (Kuramoto/ALZ) or $K$ (others). |
| $A_{kl}$ | Edge weight from node $l$ to node $k$ (typically $1.0$). |
| $\mathcal{N}_k$ | Neighbour set of oscillator $k$. |
| $r$, $\psi$ | Kuramoto order parameter $r e^{i\psi} = \frac{1}{N}\sum_k e^{i\theta_k}$. |
| $c$ | Clustering coefficient. |
| $L$ | Average shortest‑path length. |
| $\lambda$ | Gradual ring‑reconnection probability (`-Gr λ$). |
| $p$ | ER probability (`-Er p$), WS rewiring probability (`-Ws k p$). |
| $m$ | BA attachment number (`-Ba m$). |
| $r$ (topology) | Ring coupling radius (`-r$). |
| $\Delta t$ | Timestep (`-d$). |
| $T$ | Total integration time (`-T$). |
| $s$ | Perturbation flag (`-s$). |
| $n_c$ | Number of control units (`-c$). |
| $\mu$ | Stuart‑Landau bifurcation parameter (`--mu$). |
| $\epsilon$ | FHN time‑scale (`--fhn-epsilon$). |
| $\sigma, \rho, \beta$ | Lorenz parameters (`--lorenz‑*$). |
| $a, b, c$ | Rossler parameters (`--rossler‑*$). |
| $\alpha$ | Sakaguchi‑Kuramoto phase lag (`--phase-lag$). |
| $\eta$ | Theta‑neuron excitability (`--theta-eta / -w$). |
| $p$ (pulse power) | Theta‑neuron pulse power (`--theta-pulse-power$). |

## 11.3 Symbol table (quick reference)

| Symbol | Command in docs | Section |
|---|---|---|
| $N$ | `N` | everywhere |
| $\theta_k$ | `\theta_k$` | 03‑models |
| $W_k$ | `W_k$` | 03‑models |
| $\Gamma_k$ | `\Gamma_k$` | 03‑models |
| $K$ | `K$` | 03‑models |
| $A_{kl}$ | `A_{kl}$` | 02‑math |
| $\mathcal{N}_k$ | `\mathcal{N}_k$` | 02‑math |
| $r e^{i\psi}$ | `r e^{i\psi}$` | 02‑math |
| $c$ | `c$` | 04‑topologies |
| $L$ | `L$` | 04‑topologies |
| $\lambda$ | `\lambda$` | 04‑topologies |
| $p$ | `p$` | 04‑topologies |
| $m$ | `m$` | 04‑topologies |
| $r$ (radius) | `r$` | 04‑topologies |
| $\Delta t$ | `\Delta t$` | 05‑cli |
| $T$ | `T$` | 05‑cli |
| $s$ (perturb) | `s$` | 06‑control |
| $n_c$ | `n_c$` | 06‑control |
| $\mu$ | `\mu$` | 03‑models |
| $\epsilon$ | `\epsilon$` | 03‑models |
| $\sigma, \rho, \beta$ | `\sigma, \rho, \beta$` | 03‑models |
| $a, b, c$ | `a, b, c$` | 03‑models |
| $\alpha$ | `\alpha$` | 03‑models |
| $\eta$ | `\eta$` | 03‑models |
| $p$ (pulse power) | `p$` | 03‑models |

## 11.4 Further reading

- **Reviews**: Pikovsky et al., *Synchronization* (Cambridge, 2003); Strogatz, *Sync* (Penguin, 2003).
- **Network theory**: Newman, *Networks* (Oxford, 2018); Barabási, *Network Science* (Cambridge, 2016).
- **Numerical methods**: Press et al., *Numerical Recipes* (Cambridge, 2007); GSL documentation (https://www.gsllib.org/).
- **Citation file**: `CITATION.cff$ in the repo root for Zenodo/GitHub metadata.

## 11.5 Software citations

| Software | Version | Reference |
|---|---|---|
| `lzcomplexity` | 3.0.0 | pleros-ai, `lzcomplexity`, 2026. <https://github.com/pleros-ai/lzcomplexity> |

```bibtex
@software{pleros-ai2026lzcomplexity,
  author       = {{pleros-ai}},
  title        = {{lzcomplexity}},
  year         = {2026},
  version      = {3.0.0},
  url          = {https://github.com/pleros-ai/lzcomplexity}
}
```

`lzcomplexity` computes the Lempel‑Ziv (LZ76) entropy density and effective‑measure
complexity used by `scripts/transitions-map.py` for the spatial `h`/`E` maps.