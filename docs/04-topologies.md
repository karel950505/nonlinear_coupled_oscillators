# 04 Topologies

## 1. 1D Periodic Ring (`-Z ring`)

Oscillators are arranged on a regular periodic 1D lattice of size $N$.  
Oscillator $k$ couples to all neighbours within symmetric range $r \ge 1$:

$$
\mathcal{N}_k = \{(k + \delta) \bmod N \mid \delta \in [-r, r],\;\delta \neq 0\}.
$$

Each edge has unit weight $A_{kl} = 1.0$.  
Degree of every node: $2r$.  
Clustering coefficient (exact for symmetric ring):

$$
C_{\text{ring}} = \frac{3(2r-2)}{4(2r-1)}.
$$

## 2. Explicit Graph (`-Z graph`)

Connectivity defined by an $N\times N$ adjacency matrix loaded via `-A / --adjacency`.  
Each row $k$ is a string of $N$ characters (`0`/`1`); $A_{kl}=1$ means a directed link $k \leftarrow l$.  
For modern graph solvers, weights are unit; legacy `kuramoto_random_graph` supports arbitrary floating-point weights.

## 3. Built‑in random graph generators (implies `-Z graph`, incompatible with `-A$)

### 3.1 Erdős‑Rényi $G(N,p)$ (`-Er p$)

Each ordered pair $k \neq l$ is connected independently with probability $p \in [0,1]$.  
No self‑loops.  
Expected number of directed edges: $N(N-1)p$.  
Mean degree: $\langle k \rangle = (N-1)p$.  
Giant‑component threshold: $p \sim \frac{\log N}{N}$ (Erdős–Rényi percolation).

### 3.2 Watts‑Strogatz small‑world (`-Ws k p$)

- Start from a $k$‑nearest‑neighbor ring ($k$ even, $0 < k < N$).  
- Rewire each original edge with probability $p$.  
- Undirected: both adjacency directions are added.  
- **Clustering** decays as $C(p) \approx C_{\text{ring}} (1-p)^3$.  
- **Average path length** $L(p)$ drops sharply when $p \gtrsim \frac{\log N}{N}$, giving the classic small‑world window.

### 3.3 Barabási‑Albert scale‑free (`-Ba m$)

- Seed with a complete graph of $m_0 = \max(2,m)$ nodes.  
- Add $N-m$ new nodes; each new node attaches $m$ existing edges via **preferential attachment** (probability proportional to node degree).  
- Degree distribution follows a power law $P(k) \sim k^{-3}$.  
- Undirected: both directions added.

## 4. Gradual ring reconnection (`-Gr λ$)

### 4.1 Definition

The `-Gr λ` flag implements **Watts‑Strogatz‑style gradual ring reconnection**:

- Starts from the `-r` nearest‑neighbor ring (same as `-Z ring -r`).
- Each of the $N\cdot r$ edges is rewired with probability $\lambda \in [0,1]$.
- The total number of edges is **conserved**: $N \cdot r$ undirected links.

### 4.2 Limits

| $\lambda$ | Graph |
|---|---|
| $\lambda = 0$ | Pure 1D periodic ring (exactly `build_ring_neighbors()`). |
| $\lambda = 1$ | Randomized graph with the same edge count $N\cdot r$ (Erdős‑Rényi‑like, low clustering). |
| $0 < \lambda < 1$ | Watts‑Strogatz‑type mixed state. |

### 4.3 Small‑window regime

Because the WS rewiring probability $p$ in the standard WS model is equivalent to our $\lambda$ (with $K = 2r$), the **small‑window** on the $\lambda$ axis is

$$
\lambda_{\min} \sim \frac{\log N}{N r}, \qquad
\lambda_{\max} \sim 0.5\;{\sim}\;1.
$$

- For $N=100$, $r=1$: $\lambda_{\min} \approx 0.046$.  
- For $N=1000$, $r=1$: $\lambda_{\min} \approx 0.0069$.  
- For $N=100$, $r=5$: $\lambda_{\min} \approx 0.046 / 5 \approx 0.009$.

In practice, interesting small‑world behaviour is observed for $\lambda \in [\lambda_{\min},\,0.5]$.  
Beyond $\lambda \approx 0.5$ the clustering has decayed to ER levels and the network is effectively random.

### 4.4 Expected rewired edges

$$
\text{rewired edges} = \lambda \, N r.
$$

### 4.5 Clustering scaling

For $\lambda \ll 1$, the clustering coefficient approximately follows the WS law

$$
C(\lambda) \approx C_{\text{ring}} (1-\lambda)^3.
$$

### 4.6 Validation rules (enforced in `validate_random_graph$)

- $r > 0$ and $2r < N$ (otherwise the ring would self‑overlap).  
- $\lambda \in [0,1]$ must be finite.  
- Incompatible with `-A / --adjacency`.  
- Implies graph topology (`-Z graph`).

## Topology comparison table

| Topology | Flag | Edge count | Clustering $C$ | Path length $L$ | Typical use |
|---|---|---|---|---|---|
| Ring | `-Z ring -r` | $N\cdot r$ | $C_{\text{ring}} = \frac{3(2r-2)}{4(2r-1)}$ | $\sim N/(2r)$ | Phase synchronization studies |
| ER | `-Er p` | $\sim N(N-1)p$ | $\sim \frac{\langle k \rangle}{N}$ | $\sim \frac{\log N}{\langle k \rangle}$ | Null model, percolation |
| WS | `-Ws k p` | $\sim N\cdot k/2$ | $C_{\text{ring}}(1-p)^3$ | drops sharply at $p \gtrsim \frac{\log N}{N}$ | Small‑window study |
| BA | `-Ba m` | $\sim N\,m$ (growing) | $\sim m^{-1}$ (power law) | ultra‑short (hubs) | Scale‑free networks |
| **`-Gr λ`** | **Gradual reconnection** | **conserved $N\cdot r$** | **$C_{\text{ring}}(1-\lambda)^3$** | **crosses over from ring to ER** | **Controlled WS transition** |

## Filename suffixes

| Generator | Suffix in output filename |
|---|---|
| `-Er p` | `_er=pppppp00` (six decimals) |
| `-Ws k p` | `_ws=k_pppppp00` (k and p six decimals) |
| `-Ba m` | `_ba=mmmmmm00` (m six decimals) |
| `-Gr λ` | `_gr=llllll00` (λ six decimals) |

The suffix appears after `range=...` in the filename, e.g.:

```
activity_phase_W=2.000000_Gamma=0.000000_K=1.000000_N=50_T=1_deltaT=0.100000_range=1_gr=0.300000.dat
```

## Quick generate‑graph cheat‑sheet

| Goal | Flag(s) | Example |
|---|---|---|
| Pure ring, $r=2$ | `-Z ring -r 2` | `./build/nco -M kuramoto -Z ring -N 100 -T 10 -d 0.1 -r 2 -p ./out/` |
| ER $p=0.1$, $N=50$ | `-Er 0.1` | `./build/nco -M kuramoto -Er 0.1 -N 50 -T 1 -d 0.1 -p ./out/` |
| WS $k=4$, $p=0.3$ | `-Ws 4 0.3` | `./build/nco -M kuramoto -Ws 4 0.3 -N 50 -T 1 -d 0.1 -p ./out/` |
| BA $m=3$ | `-Ba 3` | `./build/nco -M kuramoto -Ba 3 -N 100 -T 1 -d 0.1 -p ./out/` |
| Ring reconnection $\lambda=0.3$, $r=1$ | `-Gr 0.3` | `./build/nco -M kuramoto -Gr 0.3 -N 100 -T 1 -d 0.1 -r 1 -p ./out/` |

All generators default `range` to $1$ for graph topologies; for the ring it is required.