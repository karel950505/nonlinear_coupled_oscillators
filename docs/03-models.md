# 03 Models

All models share the same topology, control‑unit, output, binarization, seeding, and perturbation workflow. The state vector is node‑major of length $N \times d$ where $d$ is the model dimension.

## Adler‑Kuramoto Model (`-M kuramoto`)

**Equation**

$$
\frac{d\theta_k}{dt} = W_k + \Gamma_k \cos\theta_k + K_k \sum_{l \in \mathcal{N}_k} A_{kl} \sin(\theta_l - \theta_k)
$$

- $W_k$: natural frequency (input via `-w` / `--W`).
- $\Gamma_k$: self‑feedback (input via `-g` / `--gamma`).
- $K_k = (-1)^k K$: coupling alternates sign with oscillator index (input via `-k` / `--K`).
- Valid observables: `phase`, `sin`, `cos`. Default: `phase`.

## Adler‑Alonso‑Zanette (ALZ) Model (`-M alz`)

**Equation**

$$
\frac{d\theta_k}{dt} = W_k + \Gamma_k \cos\theta_k + K_k \sum_{l \in \mathcal{N}_k} A_{kl} \cos\theta_l
$$

In contrast to Kuramoto (phase‑difference $\sin(\theta_l-\theta_k)$), ALZ uses mean‑field cosine driving $\cos\theta_l$.

- Same parameter flags as Kuramoto (`-w`, `-g`, `-k`).
- Valid observables: `phase`, `sin`, `cos`. Default: `phase`.

## Sakaguchi‑Kuramoto Model (`-M sakaguchi-kuramoto` / `-M sk`)

**Equation**

$$
\frac{d\theta_k}{dt} = W_k + \Gamma_k\cos\theta_k + K\sum_{l \in \mathcal{N}_k} A_{kl}\sin(\theta_l-\theta_k-\alpha)
$$

- $\alpha$: phase lag (`--phase-lag`, default `0`).
- `-w` sets $W_k$; `-g` sets $\Gamma_k$; `-k` sets uniform $K$.
- Valid observables: `phase`, `sin`, `cos`. Default: `phase`.

## Winfree Model (`-M winfree`)

**Equation**

$$
\frac{d\theta_k}{dt} = W_k + \frac{K}{N}\Bigl[\sum_{l \in \mathcal{N}_k} A_{kl}\bigl(1+\cos\theta_l\bigr)\Bigr]\bigl(-\sin\theta_k\bigr)
$$

- `-w` sets $W_k$; `-k$ sets pulse coupling $K$.
- Valid observables: `phase`, `sin`, `cos`. Default: `phase`.

## Theta‑Neuron Model (`-M theta-neuron` / `-M theta` / `-M qif`)

**Equation**

$$
\frac{d\theta_k}{dt} = 1-\cos\theta_k + \bigl(1+\cos\theta_k\bigr)\Bigl[\eta_k + K\sum_{l \in \mathcal{N}_k} A_{kl}P_n(\theta_l)\Bigr]
$$

$$
P_n(\theta)=a_n(1-\cos\theta)^n,\qquad a_n=\frac{2^n(n!)^2}{(2n)!}
$$

- $\eta_k$: excitability (input via `-w` / `--theta-eta`).
- $n$: pulse power (`--theta-pulse-power`, default `2`, valid `1..20`).
- Valid observables: `phase`, `sin`, `cos`. Default: `phase`.

## Stuart‑Landau Model (`-M stuart-landau` / `-M sl`)

Writing $z_k=x_k+i y_k$, $r_k^2=x_k^2+y_k^2$, $\omega_k=W_k$:

$$
\frac{dz_k}{dt} = (\mu+i\omega_k)z_k - |z_k|^2z_k + K\sum_{l \in \mathcal{N}_k} A_{kl}(z_l-z_k)
$$

Equivalently:

$$
\dot x_k = \mu x_k-\omega_k y_k-r_k^2x_k+K\sum_l A_{kl}(x_l-x_k)\\
\dot y_k = \omega_k x_k+\mu y_k-r_k^2y_k+K\sum_l A_{kl}(y_l-y_k)
$$

- $\mu$: bifurcation parameter (`--mu`, default `1`, must be $\ge 0$).
- `-w$ sets $\omega_k$; `-k$ sets coupling $K$.
- Valid observables: `phase` ($\operatorname{atan2}(y_k,x_k)$), `sin`, `cos`, `real`/`re` ($x_k$), `imag`/`im` ($y_k$), `amplitude` ($\sqrt{x_k^2+y_k^2}$). Default: `amplitude`.

## FitzHugh‑Nagumo Model (`-M fitzhugh-nagumo` / `-M fhn`)

**Equation**

$$
\dot v_k = v_k - \frac{v_k^3}{3} - w_k + I + K\sum_{l \in \mathcal{N}_k}A_{kl}(v_l-v_k)\\
\dot w_k = \epsilon\bigl(v_k + a - b w_k\bigr)
$$

- $\epsilon$: time‑scale (`--fhn-epsilon`, default `0.08`, must be $>0$).
- $a$: (`--fhn-a`, default `0.7`), $b$: (`--fhn-b`, default `0.8`), $I$: input current (`--fhn-current`, default `0.5`).
- Coupling diffusive on $v_k$ only; `-k$ sets $K$; `-w$ ignored.
- Valid observables: `v` (membrane variable), `w`/`recovery`. Default: `v`.

## Van der Pol Model (`-M van-der-pol` / `-M vdp`)

**Equation**

$$
\dot x_k = y_k\\
\dot y_k = \mu\bigl(1-x_k^2\bigr)y_k - x_k + K\sum_{l \in \mathcal{N}_k}A_{kl}(x_l-x_k)
$$

- $\mu$: nonlinear damping (`--vdp-mu`, default `1`).
- `-k$ sets coupling $K$ on $x_k$; `-w$ ignored.
- Valid observables: `x`, `y`. Default: `x`.

## Rossler Model (`-M rossler`)

**Equation**

$$
\dot x_k = -y_k - z_k + K\sum_{l \in \mathcal{N}_k}A_{kl}(x_l-x_k)\\
\dot y_k = x_k + a y_k\\
\dot z_k = b + z_k(x_k - c)
$$

- $a$: (`--rossler-a`, default `0.2`), $b$: (`--rossler-b`, default `0.2`), $c$: (`--rossler-c`, default `5.7`).
- Coupling diffusive on $x_k$ only; `-k$ sets $K$; `-w$ ignored. Default parameters produce chaotic single‑oscillator dynamics.
- Valid observables: `x`, `y`, `z`. Default: `x`.

## Lorenz Model (`-M lorenz`)

**Equation**

$$
\dot x_k = \sigma(y_k - x_k) + K\sum_{l \in \mathcal{N}_k}A_{kl}(x_l-x_k)\\
\dot y_k = x_k(\rho - z_k) - y_k\\
\dot z_k = x_k y_k - \beta z_k
$$

- $\sigma$: (`--lorenz-sigma`, default `10`), $\rho$: (`--lorenz-rho`, default `28`), $\beta$: (`--lorenz-beta`, default `8/3`).
- Coupling diffusive on $x_k$ only; `-k$ sets $K$; `-w$ ignored. Default parameters produce chaotic single‑oscillator dynamics.
- Valid observables: `x`, `y`, `z`. Default: `x`.

## Model‑parameter overrides

Generic `--model-param key=value` accepts the same keys as the dedicated flags:

| Model | Accepted keys |
|---|---|
| Sakaguchi‑Kuramoto | `alpha` |
| Theta‑neuron | `pulse` / `pulse-power` |
| Stuart‑Landau | `mu` |
| FitzHugh‑Nagumo | `epsilon`, `a`, `b`, `I` / `current` |
| Van der Pol | `mu` |
| Rossler | `a`, `b`, `c` |
| Lorenz | `sigma`, `rho`, `beta` |

Output files for additional models include the model name and active parameters, e.g.:

```
x_model=rossler_N=4_T=1_deltaT=0.050000_range=1_a=0.200000_b=0.200000_c=5.700000.dat
```

Legacy Kuramoto/ALZ filenames are unchanged.

## Model summary table

| Model (`-M`) | State dim $d$ | Default observable |
|---|---|---|
| `kuramoto` | 1 (phase) | `phase` |
| `alz` | 1 (phase) | `phase` |
| `sakaguchi-kuramoto` / `sk` | 1 (phase) | `phase` |
| `winfree` | 1 (phase) | `phase` |
| `theta-neuron` / `theta` / `qif` | 1 (phase) | `phase` |
| `stuart-landau` / `sl` | 2 (real) | `amplitude` |
| `fitzhugh-nagumo` / `fhn` | 2 (real) | `v` |
| `van-der-pol` / `vdp` | 2 (real) | `x` |
| `rossler` | 3 (real) | `x` |
| `lorenz` | 3 (real) | `x` |