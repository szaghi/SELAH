---
title: Methodology & GCI
icon: order-conditions
---

# Methodology & GCI

SELAH separates every quantitative claim in its verification suite into two distinct epistemic regimes—**Code
Verification** (where an exact, manufactured, or extended-precision oracle is known) and **Solution Verification**
(where no closed-form trajectory exists and discretization uncertainty must be bounded from multi-level self-convergence
alone)—plus deterministic **Contract & Regression** invariants.

```mermaid
flowchart LR
    A["SELAH Operators<br/>(stepper, forms, pushers)"] --> B{"Reference Truth<br/>Known?"}
    B -- "Yes: AMOS / Closed Form" --> C["Code Verification<br/>OLS p_obs +- sigma_p<br/>R_asym, U_floor"]
    B -- "No: Nonlinear PDE QoI" --> D["Solution Verification<br/>4-Grid Roache GCI_21<br/>F_s = 1.25, R_asym"]
    C --> E["Coverage Audit<br/>GCI_21 / |E_true| >= 1"]
    D --> E
```

## 1. Code Verification (Known Reference Truth)

When integrating against an independent external oracle $q_{\text{ref}}(\mathbf{x}, t)$—such as an
[AMOS](https://github.com/szaghi/AMOS) closed-form 3-D oblique Maxwell–Whistler wave, a 9-component manufactured
GLM-MHD state, or an analytical Lagrangian particle orbit—the true discretization error norm on refinement level $m$
with step $\Delta t_m$ is measured directly:

$$E_m = \lVert q_h(\Delta t_m) - q_{\text{ref}} \rVert_{L_2}.$$

Across an $M$-level dyadic refinement sequence ($\Delta t_1 > \Delta t_2 > \dots > \Delta t_M$, ratio $r = 2$) strictly
above the measurement floor $3\,U_{\text{floor}}$, `docs/scripts/vv_metrics.py` reports:

- **Observed order and uncertainty ($\hat{p} \pm \sigma_p$):** log-log ordinary least-squares slope $\hat{p}_{\text{OLS}}$
  over the resolved asymptotic window, with conservative uncertainty
  $\sigma_p = \max\!\left(\mathrm{SE}_{\text{OLS}},\, \tfrac{1}{2}\lvert p_{M-1} - p_{M-2}\rvert\right)$;
- **Asymptotic consistency ($R_{\text{asym}}$):** $R_{\text{asym}} = r^{\,p_{M-2} - p_{M-1}}$, which converges to $1.000$
  once higher-order truncation terms vanish;
- **Measurement floor budget ($U_{\text{floor}}$):** $U_{\text{floor}} = U_{\text{ref}} + U_{\text{ro}}$, combining any
  fixed spatial operator floor (e.g., `GIDEON` 10th-order `gideon_fd_curl_c10` at $3.1\times 10^{-11}$ on $32^3$) with
  accumulated floating-point round-off $U_{\text{ro}}$.

## 2. Solution Verification (4-Grid Roache $\mathrm{GCI}_{21}$)

For nonlinear multi-dimensional PDE evolutions where no closed-form trajectory exists at finite viscosity or finite
time $T_f$, a 3-grid Richardson fit cannot test whether the grids lie inside the asymptotic range without tautology.
SELAH therefore executes **4-grid ($r = 2$) temporal refinement** ($q_4, q_3, q_2, q_1$ from coarse to fine), defining
$\Delta_{43} = \lvert q_4 - q_3\rvert$, $\Delta_{32} = \lvert q_3 - q_2\rvert$, and
$\Delta_{21} = \lvert q_2 - q_1\rvert$:

$$p_{32} = \frac{\ln(\Delta_{43}/\Delta_{32})}{\ln r}, \qquad
  p_{21} = \frac{\ln(\Delta_{32}/\Delta_{21})}{\ln r}, \qquad
  \hat{p}_{\text{sol}} = \frac{p_{32} + p_{21}}{2} \pm \frac{\lvert p_{21} - p_{32}\rvert}{\sqrt{2}}.$$

Following Roache (1998) and ASME V&V 20-2009 with safety factor $F_s = 1.25$ (appropriate for $\ge 3$ grids with
verified observed order), the fine-grid epistemic discretization uncertainty bound and non-tautological asymptotic ratio
are:

$$\mathrm{GCI}_{21} = \frac{F_s\,\lvert q_2 - q_1\rvert}{r^{p_{21}} - 1}, \qquad
  R_{\text{asym}} = \frac{\mathrm{GCI}_{32}}{r^{p_{21}}\,\mathrm{GCI}_{21}} = r^{\,p_{32} - p_{21}} \longrightarrow 1.$$

On benchmark cases where an exact `AMOS` solution *is* available, SELAH additionally audits *a posteriori* coverage,
verifying $\mathrm{GCI}_{21} / \lvert q_1 - q_{\text{exact}}\rvert \ge 1.0$.

## Results

![Observed convergence orders and 4-grid Roache GCI coverage across SELAH x AMOS oracles](/verification/amos-vv-ledger.png)

*Left: observed log-log OLS orders $\hat{p} \pm \sigma_p$ against design orders $p \in \{1, 2, 3, 4, 5\}$ across the AMOS 3-D PDE and particle-pusher suites. Right: 4-grid Roache $\mathrm{GCI}_{21}$ discretization bounds ($F_s = 1.25$), non-tautological asymptotic ratios $R_{\mathrm{asym}} \approx 1$, and exact Whistler coverage $\mathrm{GCI}_{21} \ge \lvert E_1\rvert$.*

<!--@include: ./_tables/amos-executive-ledger.md-->
