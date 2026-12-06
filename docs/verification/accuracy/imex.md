---
title: A12 IMEX pairs
icon: order-conditions
---

# A12 IMEX pairs

| ID | Group | Type | Backends | Figure | Program |
|---|---|---|---|---|---|
| A12 | Accuracy | P | CPU (gfortran, nvfortran, ifx; R8P and R4P: orders up to 3) | no | `selah_test_imex`, `selah_vv_imex` |

## Case and scope

The IMEX (additive) Runge–Kutta pairs of `IMEX_SCHEMES` ([Schemes](/reference/schemes#imex-schemes)) through the
stepper ([Stepper](/reference/stepper#imex-stages)): $y' = R^{\mathrm E} + R^{\mathrm I}$, the explicit residual in
`rhs_register()`, the implicit one in `rhs_implicit_register()`, in both modes of the implicit part: the caller's solve
(`iterations=0`, $K^{\mathrm I}$ recovered from the solve) and SELAH's fixed-point stages. Their coefficients are
checked before they reach the library by `notes/dirk-imex-check.py`, on the two-coloured trees, the coupling conditions
between the tableaux included ([A1](./order-conditions#implicit-and-additive-tableaux-13)).

What the case catches:
- **a wrong stage state**: $E_i$ sums both tableaux' derivatives of the earlier stages, interleaved in their registers;
- **a residual in the wrong register**, or a term evaluated at the other term's time;
- **a wrong recovery** of $K^{\mathrm I}_i$, or a wrong count of stages, weights or abscissae in either mode;
- **a pair below its order**, with a Newton solve or with fixed-point stages.

## Setup

| Item | Value |
|---|---|
| The step | $u' = \lambda_{\mathrm E}u + \lambda_{\mathrm I}u$ per cell (8 cells), the stage solved exactly by the test, $(z_{\mathrm E}, z_{\mathrm I}) = (-1/2, -1/2)$, $(1/2, -10)$, $(-1/5, -10^6)$; against $R(z_{\mathrm E}, z_{\mathrm I})\,u^n$ by forward substitution, $Y_i = 1 + \sum_{j<i}(z_{\mathrm E}a^{\mathrm E}_{ij} + z_{\mathrm I}a^{\mathrm I}_{ij})Y_j + z_{\mathrm I}a^{\mathrm I}_{ii}Y_i$, within 64 ε $(u^n + \sum_i \lvert b^{\mathrm E}_iK^{\mathrm E}_i\rvert + \lvert b^{\mathrm I}_iK^{\mathrm I}_i\rvert)$ |
| Each tableau alone | $z_{\mathrm E} = 0$: the implicit tableau's $R_{\mathrm I}(z_{\mathrm I})$; $z_{\mathrm I} = 0$: the explicit tableau's $R_{\mathrm E}(z_{\mathrm E})$, each by its own substitution |
| Fixed-point stages | 40 iterations per implicit row at $(z_{\mathrm E}, z_{\mathrm I}) = (-1/10, -1/10)$: the same $R$ within $10^{-13}$ |
| Orders | $R^{\mathrm E} = -\kappa(y^2 - g^2) + \tfrac34 g'$ at `stage_time`, $R^{\mathrm I} = -\mu(y^3 - g^3)/9 + \tfrac14 g'$ at `stage_time_implicit`, $\kappa = \mu = 1/5$, $g = 2 + \sin(t + 1/2 + j/8)$ in cell $j$ (the exact solution), $t \in [0, 1]$, 8 to 256 steps; `newton_solver` on $R^{\mathrm I}$ (`NEWTON_BLOCK`, atol = rtol = $10^{-15}$, R4P $2\cdot10^{-7}$) and the default fixed-point stages; the last refinement whose finer error is above $10^{-12}$ within 0.1 of the order (R4P: above $2\cdot10^{-5}$, within 0.4, the pairs up to order 3; with Newton the pairs up to order 2, one-sided, at least the order less 0.4: the solve to $2\cdot10^{-7}$ leaves a plateau near $10^{-6}$ and only the coarse refinement before it) |
| The contract | `registers_needed` $= 2s + 2$; `stages()`, `stage_gamma` ($a^{\mathrm I}_{ii}$), `stage_time` and `stage_time_implicit`, `stage_weight` and `stage_weight_implicit`, `stage_needs_residual` and `stage_needs_explicit_residual` in both modes; `rhs_implicit_register()` null for a DIRK and an explicit scheme; a rejected step keeps stage 1's two residuals |
| Coefficients | each stored tableau in quadruple precision on its own rooted trees up to the pair's order (as [A1](./order-conditions)), within 64 ε scaled; the coupling conditions in 100 digits before generation |

## Program

```bash
fobis build --mode tests-gnu && ./exe/selah_test_imex && ./exe/selah_vv_imex
SELAH_VV_DIR=exe/vv-data ./exe/selah_vv_imex      # report mode: imex-orders.dat
```

## Results

The step with the caller's exact solve equals $R(z_{\mathrm E}, z_{\mathrm I})\,u^n$ for every pair at the three
points (relative errors near $10^{-16}$), and each tableau alone gives its own stability function. The fixed-point
stages converge to the same step.

Observed orders, the order of the last refinement (gfortran, R8P; the largest error at $t = 1$ with 256 steps):

| Pair | Order | Newton | error | fixed-point | error |
|---|---|---|---|---|---|
| `ars-111` | 1 | 1.00 | $4.4\cdot10^{-4}$ | 1.00 | $4.9\cdot10^{-4}$ |
| `ars-121` | 1 | 1.01 | $8.9\cdot10^{-4}$ | 1.01 | $1.2\cdot10^{-3}$ |
| `ars-122` | 2 | 2.00 | $8.2\cdot10^{-7}$ | 2.00 | $7.7\cdot10^{-7}$ |
| `ars-222` | 2 | 2.00 | $5.7\cdot10^{-7}$ | 2.00 | $4.7\cdot10^{-7}$ |
| `ars-232` | 2 | 2.04 | $4.1\cdot10^{-8}$ | 2.02 | $1.1\cdot10^{-7}$ |
| `ars-233` | 3 | 3.00 | $6.1\cdot10^{-10}$ | 3.00 | $1.1\cdot10^{-9}$ |
| `ars-343` | 3 | 3.00 | $9.1\cdot10^{-10}$ | 3.00 | $9.9\cdot10^{-10}$ |
| `ars-443` | 3 | 3.00 | $5.6\cdot10^{-10}$ | 3.00 | $4.5\cdot10^{-10}$ |

## Findings

- **The two terms' time dependence is tested apart.** $g'$ is split $3/4$ and $1/4$: with half each, forward–backward
  Euler (`ars-111`)'s two local errors, $\tfrac{h^2}{2}(\tfrac{d}{dt}R^{\mathrm E} - \tfrac{d}{dt}R^{\mathrm I})$
  along the solution, cancel exactly and it shows order 2.
- **Fixed-point stages evaluate $R^{\mathrm E}$ once per row**, on the last iteration, at its state: the order stays
  $\min(p, m)$, $m$ the iterations (the default $p$).
- On a stiff relaxation, the order a pair keeps depends on its explicit tableau too: [IMEX pairs](/cookbook/imex#a-stiff-relaxation).
