---
title: P7 Order reduction
icon: ssp
---

# P7 Order reduction

| ID | Group | Type | Backends | Figure | Program |
|---|---|---|---|---|---|
| P7 | Properties | P | CPU (gfortran, nvfortran, ifx; R8P, and R4P above $10^{-4}$); GPU (A30 and RTX 4070, [C5](/verification/contracts/device)) | yes | `selah_vv_dirk` |

## Case and scope

A diagonally implicit scheme of order $p$ has a stage order of 1, or 2 with an explicit first stage: on a stiff
problem its observed order falls toward the stage order, whatever $p$ ([Schemes](/reference/schemes#diagonally-implicit-runge–kutta-schemes)).
Weak stage order is the cure the literature built for DIRKs: the conditions $b^T A^j \tau^{(k)} = 0$ keep the stage
defects invisible to the step, and a scheme of weak stage order $q_{\mathrm w}$ keeps the order $\min(p, q_{\mathrm w})$
(Ketcheson, Seibold, Shirokoff & Zhou 2020; Biswas, Ketcheson, Seibold & Shirokoff 2023; `notes/dirk-imex.md` §3).

The case runs every DIRK on the Prothero–Robinson problem $u' = \lambda(u - g) + g'$, whose solution is $g$ whatever
the stiffness, and compares the library's errors with the errors `notes/dirk-imex-check.py` computes from the
published tableaux in 100-digit arithmetic, each stage solved exactly. The same numbers, not only the same slopes:
what the library does on a stiff problem is what the scheme does.

## Setup

| Item | Value |
|---|---|
| Problem | $u' = \lambda(u - g) + g'$, $g = \sin(t + 1/2)$, $\lambda = -10^4$, $t \in [0, 1]$, 8 cells |
| Steps | 5, 10, 20, 40, 80 ($\lvert\lambda\Delta t\rvert$ from 2000 to 125: stiff throughout) |
| Solve | each implicit stage by `newton_solver` (atol = rtol $= 10^{-15}$), the derivative recovered (decision D2 of #13) |
| Prediction | `python3 -I notes/dirk-imex-check.py --pr-fortran ...`: the 100-digit errors, compiled into `selah_vv_dirk` as `PR_PREDICTED` |
| Bound | the library's error within 1% of the prediction where the prediction is above $10^{-12}$ (R4P: 5% above $10^{-4}$) |

## Program

```bash
fobis build --mode tests-gnu && ./exe/selah_vv_dirk
SELAH_VV_DIR=exe/vv-data ./exe/selah_vv_dirk      # report mode: dirk-pr.dat
```

## Results

![Order reduction of the DIRK schemes on the Prothero–Robinson problem](/verification/order-reduction.png)

*The library's errors (lines) and the 100-digit predictions (dots) at $t = 1$; each panel a kind of scheme.*

<!--@include: ../_tables/order-reduction.md-->

## Findings

- **The library reproduces the 100-digit errors** to $4\cdot10^{-5}$ relative at worst: the stage solve, the recovered
  derivatives and the update add nothing visible on a stiff problem.
- **Stage order 1 means order 1**, for the stiffly accurate SDIRKs of every order (`alexander-3`, `hw-sdirk-43`,
  `kc-sdirk-43`: 1.05), with small errors, near $10^{-7}$ relative to $1/\lvert\lambda\rvert$; the schemes that are
  not stiffly accurate (`gauss-1`, `crouzeix-3`, `kc-sdirk-5`) fall to about 2 with errors near $10^{-5}$.
- **Stage order 2 gives about 2**: the ESDIRKs of Kennedy and Carpenter, 2.1 to 2.3, with errors three orders of
  magnitude smaller than the SDIRKs'. The trapezoid's last halving (9) is its transition out of the stiff regime as
  $\lvert\lambda\Delta t\rvert$ falls to 125, where its $R(-\infty) = -1$ stops damping nothing; the prediction shows the
  same.
- **Weak stage order restores the order**: `wso-433` and `wso-643` at 3.0 (their $q_{\mathrm w} = 3$), `wso-744` at 4.1,
  `wso-1255` at 5.0; `wso-432` ($q_{\mathrm w} = 2$) at 2.1, and `wso-1254` ($q_{\mathrm w} = 4$, order 5) at 3.5 on
  its first halvings, reaching $10^{-15}$ by 80 steps.
- **For a stiff PDE**, a DIRK of weak stage order equal to its order is the one whose accuracy does not depend on the
  stiffness; among the others, the ESDIRKs of stage order 2 ([Stiff terms](/cookbook/stiff#which-dirk-for-a-stiff-problem)).
