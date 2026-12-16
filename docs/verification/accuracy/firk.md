---
title: A14 Fully implicit Runge–Kutta
icon: order-conditions
---

# A14 Fully implicit Runge–Kutta

| ID | Group | Type | Backends | Figure | Program |
|---|---|---|---|---|---|
| A14 | Accuracy | P | CPU (gfortran, nvfortran, ifx; R8P and R4P); GPU (A30 and RTX 4070, [C5](/verification/contracts/device)) | yes | `selah_vv_firk` |

## Case and scope

The fully implicit schemes of #17 (`gauss-2`, `gauss-3`, `radau-iia-2`, `radau-iia-3`, `lobatto-iiic-2`,
`lobatto-iiic-3`) and their four-stage members of #19 (`gauss-4`, `radau-iia-4`, `lobatto-iiic-4`;
[Schemes](/reference/schemes#fully-implicit-runge–kutta-schemes)) through the stepper's iteration
window (`FORM_FULLY_IMPLICIT`, [Stepper: fully implicit stages](/reference/stepper#fully-implicit-stages)), the coupled
stages solved by the caller and by SELAH (#17, 2.3): the problems of the prototype `notes/fully-implicit-proto.F90` on
the library. Their
coefficients are checked before they reach the library (`notes/dirk-imex-check.py`: the orders, stage orders, stiff
accuracy, A-stability and algebraic stability, in 100 digits), and `selah_test_firk_window` checks the window and the
update against each family's Padé approximant ([C3](/verification/contracts/stage-contract)).

What the case catches:
- **a wrong update**: $d = A^{-T}b$ wrong for Gauss, or the stiffly accurate shortcut $q + Z_s$ applied where $b$ is
  not $A$'s last row: the order falls;
- **a wrong stage time**: $c_i$ off its tableau shows on the time-dependent problem;
- **a lost order on a stiff problem**: Radau IIA's order on van der Pol's differential variable;
- **a wrong transformation in SELAH's solve** ($T$ and $T^{-1}$ swapped, the complex shift's sign, a wrong $\Lambda$ row):
  its iterates leave the coupled block's.

## Setup

| Item | Value |
|---|---|
| The caller's solve | per cell, the simplified Newton iteration on the coupled $sm \times sm$ block $I - h\,A\otimes J$, $J$ at $(t^n, u^n)$, one iteration window per Newton step, until the increment is below $10^{-14}$ relative ($16\varepsilon$ in single precision; at most 30 windows); each case prints a checksum, its final state to 17 digits, on which the device runs are compared; the stepper builds $Y_i = q + Z_i$, the caller writes $R(Y_i)$ and updates $Z_i$ |
| Orders | $y' = y\cos t$ ($y = e^{\sin t}$) and $y' = -y^3$ ($y = 1/\sqrt{1 + 2t}$) on $[0, 1]$, 2 to 64 steps; the bound: the last halving whose finer error is above $10^{-12}$ (R4P $2\cdot10^{-5}$) and still falling within 0.1 (R4P 0.5) of $2s$, $2s - 1$, $2s - 2$; the four-stage schemes, whose errors reach the rounding within three halvings, one halving further (above $10^{-13}$) and, on $y' = -y^3$, where their orders still rise inside the ladder (`gauss-4`: 7.15, 7.66, 7.86), within 0.4; in single precision only `radau-iia-2` and `lobatto-iiic-2` have such a halving, the others meet the rounding from the first one (reported, not checked). $y' = -y^2$, the first choice, is left out: with $y = 1/(1 + t)$ the leading error term of most of these schemes vanishes (`gauss-2` showed 6.0, `radau-iia-3` 7.4) |
| Van der Pol | $y_1' = y_2$, $y_2' = ((1 - y_1^2)y_2 - y_1)/\varepsilon$, $\varepsilon = 10^{-6}$, $y(0) = (2, -2/3 + 10\varepsilon/81)$, $t \in [0, 1/2]$, `radau-iia-3` and `radau-iia-4` at 2 to 64 steps, each against itself at 20480; the bound: $y_1$'s last halving above $10^{-13}$ at least 4.8 (`radau-iia-3`) and 6.7 (`radau-iia-4`), R8P |
| SELAH's solve | `iterations=30`, `solve_iteration` with the same frozen block $J$ per cell, one real and one complex $m \times m$ solve per window (two complex ones for four stages, #19) through the scheme's typed $T^{-1}A^{-1}T = \Lambda$; the same stopping test (atol the caller's tolerance, rtol 0); every case below run again with it, the same bounds |
| The two solves in lockstep | two steppers, the same windows (those of the caller's stopping test): every window's $Z$ of SELAH's solve against the caller's coupled $sm\times sm$ solve, $\max\lvert Z_{\mathrm{SELAH}} - Z\rvert / \max(1, \lvert y\rvert)$, on van der Pol (64 steps) and Robertson (the 1002 steps) by `radau-iia-3` and `radau-iia-4`, and every scheme on $y' = -y^3$ (8 steps); the bound $10^{-14}$ (R8P) |
| Robertson | to $t = 40$ by `radau-iia-3` and `radau-iia-4`, 1002 steps growing from $10^{-6}$ by 1.05 to 0.05; the bound: $y(40)$ within $10^{-12}$ relative of Hairer & Wanner's reference (*Solving ODEs II*, IV.10), the mass within $10^{-14}$ (R8P) |

## Program

```bash
fobis build --mode tests-gnu && ./exe/selah_vv_firk
SELAH_VV_DIR=exe/vv-data ./exe/selah_vv_firk      # report mode: firk-orders.dat, firk-stiff.dat
```

## Results

Observed orders (gfortran, R8P), and `radau-iia-3` and `radau-iia-4` on van der Pol:

![The fully implicit schemes: orders, and van der Pol's two variables](/verification/firk.png)

<!--@include: ../_tables/firk-orders.md-->

<!--@include: ../_tables/firk-stiff.md-->

## Findings

- **Every scheme at its order through the window.** Gauss at $2s$, Radau IIA at $2s - 1$, Lobatto IIIC at $2s - 2$
  on both problems, the time-dependent one included: the update $\sum_i d_i Z_i$ and the stage times are right for
  the stiffly accurate schemes and for Gauss alike.
- **The differential variable keeps the order.** On van der Pol at $\varepsilon = 10^{-6}$ `radau-iia-3`'s $y_1$
  converges at 5.0 (the prototype's 4.84 to 5.03, the same numbers to the digits printed); $y_2$, the algebraic
  variable, falls toward the stage order 3, as Hairer & Wanner's theory says. `radau-iia-4`'s $y_1$ converges at 6.88
  until it meets the reference's own error near $10^{-14}$ at 16 steps, and its $y_2$ at 3.94, its stage order 4.
- **The four-stage schemes at their orders** (#19, 1.2). With the caller's solve `gauss-4`, `radau-iia-4` and
  `lobatto-iiic-4` show 7.93, 7.00 and 5.95 on $y' = y\cos t$; on $y' = -y^3$ 7.66, 6.89 and 5.96, the first two still
  rising when the errors meet the rounding (`gauss-4`'s error is exactly 0 at 64 steps). Robertson's $y(40)$ by
  `radau-iia-4` is within $1.6\cdot10^{-13}$ of the reference, as `radau-iia-3`'s.
- **SELAH's solve with two complex blocks** (#19, 2.3). The four-stage schemes with `solve_iteration` meet the same
  orders as with the caller's solve, to the digits printed; `radau-iia-4`'s transformed solve stays within
  $6.6\cdot10^{-15}$ of the coupled $4m \times 4m$ solve over van der Pol's 64 steps and $1.1\cdot10^{-16}$ over
  Robertson's 1002 (gfortran; on the A30, job 1373964, $3.9\cdot10^{-15}$ and $5.6\cdot10^{-17}$, its 44 checksums within
  $4.3\cdot10^{-16}$ of gfortran's host build).
- **The device steps the same scheme.** On the NVIDIA A30 (jobs 1373763 and 1373765, OpenACC and OpenMP offload)
  and the RTX 4070 every checksum is nvfortran's host result bit for bit, and gfortran's and ifx's within
  $4.3\cdot10^{-16}$ relative ([C5](/verification/contracts/device)). With SELAH's solve on the device (jobs 1373825
  and 1373827, #17 2.3) the 28 checksums are within $1.9\cdot10^{-16}$ of nvfortran's host build and $4.3\cdot10^{-16}$
  of gfortran's and ifx's (2.3 asks $10^{-13}$), the OpenMP-offload build the OpenACC one bit for bit, and the lockstep
  figures nvfortran's host ones ($5.9\cdot10^{-15}$, $8.7\cdot10^{-19}$).
- **SELAH's solve gives the coupled block's iterates.** Window by window, the transformed solve's $Z$ stays within
  $4.8$ to $7.7\cdot10^{-15}$ of the coupled $sm \times sm$ solve's over van der Pol's 64 steps (gfortran, nvfortran,
  ifx; each solve on its own states, so the figure accumulates over the steps) and within $1.7\cdot10^{-18}$ over
  Robertson's 1002 (each step from the same state), the prototype's agreement; every scheme meets its order with it,
  `radau-iia-3` keeps 5.03 on van der Pol's $y_1$, and Robertson's $y(40)$ is the caller's solve's to the printed
  digits.
- **Robertson to the reference.** $y(40)$ within $1.6\cdot10^{-13}$ relative of Hairer & Wanner's reference, the
  prototype's figure, and the mass conserved to $4.4\cdot10^{-16}$.
