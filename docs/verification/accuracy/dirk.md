---
title: A11 DIRK schemes
icon: order-conditions
---

# A11 DIRK schemes

| ID | Group | Type | Backends | Figure | Program |
|---|---|---|---|---|---|
| A11 | Accuracy | P | CPU (gfortran, nvfortran, ifx; R8P and R4P: orders up to 3); GPU (A30 and RTX 4070, [C5](/verification/contracts/device)) | yes | `selah_test_dirk`, `selah_vv_dirk` |

## Case and scope

The diagonally implicit Runge–Kutta schemes of `DIRK_SCHEMES` ([Schemes](/reference/schemes#diagonally-implicit-runge–kutta-schemes))
through the stepper, in both modes of an implicit stage ([Stepper](/reference/stepper#implicit-runge–kutta-stages)):
the caller's solve (`iterations=0`, the stage's derivative recovered from the solve) and SELAH's fixed-point stages.
Their coefficients are checked before they reach the library by `notes/dirk-imex-check.py`
([A1](./order-conditions#implicit-and-additive-tableaux-13)).

What the case catches:
- **a wrong stage state**: $E_i$, the explicit part of a stage, from the earlier derivatives;
- **a wrong recovery**: the derivative $K_i = (Y_i - E_i)/(\Delta t\,a_{ii})$ of a solved stage;
- **a wrong count of stages, weights or abscissae** in either mode;
- **a scheme below its order**, with a Newton solve or with fixed-point stages.

## Setup

| Item | Value |
|---|---|
| The step | $u' = \lambda u$ per cell (8 cells), the stage solved exactly by the test, $\lambda\Delta t = -1/2$, $-10$, $-10^6$; against $R(\lambda\Delta t)\,u^n$, $R$ from the tableau by forward substitution, within 64 ε $(u^n + \sum_i \lvert b_i K_i\rvert)$ |
| Fixed-point stages | 40 iterations per implicit row at $\lambda\Delta t = -1/10$: the same $R(\lambda\Delta t)$ within $10^{-13}$ |
| The recovered derivative | backward Euler, the stage solved with a relative error of $10^{-8}$ (R4P $10^{-4}$), at $\lambda\Delta t = -10^2$ and $-10^6$; the step's error less the update's own rounding, $16\varepsilon u^n$, within twice the solve's |
| Orders | $y' = -\kappa(y^2 - g^2) + g'$, $\kappa = 1/5$, $g = 2 + \sin(t + 1/2 + j/8)$ in cell $j$ (the exact solution is $g$), $t \in [0, 1]$, 8 to 256 steps; `newton_solver` (`NEWTON_BLOCK`, atol = rtol = $10^{-15}$, R4P $2\cdot10^{-7}$) and the default fixed-point stages ($p$ per implicit row); the bound: the last refinement whose finer error is above $10^{-12}$ within 0.1 of the order; R4P: the schemes up to order 3 (with Newton up to 2), the last refinement whose finer error is above $2\cdot10^{-5}$, within 0.4 (single precision's plateau, near $10^{-6}$, comes after one or two refinements) |
| A stiff problem | Prothero–Robinson: [P7 Order reduction](/verification/properties/order-reduction) |
| Embedded estimates | `step_error` (atol 1, rtol 0) over one step at $h = 1/8 \dots 1/64$: the decay at least the embedded order + 1, less 0.15 (R8P only) |
| Coefficients | the stored tableaux in quadruple precision, the rooted trees with the diagonal (as [A1](./order-conditions)), within 64 ε scaled |

## Program

```bash
fobis build --mode tests-gnu && ./exe/selah_test_dirk && ./exe/selah_vv_dirk
SELAH_VV_DIR=exe/vv-data ./exe/selah_vv_dirk      # report mode: dirk-orders.dat, dirk-tableaux.dat
```

## Results

The step with the caller's exact solve equals $R(\lambda\Delta t)\,u^n$ for every scheme at the three $\lambda\Delta t$
(relative errors from $10^{-16}$ to $10^{-10}$, the last at $\lambda\Delta t = -10^6$, where the step's terms reach
$10^6 u^n$). The fixed-point stages converge to the same step. With the stage solved to a relative error of
$10^{-8}$, backward Euler's step has the error $1.0\cdot10^{-8}$ at both $\lambda\Delta t$; the derivative evaluated
at the solved stage would have given $10^{-6}$ and $10^{-2}$: the solve's error multiplied by $\lvert\lambda\Delta t\rvert$
(decision D2 of #13).

Observed orders, the largest error at $t = 1$ (gfortran, R8P):

![The observed orders of the DIRK schemes](/verification/dirk-orders.png)

<!--@include: ../_tables/dirk-orders.md-->

The embedded estimates (`step_error`, one step from the same state at $h = 1/8 \dots 1/64$) decay at the embedded
order + 1: `hw-sdirk-43` 4.00, `kc-sdirk-43` 3.99, `kc-esdirk-3` 2.97, `kc-esdirk-4` 3.98, `kc-esdirk-5` 5.03,
`kc-esdirk-437` 4.00, `kc-esdirk-548` 4.98.

On a stiff problem every DIRK keeps the errors its tableau predicts, and falls to its stage order or keeps its weak
stage order: [P7 Order reduction](/verification/properties/order-reduction).

## Algebraic stability (#14)

A-stability is about $y' = \lambda y$; algebraic stability (Burrage & Butcher 1979; Crouzeix 1979) is about every
contractive nonlinear problem: the scheme is B-stable when every $b_i \ge 0$ and $M = BA + A^TB - bb^T$ is positive
semidefinite. `notes/analysis.py` computes $\lambda_{\min}(M)$ in 60 digits for every DIRK and every IMEX pair's implicit
tableau (`notes/analysis-check.txt`, the column of the [DIRK table](/reference/schemes#diagonally-implicit-runge–kutta-schemes)).
Of the DIRKs only `backward-euler`, `gauss-1` (the implicit midpoint rule, $M = 0$) and `crouzeix-3` ($M$ singular,
$\lambda_{\min} = 0$ to 60 digits) are; `trapezoid` is A-stable and not B-stable ($\lambda_{\min} = -1/4$), and every
L-stable DIRK of the catalogue has a negative weight or an indefinite $M$. Of the IMEX pairs' implicit tableaux:
`ars-111`, `ars-121`, `ars-122`, `ars-233`, `cb-3a` and `pr-ssp2-222`. The fully implicit tableaux of #17 (`gauss-2`,
`gauss-3`, `radau-iia-2`, `radau-iia-3`, `lobatto-iiic-2`, `lobatto-iiic-3`) are all algebraically stable,
$\lambda_{\min}(M)$ zero to 60 digits, as Hairer & Wanner II, IV.12 states for the three families. Checked: the verdicts on `backward-euler`,
`gauss-1` and `trapezoid` (Hairer & Wanner II, IV.12) and `crouzeix-3`'s; a planted tableau with $b_2 < 0$ rejected.

## Findings

- **The recovered derivative is the stiff-safe one.** The step's error is the solve's, whatever the stiffness.
- **The fixed-point stages are a non-stiff default.** Their errors are larger at a given step, since each iteration
  stage is an explicit step of the scheme's own fixed-point map; they converge only where $\lvert\Delta t\,a_{ii}
  \lambda\rvert < 1$.
- **The coupling $\kappa = 1/5$ keeps every scheme asymptotic from 8 steps.** With $\kappa = 1$ ($2y\,\Delta t$ up to
  0.75) the weak-stage-order schemes, whose abscissae reach 2.3, are still pre-asymptotic with Newton at 256 steps
  (`wso-744` at 3.5); their fixed-point form is not. How a DIRK's order falls on a stiff problem, and how weak stage order
  restores it: [P7](/verification/properties/order-reduction).
