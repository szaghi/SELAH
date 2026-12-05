---
title: A11 DIRK schemes
icon: order-conditions
---

# A11 DIRK schemes

| ID | Group | Type | Backends | Figure | Program |
|---|---|---|---|---|---|
| A11 | Accuracy | P | CPU (gfortran, nvfortran, ifx; R8P and R4P: orders up to 3) | yes | `selah_test_dirk`, `selah_vv_dirk` |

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
| Orders | (R4P: the schemes up to order 3, the higher ones being at single precision's rounding from the coarsest step) $y' = -(y^2 - g^2) + g'$, $g = 2 + \sin(t + 1/2 + j/8)$ in cell $j$ (the exact solution is $g$), $t \in [0, 1]$, 8 to 256 steps; `newton_solver` (`NEWTON_BLOCK`, atol = rtol = $10^{-13}$, R4P $2\cdot10^{-7}$) and the default fixed-point stages ($p$ per implicit row); the bound: the last refinement within 0.1 of the order (R4P: within 0.4, the last refinement whose finer error is above $10^{-5}$: R4P's rounding plateau near $10^{-6}$ leaves the third-order schemes one coarse refinement) |
| A stiff decay | Prothero–Robinson, $\lambda = -10^4$, 8 steps ($\lambda\Delta t = -1250$), every scheme with $\lvert R(-10^8)\rvert < 10^{-6}$, within $10^{-2}$ |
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

The embedded estimates (`step_error`, one step from the same state at $h = 1/8 \dots 1/64$) decay at least at the
embedded order + 1: `hw-sdirk-43` and `kc-sdirk-43` at 3.93, `kc-esdirk-3` at 2.90, `kc-esdirk-4` at 4.00, and
`kc-esdirk-5` faster than its 5, at 5.48 (the order-5 error coefficients of its embedded weights are small, as
Kennedy and Carpenter design them).

On the stiff decay ($\lambda\Delta t = -1250$, far beyond any explicit scheme's real-axis bound) every L-stable scheme
ends within $10^{-2}$ of the solution: the stiffly accurate ones within $6.3\cdot10^{-6}$ (the ESDIRKs of stage order 2
within $10^{-7}$), `kc-sdirk-5`, which is not stiffly accurate, at $1.7\cdot10^{-3}$.

## Findings

- **The recovered derivative is the stiff-safe one.** The step's error is the solve's, whatever the stiffness.
- **The fixed-point stages are a non-stiff default.** Their errors are larger at a given step, since each iteration
  stage is an explicit step of the scheme's own fixed-point map; they converge only where $\lvert\Delta t\,a_{ii}
  \lambda\rvert < 1$.
- **The third-order schemes approach their order from below** with Newton (2.96, 2.97 at 256 steps): the problem's
  $2y\,\Delta t$ is not small at the coarse steps.
- **The ESDIRKs of stage order 2 are the most accurate on this problem** at each order, and on the stiff decay by two
  orders of magnitude. How a DIRK's order falls on a stiff problem, and how weak stage order
  restores it, is the business of #13's step 2.3.
