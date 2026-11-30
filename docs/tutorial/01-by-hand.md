---
title: 1. A step by hand
---

# 1. A step by hand

**Goal:** write one explicit Runge–Kutta step with SELAH's two flat kernels around your own residual, and measure its
order.

Before any field, any box or any stepper: what does SELAH compute? An explicit Runge–Kutta step of
$y' = f(y)$ with $s$ stages, written in Butcher's form, is two operations repeated:

$$
U_s = y^n + \Delta t \sum_{j<s} a_{sj} F_j, \qquad F_s = f(U_s), \qquad
y^{n+1} = y^n + \Delta t \sum_{s} b_s F_s .
$$

SELAH provides the first and the third as kernels. The second, the residual, is always yours. This chapter writes a
whole step of SSP(5,4) with them, on three decoupled equations $y_i' = -\lambda_i y_i$.

## The tableau

<<< @/examples/snippets/by_hand-tableau.F90{fortran}

`butcher(SCHEME_SSP_54)` returns the scheme's coefficients as a `butcher_tableau`: `stages`, `order`, the matrix `a`,
the weights `b` and the abscissae `c`. The program keeps one residual register per stage, `regs(:,s)`.

## A step

<<< @/examples/snippets/by_hand-step.F90{fortran}

- `selah_stage_state(n, dt, coef, q, regs, u)` writes `u = q + dt Σ_{k≤n} coef(k) regs(:,k)`. For stage `s`, `n = s-1`
  and `coef` is row `s` of A. With `n = 0` it is a copy.
- The loop body `regs(:,s) = -LAMBDA * u` is the caller's residual: SELAH never calls back into your code.
- `selah_step_update(n, dt, coef, regs, y)` writes `y = y + dt Σ_k coef(k) regs(:,k)`.

These are the **flat** forms of the kernels: they work on rank-1 arrays of any length (particles, a reduced model, a
whole field flattened). Chapter 3 introduces their **box** forms for block-structured fields.

The program takes 5, 10, 20 and 40 steps to $t = 1$ and compares $y$ with $e^{-\lambda_i}$.

## Running it

<<< @/examples/output/by_hand.txt{text}

Halving the step divides the error by 16: fourth order, as SSP(5,4) promises.

![Every scheme of the catalogue on y' = -y: error at t = 1 against the number of steps](/verification/scalar-orders-1.png)

*The same measurement for every scheme of the catalogue on $y' = -y$, from [A2](/verification/accuracy/scalar-orders)
(the tableaux integrated in quadruple precision, outside the kernels). The ssp-54 line falls with slope 4, as above.*

## What you learned

- A Runge–Kutta step is stage states, residuals and an update. SELAH computes the first and the last; you compute the
  residual.
- `butcher(name)` gives a scheme's coefficients: `stages`, `order`, `a`, `b`, `c`.
- `selah_stage_state` and `selah_step_update` are flat kernels: rank-1 arrays of any length, no ghost cells, no
  callback.
- Halving $\Delta t$ and taking $\log_2$ of the error ratio gives the observed order.

Reference: [Kernels](/reference/kernels), [Schemes](/reference/schemes).

## Try this

- **Another scheme.** Declare `a_row` allocatable (`real(R_P), allocatable :: a_row(:)`), so that `a_row = bt%a(s,:)`
  sizes it for any scheme, then replace `SCHEME_SSP_54` by `SCHEME_SSP_33`. The observed orders fall to 3 (3.23, 3.12,
  3.06). `SCHEME_RK4` and `SCHEME_SSP_104` give 4 again; ssp-104's error at 5 steps, 3.656E-06, is about 9 times
  smaller than ssp-54's. The first line keeps its `ssp-54:` label: it is a literal in the `print`.
- **A stiff rate.** Change the third rate from 2 to 50. With 5 steps, $\lambda\Delta t = 10$ lies outside SSP(5,4)'s
  real-axis stability interval (`real_axis_bound(bt)` prints 5.3315), and the error is 9.470E+10. From 10 steps on
  ($\lambda\Delta t = 5$) the step is stable and the observed order returns to 4 (4.02 at the last halving).

## Pitfalls

- **A coefficient buffer too small.** `a_row(5)` holds a row of a scheme of at most 5 stages. With `SCHEME_SSP_104`
  (10 stages) the program still compiles and runs, and prints `NaN` for every error. Compiled with `-fcheck=bounds` it
  stops: `Array bound mismatch for dimension 1 of array 'a_row' (5/10)`. Fix: size the buffer from the tableau (an
  allocatable `a_row`, or `bt%stages`).
- **Arrays shorter than the output.** A flat kernel loops over the size of its output, so every array it takes (`q`,
  each column of `regs`) must have at least that size. Nothing checks it ([Kernels](/reference/kernels#operations)).
  Fix: allocate the registers with the length of the state, as `regs(N, bt%stages)` does here.
- **Strided coefficients on a device.** The program copies row `s` of A into `a_row` before the call. On the host a
  strided section `bt%a(s,:)` works too, so the mistake shows only in a device build: a device kernel receives its
  arrays by address (`deviceptr`), and on a GPU the coefficients must be contiguous. Fix: pass a contiguous copy, as
  here. The stepper keeps the transpose of A for this reason.

<details><summary>The whole program</summary>

<<< @/examples/snippets/by_hand.F90{fortran}

</details>

Next: [2. The catalogue](./02-catalogue).
