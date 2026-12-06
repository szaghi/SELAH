---
title: 16. An IMEX pair
---

# 16. An IMEX pair

**Goal:** advance advection–diffusion with an IMEX pair, the transport explicit and the diffusion implicit, solved
by your own linear solver, at a step where an explicit scheme diverges; and measure the pair's order.

$u_t + a u_x = \mu u_{xx}$ on a periodic $[0, 1)$, 256 cells, $a = 1$, $\mu = 1/2$, $u(0) = \sin 2\pi x$. The
transport is the upwind residual (GIDEON's first-order face), the diffusion the centred second derivative. At a
Courant number of 0.8 the diffusion number $\mu\,\Delta t/\Delta x^2$ is 102: the diffusion's eigenvalues reach
$-4 \cdot 102 \approx -410$ times $\Delta t$: 160 times `ssp-33`'s real-axis bound, 2.51, and 22 times the largest of
the catalogue, `lsrk-144`'s 18.5.

An IMEX pair splits the residual into $R^{\mathrm E} + R^{\mathrm I}$ and takes each with its own tableau on the same
stages ([Stepper: IMEX stages](/reference/stepper#imex-stages)). The stepper builds each stage's explicit part $E_i$,
you solve $Y_i = E_i + \Delta t\,a^{\mathrm I}_{ii}R^{\mathrm I}(Y_i)$ for the stiff term only, then write the
explicit residual at $Y_i$.

## An explicit scheme on both terms

<<< @/examples/snippets/imex-explicit.F90{fortran}

`ssp-33`, whose real-axis bound is 2.51, on the whole residual: after 10 steps the solution is $10^{54}$. The step is
set by the transport (a Courant number of 0.8); the diffusion would ask for a step 160 times smaller.

## The IMEX step

<<< @/examples/snippets/imex-step.F90{fortran}

The loop is chapter 4's with two residual registers:

- `rhs_register()` takes $R^{\mathrm E}$ (the transport) and `rhs_implicit_register()` $R^{\mathrm I}$ (the
  diffusion); `stage_needs_explicit_residual(k)` and `stage_needs_residual(k)` say which the stage asks.
- With `iterations=0` an implicit stage is yours to solve. The diffusion is linear, so the stage equation is the
  linear system $(I - \gamma\mu D_2)\,Y = E$, $\gamma = \Delta t$ `stage_gamma(k)`, $E$ = `explicit_part()`: here a
  cyclic tridiagonal solve, written into `stage_state()`. You write no implicit residual after it: the stepper
  recovers $K^{\mathrm I}_i = (Y_i - E_i)/(\Delta t\,a^{\mathrm I}_{ii})$ from your solution.
- The transport is evaluated at the solved stage, and only there: the explicit term never sees an unsolved state.
- A nonlinear stiff term takes `newton_solver` or `newton_krylov` instead of the direct solve
  ([Stiff terms](/cookbook/stiff), [IMEX pairs](/cookbook/imex)).

## The order

<<< @/examples/snippets/imex-orders.F90{fortran}

## Running it

<<< @/examples/output/imex.txt{text}

The error is against the semi-discrete exact solution, $u_i = \mathrm{Im}(e^{2\pi i x_i}e^{\lambda t})$, $\lambda$
the two residuals' symbol for the mode: so it is the time integration's alone. Each pair converges at its order,
`ars-222` 2, `kc-ark-3` 3, `kc-ark-4` 4, at diffusion numbers from 102 to 26.

- The step is chosen by the transport, the term the pair takes explicitly: its Courant number must stay within the
  explicit tableau's stability (`imag_axis_bound()`, `real_axis_bound()` of a pair are its explicit tableau's).
- In a stiff limit, a relaxation for instance, the pair's choice matters beyond its order: see the last column of
  the [table of pairs](/reference/schemes#imex-schemes) and [IMEX pairs](/cookbook/imex#a-stiff-relaxation).

## What you learned

- An IMEX pair takes $R^{\mathrm E}$ explicitly and $R^{\mathrm I}$ implicitly on the same stages: two residual
  registers, `rhs_register()` and `rhs_implicit_register()`.
- With `iterations=0` each implicit stage is yours: solve $Y_i = E_i + \Delta t\,a^{\mathrm I}_{ii}R^{\mathrm I}(Y_i)$
  from `explicit_part()` and `stage_gamma(k)` into `stage_state()`, and write no implicit residual after it.
- The explicit residual goes after the solve, at the solved stage, when `stage_needs_explicit_residual(k)` says so.
- The step is set by the explicit term's stability alone; the implicit one can be as stiff as the solver allows.

Reference: [Stepper: IMEX stages](/reference/stepper#imex-stages), [Schemes: IMEX schemes](/reference/schemes#imex-schemes);
the checks behind them: [A12 IMEX pairs](/verification/accuracy/imex).

## Try this

- **A fifth-order pair.** Add `'kc-ark-5'` to `PAIRS` (`PAIRS(4)`). Its error is 1.259E-10 at 32 steps and 4.015E-12
  at 64, order 4.97 on that halving; at 128 steps it has reached a floor near $5\cdot10^{-13}$ (5.595E-13), and the
  printed order falls to 2.84: read the order from the halvings above the floor.
- **The low-storage form.** Take `PAIRS` = `'cb-3c'` and `FORM_IMEX_LOW_STORAGE` in place of `FORM_BUTCHER` in `run`'s
  `initialize`. The errors are the Butcher form's to every printed digit (2.927E-05, 3.750E-06, 4.748E-07, order 2.98),
  in 4 registers instead of 10 (`registers_needed`).

## Pitfalls

- **Forgetting `iterations=0`.** The stepper then makes fixed-point stages: `stage_needs_residual(k)` is true on every
  implicit iteration, the loop's solver is never called, and the iterations diverge at a diffusion number of 102:
  `ars-222` reaches 9.7E+253 at 32 steps and NaN after. Fix: `iterations=0` whenever you solve the stages yourself.
- **The transport before the solve.** Writing $R^{\mathrm E}$ before `periodic_solve`, at $E_i$ instead of $Y_i$:
  `ars-222` falls to first order (1.993E-02, 9.825E-03, 4.878E-03) and `kc-ark-3` blows up (2.588E+45 at 32 steps).
  Fix: the explicit residual after the solve, at the stage state.

<details><summary>The whole program</summary>

<<< @/examples/snippets/imex.F90{fortran}

</details>

Next: [Cookbook](/cookbook/).
