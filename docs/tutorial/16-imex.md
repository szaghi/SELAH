---
title: 16. An IMEX pair
---

# 16. An IMEX pair

**Goal:** advance advection–diffusion with an IMEX pair, the transport explicit and the diffusion implicit, solved
by your own linear solver, at a step where an explicit scheme diverges; and measure the pair's order.

$u_t + a u_x = \mu u_{xx}$ on a periodic $[0, 1)$, 256 cells, $a = 1$, $\mu = 1/2$, $u(0) = \sin 2\pi x$. The
transport is the upwind residual (GIDEON's first-order face), the diffusion the centred second derivative. At a
Courant number of 0.8 the diffusion number $\mu\,\Delta t/\Delta x^2$ is 102: the diffusion's eigenvalues reach
$-4 \cdot 102 \approx -410$ times $\Delta t$, two orders of magnitude past any explicit scheme's real-axis bound.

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

<<< @/examples/output/imex.txt{text}

The error is against the semi-discrete exact solution, $u_i = \mathrm{Im}(e^{2\pi i x_i}e^{\lambda t})$, $\lambda$
the two residuals' symbol for the mode: so it is the time integration's alone. Each pair converges at its order,
`ars-222` 2, `kc-ark-3` 3, `kc-ark-4` 4, at diffusion numbers from 102 to 26.

- The step is chosen by the transport, the term the pair takes explicitly: its Courant number must stay within the
  explicit tableau's stability (`imag_axis_bound()`, `real_axis_bound()` of a pair are its explicit tableau's).
- In a stiff limit, a relaxation for instance, the pair's choice matters beyond its order: see the last column of
  the [table of pairs](/reference/schemes#imex-schemes) and [IMEX pairs](/cookbook/imex#a-stiff-relaxation).

Verification: [A12 IMEX pairs](/verification/accuracy/imex).
