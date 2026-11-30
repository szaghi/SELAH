---
title: 11. Limiters
---

# 11. Limiters

**Goal:** limit a stage for positivity at the forward-Euler step that stage takes, `stage_euler_fraction(k)` times
$\Delta t$, so that every stage state and every step keep the density admissible, with solid cells that hold $q^n$.

A strong-stability-preserving (SSP) scheme is a convex combination of forward-Euler steps. In its Shu–Osher form,
stage $i$ is

$$Y_i = \sum_{k<i} \alpha_{ik} \left( Y_k + \Delta t\, \frac{\beta_{ik}}{\alpha_{ik}} R(Y_k) \right),
\qquad \alpha_{ik} \ge 0,\ \beta_{ik} \ge 0,\ \textstyle\sum_k \alpha_{ik} = 1 ,$$

so the residual of stage $k$ enters forward-Euler steps from $Y_k$, the longest of which is
$f_k\,\Delta t$ with $f_k = \max_i \beta_{ik}/\alpha_{ik}$, the stepper's `stage_euler_fraction(k)`. A limiter that
makes $Y_k + f_k\,\Delta t\, R(Y_k)$ admissible makes every shorter step admissible too, when the admissible set is
convex (a density above a floor is). Every later stage and the step are then convex combinations of admissible
states (Zhang & Shu 2010; Gottlieb, Ketcheson & Shu 2011). The step the limiter must make admissible is
$f_k\,\Delta t$: not $\Delta t$, and not less.

This chapter's program advects a density on the tutorial's four blocks: 1 on block 2, 0.1 elsewhere, with block 4
solid. The residual is the central difference, the scheme `ssp-54` in the Butcher form, at a Courant number of 1.

## The stepper and its fractions

<<< @/examples/snippets/limiters-setup.F90{fortran}

<<< @/examples/snippets/limiters-fractions.F90{fortran}

- `stage_euler_fraction(k)` is $f_k$ for stage $k$: 0.3918, 0.6631, 0.6631, 0.6631, 0.5844 for `ssp-54`. It is the
  same in every storage form of a scheme, since the stages are the same.
- `ssp_coefficient()` is the SSP coefficient $C$, 1.5082 for `ssp-54`, and $C \max_k f_k = 1$. When forward Euler on
  the residual keeps the density admissible up to a step $\Delta t_{FE}$, the scheme keeps it up to
  $\Delta t \le C\,\Delta t_{FE}$; at that step the longest forward-Euler step of any stage, $\max_k f_k\,\Delta t$,
  is $\Delta t_{FE}$ itself.
- A central difference has no such $\Delta t_{FE}$: a cell at the floor next to a denser cell drops below the floor at
  any step. Here the limiter does the work, at any $\Delta t$.
- `masked_q=.true.` is for the solid block. The Butcher form builds each stage state in a register, and with the mask
  policy the solid cells of every stage state hold $q^n$ ([chapter 7](./07-masks)). The program reads the whole stage
  state, solid cells included, and so does the ghost fill of the fluid cells next to block 4.

## The limited stage

<<< @/examples/snippets/limiters-step.F90{fortran}

- The limiter acts in the window of stage $k$, after the residual and before `end_stage(k)`: it changes the residual
  the stepper will combine, nothing else.
- Its step is `stage_euler_fraction(k) * dt`. The program runs the step twice: with `share = 1`, the step the stage
  takes, and with `share = 2`, half of it, so that the stage takes a forward-Euler step twice as long as the one the
  limiter made admissible.
- The stage loop asks `stage_state_is_q(k)`, as in [chapter 5](./05-low-storage), so it runs in every form; in this
  Butcher form the answer is always false.

## The limiter

<<< @/examples/snippets/limiters-limiter.F90{fortran}

The simplest limiter that keeps $\rho + \tau R \ge \rho_{min}$: in a fluid cell whose forward-Euler state would fall
below the floor, the residual is replaced by the largest decrease the floor allows. It skips the solid cells, whose
residual the masked update ignores. It is not conservative: a production limiter scales the fluxes, so that what
leaves one cell enters its neighbour. The time-stepping argument is the same for both: only the step $\tau$ matters.

## Running it

<<< @/examples/snippets/limiters-result.F90{fortran}

<<< @/examples/output/limiters.txt{text}

With $\tau_k = f_k\,\Delta t$, the lowest density of every step's stage states is at the floor or above it, as the
convexity argument says: the limited forward-Euler states sit at the floor, and every stage is a convex combination
of them and of admissible states. With $\tau_k = f_k\,\Delta t/2$ the density goes negative at the first step
($-0.0763$) and at nine more: the step $f_k\,\Delta t$ is necessary, not only sufficient.

![The lowest density of each step's stage states, limiter at f_k dt and at f_k dt / 2, ssp-54 at a Courant number of 1](/tutorial/t11-limiters.png)

*The lowest density of each step's stage states and result, from the table above (`docs/scripts/make_tutorial_figures.py`).
At $\tau_k = f_k\,\Delta t$ it never leaves the floor's side of the dashed line; at half that step it crosses zero.*

## What you learned

- `stage_euler_fraction(k)` is the forward-Euler step, as a fraction of $\Delta t$, that the residual of stage $k$
  enters; a limiter makes the state of stage $k$ plus that step of its residual admissible.
- The limiter acts between the residual and `end_stage(k)`, on the residual register.
- Less than $f_k\,\Delta t$ loses the guarantee; $\Delta t$ for every stage keeps it and limits more than needed.
- `ssp_coefficient()` is $C = 1/\max_k f_k$: the bound $\Delta t \le C\,\Delta t_{FE}$ for a residual that has a
  forward-Euler limit.
- With `masked_q=.true.` the solid cells of a Butcher stage state hold $q^n$, and a limiter or a stencil that reads
  them reads the solution.

Reference: [Stepper: limiters and forward-Euler steps](/reference/stepper#limiters-and-forward-euler-steps),
[Stepper: masks](/reference/stepper#masks); the checks behind them:
[P2 SSP coefficients](/verification/properties/ssp-coefficients#per-stage-forward-euler-steps).

## Try this

- **No limiter.** Comment out `call limit(u, r, tau, limited)`. Both columns are the same, negative at every step
  ($-0.208$ at step 1, $-0.304$ at the lowest, step 11), and the program stops at its first check:
  `ERROR STOP limiters: below the floor at tau_k = f_k dt`.
- **Another SSP scheme.** Set `SCHEME=SCHEME_SSP_33`: $f_k = 1$ at every stage and $C = 1$; the first column is at the
  floor at all 16 steps (67 cells limited), the second negative at 13 of them. `SCHEME_SSP_104` gives
  $f_k = 1/6$ and $C = 6$: 123 cells limited, and at half the step the density is negative at steps 1 and 10 only
  ($-0.0050$ and $-0.0043$).
- **The whole step for every stage** (ADAM's FLUME did so). Write `tau = dt / share`. The first column stays above
  the floor (lowest 0.0131, at step 13), and the limiter changes 113 cells instead of 79: it enforces a forward-Euler
  step longer than any stage of `ssp-54` takes. In this run the second column stays positive as well, so the program
  stops at its second check: `ERROR STOP limiters: no negative density at tau_k = f_k dt / 2`.

## Pitfalls

- **Solid cells without `masked_q`.** Initialise without `masked_q=.true.` and the solid cells of the Butcher stage
  state keep the register's initial value, 0 here; the ghost fill hands those zeros to the fluid cells next to block 4.
  The lowest density is 0.000E+00 at every step, the limiter changes 442 cells instead of 79, and the program stops:
  `ERROR STOP limiters: below the floor at tau_k = f_k dt`. Fix: `initialize(..., masked_q=.true.)` whenever the
  limiter, the residual or a diagnostic reads the solid cells of a stage state
  ([Stepper: masks](/reference/stepper#masks)).
- **The wrong query for the step.** `stage_weight(k)` is the weight $b_k$ of the stage in the step (the flux register's
  query, [chapter 8](./08-flux-register)), not its forward-Euler step. With `tau = st%stage_weight(k) * dt / share`
  the first column is $-0.0763$ at step 1 and negative at 9 of the 16 steps. Fix: `stage_euler_fraction(k)`.
- **A scheme that is not SSP.** `rk4`, `lsrk-33` and `lsrk-54` have no forward-Euler decomposition:
  `stage_euler_fraction(k)` and `ssp_coefficient()` are 0. With `SCHEME=SCHEME_RK4` the limiter's step is 0, it
  divides by it, and the density is `-Infinity` from step 1 (`IEEE_DIVIDE_BY_ZERO` signalling). Fix: limit with an
  SSP scheme, and check `st%ssp_coefficient() > 0` after `initialize`.

<details><summary>The whole program</summary>

<<< @/examples/snippets/limiters.F90{fortran}

</details>

Next: [12. Additive splitting](./12-additive).
