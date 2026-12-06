---
title: AMR
---

# AMR

[[toc]]

## Reflux with stage_weight

At a face where two sides compute different fluxes (a coarse and a fine level, two solvers coupled), conservation needs
one side corrected with the other's flux, summed over the step with the stage weights. Accumulate the difference inside
each stage window, and apply it once after `finish_step`.

<<< @/examples/snippets/cookbook_amr-reflux.F90{fortran}

<<< @/examples/output/amr-reflux.txt{text}

- The register is zeroed at the start of each step and accumulated with `stage_weight(k)`, in every Runge–Kutta form
  (the low-storage forms included: their weights are derived). An IMEX pair weighs the fluxes of its implicit term
  with `stage_weight_implicit(k)`: one weight for both stops conserving where $b^{\mathrm E} \ne b^{\mathrm I}$
  ([P4](/verification/properties/conservation)).
- The correction replaces block 1's flux through the shared face with block 2's: $q_N \mathrel{-}= \frac{\Delta t}{\Delta x}\sum_k b_k (F_2 - F_1)_k$.
- Accumulate from the stage state, in the window between `begin_stage` and `end_stage`, after the ghost fill: the flux
  of stage `k` is the flux of the state of stage `k`.

## Regrid a multistep run

A multistep scheme (`leapfrog`, `ab-<k>`) keeps earlier levels between steps ([Stepper: the
history](/reference/stepper#the-history)). A regrid prolongs (or restricts) each of them with `q`, through
`history_view(h, level)` for `level = 1, ..., history_levels()`, with the operator that prolongs `q`; then
`resume_history(dt)` declares the history valid, and the run goes on with no start-up. A residual level is a
time derivative of the solution, so it takes the same interpolation. A regrid that changes `dt` calls
`restart_history()` instead. `selah_test_history` regrids `ab-1` to `ab-6` by injection: each fine cell is then its
coarse cell's run, bitwise.

## A coarse level at an intermediate time

A subcycled fine level needs the coarse solution at its own times, inside the coarse step, for its ghost cells. After
the coarse `finish_step`, `dense_output(theta, ...)` (a scheme with a continuous extension, or `ab-k`) or
`hermite_output(theta, ...)` (any explicit scheme of the Butcher form, or a DIRK with an explicit first row) gives it at $t^n + \theta\,\Delta t$ to the scheme's
accuracy, from residuals the step already has, instead of a linear interpolation between $q^n$ and $q^{n+1}$, which
is first order in time ([Dense output](./dense-output)).

## Fill the ghost cells from the stage state

The ghost cells of a stage are a function of the neighbours' **stage state**. Filling them from the neighbours' $q^n$
(a stale exchange) is a classic bug: the program still runs, and still converges, but at first order.

<<< @/examples/snippets/cookbook_amr-ghosts.F90{fortran}

<<< @/examples/output/amr-ghosts.txt{text}

In a multi-block or MPI solver, the exchange happens inside the stage window, on the arrays `stage_state()` (or `q`,
when `stage_state_is_q(k)`) of every block.
