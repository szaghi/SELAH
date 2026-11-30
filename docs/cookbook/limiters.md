---
title: A stage limited admissibly
---

# Limit a stage admissibly

[[toc]]

A strong-stability-preserving scheme is a convex combination of forward-Euler steps, and the residual of stage $k$
enters steps of at most $f_k\Delta t$. A limiter that makes the state of stage $k$ plus $f_k\Delta t$ times its
residual admissible (a positive density, a bound) keeps every later stage and the step admissible. The theory:
[Stepper](/reference/stepper#limiters-and-forward-euler-steps); [Tutorial 11](/tutorial/11-limiters) is the long form,
on `ssp-54` with a mask.

## The forward-Euler step of each stage

$f_k$ comes from the scheme's Shu–Osher form: `stage_euler_fraction(k)` of a stepper, or `euler_step_fractions` of the
form itself, with `ssp_coefficient` beside it:

<<< @/examples/snippets/cookbook_limiters-fractions.F90{fortran}

<<< @/examples/output/limiters-fractions.txt{text}

$\max_k f_k = 1/C$. Only `ssp-54` has stages of different steps; `ssp-104` takes $\Delta t/6$ at every stage. `rk4`
and the `lsrk` schemes have no Shu–Osher form: no convex decomposition, no guarantee.

## The limiter in the stage loop

`ssp-104` in its two registers (`FORM_KETCHESON_2R`), on a 1-D density slab advected by central differences, which do
not preserve positivity, at a Courant number of 4 (below the scheme's imaginary-axis bound, 4.92). The stage state is
$q$ itself in every form but the Butcher one (`state_aliases_q()`), so the limiter reads $q$ and cuts the residual
where $q + \tau r$ would fall below the floor:

<<< @/examples/snippets/cookbook_limiters-limit.F90{fortran}

<<< @/examples/snippets/cookbook_limiters-step.F90{fortran}

<<< @/examples/output/limiters-limit.txt{text}

- Without a limiter the density goes negative.
- With $\tau = f_k\Delta t$ every stage state stays at or above the floor $10^{-3}$.
- With $\tau = \Delta t$, the forward-Euler step of the whole step, the result is admissible too, but the limiter cuts
  more than four times as many residuals: it enforces a step six times longer than the one each stage takes.
- A $\tau$ below $f_k\Delta t$ loses the guarantee ([Tutorial 11](/tutorial/11-limiters) shows $f_k\Delta t/2$ going
  negative).
