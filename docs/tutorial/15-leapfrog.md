---
title: 15. The leapfrog
---

# 15. The leapfrog

**Goal:** run `leapfrog` and `leapfrog-raw` through the stepper: the start-up, the computational mode and the filter
that damps it, a checkpoint with `history()` and `resume_history`, a new step with `restart_history`, and the stability
bound.

The leapfrog is a two-step method, $U^{n+1} = U^{n-1} + 2\Delta t\,R(U^n)$: one residual per step, second order, and a
second, spurious solution, the **computational mode**, which flips sign every step. `leapfrog-raw` adds the
Robert–Asselin–Williams filter ($\nu = 0.2$, $\alpha = 0.53$), which damps that mode
([Schemes: leapfrog](/reference/schemes#leapfrog)). In the stepper both are `FORM_LEAPFROG`. The form keeps one more
register than the others need between steps: the **history**, the filtered $U^{n-1}$, which survives `finish_step` and
is part of the solution's state ([Stepper: leapfrog](/reference/stepper#leapfrog)).

The program runs the tutorial's advection, $u = \sin 2\pi x$ with the central residual, at a Courant number of 0.4.

## The step and the start-up

<<< @/examples/snippets/leapfrog-step.F90{fortran}

The loop is chapter 4's, with `q` as the stage state: in this form the stage state is always `q`. It asks `stages()` at
every step, because the first step is different:

<<< @/examples/snippets/leapfrog-startup.F90{fortran}

- The first step after `initialize` has no $U^{n-1}$. It is a **start-up**: one `ssp-22` step in the two-register form,
  so `stages()` is 2 for that step. After it the history holds $U^0$ and `stages()` is 1.
- `history_is_ready()` tells which kind of step comes next.
- The start-up excites the computational mode only at about $\Delta t^4/16$ on an oscillation
  ([P6](/verification/properties/leapfrog)).

## The computational mode

To see the mode, the program starts a second run without the start-up: it writes $q$ into the history,
$U^{-1} = U^0$, and declares the history valid with `resume_history(dt)`. The first leapfrog step is then a step of
$2\Delta t$ from $U^0$, and the two-step oscillation it creates is the computational mode.

<<< @/examples/snippets/leapfrog-cold.F90{fortran}

The program measures the mode as the two-step oscillation of the difference $D^n$ between this run and the started one,
$\max |D^{n+1} - 2D^n + D^{n-1}|/4$.

## A checkpoint and a new step

<<< @/examples/snippets/leapfrog-checkpoint.F90{fortran}

- A checkpoint saves `q` and `history()` after `finish_step`. A restart writes both back into a new stepper and calls
  `resume_history(dt)`, with the step the history was made with.
- Below rank 5 the history comes from `history_view(h)`, as `stage_state_view` does for the stage state.
- With a filter, `q` is the singly filtered $U^{n+1}$, offset from the solution by $O(\nu(1-\alpha)\Delta t^2)$, and the
  history is the doubly filtered $U^n$. Both are the state: save them as they are.

<<< @/examples/snippets/leapfrog-restart.F90{fortran}

The leapfrog and its filter assume a constant step. `restart_history()` forgets the history: the next step is a
start-up, with any `dt`, and after it the steps must keep that `dt`.

## The stability bound

<<< @/examples/snippets/leapfrog-bound.F90{fortran}

`imag_axis_bound()` is the largest $\omega\Delta t$ of a stable oscillation: 1 for `leapfrog`, 0.4371 for
`leapfrog-raw`. The central residual's fastest mode, 4 cells long, has $\omega\Delta t$ equal to the Courant number.
`leapfrog_roots(f, z, a_phys, a_comp)` gives the two roots of one filtered step at $z = i\omega\Delta t$, the physical
mode and the computational one; the larger of the two says how fast the fastest mode grows.

![The amplification factors of the leapfrog and its filters against the step](/verification/leapfrog-modes.png)

*The two roots of each filter's amplification factor on $y' = i\omega y$: the bound is where they leave the unit circle ([A9](/verification/accuracy/leapfrog)).*

## Running it

<<< @/examples/output/leapfrog.txt{text}

- Without the filter the computational mode keeps its amplitude, 1.96E-02, at every step. With it, the mode shrinks by
  0.8 per step, $1 - \nu$, to 1.39E-05 by step 31, where the measure wobbles at a few $10^{-5}$.
- The run resumed from the checkpoint at step 12 equals the uninterrupted run at step 24 bit for bit, and the program
  checks it.
- At 0.95 times the bound both schemes stay bounded. At twice the bound the plain leapfrog's root is 3.7321 and
  `q` reaches 2.244E+226 in 400 steps; `leapfrog-raw`'s is 1.0421, and `q` reaches 3.328E+05.

![The computational mode per step: constant without the filter, falling by 1 - nu per step with it](/tutorial/t15-leapfrog.png)

*The computational mode of the run without start-up, from the table above, with the filter's damping $(1-\nu)^n$
(`docs/scripts/make_tutorial_figures.py`).*

## What you learned

- `FORM_LEAPFROG` starts with a two-stage `ssp-22` step; ask `stages()` at every step.
- The computational mode keeps its amplitude without a filter; `leapfrog-raw` damps it by $1 - \nu$ per step.
- The history is part of the state: a checkpoint saves `q` and `history()`, a restart writes both and calls
  `resume_history(dt)`, and the run continues bit for bit.
- A new `dt` needs `restart_history()` first; the next step is a start-up.
- `imag_axis_bound()` bounds $\omega\Delta t$: 1 unfiltered, 0.4371 with the filter.

Reference: [Schemes: leapfrog](/reference/schemes#leapfrog), [Stepper: leapfrog](/reference/stepper#leapfrog); the
checks behind them: [A9 Leapfrog](/verification/accuracy/leapfrog),
[P6 Leapfrog filter](/verification/properties/leapfrog).

## Try this

- **Robert–Asselin.** Add `alpha=1._R_P` to every `initialize` (it changes `leapfrog-raw` only: the plain leapfrog has
  $\nu = 0$). The imaginary-axis bound rises to 0.9045, and the computational mode still falls by $1 - \nu$ per step,
  1.766E-02 to 1.461E-05 by step 31: the damping is the filter's $\nu$, not its $\alpha$. The price is a first-order
  amplitude drift ([A9](/verification/accuracy/leapfrog)).
- **Just past the bound.** Replace `2._R_P` by `1.05_R_P` in the bound loop. The plain leapfrog's root is 1.3702 and `q`
  reaches 4.294E+50; `leapfrog-raw`'s is 1.0001 and `q` stays at 1.259E+00 after 400 steps: past its bound the filtered
  scheme grows, but slowly.
- **Restart instead of resume.** After the checkpoint, call `sb%restart_history` in place of `sb%resume_history(dt)`.
  The resumed run starts with a start-up instead of a leapfrog step, is no longer bit for bit the uninterrupted one,
  and the program stops: `ERROR STOP leapfrog: the resumed run differs from the uninterrupted one`.

## Pitfalls

- **A new step without `restart_history`.** Comment out `call sa%restart_history`: the step with `dt / 2` stops the
  program, `ERROR STOP selah stepper: the leapfrog step changed (dt): call restart_history() before such a step`
  (also `selah_test_xfail_leapfrog_dt`). Fix: `restart_history()` before the first step with the new `dt`.
- **A checkpoint without the history.** Skip `h = hc`: the new stepper resumes from its zero history, the run differs
  from the uninterrupted one, and the program stops: `ERROR STOP leapfrog: the resumed run differs from the
  uninterrupted one`. Fix: save and write back
  `history()` with `q`.
- **A fixed stage count.** A loop `do k=1, 1` runs the start-up with one of its two stages, and nothing stops: the
  results change silently (the bound table's 1.319E+000 becomes 1.320E+000). Fix: `do k=1, st%stages()`, asked at every
  step.
- **What the leapfrog does not take.** `decay=`, `dq`, `lookahead` and `stage_current` are the Butcher form's;
  `begin_stage(..., decay=)` on a leapfrog stepper stops with `selah stepper: decay= is the Butcher form's`
  (`selah_test_xfail_leapfrog_decay`). Fix: an explicit Runge–Kutta scheme in `FORM_BUTCHER` for those features.

<details><summary>The whole program</summary>

<<< @/examples/snippets/leapfrog.F90{fortran}

</details>

Next: [16. An IMEX pair](./16-imex).
