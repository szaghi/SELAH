---
title: 4. The stepper
---

# 4. The stepper

**Goal:** drive a step of a block-structured solver through the stepper, one stage at a time, with your own ghost fill
and residual between the stepper's calls, on a field of any rank.

Chapter 1 wrote the step by hand. On a block-structured field, the step also has to leave room for what a real solver
does between stages: fill the ghost cells of the stage state (exchange between blocks, AMR seams, physical boundaries)
and evaluate the residual. The **stepper** (`type(stepper)`) owns the registers and the coefficients; you call it
around your own work, one stage at a time. It never calls back.

## A step, stage by stage

<<< @/examples/snippets/stepper-step.F90{fortran}

- **`begin_step(bx, q)`** opens the step. Forms that need a copy of $q^n$ take it here.
- **`begin_stage(k, bx, dt, q)`** builds the state of stage `k`. In the Butcher form it goes into the stepper's own
  register, which `stage_state()` returns.
- **Between the two stage calls, the stage is yours:**
  - fill the ghost cells of the stage state;
  - write its residual into `rhs_register()`.
- **`end_stage(k, bx, dt, q)`** closes the stage; the in-place forms (chapter 5) advance `q` here.
- **`finish_step(bx, dt, q)`** closes the step; the Butcher form computes $q^{n+1}$ here.

## The setup and the caller

<<< @/examples/snippets/stepper-setup.F90{fortran}

<<< @/examples/snippets/stepper-caller.F90{fortran}

- `initialize(scheme, form, lb, ub)` takes the bounds of the field, ghost cells included, and allocates the
  registers with them through FUNDAL: host memory here, device memory in a device build (chapter 9).
- The box describes the field: one component, 16 × 1 × 1 cells per block, one ghost cell, 4 blocks.
- The caller's two routines declare their dummies with the field's lower bounds, `u(1:,0:,0:,0:,1:)`.

## A field of any rank

The field so far is rank 5: components, three cell indices and blocks. A 1-D, 2-D or 3-D solver holds fields of rank
1 to 4, and the stepper takes them at their own rank. SELAH views such a field as rank 5 with singleton dimensions,
so the kernels are the same and nothing is copied. The box and the stepper are built from the field's own bounds,
and `components` says whether its first dimension holds components:

<<< @/examples/snippets/ranks-rank1.F90{fortran}

<<< @/examples/snippets/ranks-rank3.F90{fortran}

The step is the one of this chapter, at the field's rank. `stage_state()` and `rhs_register()` keep their rank-5
result. At rank 1 to 4 the pointers come from `stage_state_view(u)` and `rhs_register_view(r)`, with the field's
bounds:

<<< @/examples/snippets/ranks-step.F90{fortran}

The same field declared rank 5 gives the same values, bit for bit:

<<< @/examples/snippets/ranks-rank5.F90{fortran}

## Running it

<<< @/examples/output/stepper.txt{text}

Fourth order through the stepper, as by hand.

![Every scheme through the stepper on the periodic advection: error at t = 0.25 against the number of steps](/verification/stepper-orders.png)

*Every scheme through the stepper, Butcher form, on this chapter's problem (4 blocks of 16 cells, central residual,
$t = 0.25$), from [A3](/verification/accuracy/stepper-orders). The ssp-54 line is this chapter's scheme, from 8 to 64 steps.*

The fields of rank 1, 3 and 5:

<<< @/examples/output/ranks.txt{text}

The rank-1 field is viewed as `(1, i, 1, 1, 1)`, the rank-3 field `w(v, i, j)` as `(v, i, j, 1, 1)`. The whole
mapping is in [Kernels](/reference/kernels#fields-of-rank-1-to-4); the preconditions (a contiguous field, caller registers
for rank 5 only) are in [Stepper](/reference/stepper#fields-of-rank-1-to-4).

## What you learned

- The four calls of a step: `begin_step`, `begin_stage(k)`, `end_stage(k)`, `finish_step`.
- Who does what: the stepper builds stage states and updates; the caller fills ghost cells and writes residuals, in
  the window between `begin_stage(k)` and `end_stage(k)`.
- `stage_state()` and `rhs_register()` are pointers into the stepper's registers, valid for one stage.
- A field of rank 1 to 4 runs through the same calls, with `components=` and the `_view` pointers.

Reference: [Stepper](/reference/stepper), the [stage contract](/guide/concepts#the-stage-contract).

## Try this

- **Third order.** Call `advect(SCHEME_SSP_33, ...)`: the errors are 4.919E-04, 6.149E-05 and 7.691E-06, observed
  orders 3.00 and 3.00. `SCHEME_RK4` gives 4.00, with errors about twice ssp-54's.
- **Forget the ghost cells.** Comment out `call fill_ghosts(u)`. The stepper never writes a ghost cell, so the
  residual reads whatever the stage-state register holds there, and the error no longer falls with the step: here
  1.944, 1.961, 1.961, observed orders 0.
- **The rank-1 field in Butcher form.** In `ranks`, initialise `st` with `FORM_BUTCHER` instead of
  `FORM_SHU_OSHER_2R`. The step loop runs unchanged, since it asks `stage_state_is_q(k)`, and `q(3)` prints the same
  nine digits. The last line prints `F`: the rank-5 field still runs the two-register form, and two forms agree to
  round-off, not bit for bit (chapter 5).

## Pitfalls

- **A pointer kept past its stage.** `stage_state()` and `rhs_register()` point into the stepper's registers. Take
  them after `begin_stage(k)` and use them before `end_stage(k)`: after `end_stage` both are null, and the next stage
  uses other registers. Fix: fetch them again at every stage, as the loop above does.
- **Caller dummies with other lower bounds.** The caller's routines declare `u(1:,0:,0:,0:,1:)`, the field's bounds.
  Allocate `q` from 1 on the cell index instead of 0 and the program still runs, every stencil one cell off: the error
  is 1.048 at 32 steps, observed orders 0. Fix: declare the dummies with the field's lower bounds, `bx%lb`.
- **A field of rank below 5 without `components=`.** `initialize` stops:
  `ERROR STOP selah stepper: a field of rank below 5 needs components= (its first dimension holds components?)`. Fix:
  say whether the first dimension holds components, in `box_interior` and in `initialize`.
- **No finalizer.** The registers are pointers allocated through FUNDAL, and a stepper going out of scope does not free
  them. Fix: call `st%destroy` when done, as `advect` does before it returns.

<details><summary>The whole program</summary>

<<< @/examples/snippets/stepper.F90{fortran}

</details>

<details><summary>The whole program: fields of rank 1, 3 and 5</summary>

<<< @/examples/snippets/ranks.F90{fortran}

</details>

Next: [5. Low-storage forms](./05-low-storage).
