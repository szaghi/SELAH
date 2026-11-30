---
title: 10. Production
---

# 10. Production

**Goal:** turn chapter 4's loop into a production one: registers from your own pool, stage 1 evaluated on `q` without a
copy, and the step residual fused with the update for convergence monitoring.

Three things a production solver adds to chapter 4:
- registers from its own memory pool;
- no copy for the first stage;
- the step residual, for convergence monitoring.

## Your registers, and stage 1 on q

<<< @/examples/snippets/production-setup.F90{fortran}

- **Your registers.** `registers=` takes a rank-6 array with the field's bounds and enough slots, numbered from 1
  (`registers_needed` says how many). The stepper checks the bounds and stops on a mismatch. In a device build the pool
  must be device memory. The stepper never frees it, and it does not need it zeroed: no form reads a register before
  writing it.
- **`stages_on_q=.true.`** The state of stage 1 of an explicit scheme is $q^n$ itself. With this option the Butcher
  form skips the copy into its register: `stage_state_is_q(1)` is true, and you evaluate that stage's residual on `q`.
  On the A30 this takes 6% off the integrator's step ([Performance](/reference/performance)).

## The step residual

<<< @/examples/snippets/production-step.F90{fortran}

- **`finish_step(..., dq=dq)`** writes the step residual $dq = \sum_k b_k F_k$ in the same pass as the update, so the
  monitoring costs one write and no extra read of the registers. Only the Butcher form has it: the in-place forms
  never hold all the stage residuals at once.

## Running it

<<< @/examples/output/production.txt{text}

`dq` is exactly the rate of the step, $(q^{n+1} - q^n)/\Delta t$, to round-off.

![Time per step and field accesses per step on the A30, ADAM against SELAH's stepper](/guide/perf-steps.png)

*Whole SSP(5,4) steps on the A30 (256 blocks of 16³ cells, 5 components), from
[Performance](/reference/performance#whole-steps-through-the-stepper): the fused step residual adds one field access
(27 to 28), and `stages_on_q` removes the copy of stage 1 (28 to 26), 2.714 ms to 2.552 ms.*

## What you learned

- `registers=` takes the registers from your pool: rank 6, the field's bounds, slots from 1, at least
  `registers_needed(scheme, form)` of them.
- `stages_on_q=.true.` evaluates stage 1 on `q` without a copy, with the same solution bit for bit.
- `finish_step(dq=)` fuses the step residual with the update, in the Butcher form only.

Reference: [Stepper](/reference/stepper), [Cookbook](/cookbook/).

## Try this

- **Without `stages_on_q`.** Set `stages_on_q=.false.`: the table is the same, and `q` is the same bit for bit in
  every cell after the 6 steps. The option removes a copy, not a term.
- **A larger scheme from the same code.** Replace `SCHEME_SSP_54` by `SCHEME_SSP_104` in both lines of the setup: the
  pool grows to 11 slots, and `dq` stays the rate of the step to round-off (5.55E-17 or less).
- **A pool one slot short.** Allocate `registers_needed(...) - 1` slots: `initialize` stops with
  `ERROR STOP selah stepper: too few registers passed`.

## Pitfalls

- **Slots numbered from 0.** A pool allocated `0:registers_needed(...)-1` on dimension 6 stops the program:
  `ERROR STOP selah stepper: the registers passed must be numbered from 1 (dim 6)` (the expected-failure test
  `selah_test_xfail_registers`). Fix: number the slots from 1.
- **The step residual of a low-storage form.** `finish_step(..., dq=dq)` with `ssp-33` in `FORM_SHU_OSHER_2R` stops:
  `ERROR STOP selah stepper: the step residual dq is computed by the Butcher form only`
  (`selah_test_xfail_dq_form`). Fix: the Butcher form, or $(q^{n+1} - q^n)/\Delta t$ computed yourself.
- **Stage 1 is `q`.** With `stages_on_q`, `stage_state()` is null at stage 1, and stage 1's ghost fill writes the ghost
  cells of `q` (the stage state *is* `q`). That is allowed: ghost cells are the caller's (contract clause 3). A plain
  Butcher form never shows `q` to the ghost fill. Fix: ask `stage_state_is_q(k)`, as the loop does, and keep elsewhere
  any ghost value of `q` you need after the step.
- **What the stepper cannot check.** The pool must be a pointer or a target, device memory in a device build, and two
  steppers in use at the same time need two pools: shared, they overwrite each other's registers
  ([Stepper: the caller's registers](/reference/stepper#the-caller-s-registers)).

<details><summary>The whole program</summary>

<<< @/examples/snippets/production.F90{fortran}

</details>

That is the whole API surface a solver needs. The [Cookbook](/cookbook/) has recipes for specific tasks, and
[Verification](/verification/) shows the evidence behind every claim on these pages.

Next: [11. Limiters and the per-stage Euler step](./11-limiters).
