---
title: An adaptive step
---

# An adaptive step

An embedded pair (`heun-euler-21`, `cash-karp-54`, `dopri-54`, `calvo-65`, `feagin-108`, `ssp-43` and the pairs of
issue #11; the embedded DIRKs and IMEX pairs: [Schemes](./schemes#the-embedded-pairs))
estimates the error of each step from the difference of its two sets of weights. SELAH computes the estimate; the
decision stays yours, as the time loop does ([the stepper](/reference/stepper)): after the last `end_stage`,
`step_error` gives the largest scaled error of the box and the sum of their squares, and you accept the step
(`finish_step`) or do it again with a smaller `dt`. A [step controller](/reference/step-control) proposes both the
decision and the next step from your norm of the error. A rejected step costs nothing to undo: `q` is untouched until
`finish_step`.

<<< @/examples/snippets/cookbook_adaptive_step-loop.F90{fortran}

<<< @/examples/output/adaptive-step.txt{text}

- **The scaled error.** At each cell $e = \Delta t \sum_k (b_k - \hat b_k) R_k$, divided by
  $\mathrm{atol} + \mathrm{rtol}\,\max(|q^n|, |q^{n+1}|)$, $q^{n+1}$ computed but not written. `emax` is its largest
  magnitude over the box, `esum` the sum of its squares over the `ncells` cells visited (the active ones with a mask).
- **A tolerance per component.** Components of different scales (a density near 1, an energy near $10^5$) need their
  own: pass `atol` and `rtol` as arrays, one value per component (`step_error(bx, dt, q, atol_v, rtol_v, ...)`). The
  stepper copies them to the device only when they change.
- **Your norm.** The max norm is `emax`; the root mean square is `sqrt(esum / ncells)` once each is summed over your
  boxes and ranks. A step is accepted when the norm is at most 1.
- **Several boxes and ranks.** SELAH has no MPI: reduce `emax` with a max, `esum` and `ncells` with a sum, over every
  box of every rank, before you decide. Every rank then takes the same decision.
- **The controller.** `ctl%propose(dt_try, err, dt, accept)` accepts the step when the norm is at most 1 and gives the
  next step, larger or smaller: here the PI controller, from $10^{-3}$ up to $8 \times 10^{-2}$ with one rejection. The
  elementary, H211b, PI.4.2 and your own filters, their limits and when to choose which: [Step
  control](/reference/step-control). The step cut to end at $t = 1$ is one the controller did not propose: it takes the
  ratio of the steps you took.
- **No residual twice.** With `fsal=.true.`, `dopri-54`'s last residual is the next step's first, and a step done again
  after a rejection keeps its first: `stage_needs_residual(k)` says which to skip ([Stepper: residuals already in their
  register](/reference/stepper#residuals-already-in-their-register)): here 133 residuals of 154.
- **A pair in two registers plus one.** `ssp-43`, Kraaijevanger's SSP(4,3) with the embedded second-order weights of
  Conde, Fekete and Shadid, runs in the two-register form with a third register that accumulates
  $\Delta t \sum_k (b_k - \hat b_k) R_k$ stage by stage: 3 registers instead of the Butcher form's 5, and the
  estimate of the Butcher form to its rounding. That form advances `q` in place: after `step_error`, `q` is
  $q^{n+1}$, and a rejected step calls `reject_step(bx, q)` to put $q^n$ back before it starts again (in the Butcher
  form `reject_step` does nothing, so one loop serves both). Kennedy, Carpenter & Lewis's pairs (#14) run the same
  loop in `FORM_KCL_2R` (4 registers) and `FORM_KCL_3R` (5): their stages past the first are in a register of their
  own (`stage_state_is_q`), and they keep $u^n$ for `reject_step` ([C2](/verification/contracts/forms#kcl-forms)); so do
  the 3S* pairs in `FORM_KETCHESON_3S` (4 registers, every stage on `q`):

<<< @/examples/snippets/cookbook_adaptive_low_storage-loop.F90{fortran}

<<< @/examples/output/adaptive-step-low-storage.txt{text}

- <a id="two-estimates"></a>**Two estimates.** `dopri-853` and `bs-54` carry a second embedded set, `b_hat2`:
  `step_error(..., second=.true.)` gives its sums, from the same registers. Combine the two once reduced over your
  boxes and ranks: `dop853_error(esum, esum2, ncells)` is DOP853's norm, $\mathrm{esum}/\sqrt{n\,(\mathrm{esum} +
  0.01\,\mathrm{esum_2})}$, where the third-order estimate guards the fifth-order one; `bs-54` passes a step when both
  of its fourth-order estimates do:

<<< @/examples/snippets/cookbook_adaptive_two_estimates-loop.F90{fortran}

<<< @/examples/output/adaptive-step-two-estimates.txt{text}

- <a id="variable-order"></a>**Variable order.** The Nordsieck form chooses its order too: `error_sums` and
  `select` replace `step_error` and the controller, and `set_spectral_radius` caps the step at the stability bound of
  each order ([Step control: order and step in the Nordsieck form](/reference/step-control#order-and-step-in-the-nordsieck-form)).
- <a id="constraints"></a>**Inequality constraints.** A concentration, a density, a temperature must not cross 0, and
  a step the error estimate accepts can still take it there: once a decay is below the tolerance the controller grows
  the step to the scheme's stability bound, where the stability function is negative. After the stages,
  `step_constraint(bx, dt, q, constraints, ratio)` gives the smallest ratio of the step that keeps every constrained
  component admissible along the straight path from $q^n$: `constraints(v)` is `CONSTRAINT_NONE`,
  `CONSTRAINT_NONNEGATIVE` ($\ge 0$), `CONSTRAINT_POSITIVE` ($> 0$), `CONSTRAINT_NONPOSITIVE` ($\le 0$) or
  `CONSTRAINT_NEGATIVE` ($< 0$). Reduce it (a minimum over your boxes and ranks); below 1, reject the step and redo it
  with $\Delta t$ times the ratio times a safety factor below 1, before asking the error estimate:

<<< @/examples/snippets/cookbook_adaptive_constraints-loop.F90{fortran}

<<< @/examples/output/adaptive-step-constraints.txt{text}

  The constraint costs steps where it binds: 93 steps redone here, each reusing its first stage's residual. It reads
  the step's result without writing anything, so a run whose constraints never bind takes the same steps, bit for bit,
  as one that never asks (`selah_test_constraints`). A ratio of 0 means $q^n$ itself is not admissible.

- **FOODIE's rule.** `embedded_step_size(dt, err, tol, embedded_order)` is FOODIE's: $0.9\,\Delta t\,
  (\mathrm{tol}/\mathrm{err})^{1/(\hat p + 1)}$ when the error exceeds the tolerance, $\Delta t$ otherwise. It only
  shrinks the step.
- **Reproducibility.** `emax` is the same in every build. `esum` is summed in the loop order on the host without
  OpenMP, and in the order of the OpenMP or OpenACC reduction otherwise: equal to rounding, not bit for bit. A loop
  that must take the same decisions on every build uses `emax`.

`selah_vv_embedded` runs this loop with FOODIE's rule on the Riccati equation for the pairs whose error R8P can
resolve: the global error at $t = 1$ follows the tolerance as $\mathrm{tol}^{p/(\hat p + 1)}$ over tolerances $10^{-4}$
to $10^{-10}$, slopes 0.85 to 1.02 for `heun-euler-21`, `cash-karp-54`, `dopri-54`, `calvo-65` and Euler
extrapolation ($\hat p = p - 1$), and 1.40, 1.17, 1.11 for `midpoint-ex-4`, `-6`, `-8`, whose estimates are two
orders down ($\hat p = p - 2$: 4/3, 6/5, 8/7 expected). Error per step on a pair whose estimate is two orders below
its solution makes the global error fall faster than the tolerance. `selah_test_step_control` runs it with each controller ([Step control: verification](/reference/step-control#verification)).
