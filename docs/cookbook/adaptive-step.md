---
title: An adaptive step
---

# An adaptive step

An embedded pair (`heun-euler-21`, `cash-karp-54`, `dopri-54`, `calvo-65`, `feagin-108`: [Schemes](./schemes#the-embedded-pairs))
estimates the error of each step from the difference of its two sets of weights. SELAH computes the estimate; the
step-size control stays yours, as the time loop does ([the stepper](/reference/stepper)): after the last `end_stage`,
`step_error` gives the largest scaled error of the box and the sum of their squares, and you accept the step
(`finish_step`) or do it again with a smaller `dt`. A rejected step costs nothing to undo: `q` is untouched until
`finish_step`.

<<< @/examples/snippets/cookbook_adaptive_step-loop.F90{fortran}

<<< @/examples/output/adaptive-step.txt{text}

- **The scaled error.** At each cell $e = \Delta t \sum_k (b_k - \hat b_k) R_k$, divided by
  $\mathrm{atol} + \mathrm{rtol}\,\max(|q^n|, |q^{n+1}|)$, $q^{n+1}$ computed but not written. `emax` is its largest
  magnitude over the box, `esum` the sum of its squares over the `ncells` cells visited (the active ones with a mask).
- **Your norm.** The max norm is `emax`; the root mean square is `sqrt(esum / ncells)` once each is summed over your
  boxes and ranks. A step is accepted when the norm is at most 1.
- **Several boxes and ranks.** SELAH has no MPI: reduce `emax` with a max, `esum` and `ncells` with a sum, over every
  box of every rank, before you decide. Every rank then takes the same decision.
- **The step-size rule.** `embedded_step_size(dt, err, tol, embedded_order)` is FOODIE's: $0.9\,\Delta t\,
  (\mathrm{tol}/\mathrm{err})^{1/(\hat p + 1)}$ when the error exceeds the tolerance, $\Delta t$ otherwise. It only
  shrinks the step; growing it again is a policy of your loop.
- **Reproducibility.** `emax` is the same in every build. `esum` is summed in the loop order on the host without
  OpenMP, and in the order of the OpenMP or OpenACC reduction otherwise: equal to rounding, not bit for bit. A loop
  that must take the same decisions on every build uses `emax`.

`selah_vv_embedded` runs this loop on the Riccati equation for the four pairs whose error R8P can resolve: the global
error at $t = 1$ follows the tolerance, with slopes 0.85 to 1.02 over tolerances $10^{-4}$ to $10^{-10}$.
