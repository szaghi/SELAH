---
title: 8. The flux register
---

# 8. The flux register

**Goal:** accumulate the stage fluxes through a boundary with `stage_weight(k)`, so that a flux register (AMR
refluxing) conserves to round-off in every Runge–Kutta form.

On an AMR grid, a coarse cell next to a fine level is updated with the coarse flux through the shared face. The fine
level computes its own, more accurate fluxes. To keep the scheme conservative, the solver accumulates the difference
over the step in a **flux register** and corrects the coarse cell afterwards (refluxing).

With a Runge–Kutta step, "the flux over the step" is a weighted sum of the stage fluxes, and the weights are the
scheme's $b_k$:

$$
q^{n+1} - q^n = -\frac{\Delta t}{\Delta x} \sum_k b_k \left(F_{\text{right}} - F_{\text{left}}\right)_k .
$$

`stage_weight(k)` returns $b_k$ in every Runge–Kutta form, including the low-storage ones, whose coefficients are not
$b_k$ but imply them.

## The register

<<< @/examples/snippets/flux_register-register.F90{fortran}

The program advects a profile with inflow on the left and outflow on the right. For each stage it adds the stage's net
boundary flux, once with `stage_weight(k)` and once with uniform weights $1/s$, then compares both sums with the
change of the mass over the step. The boundary flux reads the stage state `u` after its ghost fill.

## Running it

<<< @/examples/output/flux_register.txt{text}

With `stage_weight` the identity holds to round-off. With uniform weights it misses by the size of the time error,
which is how a refluxed AMR solver silently stops conserving.

![The conservation defect of every scheme in every form, with stage_weight and with uniform weights](/verification/telescoping.png)

*Every scheme in every form, the largest defect over 4 steps, from [P4](/verification/properties/conservation): with
`stage_weight` (coloured) and with uniform weights (grey). Uniform weights are exact only for the schemes whose $b_k$
are uniform: euler, ssp-22, heun-2, heun-euler-21 and ssp-104.*

## What you learned

- The flux over a Runge–Kutta step is the sum of the stage fluxes weighted by $b_k$.
- `stage_weight(k)` gives that weight in every Runge–Kutta form, low-storage included; an IMEX pair weighs its
  implicit fluxes with `stage_weight_implicit(k)` ([IMEX pairs](/cookbook/imex)).
- The stage flux is the flux of the stage state, after its ghost fill.
- Wrong weights cost conservation by the size of the time error, which looks like a time error.

Reference: [Stepper](/reference/stepper), [P4 Conservation](/verification/properties/conservation),
[Cookbook: AMR](/cookbook/amr).

## Try this

- **Another scheme.** Initialise with `SCHEME_SSP_33`: uniform weights miss by 3.93E-06, `stage_weight` by 3.78E-16.
  With `SCHEME_SSP_104` both are at round-off (3.53E-16): its ten weights are all 1/10, so uniform weights happen to be
  its weights.
- **A low-storage form.** Run `SCHEME_SSP_33` in `FORM_SHU_OSHER_2R`, taking `u => q` when `stage_state_is_q(k)`
  (chapter 5). The identity still holds, 5.98E-16: `stage_weight(k)` gives the $b_k$ the two-register coefficients
  imply.
- **A smaller step.** Set `dt = 0.25_R_P * dx`: the uniform-weight defect falls from 3.60E-06 to 5.74E-07, still far
  above round-off; the `stage_weight` one stays at 3.63E-16.

## Pitfalls

- **Uniform or hand-typed weights.** The register runs, and misses by the size of the time error (3.60E-06 here). The
  miss shrinks with $\Delta t$, so it passes for a time error. Fix: `stage_weight(k)`.
- **The flux of `q` instead of the stage state.** Every stage's flux must be the flux of that stage's state. Taking
  `boundary_flux(q)` at every stage gives a defect far above round-off, with either weights (3.66E-04 in our run: this
  program never fills the ghost cells of `q`, so the number depends on what they hold). Fix: the flux of `u`, the
  stage state.
- **A flux before the ghost fill.** The boundary flux reads the ghost cells of the stage state. Accumulated before
  `fill_ghosts(u)`, it reads the previous stage's ghosts: the defect is 2.41E-05 with `stage_weight`. Fix: accumulate
  after the ghost fill, with the residual.

<details><summary>The whole program</summary>

<<< @/examples/snippets/flux_register.F90{fortran}

</details>

Next: [9. On the GPU](./09-gpu).
