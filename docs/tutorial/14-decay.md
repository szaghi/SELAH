---
title: 14. An absorbing layer
---

# 14. An absorbing layer

**Goal:** advance a stiff auxiliary field $\psi' = g - \lambda\psi$ as a companion of the field stepper with
`decay=lambda`, so that its decay is integrated exactly and the step stays stable at $\lambda\Delta t$ far above the
scheme's explicit bound.

Absorbing layers carry auxiliary fields that relax fast: the convolutional perfectly matched layer (PML) of a wave
solver is the common case, with $\psi' = g - \lambda\psi$ and $g$ computed from the field. Inside the layer
$\lambda\Delta t$ is often far beyond the scheme's real-axis bound, `real_axis_bound()`, and explicit stages of
$-\lambda\psi$ blow up. With `decay=lambda` the stepper integrates the decay exactly and the residual is the source $g$
alone ([Stepper: a decay integrated exactly](/reference/stepper#a-decay-integrated-exactly)).

This chapter's program is not a PML. It has the PML's auxiliary equation without its geometry: a Gaussian pulse
advected with the tutorial's central residual, $u_t + u_x = -\psi$, enters a layer in block 4 ($x > 3/4$) where
$\psi' = \sigma u - \lambda\psi$ with $\sigma = \kappa(x)\lambda$. There $\psi$ relaxes to $\kappa u$ within
$1/\lambda$, so the pulse is damped at the rate $\kappa(x) = 40\,((x - 3/4)/(1/4))^2$, graded from 0 at the layer's
edge.

## The layer and its auxiliary field

<<< @/examples/snippets/decay_layer-layer.F90{fortran}

- `psi` is a companion of the field stepper ([chapter 13](./13-particles)): the same scheme and form, the same calls in
  the same stage window.
- `lam` has the shape of `psi`. It is 0 outside the layer, where the step with `decay=` is bitwise the explicit one,
  and $\lambda = 50/\Delta t$ inside.

<<< @/examples/snippets/decay_layer-bound.F90{fortran}

`real_axis_bound()` is 5.3315 for `ssp-54`: the largest $\lambda\Delta t$ at which the explicit stages of a decay are
stable. The layer's $\lambda\Delta t = 50$ is 9.4 times that.

## The step

<<< @/examples/snippets/decay_layer-step.F90{fortran}

<<< @/examples/snippets/decay_layer-residual.F90{fortran}

- With `decay=lam` at every `begin_stage` of `psi` and at its `finish_step`, the residual of `psi` is the source
  $g = \sigma u$ alone. With $z = -\lambda\Delta t$ the stage state is $e^{c_i z}\psi^n + \varphi_1(c_i z)\,\Delta t
  \sum_j a_{ij} g_j$ and the step $e^{z}\psi^n + \varphi_1(z)\,\Delta t \sum_j b_j g_j$, $\varphi_1(z) = (e^z - 1)/z$.
- The explicit run is the same program with $-\lambda\psi$ in the residual and no `decay=`.
- The field `u` is stepped as always; only `psi` takes `decay=`.

The exact decay is exponential Euler on the Runge–Kutta-averaged source: exact for a source frozen over the step and
for static equilibria, stable at any $\lambda\Delta t$, and second order in time whatever the scheme's order
([P5](/verification/properties/decay)).

## Running it

<<< @/examples/snippets/decay_layer-result.F90{fortran}

<<< @/examples/output/decay_layer.txt{text}

The explicit run blows up at step 6, long before the pulse arrives: the Gaussian's tail in the layer, below
$10^{-25}$, is enough, and the energy grows by twelve decades in one step. With `decay=` the energy never exceeds
its start, and the layer takes it down to 0.2% by $t = 1$.

![Energy against time: with decay= it stays at 1 and falls as the pulse enters the layer; explicit, it blows up within 6 steps](/tutorial/t14-decay.png)

*The energy of both runs, from the table and the step-by-step line above (`docs/scripts/make_tutorial_figures.py`).*

## What you learned

- `decay=lambda` at every `begin_stage` and at `finish_step` integrates $-\lambda\psi$ exactly; the residual is the
  source alone.
- It is stable at any $\lambda\Delta t$; the explicit stages are stable only up to `real_axis_bound()`.
- Where $\lambda = 0$ the step is bitwise the explicit one, so one `lam` array covers the layer and the rest.
- `decay=` is the Butcher form's and an explicit scheme's, takes no mask and no `dq`; the field that feeds the source still sets the step.

Reference: [Stepper: a decay integrated exactly](/reference/stepper#a-decay-integrated-exactly),
[Stepper: companion states](/reference/stepper#companion-states); the checks behind them:
[P5 Exact decay](/verification/properties/decay).

## Try this

- **Below the bound.** Set `LAMBDA_DT=5._R_P`, under 5.3315: both runs stay bounded and absorb alike (2.01E-03 and
  1.99E-03 of the energy left at $t = 1$), and the program stops: `ERROR STOP decay_layer: the explicit run did not
  blow up`. At `LAMBDA_DT=6._R_P` the explicit run blows up at step 59 ($t = 0.4609$), once the pulse is in the layer.
- **A stronger layer.** Set `KAPPA=200._R_P`: with `decay=` 4.03E-04 of the energy is left at $t = 1$, five times less;
  the explicit run still blows up at step 6.
- **Another scheme.** Set `SCHEME=SCHEME_RK4`: the real-axis bound is 2.7853, `decay=` leaves 1.99E-03 of the energy
  at $t = 1$, and the explicit run blows up at step 6. `SCHEME_SSP_33`: 2.5127, 1.71E-03, step 8.

## Pitfalls

- **$-\lambda\psi$ left in the residual.** With `decay=` the stepper integrates the decay; keeping it in the residual
  counts it twice. The run stays bounded but absorbs less: 3.37E-02 of the energy left at $t = 1$, and the program
  stops: `ERROR STOP decay_layer: the layer did not absorb the pulse`. Fix: the residual is the source alone.
- **`decay=` at `begin_stage` only.** Without it at `finish_step` the step's update is explicit while its stages are
  not: 6.85E-01 of the energy is left at $t = 1$, the same stop. Fix: pass `decay=lam` to every `begin_stage` and to
  `finish_step` of the companion.
- **A source too stiff for the step.** The source $\sigma u = \kappa\lambda u$ is stiff too: the damping
  $-\kappa u$ it gives the field is integrated explicitly. With `KAPPA=1000._R_P`, $\kappa\Delta t$ reaches 7.3,
  above the bound 5.3315, and the run with `decay=` blows up at step 76 ($t = 0.5938$), when the pulse is in the layer:
  `ERROR STOP decay_layer: the energy grew with decay=`. Fix: take $\Delta t$ from the coupled field–$\psi$ limit,
  not from the CFL condition alone ([Stepper](/reference/stepper#a-decay-integrated-exactly)).
- **Another form.** `decay=` is the Butcher form's. With `ssp-33` in `FORM_SHU_OSHER_2R` the program stops:
  `ERROR STOP selah stepper: decay= is the Butcher form's`; the leapfrog form stops the same way
  (`selah_test_xfail_leapfrog_decay`), and a mask with it stops with `decay= takes no mask`. Fix: `FORM_BUTCHER`, no
  mask.

<details><summary>The whole program</summary>

<<< @/examples/snippets/decay_layer.F90{fortran}

</details>

Next: [15. The leapfrog](./15-leapfrog).
