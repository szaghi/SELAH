---
title: Step control
---

# Step control

An embedded pair estimates the error of each step ([Stepper: procedures](./stepper#procedures), `step_error`); the
time loop, and with it the decision, stays yours. A `step_controller` turns the error of each step into that decision:
accept or reject, and the step to try next. It is a scalar object on the host. It keeps the earlier errors and steps
its filter needs, touches no field and calls nothing back, so every rank holding the same reduced error takes the same
decision.

```fortran
type(step_controller) :: ctl
type(butcher_tableau)  :: bt

bt = butcher(SCHEME_DOPRI_54)
call ctl%initialize(CONTROL_PI, bt%embedded_order)
! ... every step: the stages, then step_error, then your norm err of the scaled error (reduced over boxes and ranks)
call ctl%propose(dt_try, err, dt, accept)   ! accept: finish_step; otherwise q is still q^n: redo it with dt
```

[An adaptive step](/cookbook/adaptive-step) runs this loop.

## The controllers

With $k = \hat p + 1$, the power of $\Delta t$ in the estimate of a pair whose embedded order is $\hat p$ (RKC2's
estimate is $O(\Delta t^3)$: $\hat p = 2$, [Diffusion with RKC](/cookbook/diffusion-rkc)), the step
after an accepted one is Söderlind's digital filter (Söderlind 2003):

$$
\Delta t_{n+1} = \Delta t_n\, s\, e_n^{-\beta_1/k}\, e_{n-1}^{-\beta_2/k}\, e_{n-2}^{-\beta_3/k}\,
\rho_{n-1}^{-\alpha_2}\, \rho_{n-2}^{-\alpha_3}, \qquad \rho_{n-1} = \frac{\Delta t_n}{\Delta t_{n-1}},
$$

$e_n$ the scaled error of the step (accepted when $e_n \le 1$), $s$ the safety factor, and the ratios $\rho$ those of
the steps you took, which may differ from the proposals (the last step of a run, a step cut at an output time).

| Name | Constant | $\beta_1, \beta_2, \beta_3$ | $\alpha_2, \alpha_3$ | Reference |
|---|---|---|---|---|
| `elementary` | `CONTROL_ELEMENTARY` | $1, 0, 0$ | $0, 0$ | the classical rule |
| `pi` | `CONTROL_PI` | $0.7, -0.4, 0$ | $0, 0$ | Gustafsson, Lundh & Söderlind (1988); Hairer & Wanner, *Solving ODEs II*, IV.2 |
| `h211b` | `CONTROL_H211B` | $1/4, 1/4, 0$ | $1/4, 0$ | Söderlind (2003), $b = 4$ |
| `pi42` | `CONTROL_PI42` | $3/5, -1/5, 0$ | $0, 0$ | Söderlind (2003), PI.4.2 |
| `custom` | `CONTROL_CUSTOM` | `beta=` | `alpha=` | yours |

`CONTROLLERS` lists the five names.

- **The limits.** The ratio $\Delta t_{n+1}/\Delta t_n$ stays in $[f_{\min}, f_{\max}]$ (`fac_min`, default 0.2;
  `fac_max`, default 5), and in $[f_{\min}, 1]$ for the step after a rejection: no growth right after a failure. The
  step stays in $[\Delta t_{\min}, \Delta t_{\max}]$ (`dt_min`, default 0; `dt_max`, default huge).
- **A rejected step** is redone with the elementary rule, $s\, e_n^{-1/k}$ limited to $[f_{\min}, 1]$, and leaves the
  filter's history as it was. When that step would fall below `dt_min`, the controller proposes `dt_min` and sets
  `stalled`: the tolerance cannot be met there, and what to do is your decision.
- **The start.** Before a filter has its earlier errors and steps, the missing ones count as 1 (an error at the
  tolerance, an unchanged step). The history keeps an error below $10^{-4}$ as $10^{-4}$, as Hairer's DOPRI5 does: a
  step whose error vanished must not make `pi` or `pi42`, whose $e_{n-1}$ has a positive exponent, shrink the next.
- **A restart.** `reset()` forgets the history (a discontinuity, a regrid, a step the controller did not propose);
  the counters `accepted` and `rejected` are kept.
- **FOODIE's rule.** `embedded_step_size(dt, err, tol, embedded_order)` stays as it was: it only shrinks the step.

## Which controller

<<< @/examples/snippets/cookbook_step_control-controllers.F90{fortran}

<<< @/examples/output/step-control.txt{text}

- **`pi` at the stability boundary.** When the step is limited by stability rather than accuracy (a stiff term, a CFL
  limit), the elementary rule makes the step oscillate around the boundary, with a rejection every few steps. `pi`
  and `pi42` damp the oscillation: above, `dopri-54` on $y' = -500(y - \cos t) - \sin t$, $t \le 2$, rtol = atol =
  $10^{-4}$ (`custom` is PI.4.2 written out). FOODIE's rule never grows the step from its $10^{-3}$ start.
- **`h211b` for smooth steps.** It filters the step sequence itself (its $\alpha_2$), at the cost of a slower response;
  at the stability boundary it oscillates with every pair but `verner-87e`.
- **Any of them in the asymptotic range.** The global error follows the tolerance: with `dopri-54` on the logistic
  equation, $t \le 10$, the largest global error against tol $= 10^{-4} \dots 10^{-10}$ has slope 0.97 (`elementary`),
  0.90 (`pi`), 0.99 (`h211b`, `pi42`).

## At the stability boundary, pair by pair

Linearised at the stability boundary, the controller and the solution settle or oscillate depending on the pair as much
as on the controller: [P8 Controller stability](/verification/properties/controller-stability) predicts it for every
pair and controller and observes it, 130 of 130. `pi` and `pi42` settle for most pairs; `tsit-pap-86`,
`enright-ver-87` and `ssp-43` oscillate whatever the controller (choose another pair for a stiff problem).

## The starting step

The first step has no earlier error to learn from. The rule of Hairer, Nørsett & Wanner (*Solving ODEs I*, II.4,
after Gladwell, Shampine & Brankin 1987) estimates it from three norms, scaled by $\mathrm{atol} + \mathrm{rtol}\,|q^0|$:
$d_0 = \|q^0\|$, $d_1 = \|F^0\|$ and $d_2 = \|F^1 - F^0\| / h_0$, $F^1$ the residual of the probe $q^0 + h_0 F^0$.
The probe's step is $h_0 = 0.01\, d_0 / d_1$ ($10^{-6}$ when $d_0$ or $d_1$ is below $10^{-5}$), and the first step
$\min(100 h_0, (0.01/\max(d_1, d_2))^{1/k})$ ($\max(10^{-6}, 10^{-3} h_0)$ when $d_1$ and $d_2$ are below $10^{-15}$),
within `dt_min` and `dt_max`. The stepper measures the norms in the Butcher form; the controller applies the rule:

<<< @/examples/snippets/cookbook_initial_step-start.F90{fortran}

<<< @/examples/output/initial-step.txt{text}

- **One residual more.** The probe costs one residual, $F^1$, written into stage 2's register. $F^0$ is stage 1's
  residual of the first step: `begin_step` begins that step again and keeps it (`stage_needs_residual(1)` is false).
- **Two reductions.** `initial_step_norms` gives the parts of $d_0$ and $d_1$ (the largest and the sum of squares of
  each, over `ncells`), `initial_step_difference` those of $d_2$, as `step_error` does: reduce them over your boxes and
  ranks, then take the max norm or the RMS.
- **Conservative by design.** The rule aims at an error of 0.01 from the first two derivatives. For a fifth-order pair
  the step it gives is 10 to 20 times below the largest first step accepted (`selah_test_step_control`); the controller
  grows it in the next steps.

## Order and step in the Nordsieck form

The Nordsieck form (`nordsieck_stepper`, [Schemes](./schemes#the-nordsieck-form)) chooses its order as well as its
step. After the stages of a step, `error_sums(bx, q, atol, rtol, sums)` returns the box's sums of the squared local
error estimates at the orders $q - 1$, $q$ and $q + 1$, each scaled by $\mathrm{atol} + \mathrm{rtol}\,|y|$
($y$ the corrected value), the count, and the squared residual (BDF's stability-limit detection,
[Schemes](./schemes#the-nordsieck-form)): one reduction for the caller. With $C_{p+1}$ the error constant of the
order-$p$ method (its `am-<p-1>` or `bdf-<p>`, computed from SELAH's own coefficients) and
$h^{q+1}y^{(q+1)} \approx q!\,l_q\Delta$, the estimates are

$$e_{q-1} = C_q\,q!\,z_q,\qquad e_q = C_{q+1}\,q!\,l_q\,\Delta,\qquad e_{q+1} = C_{q+2}\,q!\,l_q\,(\Delta - \Delta_{n-1}).$$

`select(sums, accept, h_next, q_next)` turns the reduced sums into RMS norms. The step is accepted when $e_q \le 1$.
After $q + 1$ accepted steps at an order it compares the steps each order allows, $\eta_p = 1/(b_p e_p^{1/(p+1)})$
with the biases $b$ = 1.3, 1.2, 1.4 (at most 10 times the step), keeps the largest, and changes the step only when it
grows by 10 % or must shrink: the fixed coefficients interpolate the array at every change, and frequent changes cost
the high orders their digits ([the Nordsieck form](./schemes#the-nordsieck-form)). A rejection shrinks the step by
0.2 to 0.9, and the order after three in a row. The caller applies the choice between steps: `finish_step` or
`reject_step`, then `set_order` and `set_step`.

**The stability cap.** Given the largest $|\lambda|$ of the residual's Jacobian on the imaginary axis,
`set_spectral_radius(rho)` (an advection's $a/\Delta x$) caps the step of each order at $0.9\,\beta_p/\rho$, with
$\beta_p$ = `stability_bound(p)` the imaginary-axis bound of the order-$p$ step: for Adams, the step its stages make
from the predictor, as `fixed_point_imag_axis_bound` of [Schemes](./schemes) computes it; for BDF, the scheme's own.
The order with the largest capped step wins, so a CFL-limited run stays at the orders that allow the largest stable
step, and an order with no interval on the imaginary axis (Adams 3, 4, 7, 8, 11, 12 with two stages) is never chosen.
Without the cap the error estimate alone lets the step grow past the bound, and instability drives the rejections:

<<< @/examples/snippets/cookbook_nordsieck-adaptive.F90{fortran}

<<< @/examples/output/nordsieck-adaptive.txt{text}

`selah_test_nordsieck`: the oscillator's error at $t = 10$ follows the tolerance with a slope of 0.94 over $10^{-4}$
to $10^{-10}$, and the order reaches 9; the advection of 64 cells at a tolerance of $10^{-3}$ takes 1000 steps with 1
rejection with the cap, 18 without it, where its maximum grows to 1.0067. Its steps stay accuracy-limited, at most
0.71 of the cap; the cap's value itself is checked on error sums that allow any step: the next step is exactly
$0.9\,\beta_q/\rho$.

## Procedures

| Procedure | What it does |
|---|---|
| `initialize(name, embedded_order [, safety] [, fac_min] [, fac_max] [, dt_min] [, dt_max] [, beta] [, alpha])` | chooses the controller and its limits; resets the history and the counters. `embedded_order` is the order $\hat p$ of the estimate's lower-order solution: `min(bt%order, bt%embedded_order)`, which is `bt%embedded_order` except for a pair that advances with its lower-order weights (`fehlberg-45`: 4) |
| `propose(dt, err, dt_next, accept)` | `accept = err <= 1`; `dt_next` the step to try next (to redo the step with, after a rejection) |
| `reset()` | forgets the history |
| `initial_probe(d0, d1)` | the starting step's probe step $h_0$ |
| `initial_step(h0, d1, d2)` | the first step |

The components `accepted`, `rejected`, `stalled` and `after_reject` can be read.

`dop853_error(esum, esum2, ncells)`, a function of the module, is the error norm of `dopri-853` from the sums of its two
estimates (`step_error` and `step_error(second=.true.)`, reduced): $\mathrm{esum} / \sqrt{n\,(\mathrm{esum} + 0.01\,
\mathrm{esum_2})}$, as Hairer's DOP853 forms it ([An adaptive step: two
estimates](/cookbook/adaptive-step#two-estimates)).

## Verification

`selah_test_step_control`: each controller's proposals on a scripted sequence of accepted, rejected and shortened steps
equal the filter written out with its published coefficients within 4 ε; the limits, `stalled`, the counters and
`reset`; the stability-boundary and tolerance-proportionality runs above (R8P); the starting-step rule against its
formulas, and through the stepper on $y' = -y$, $u' = t u^2$ from $t = 1/2$ and the logistic equation: the first step
accepted, within a factor 20 of the largest first step accepted, $s + 1$ residuals for the probe and the first step;
$u' = t u^2$ from $t = 0$ ($F^0 = 0$): the rule's branch.
