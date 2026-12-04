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

call ctl%initialize(CONTROL_PI, butcher(SCHEME_DOPRI_54)%embedded_order)
! ... every step: the stages, then step_error, then your norm err of the scaled error (reduced over boxes and ranks)
call ctl%propose(dt_try, err, dt, accept)   ! accept: finish_step; otherwise q is still q^n: redo it with dt
```

[An adaptive step](/cookbook/adaptive-step) runs this loop.

## The controllers

With $k = \hat p + 1$, the power of $\Delta t$ in the estimate of a pair whose embedded order is $\hat p$, the step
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
- **`h211b` for smooth steps.** It filters the step sequence itself (its $\alpha_2$), at the cost of a slower response.
- **Any of them in the asymptotic range.** The global error follows the tolerance: with `dopri-54` on the logistic
  equation, $t \le 10$, the largest global error against tol $= 10^{-4} \dots 10^{-10}$ has slope 0.97 (`elementary`),
  0.90 (`pi`), 0.99 (`h211b`, `pi42`).

## Procedures

| Procedure | What it does |
|---|---|
| `initialize(name, embedded_order [, safety] [, fac_min] [, fac_max] [, dt_min] [, dt_max] [, beta] [, alpha])` | chooses the controller and its limits; resets the history and the counters |
| `propose(dt, err, dt_next, accept)` | `accept = err <= 1`; `dt_next` the step to try next (to redo the step with, after a rejection) |
| `reset()` | forgets the history |

The components `accepted`, `rejected`, `stalled` and `after_reject` can be read.

## Verification

`selah_test_step_control`: each controller's proposals on a scripted sequence of accepted, rejected and shortened steps
equal the filter written out with its published coefficients within 4 ε; the limits, `stalled`, the counters and
`reset`; the stability-boundary and tolerance-proportionality runs above (R8P).
