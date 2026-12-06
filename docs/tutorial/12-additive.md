---
title: 12. Additive splitting
---

# 12. Additive splitting

**Goal:** advance $u' = F(u) + G(u)$ with `additive_splitting`, the stepper integrating $F$ and your own exact flow
integrating $G$, and measure the orders 1 of `lie` and 2 of `strang`.

Some terms are better integrated by the caller than by a Runge–Kutta stage: a cooling law with an exact solution, a
stiff relaxation, a particle step (a stiff relaxation can also stay inside the stages, without a splitting error, with
an [IMEX pair](/cookbook/imex)). `additive_splitting` composes a step of the stepper (the **field step**, $F$) with
a flow you integrate yourself (the **flow**, $G$). SELAH owns the composition: which operator runs, for what fraction
of the step. You own both operators. The stepper itself is unchanged: the field step is the step of
[chapter 4](./04-stepper), of the substep's length.

This chapter's program advects $u = 1 + \tfrac12 \sin 2\pi x$ on the tutorial's four blocks with the central residual
($F = -u_x$, `ssp-54`), and cools it with $G = -k(x)\,u^2$, a cooling rate $k(x) = 8 \sin^2 \pi x$ that varies in
space, so that the two operators do not commute.

## The composition

<<< @/examples/snippets/additive-split.F90{fortran}

- `initialize('lie')` is field $h$, then flow $h$; `initialize('strang')` is flow $h/2$, field $h$, flow $h/2$. The
  `first=` argument swaps the operators: `OPERATOR_FIELD` for strang is field $h/2$, flow $h$, field $h/2$.
- `substeps()` is 2 for lie and 3 for strang. Substep `m` runs operator `substep_operator(m)`, `OPERATOR_FIELD` or
  `OPERATOR_FLOW`, for `substep_fraction(m)` of the step.
- Both operators here are autonomous. With a term that depends on time, substep `m` starts at
  `t + substep_time(m)*dt`: each operator keeps its own clock
  ([Composition: time](/reference/composition#additive-splitting-the-field-step-and-your-flow)).

## The two operators

The field step is one step of the stepper, of length `h`, on the advection alone:

<<< @/examples/snippets/additive-field.F90{fortran}

The flow is the exact solution of $u' = -k u^2$ over `h`: $1/u$ grows by $k h$ (Townsend's exact cooling has this
form):

<<< @/examples/snippets/additive-cool.F90{fortran}

- The flow is the caller's code: SELAH calls nothing. It runs on `q`, between two steps of the stepper, when no
  stage window is open.
- The order of the composition is that of `lie` or `strang` only when each operator is at least that accurate. The
  exact flow is; the field step, `ssp-54` of order 4, adds an $O(h^4)$ error that is invisible next to the splitting's
  ([A6](/verification/accuracy/additive-splitting) measures this with exact field flows: the same errors to three
  digits).
- The reference solution is the whole system $u' = -u_x - k u^2$ through the stepper with `rk4` and 4096 steps.

## Running it

<<< @/examples/snippets/additive-result.F90{fortran}

<<< @/examples/output/additive.txt{text}

Halving the step halves the error of `lie` and quarters that of `strang`: the observed orders are 0.98 to 1.00, and
1.96 to 2.00, and the program checks every one of them within 0.15 of 1 and 2. At 128 steps `strang` is 436 times
more accurate than `lie`, for one more flow per step.

![Error of lie and strang against the step: slopes 1 and 2](/tutorial/t12-additive.png)

*The errors of the table against the step, with slope-1 and slope-2 guides (`docs/scripts/make_tutorial_figures.py`).*

`strang` puts the flow outside by default: the field step, the costly one, runs once per step. An exact autonomous
flow merges across steps, $\varphi_a \circ \varphi_b = \varphi_{a+b}$, so the last half flow of a step and the first
of the next can be one flow of $h$, and `strang` then costs what `lie` does
([Composition](/reference/composition#additive-splitting-the-field-step-and-your-flow)). The program keeps them apart.

## What you learned

- `additive_splitting` gives the composition (`substeps`, `substep_operator`, `substep_fraction`, `substep_time`);
  the caller runs both operators.
- The field step is an ordinary step of the stepper, with `h` in place of `dt`; the flow is any code that advances
  `q` over `h`.
- `lie` is first order and `strang` second, when each operator is at least as accurate as the composition.
- The default `first` puts the cheap flow outside in `strang`, so the field step runs once per step.

Reference: [Composition](/reference/composition#additive-splitting-the-field-step-and-your-flow); the checks behind
it: [A6 Additive splitting](/verification/accuracy/additive-splitting).

## Try this

- **Field first.** `call sp%initialize(scheme, first=OPERATOR_FIELD)`: `strang` becomes field $h/2$, flow $h$, field
  $h/2$, twice the field steps and half the error here (2.618E-06 at 128 steps), still order 2. `lie` is unchanged,
  since field first is its default.
- **Flow first for lie.** `first=OPERATOR_FLOW` makes `lie` flow $h$, field $h$: errors within 7% of the field-first
  ones (2.319E-03 at 128 steps), orders 1.02 to 1.00.
- **A stiffer cooling.** Set `K0=1000._R_P`, so that $k\,\Delta t$ reaches about 31 at 8 steps. `lie` keeps orders
  1.01 to 1.11; `strang` measures 3.36, 2.28, 1.81, 1.95 and reaches its order only at the finest steps, so the program
  stops: `ERROR STOP additive: strang off its order`.

## Pitfalls

- **A splitting of higher order with cooling.** `yoshida-4`, `blanes-moan-s6` and `blanes-moan-s10` run each operator
  backward over part of the step, which is ill-posed for cooling or for a field step with an upwind or limited
  residual. `initialize` refuses them:
  `ERROR STOP selah additive splitting: "yoshida-4" runs substeps backward in time: lie or strang for an irreversible field step or flow (reversible=.true. if both operators are reversible)`.
  Fix: `lie` or `strang`; pass `reversible=.true.` only when both operators are reversible (a particle Hamiltonian).
- **The flow over `dt` instead of `h`.** `call cool(q, dt)` changes nothing for `lie`, whose fraction is 1, but
  `strang` then cools twice per step: its error is 0.211 at every step count, order 0. Fix: every operator runs for
  `substep_fraction(m) * dt`.
- **A flow less accurate than the composition.** Replace the exact flow by a forward-Euler step,
  `u = u - k h u**2`: `lie` keeps order 1, `strang` drops to order 1 (1.453E-03 at 128 steps, 275 times the exact
  flow's error), and the program stops. Fix: an exact flow, or one of order 2 at least for `strang`.

<details><summary>The whole program</summary>

<<< @/examples/snippets/additive.F90{fortran}

</details>

Next: [13. Particles](./13-particles).
