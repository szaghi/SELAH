---
title: 6. Splittings
---

# 6. Splittings

**Goal:** advance a separable system with a splitting composition through the stepper, computing at each flow only the
residual of the partition it moves, and know when the composition reaches its declared order.

A splitting scheme advances a system $y' = f_1(y) + f_2(y)$ by composing *flows*, each moving one **partition** of the
components by a fraction of the step. Hamiltonian systems split into positions and momenta, and the compositions of
SELAH's catalogue (Strang, Yoshida, Blanes–Moan) are symmetric and symplectic.

The stepper drives a splitting like a Runge–Kutta scheme, one flow per stage. You declare the partitions as component
ranges, and `stage_partition(k)` tells you which partition flow `k` advances, so you compute only that half of the
residual.

## The partitions

<<< @/examples/snippets/splittings-setup.F90{fortran}

`partitions(:,p)` holds `(v1, v2)`, the components of partition `p`: here `q` alone and `p` alone.

## The flows

<<< @/examples/snippets/splittings-step.F90{fortran}

- `stage_partition(k)` is the partition flow `k` advances; the residual is computed for that partition only.
- `end_stage` advances the partition's components by $c_k\,\Delta t\,R$: a forward-Euler sub-flow.
- The program integrates the oscillator $q' = p$, $p' = -q$ from $(0, 1)$ to $t = 1$ and compares with
  $(\sin t, \cos t)$.

## When a splitting reaches its order

The sub-flow $y_p \mathrel{+}= c_k \Delta t\, R_p$ is the exact flow of partition $p$ only when $R_p$ does not depend on
partition $p$ itself: $\dot q = p$ moves $q$ with $p$ frozen, and $\dot p = -q$ moves $p$ with $q$ frozen. This holds
for separable Hamiltonians, kinetic and potential. For other splittings the forward-Euler sub-flow is first order and
caps the composition at first order.

![The energy error of the splittings over a long run, against Runge–Kutta](/verification/splitting-energy.png)

*Why a splitting: over a long run its energy error stays bounded, where a Runge–Kutta scheme's drifts ([P3](/verification/properties/splitting-energy)).*

## Running it

<<< @/examples/output/splittings.txt{text}

![The four splittings on the pendulum: error at t = 1 against the steps per unit time](/verification/splitting-orders.png)

*The four compositions on the pendulum $q' = p$, $p' = -\sin q$, from [A4](/verification/accuracy/splittings): the
orders of the oscillator above, 2, 4, 4 and 6, on a nonlinear problem.*

## What you learned

- A splitting composes flows, each advancing one partition by a fraction of the step.
- The partitions are component ranges, given to `initialize` as `partitions`.
- At flow `k`, compute the residual of `stage_partition(k)` only; `end_stage` advances that partition.
- The declared order holds when each partition's residual does not depend on the partition itself.

Reference: [Schemes: splittings](/reference/schemes#splitting-schemes), [A4](/verification/accuracy/splittings).

## Try this

- **Blanes–Moan S6.** Replace `SCHEME_BLANES_MOAN_S10` by `SCHEME_BLANES_MOAN_S6`: the third line becomes order 4
  (4.01, 4.00). It keeps the third scheme's step counts (from 4, the `merge`), and its error at 4 steps, 4.33E-07, is
  below Yoshida's at 16.
- **A partition that depends on itself.** Make the momentum decay on its own, $p' = -p$ (exact $p = e^{-t}$):
  `r(2,1,1,1,1) = -y(2,1,1,1,1)` in `case(2)`. Measure it alone: `err = abs(y(2,1,1,1,1) - exp(-1._R_P))`.
  Every composition falls to first order: 1.01, 0.96 and 1.01 at the last halving. This is the section above.

## Pitfalls

- **A splitting without its partitions.** `initialize` stops:
  `ERROR STOP selah stepper: a splitting needs the components of its partitions`. Fix: pass `partitions=`, one column
  `(v1, v2)` per partition.
- **A residual that depends on its own partition.** The composition runs, and converges at first order whatever its
  declared order (the second exercise). Fix: split so that each partition's residual depends on the other partition
  only (positions and momenta of a separable Hamiltonian), or use a Runge–Kutta scheme.
- **`stage_state()` in a splitting.** It is always null: the state of every flow is `q` itself, which is why the
  program reads `y` directly. Fix: evaluate the residual on `q` (`stage_state_is_q(k)` is true at every flow).

<details><summary>The whole program</summary>

<<< @/examples/snippets/splittings.F90{fortran}

</details>

Next: [7. Masks](./07-masks).
