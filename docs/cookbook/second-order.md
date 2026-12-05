---
title: Second-order systems
---

# Second-order systems

A second-order system $y'' = f(t, y)$ whose force does not depend on $y'$ (a wave equation, an N-body or molecular
dynamics force, an elastic structure) needs no stage for the velocity. A Runge–Kutta–Nyström (RKN) scheme advances
the position $q$ and the velocity $p$ together, its stages built from the forces alone:

$$Y_k = q + c_k h p + h^2 \sum_{j<k} \bar a_{kj} F_j,\quad F_k = f(t + c_k h, Y_k),\qquad
q \leftarrow q + h p + h^2 \sum_k \bar b_k F_k,\quad p \leftarrow p + h \sum_k b_k F_k.$$

`nystrom_stepper` (`selah_nystrom`) runs it with the stepper's stage contract: you evaluate the force at
`stage_state()` into `rhs_register()` for each stage; `finish_step(bx, h, q, p)` updates both. The catalogue,
`NYSTROM_SCHEMES` (each `nystrom(name)` a `nystrom_tableau`):

| Scheme | Stages | Order | Embedded | Source |
|---|---|---|---|---|
| `rkn-4` | 3 | 4 | — | Nyström (1925), as Hairer, Nørsett & Wanner I, II.14 |
| `rkn-64` | 6 | 6 | 4 | Dormand, El-Mikkawy & Prince, RKN6(4)6FM (1987) |
| `rkn-1210` | 17 | 12 | 10 | Dormand, El-Mikkawy & Prince, RKN12(10)17M (1987) |

`notes/nystrom-check.py` checks every order condition of each, tree by tree in 60 digits: `rkn-4` 11 conditions
and `rkn-64` 36 + 11 exactly, `rkn-1210` 1667 + 439 to $7\cdot 10^{-53}$ (`notes/methods/rkn/`: the coefficients
and their sources). `step_error` estimates the embedded pair's error of $q$ and $p$ for an adaptive step.

## Kepler's orbit

One period of an orbit of eccentricity 1/2, each scheme at 50 and 100 steps, and `butcher-6` on the first-order
system $(q, p)' = (p, f(q))$ through the stepper:

<<< @/examples/snippets/cookbook_second_order-kepler.F90{fortran}

<<< @/examples/output/second-order-kepler.txt{text}

`rkn-64` is 80 to 120 times more accurate than `butcher-6` at the same order with one stage less: its stages integrate the
force twice. `selah_test_nystrom`: at an error of $10^{-6}$ on this orbit, `rkn-4` takes 1703 force evaluations
against `rk4`'s 2147, `rkn-64` 462 against `butcher-6`'s 1138.

## The wave equation

$u_{tt} = u_{xx}$ on 64 periodic cells, GIDEON's second derivative, from $\sin 2\pi x$ at rest, to $t = 1$, the largest
error over the run against the semi-discrete solution $\cos(\omega t)\sin 2\pi x$,
$\omega^2 = (4/\Delta x^2)\sin^2(\pi\Delta x)$ (at $t = 1$ alone, about a period, $u_t = 0$ and a phase error shows
squared):

<<< @/examples/snippets/cookbook_second_order-wave.F90{fortran}

<<< @/examples/output/second-order-wave.txt{text}

The Nyström form is stable at 32 steps ($h\,\omega_{max} = 4$), where `butcher-6` on the first-order form is not;
both converge at order 6, and the Nyström form reaches $10^{-11}$ in 384 evaluations, where the first-order form is
at $2.5\cdot10^{-10}$ after 672.

![The error against the force evaluations: the Nyström schemes and the first-order form, Kepler and the wave equation](/tutorial/cb-second-order.png)

*The two recipes above as curves: at the same error, the Nyström form makes fewer force evaluations, on the orbit and on the wave equation (`rkn-1210` is below $10^{-12}$ at both step counts and is left out).*

## Störmer and Cowell

A multistep scheme for the same systems spends one force evaluation a step: `stormer_stepper` runs `stormer-<k>`
(explicit) and `cowell-<k>` (implicit), $k$ = 1 to `STORMER_MAX_STEPS` (16), at a constant step, from a history you
write ([Schemes: the Nyström form](/reference/schemes#the-nystrom-form)); `stormer_weights` gives a scheme's weights
and order. The same wave, from the exact history, Cowell's with 3 stages (the force at $q$, two fixed-point stages):

<<< @/examples/snippets/cookbook_second_order-stormer.F90{fortran}

<<< @/examples/output/second-order-stormer.txt{text}

Per evaluation, the explicit schemes are the cheapest at a step their stability allows, and that interval shrinks
as $k$ grows: `stormer-8` needs 256 steps on this grid ($h\,\omega_{max} = 0.5$), where it is at
$4.8\cdot10^{-11}$ for 256 evaluations, against `rkn-64`'s $1.7\cdot10^{-12}$ for 480. Cowell's implicit schemes
are stable at larger steps (`cowell-8` from 128) and pay for it in the fixed-point stages. `selah_test_nystrom`
checks each scheme against polynomials of degree order + 1 (exact) and the next (not), and its observed order on
the oscillator.
