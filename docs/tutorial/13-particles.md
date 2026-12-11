---
title: 13. Particles
---

# 13. Particles

**Goal:** advance charged particles as a companion of the field stepper, keep Gauss's law at every stage with
`lookahead` and `stage_current`, and push the same particles with `selah_push` (Boris) instead.

A particle-in-cell code has two states that advance together: the field, here the electric field $E$, and the
particles. SELAH advances the particles in one of two ways ([Particles](/reference/particles)):
- **with the field's Runge–Kutta scheme**: the particle array is a **companion** of the field stepper, a second
  stepper with the same scheme and form, driven through the same calls in the same stage window;
- **with a two-level pusher**, staggered in time with the field: `selah_push`, one call per step.

This chapter's program is a 1-D electrostatic plasma on the tutorial's four blocks of 16 cells: 64 electrons
($q/m = -1$, total charge $-1$) over a uniform background of charge $+1$, displaced by $0.01 \sin 2\pi x$ and at rest,
in a magnetic field $B_0 \hat z$, $B_0 = 1$. The field obeys Ampère's law $E' = -J$, and Gauss's law
$\partial_x E = \rho$ (background included) must hold at every stage state the particles' residual sees.

## The field and its companion

<<< @/examples/snippets/particles-declare.F90{fortran}

<<< @/examples/snippets/particles-setup.F90{fortran}

- $E$ lives at the right face of each cell, `e(1,i,1,1,b)`: a rank-5 field with no ghost cells, since $E' = -J$ has
  no stencil.
- `initialize_companion(st, lb, ub, components=.true.)` makes `sp` a stepper with the scheme, the form and the stages
  on q of `st`. Its bounds are a capacity: `p(8, NP)`, with $x$ at 1:3, $v$ at 4:6, $q$ at 7 and $m$ at 8.
- The box `bp` covers components 1:6 of particles `1..NP`: what evolves. The kernels never touch components 7 and 8
  of `p` or of the companion's registers.
- `jall` holds the stage currents $J_1 \ldots J_s$, one slot per stage: the caller's registers.

## The coupled step

<<< @/examples/snippets/particles-step.F90{fortran}

- Every call goes to both steppers, the field's first, in the same window of stage $k$.
- The particles' residual is $(v, (q/m)(E + v \times B))$, with $E$ gathered at the stage positions from the field's
  stage state. The charge-to-mass ratio comes from `p`, not from the companion's stage state (Pitfalls).
- After that residual, `sp%lookahead(k, bp, DT, p, pt)` gives the particles' state at stage $k+1$ (the step's result
  at the last stage), from the residuals written so far.
- `deposit` gives $H$, the current that moves the charge from `p` to `pt` in `DT`.
- `st%stage_current(k, bx, h, jall, jk)` gives $J_k = (H - \sum_{r<k} a_{k+1,r} J_r)/a_{k+1,k}$, so that
  $\sum_{r\le k} a_{k+1,r} J_r = H$: the field at stage $k+1$ is the field moved by exactly the charge that moved.
  The caller stores $J_k$ in `jall` and writes $-J_k$ as the field's residual.
- The individual $J_k$ are not physical currents (the inversion amplifies them, up to 25 times for `ssp-104`): only
  their weighted sums are ([C9](/verification/contracts/stage-currents)).

The deposit is Esirkepov's charge-conserving current in 1-D: through face $f$, $q$ times the change of the fraction
of the particle's cloud to the right of $f$, over $\Delta t$. Any deposit that is a function of the two end points
works:

<<< @/examples/snippets/particles-deposit.F90{fortran}

The check, at every stage state and after every step:

<<< @/examples/snippets/particles-gauss.F90{fortran}

## The Boris pusher

The same plasma, the same deposit, no Runge–Kutta stages: the positions at $t^n$, the velocities at $t^{n-1/2}$ (at
rest, $v^{-1/2} = 0$ is taken as given), one push per step.

<<< @/examples/snippets/particles-boris.F90{fortran}

`selah_push(pusher, layout, n, dt, ix, iv, iq, im, p, e, b)` pushes the first `n` particles of `p`, with $x$ at
`ix:ix+2`, $v$ at `iv:iv+2`, $q$ at `iq`, $m$ at `im`, in the fields `e` and `b` gathered at $x^n$. The current that
moves $x^n$ to $x^{n+1}$ advances $E$ by one step of Ampère's law, and Gauss's law holds after every step. Boris keeps
$|v|$ exactly in a pure magnetic field and preserves phase-space volume; the relativistic pushers are in
[Particles: two-level pushers](/reference/particles#two-level-pushers).

## Running it

<<< @/examples/snippets/particles-result.F90{fortran}

<<< @/examples/output/particles.txt{text}

With the stage currents the Gauss residual is below $10^{-12}$ at all five stage states of every step and after it
(the sixth flag). The direct deposit, the current $q\,v$ of the stage particles where they are, is what a
particle-in-cell code without this construction does: its residual is $8.6\cdot10^{-4}$ after the first step and
$2.8\cdot10^{-2}$ by step 7.

![Gauss residual per step: the direct deposit grows from 1e-3 to 3e-2, the stage currents stay below 1e-12](/tutorial/t13-particles.png)

*The direct deposit's largest Gauss residual of each step, and the bound the stage currents meet at every stage
(`docs/scripts/make_tutorial_figures.py`).*

## What you learned

- A companion is a second stepper, `initialize_companion(field, lb, ub)`, driven through the same four calls in the
  same stage window; its box is the part that evolves.
- Within the window of stage $k$, after the particles' residual: `lookahead(k)` gives the next stage's particles, the
  deposit gives $H$, `stage_current(k)` gives $J_k$, and $-J_k$ is the field's residual.
- With a charge-conserving deposit, Gauss's law then holds at every stage and step, in every scheme with `stage_current_admissible()` true (73 of
  the 103 explicit ones).
- `selah_push` is the other way: one staggered push per step, with the deposit of $x^n \to x^{n+1}$.

Reference: [Particles](/reference/particles), [Stepper: companion states](/reference/stepper#companion-states); the
checks behind them: [C8](/verification/contracts/companion), [C9](/verification/contracts/stage-currents),
[A8](/verification/accuracy/pushers).

## Try this

- **Another scheme.** Set `SCHEME=SCHEME_RK4`: four stages, five flags per step, all `T`. `SCHEME_SSP_104`: ten
  stages, eleven flags, all `T`. The direct deposit's residual is 2.522E-02 at step 8 in all three schemes.
- **A longer step.** Set `DT=0.5_R_P`: every flag stays `T`; the direct deposit's residual is 3.402E-03 after the first
  step, four times that at `DT=0.25`.
- **Another pusher.** Replace `PUSHER_BORIS` by `PUSHER_HIGUERA_CARY` (relativistic, $c = 1$ by default): Gauss's law
  still holds after every step. The deposit, not the pusher, keeps it.

## Pitfalls

- **Charges and masses from the companion's stage state.** The box covers components 1:6, so components 7:8 of the
  companion's stage state hold the register's initial value, 0. With `up(7,:) / up(8,:)` as the charge-to-mass ratio,
  `IEEE_INVALID_FLAG` is signalling, the Gauss check fails from stage 3 of step 1, the direct deposit's residual is
  `NaN` from step 2, and the program stops: `ERROR STOP particles: Gauss's law broken at a stage`. Fix: read what
  does not evolve from `p`.
- **The look-ahead before the particles' residual.** `lookahead(k)` builds the next stage from the residuals written so
  far; called before `lorentz`, it misses stage $k$'s. Gauss's law fails from stage 3 of step 1. Fix: the particles'
  residual first, then `lookahead(k)`.
- **$H$ in place of the stage current, or $J_k$ not kept.** Writing $-H$ as the field's residual breaks Gauss's law
  from stage 3 of step 1; not storing `jk` in `jall(..., k)` breaks it from stage 4. Fix: `stage_current(k)` every
  stage, and `jall(..., k) = jk` before the next.
- **Another storage form.** `lookahead` and `stage_current` are the Butcher form's. With `ssp-33` in
  `FORM_SHU_OSHER_2R` the program stops: `ERROR STOP selah stepper: the look-ahead state is the Butcher form's`.
  Fix: `FORM_BUTCHER` for the field; the companion takes the field's form.

<details><summary>The whole program</summary>

<<< @/examples/snippets/particles.F90{fortran}

</details>

Next: [14. An absorbing layer](./14-decay).
