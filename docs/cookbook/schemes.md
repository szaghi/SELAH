---
title: Schemes
---

# Schemes

[[toc]]

## Choose a scheme and its storage form

Pick the order you need, then the form with the fewest registers. Use the Butcher form only when you need what only it
gives (the step residual `dq`), or when the scheme has no other form.

<<< @/examples/snippets/cookbook_schemes-choose.F90{fortran}

<<< @/examples/output/schemes-choose.txt{text}

The Shu–Osher, Williamson 2N and Ketcheson schemes run in two registers (`ssp-43` in three); every other explicit
scheme runs in the Butcher form only. For a stiff term see [Stiff terms](./stiff) and [IMEX pairs](./imex).

## The largest strong-stability-preserving time step

If your spatial operator is TVD (or positivity-preserving, or bounded in any convex functional) under a forward-Euler
step up to $\Delta t_{FE}$, an SSP scheme with coefficient $C$ keeps that property up to $\Delta t = C\,\Delta t_{FE}$
(Gottlieb, Shu & Tadmor 2001). The cost per unit time is the number of stages divided by $C$.

<<< @/examples/snippets/cookbook_schemes-ssp-dt.F90{fortran}

<<< @/examples/output/schemes-ssp-dt.txt{text}

- `C / stages` is the effective coefficient: the fraction of a forward-Euler step gained per residual evaluation.
- `ssp-104` (Ketcheson's SSPRK(10,4)) has the best of order 4: 0.6. It needs half the residuals of `ssp-54` per unit
  time, in two registers instead of six.
- At lower order Ketcheson's families go further, in two registers whatever their stages
  ([SSP families](/reference/schemes#ssp-families)): `ssprk-<s>2` has $1 - 1/s$ (0.94 for `ssprk-162`, order 2),
  `ssprk-93` and `ssprk-163` $1 - 1/n$ (0.67 and 0.75, order 3); `ssp-63` 0.59 (order 3).

The bound is verified on a TVD advection in [P1](/verification/properties/ssp-tvd).

![The stability regions of the strong-stability-preserving Runge–Kutta schemes, from their own polynomials](/verification/stability-rk-ssp.png)

*Where each SSP scheme is stable on $y' = \lambda y$, $z = \lambda\Delta t$: `ssprk-162` reaches farthest along the negative real axis (30, 1.88 per stage, order 2); of order 3, `ssprk-163` (25.4, 1.59 per stage) and `ssprk-93` (13.3, 1.48); of order 4, `ssp-104` (13.9, 1.39; `ssp-54` 1.07). Drawn from the stability polynomial the library computes from each tableau ([A5](/verification/accuracy/stability)).*

## The optimised low-storage schemes

The five 2N schemes ported from FOODIE (#10) trade more stages for a larger stable step, in the same two registers as
`lsrk-54`. What matters for an explicit solver is the stable step per residual evaluation: an axis limit divided by
the number of stages ([A5](/verification/accuracy/stability) checks the limits in 60 digits).

<<< @/examples/snippets/cookbook_schemes-optimised.F90{fortran}

<<< @/examples/output/schemes-optimised.txt{text}

`lsrk-64` and `lsrk-74` are HALE-RK 6 and 7 (Allampalli et al. 2009); `lsrk-124`, `lsrk-134` and `lsrk-144` are
Niegemann, Diehl and Busch's (2012).

- For a spectrum close to the imaginary axis (central differences, waves with little damping) `lsrk-124` gives the
  most step per evaluation, 37 % more than `lsrk-54`; the HALE-RK schemes give 22 % more with half the stages.
- For a spectrum close to the negative real axis (diffusion, strong upwind damping) `lsrk-144` gives 42 % more than
  `lsrk-54`.
- The limits on the axes are not the whole region: Niegemann, Diehl and Busch optimised theirs for the spectra of
  discontinuous Galerkin operators. For your operator, compute the stable step of its spectrum
  ([A stable step](./stable-step#a-spectrum-off-the-axes)) before you choose.

![The stability regions of the low-storage Runge–Kutta schemes, from their own polynomials](/verification/stability-rk-low.png)

*The Williamson 2N schemes: the longer ones (`lsrk-124` to `lsrk-144`) trade stages for a region that reaches far along the real or the imaginary axis, in the same two registers.*

## The embedded pairs

An embedded pair carries a second set of weights, `b_hat`, of a lower order, `embedded_order`: the difference of the
two steps estimates the error of the step. Each pair advances with its higher-order weights, and runs in the Butcher
form (every stage residual is kept); `ssp-43` also in the two-register form, with a third register for its estimate
([An adaptive step](./adaptive-step)). The implicit schemes have embedded pairs too, which `step_error` takes the same
way: the DIRKs `hw-sdirk-43`, `kc-sdirk-43` and the `kc-esdirk-*`
([Stiff terms](./stiff#which-dirk-for-a-stiff-problem)), and the IMEX pairs `kc-ark-*`, `cb-2`, `cb-3c`, `cb-3d`, `cb-3f`
and `cb-4`, whose estimate carries both parts ([IMEX schemes](/reference/schemes#imex-schemes)).

<<< @/examples/snippets/cookbook_schemes-pairs.F90{fortran}

<<< @/examples/output/schemes-pairs.txt{text}

`dopri-54` and `calvo-65` are "first same as last": their last stage is the next step's first. With `fsal=.true.` the
stepper carries that residual into the next step, and `stage_needs_residual(1)` tells you to skip it (six residuals per
step for `dopri-54`, eight for `calvo-65`); without, it is evaluated again ([Stepper: residuals already in their
register](/reference/stepper#residuals-already-in-their-register)).

![The stability regions of the embedded Runge–Kutta pairs, by order, from their own polynomials](/verification/stability-rk-embedded.png)

*Every embedded pair's region (the polynomial of the weights that advance), in three panels by order. The reach along the negative real axis grows with the order, from 3.3 (`dopri-54`) to 6.4 (`dopri-853`), with a wide spread within an order (at order 8, `fehlberg-89` 2.9 to `dopri-853` 6.4). On a smooth problem the error estimate, not the region, sets an adaptive step.*

## The fixed-step schemes of issue #11

The schemes of the textbooks and the high-order ones, each from its paper (issue #11): their stability limits on the
axes, computed from the stability polynomial (`imag_axis_bound`, `real_axis_bound`), also per stage, the step per
residual evaluation.

<<< @/examples/snippets/cookbook_schemes-classical.F90{fortran}

<<< @/examples/output/schemes-classical.txt{text}

- `ralston-4` and `shanks-4` have the stability polynomial of every four-stage fourth-order scheme ($R(z)$ is the
  Taylor polynomial of $e^z$), so the limits of `rk4`; they differ in their error constants.
  [A1's error constants](/verification/accuracy/order-conditions#error-constants-14) give them for every tableau: `rk4`
  $A^{(5)} = 1.45\cdot10^{-2}$; at order 5 and seven stages, `tsitouras-54` ($A^{(6)} = 1.39\cdot10^{-4}$) and `stepanov-54`
  ($1.22\cdot10^{-4}$) have a principal error about three times smaller than `dopri-54`'s ($3.99\cdot10^{-4}$).
- `runge-2`, `heun-2` and `butcher-6` contain no segment of the imaginary axis: a pure transport (central fluxes,
  no dissipation) is unstable with them at any step.

![The stability regions of the high-order fixed-step Runge–Kutta schemes, from their own polynomials](/verification/stability-rk-high.png)

*Orders 7 to 10: the regions reach 3.4 to 7.2 along the negative real axis, against `rk4`'s 2.8, but for 9 to 16 stages: per stage only `tmy-7s` (0.80) does better than `rk4` (0.70), and `shanks-8`, `stepanov-10` and `zhang-10` have no interval on the imaginary axis at all. The stable step is not what the extra stages buy. The small islands right of the imaginary axis are where these polynomials happen to stay below 1, not usable steps.*

## The linear-SSP family

For a linear autonomous operator (a constant-coefficient advection or wave equation, a linear relaxation), the
linear-SSP schemes reach any order with a fixed memory: `lssp-<s>` has order s and SSP coefficient 1, `lssp-<s>-1`
order $s - 1$ and coefficient 2, and both run in two registers whatever s ([Schemes: the linear-SSP
family](/reference/schemes#the-linear-ssp-family)). On a nonlinear or time-dependent residual their order is at most 2
(the conditions of the rooted trees, `notes/foodie-port-check.py`): use them only where the residual is linear in u
and does not depend on t.

<<< @/examples/snippets/cookbook_schemes-linear-ssp.F90{fortran}

<<< @/examples/output/schemes-linear-ssp.txt{text}

## The linear multistep schemes

A multistep scheme reaches order $k$ with one residual per step, by keeping the residuals (or solutions) of $k - 1$
earlier steps ([Schemes: linear multistep schemes](/reference/schemes#linear-multistep-schemes)). Its stable steps are
short: past $k = 4$ the real-axis bound of Adams–Bashforth halves with each step, and only the orders 3, 4, 7, 8, 11,
12, 15 and 16 have any stable segment of the imaginary axis.

<<< @/examples/snippets/cookbook_schemes-multistep.F90{fortran}

<<< @/examples/output/schemes-multistep.txt{text}

## The SSP linear multistep schemes

One residual per step, and an SSP coefficient: `lmm-ssp-53` keeps a forward-Euler TVD operator TVD up to half its
step, with one residual evaluation per step where `ssp-33` needs three for a coefficient of 1 ([Schemes: the SSP
linear multistep schemes](/reference/schemes#the-ssp-linear-multistep-schemes)). The `-vss-` schemes take a step that
changes, recomputing their coefficients from the step ratios; their SSP coefficient follows (a shrinking step raises it).

<<< @/examples/snippets/cookbook_schemes-lmm-ssp.F90{fortran}

<<< @/examples/output/schemes-lmm-ssp.txt{text}

A run with a step that shrinks by 10 % per step: the steps that made the levels are what a checkpoint saves with `q`
and the levels (`history_step(j)`, then `resume_history(dts)` at the restart), and the SSP coefficient is the current
step's:

<<< @/examples/snippets/cookbook_schemes-lmm-ssp-vss.F90{fortran}

## The multistep-multistage SSP schemes

A few stages on top of a few steps: `msrk-ssp-458` reaches order 8 with 5 residuals per step and an SSP coefficient of
0.24, where no explicit Runge–Kutta scheme is SSP past order 4 ([Schemes: the multistep-multistage SSP
schemes](/reference/schemes#the-multistep-multistage-ssp-schemes)). The stages past the first take the stage-state
register; each residual is evaluated once, the past ones kept in the history's ring.

<<< @/examples/snippets/cookbook_schemes-msrk.F90{fortran}

<<< @/examples/output/schemes-msrk.txt{text}

::: warning Not SSP is not unstable
`rk4` and the `lsrk-*` schemes have no SSP coefficient: they are not guaranteed to preserve TVD-like properties at any
step. They are still stable for smooth problems up to their linear stability limit ([A5](/verification/accuracy/stability)).
:::
