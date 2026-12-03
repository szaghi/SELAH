---
title: A step of your own
---

# Write your own step from the flat kernels

The stepper runs the catalogue's schemes on a field with ghost cells and a box. For anything else (a scheme of your
own, a state with no ghost cells, a loop the stepper does not drive) the flat kernels do one stage operation over a
whole contiguous rank-1 array, with the stepper's summation order and the same device placement: no box, no mask. The
operations: [Kernels](/reference/kernels#operations).

The recipe on the oscillator $x' = v$, $v' = -x$ as a flat array $y = (x, v)$, to $t = 1$, with four hand-written
steps:

<<< @/examples/snippets/cookbook_own_step-heun.F90{fortran}

<<< @/examples/snippets/cookbook_own_step-ssp43.F90{fortran}

<<< @/examples/snippets/cookbook_own_step-lsrk.F90{fortran}

<<< @/examples/snippets/cookbook_own_step-leapfrog.F90{fortran}

<<< @/examples/output/own-step.txt{text}

A multistep scheme of the catalogue needs no hand-written start-up: the stepper's multistep form starts it with a
Runge–Kutta scheme of order $p - 1$ and keeps the history ([Stepper: the history](/reference/stepper#the-history)).
The leapfrog above is written by hand to show the kernels.

| Kernel | Operation | Here |
|---|---|---|
| `selah_copy(x, y)` | $y = x$ | $u^n$ into the second register |
| `selah_axpy(alpha, x, y)` | $y = y + \alpha x$ | a forward-Euler step |
| `selah_lincomb(alpha, x, beta, y)` | $y = \alpha x + \beta y$ | the convex average closing `ssp-22` |
| `selah_shu_osher_2r_stage(dt, a, b, c, q0, r, q)` | $q = a\,q_0 + b\,q + \Delta t\,c\,r$ | any two-register scheme: SSP(4,3) of [Coefficient forms](./forms), the leapfrog's start-up |
| `selah_williamson_2n_stage(dt, a, b, r, dqr, q)` | $\Delta Q = a\,\Delta Q + \Delta t\,r$; $q = q + b\,\Delta Q$ | `williamson_2n(SCHEME_LSRK_33)` |
| `selah_leapfrog_step(dt, nu, alpha, h, r, q)` | $U^{n+1} = U^{n-1} + 2\Delta t\,r$, filtered | the leapfrog; $h$ holds the history |

- Each scheme reaches its order: 2, 3, 3, and 2 for the leapfrog with either start-up.
- The leapfrog's start-up is yours here: one step of `shu_osher_2r(SCHEME_EULER)` or `shu_osher_2r(SCHEME_SSP_22)`,
  after which $h$ holds $U^0$. Both keep order 2; the `ssp-22` start (the stepper's) has an error 3.6 times smaller.
- `leapfrog(SCHEME_LEAPFROG)` has $\nu = 0$, the plain leapfrog; pass the `nu` and `alpha` of `leapfrog_filter`
  (`leapfrog(SCHEME_LEAPFROG_RAW)`, or your own) for the Robert–Asselin–Williams filter. The filter's effect on the
  orders: [Schemes](/reference/schemes#leapfrog).
- In a device build every array argument must be device resident.
