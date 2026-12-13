---
title: Dense output
---

# Dense output

A step of a Runge–Kutta scheme evaluates residuals inside the step. A scheme with a continuous extension combines
them with other weights, $b_i(\theta)$, into the solution at any $t^n + \theta\,\Delta t$, $0 \le \theta \le 1$:
output at given times, the interpolation a subcycled level needs, and the trial points of an event, without
shortening the step.

<<< @/examples/snippets/cookbook_dense_output-loop.F90{fortran}

<<< @/examples/output/dense-output.txt{text}

- **After `finish_step`.** `dense_output(theta, bx, dt, q, u)` reads the residuals of the step just finished, still
  in their registers until the next `begin_step`, and $q = q^{n+1}$: $u = q^{n+1} + \Delta t \sum_i (b_i(\theta) -
  b_i) R_i$, one pass of the stage-state kernel, no register of its own. At $\theta = 1$ it is $q^{n+1}$, at
  $\theta = 0$ $q^n$ to rounding.
- **The schemes.** `butcher_tableau%b_dense` holds $b_i(\theta) = \sum_j d_{ij}\theta^j$ and `dense_order` its order;
  `dense_weights(bt, theta)` evaluates them. `dopri-54` carries Dormand and Prince's extension of order 4 (1986), as
  Hairer's DOPRI5 code forms it, with no extra stage: `notes/dense-check.py` derives its $d_{ij}$ in exact rationals
  and checks every condition to order 4 for every $\theta$.
- **Its accuracy.** The output's error is the step's, plus the extension's local error, of order `dense_order` + 1
  (`selah_test_dense`: 4.9 observed for `dopri-54`).
- **Butcher form only.** The low-storage forms keep no residuals.

## Hermite's cubic, for any scheme

`hermite_output(theta, bx, dt, q, u [, r_end])` interpolates the step of any explicit scheme of the Butcher form, or a DIRK whose first row is explicit (not an IMEX
pair), by the cubic
through $q^n$, $q^{n+1}$ and the residuals at both ends. $q^n = q^{n+1} - \Delta t \sum_i b_i R_i$ and $R(t^n,
q^n)$, stage 1's, come from the registers. The residual at $t^{n+1}$ is the last stage's for a first-same-as-last
scheme (`dopri-54`, `calvo-65`, the FSAL pairs of #11). For any other scheme you pass it as `r_end`: you need it
anyway, as the next step's first residual. Its order is 3, its local error of order 4 (`selah_test_dense`: every
scheme of order 3 or more):

<<< @/examples/snippets/cookbook_dense_output-hermite.F90{fortran}

<<< @/examples/output/dense-output-hermite.txt{text}

## The multistep form

In the multistep form, `dense_output` of `ab-k` interpolates the residual history the scheme already keeps:
$u(\theta) = q^{n+1} + \Delta t \sum_j (\beta_j(\theta) - \beta_j(1)) R^{n+1-j}$, $\beta_j(\theta)$ the integral
from 0 to $\theta$ of the Lagrange polynomial of the node $1 - j$ over $0, -1, \dots, 1 - k$, so that
$\beta_j(1)$ are ab-k's own weights. Its order is k; it reproduces $u = t^k$ to rounding. Since #15 2.4 the sum is one
kernel, term by term in the order of $j$: one pass over $u$ instead of a copy and k `axpy` launches, bitwise the same
values (for ab-3 on the A30, 5 field accesses instead of 11, [Performance](/reference/performance#fewer-field-passes-in-the-stepper)).
A subcycled level's ghost
cells at an intermediate time ([Adaptive mesh refinement](./amr)) take it, or Hermite's cubic, instead of a linear
interpolation in time.
