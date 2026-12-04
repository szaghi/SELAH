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
