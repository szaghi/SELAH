---
title: A stable step
---

# Choose a stable step

[[toc]]

A scheme's stability region tells which steps keep every mode of your linearised residual bounded: a mode $\lambda$ is
stable when $|R(\lambda\Delta t)| \le 1$, $R$ the scheme's stability polynomial. SELAH gives the region's ends on the
two axes, and the polynomial itself for a spectrum off them. The definitions and the measured bounds:
[A5](/verification/accuracy/stability).

## The axis bounds of every scheme

An oscillation of frequency $\omega$ (a wave, a gyration) is stable for $\omega\Delta t \le \beta_I$, the
imaginary-axis bound; a decay of rate $\lambda$ for $\lambda\Delta t \le \beta_R$, the real-axis bound. Ask a tableau,
a stepper, or a leapfrog filter:

<<< @/examples/snippets/cookbook_stable_step-bounds.F90{fortran}

<<< @/examples/output/stable-step-bounds.txt{text}

- `imag_axis_bound(bt)` and `real_axis_bound(bt)` take any explicit tableau, your own included
  ([Coefficient forms](./forms)). The stepper's methods give the same numbers for its scheme, the last column says so.
- `euler` and `ssp-22` have no imaginary-axis interval: an undamped oscillation grows at any step.
- The leapfrog's bounds are its filter's, `leapfrog_imag_axis_bound(lf)` and `leapfrog_real_axis_bound(lf)`. The
  unfiltered leapfrog has no real-axis interval (on a decay its computational root has modulus
  $x + \sqrt{1 + x^2} > 1$, $x = \lambda\Delta t$), and a filter trades
  imaginary-axis range for a real-axis one. A filter of your own is a `leapfrog_filter(nu, alpha)`; pass the same
  `nu=` and `alpha=` to the stepper's `initialize`. The row `RA, nu = 0.1` is the Robert–Asselin filter
  ($\alpha = 1$).

![The stability regions of the Runge–Kutta schemes by family, from the library's own tableaux](/verification/stability.png)

*The regions the axis bounds above are read from ([A5](/verification/accuracy/stability)); each family's alone: [Schemes](/cookbook/schemes).*

## A spectrum off the axes

The axis bounds hold for modes on the axes. An advection-diffusion residual has modes with both parts: with central
differences on a periodic grid, $\lambda(\theta) = -\tfrac{2\nu}{\Delta x^2}(1 - \cos\theta) - i\,\tfrac{a}{\Delta
x}\sin\theta$, an ellipse; here $a = 1$, $\nu = 4\cdot10^{-3}$, $\Delta x = 1/64$, where the two axis limits are of the
same size. Compare the step that each axis bound allows on its own with the largest step that keeps the
whole ellipse inside the region, from `stability_polynomial(bt)`:

<<< @/examples/snippets/cookbook_stable_step-spectrum.F90{fortran}

<<< @/examples/snippets/cookbook_stable_step-polynomial.F90{fortran}

<<< @/examples/output/stable-step-spectrum.txt{text}

- The two axis bounds together are not a stability test: for `ssp-54`, `rk4` and `lsrk-54` (ratio above 1) the step
  they allow is unstable on this spectrum.
- For `euler` and `ssp-22` they allow no step at all, while the diffusion makes a positive step stable.
- `stability_polynomial(bt)` returns $g_0, \dots, g_s$ of $R(z) = \sum_k g_k z^k$, so evaluate $R$ on your own
  spectrum, as above, whenever its modes are not on an axis.

A stiff decay that sets $\lambda\Delta t$ far beyond $\beta_R$, in a layer or a source term, need not set the step: see
[An absorbing layer](./absorbing-layer). Nor need any stiff term: a DIRK solves it ([Stiff terms](./stiff)), an IMEX pair
solves it beside the explicit rest ([IMEX pairs](./imex)), and the step is the non-stiff terms' again.
