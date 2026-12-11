---
title: Diffusion with RKC
---

# Diffusion with RKC

An explicit scheme on a diffusion term pays for its stiffest mode: the central difference's spectrum reaches
$\rho = 4/h^2$, and `rk4` is stable to $\Delta t \le 2.785/\rho$ whatever the accuracy asks. A Runge–Kutta–Chebyshev
scheme stretches its real-axis stability limit as $s^2$ with $s$ stages ([Schemes:
RKC](/reference/schemes#rkc)): the step follows the accuracy, and $s$ follows the step. Here RKC2 steps the 1-D heat
equation $u_t = u_{xx} + 2$ on 63 cells to $t = 0.1$:

<<< @/examples/snippets/cookbook_diffusion_rkc-loop.F90{fortran}

<<< @/examples/output/diffusion-rkc.txt{text}

- **The stage count is yours to give.** `rkc_stages(kind, rho_dt, safety)` returns the fewest stages whose limit
  $\beta(s)$ covers `safety` times $\rho\Delta t$ (0 when even 16 stages do not: shorten the step). $\rho$ is your bound of
  the spectral radius of the residual's Jacobian (Gershgorin's, $4\nu/h^2$ per direction for central diffusion), which
  SELAH does not estimate: no run-time recurrence and no reduction runs on the device for it.
- **The coefficients change, the registers do not.** `rkc_set_stages(s)` between two steps switches to the typed
  coefficients of `rkc2-<s>`; `FORM_RKC` keeps 5 registers for every $s$, so a step of 2 stages and one of 13 use the
  same memory.
- **The estimate costs no residual.** With `fsal=.true.` (RKC2 only) the step has $s + 1$ stages, the last
  evaluating $F(Y_s)$ on $q^{n+1}$; `step_error` forms Sommeijer, Shampine and Verwer's
  $\frac45(Y_0 - Y_s) + \frac25\Delta t\,(F(Y_0) + F(Y_s))$, $O(\Delta t^3)$, scaled as every estimate, and $F(Y_s)$ is
  the next step's $F(Y_0)$ (`stage_needs_residual(1)` false): one residual per stage over the run. A rejected step
  keeps $F(q^n)$ too.
- **The controller.** The estimate is the error of a second-order step: `ctl%initialize(CONTROL_PI, 2)`, as an
  embedded order of 2 ([Step control](/reference/step-control)).
- **What it saves.** 393 residuals against the 2356 `rk4` needs at its stable step, for an error of $3\times10^{-5}$
  against the exact solution of the semi-discrete system at the tolerance $10^{-5}$.
