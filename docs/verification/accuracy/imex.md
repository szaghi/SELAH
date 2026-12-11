---
title: A12 IMEX pairs
icon: order-conditions
---

# A12 IMEX pairs

| ID | Group | Type | Backends | Figure | Program |
|---|---|---|---|---|---|
| A12 | Accuracy | P | CPU (gfortran, nvfortran, ifx; R8P and R4P: orders up to 3); GPU (A30 and RTX 4070, [C5](/verification/contracts/device)) | yes | `selah_test_imex`, `selah_vv_imex` |

## Case and scope

The IMEX (additive) Runge–Kutta pairs of `IMEX_SCHEMES` ([Schemes](/reference/schemes#imex-schemes)) through the
stepper ([Stepper](/reference/stepper#imex-stages)): $y' = R^{\mathrm E} + R^{\mathrm I}$, the explicit residual in
`rhs_register()`, the implicit one in `rhs_implicit_register()`, in both modes of the implicit part: the caller's solve
(`iterations=0`, $K^{\mathrm I}$ recovered from the solve) and SELAH's fixed-point stages. Their coefficients are
checked before they reach the library by `notes/dirk-imex-check.py`, on the two-coloured trees, the coupling conditions
between the tableaux included ([A1](./order-conditions#implicit-and-additive-tableaux-13)).

What the case catches:
- **a wrong stage state**: $E_i$ sums both tableaux' derivatives of the earlier stages, interleaved in their registers;
- **a residual in the wrong register**, or a term evaluated at the other term's time;
- **a wrong recovery** of $K^{\mathrm I}_i$, or a wrong count of stages, weights or abscissae in either mode;
- **a pair below its order**, with a Newton solve or with fixed-point stages.

## Setup

| Item | Value |
|---|---|
| The step | $u' = \lambda_{\mathrm E}u + \lambda_{\mathrm I}u$ per cell (8 cells), the stage solved exactly by the test, $(z_{\mathrm E}, z_{\mathrm I}) = (-1/2, -1/2)$, $(1/2, -10)$, $(-1/5, -10^6)$; against $R(z_{\mathrm E}, z_{\mathrm I})\,u^n$ by forward substitution, $Y_i = 1 + \sum_{j<i}(z_{\mathrm E}a^{\mathrm E}_{ij} + z_{\mathrm I}a^{\mathrm I}_{ij})Y_j + z_{\mathrm I}a^{\mathrm I}_{ii}Y_i$, within 64 ε $(u^n + \sum_i \lvert b^{\mathrm E}_iK^{\mathrm E}_i\rvert + \lvert b^{\mathrm I}_iK^{\mathrm I}_i\rvert)$ |
| Each tableau alone | $z_{\mathrm E} = 0$: the implicit tableau's $R_{\mathrm I}(z_{\mathrm I})$; $z_{\mathrm I} = 0$: the explicit tableau's $R_{\mathrm E}(z_{\mathrm E})$, each by its own substitution |
| Fixed-point stages | 40 iterations per implicit row at $(z_{\mathrm E}, z_{\mathrm I}) = (-1/10, -1/10)$: the same $R$ within $10^{-13}$ |
| Orders | $R^{\mathrm E} = -\kappa(y^2 - g^2) + \tfrac34 g'$ at `stage_time`, $R^{\mathrm I} = -\mu(y^3 - g^3)/9 + \tfrac14 g'$ at `stage_time_implicit`, $\kappa = \mu = 1/5$, $g = 2 + \sin(t + 1/2 + j/8)$ in cell $j$ (the exact solution), $t \in [0, 1]$, 8 to 256 steps; `newton_solver` on $R^{\mathrm I}$ (`NEWTON_BLOCK`, atol = rtol = $10^{-15}$, R4P $2\cdot10^{-7}$) and the default fixed-point stages; the last refinement whose finer error is above $10^{-12}$ within 0.1 of the order (R4P: above $2\cdot10^{-5}$, within 0.4, the pairs up to order 3; with Newton the pairs up to order 2, one-sided, at least the order less 0.5: the solve to $2\cdot10^{-7}$ leaves a plateau near $10^{-6}$ and only the coarse refinement before it) |
| The contract | `registers_needed` $= 2s + 2$; `stages()`, `stage_gamma` ($a^{\mathrm I}_{ii}$), `stage_time` and `stage_time_implicit`, `stage_weight` and `stage_weight_implicit`, `stage_needs_residual` and `stage_needs_explicit_residual` in both modes; `rhs_implicit_register()` null for a DIRK and an explicit scheme; a rejected step keeps stage 1's two residuals |
| Embedded estimates | every pair with embedded weights (`kc-ark-*`, `cb-2`, `cb-3c`, `cb-3d`, `cb-3f`, `cb-4`): `step_error` (atol 1, rtol 0) over one step at $h = 1/8 \dots 1/64$, the decay at least the embedded order + 1, less 0.15 (R8P only) |
| Kaps' problem | $\varepsilon y_1' = -(1 + 2\varepsilon)y_1 + y_2^2$, $y_2' = y_1 - y_2 - y_2^2$, $y(0) = (1, 1)$, the exact solution $y_2 = e^{-t}$, $y_1 = y_2^2$ for every $\varepsilon$; the $\varepsilon^{-1}$ terms implicit, $R^{\mathrm I} = ((y_2^2 - y_1)/\varepsilon, 0)$, solved by `newton_solver` (`NEWTON_BLOCK`, $2\times2$, to $10^{-14}$); $\varepsilon = 10^{-6}$, $t \in [0, 1]$, 8 to 256 steps; the slopes of $y_2$ (differential) and $y_1$ (algebraic) from 32 to 64 steps within 0.3 of the exponents of Kennedy & Carpenter (2003), Table 15, for their three pairs (R8P only) |
| Van der Pol | $y_1' = y_2$ explicit, $y_2' = ((1 - y_1^2)y_2 - y_1)/\varepsilon$ implicit, $y_1(0) = 2$, $y_2(0)$ on the slow manifold, $t \in [0, 1/2]$, $\varepsilon = 1, 10^{-2}, 10^{-4}, 10^{-6}$; against `kc-ark-5` at 4096 steps; at $\varepsilon = 1$ the order of both variables within 0.3, on the last refinement from 8 steps whose finer error is above $10^{-11}$ (R8P only) |
| Advection–diffusion | $u_t + a u_x = \mu u_{xx}$, periodic, 512 cells, $a = 1$, $\mu = 2$, upwind transport explicit (GIDEON's first-order face), central diffusion implicit by `newton_krylov` preconditioned with the exact periodic tridiagonal solve (rtol $10^{-12}$); $u(0) = \sin 2\pi x$, $t \in [0, 0.05]$, 32 to 256 steps: Courant 0.8 to 0.1, diffusion numbers $\mu h/\Delta x^2$ = 819 to 102, while $4\mu h/\Delta x^2 \ge 409$ exceeds the explicit tableau's real-axis bound; against the semi-discrete mode's exact solution; the order within 0.3 (R8P only) |
| A stiff relaxation | Jin–Xin: $u_t + v_x = 0$, $v_t + u_x = -(v - bu)/\varepsilon$, $b = 1/2$, periodic, 64 cells, central transport explicit, the relaxation implicit (`newton_solver`, $2\times2$ per cell), $v(0) = b\,u(0)$, $t \in [0, 1/2]$, 32 to 256 steps ($h$ by the transport alone, Courant 1 to 1/8), the pairs whose explicit tableau is stable on the imaginary axis; against the semi-discrete exact solution of the $2\times2$ system per mode. $\varepsilon = 10^{-6}$ ($h/\varepsilon$ up to $1.6\cdot10^4$): stable and at least first order; $\varepsilon = 10^{-12}$, the relaxed limit: at least the pair's order, less 0.3 (R8P only) |
| The low-storage form | every pair of depth 2 or 3 in `FORM_IMEX_LOW_STORAGE` (#13, 4.1): its registers, its steps against the Butcher form's ([C2](/verification/contracts/forms#the-low-storage-imex-form-13)), its order with `newton_solver` on the split problem within 0.1 |
| Coefficients | each stored tableau in quadruple precision on its own rooted trees up to the pair's order (as [A1](./order-conditions)), within 64 ε scaled; the coupling conditions in 100 digits before generation; `pr-ssp3-433`, printed to 13 digits, polished onto its conditions ([Schemes](/reference/schemes#imex-schemes)) |

## Program

```bash
fobis build --mode tests-gnu && ./exe/selah_test_imex && ./exe/selah_vv_imex
SELAH_VV_DIR=exe/vv-data ./exe/selah_vv_imex      # report mode: imex-orders.dat, imex-kaps.dat, imex-vdp.dat, imex-pde.dat
```

## Results

The step with the caller's exact solve equals $R(z_{\mathrm E}, z_{\mathrm I})\,u^n$ for every pair at the three
points (relative errors near $10^{-16}$), and each tableau alone gives its own stability function. The fixed-point
stages converge to the same step.

Observed orders (gfortran, R8P), on the split problem in both modes and on Kaps' problem at $\varepsilon = 10^{-6}$:

![The observed orders of the IMEX pairs](/verification/imex-orders.png)

<!--@include: ../_tables/imex-orders.md-->

The embedded estimates decay at the embedded order + 1: `kc-ark-3` 2.99, `kc-ark-4` 4.00, `kc-ark-5` 5.00,
`kc-ark-437` 4.01, `kc-ark-548` 5.04, `cb-2` 2.00, `cb-3c` 3.01, `cb-3d` 3.00, `cb-3f` 2.99, `cb-4` 3.98.

**Kaps' problem**, the stiff limit ($\varepsilon = 10^{-6} \ll h$):

<!--@include: ../_tables/imex-kaps.md-->

Kennedy and Carpenter's Table 15 gives, for $\varepsilon \le h$, the error forms $h^3 + \varepsilon h^2$ (differential)
and $h^2 + \varepsilon h$ (algebraic) for ARK3(2)4L[2]SA, $h^4 + \varepsilon h^2$ and $h^3 + \varepsilon h$ for
ARK4(3)6L[2]SA and ARK5(4)8L[2]SA: at $\varepsilon = 10^{-6}$ the $h$ terms dominate, the slopes 3/2, 4/3 and 4/3. SELAH
measures 3.11/2.03, 3.83/2.98 and 4.07/3.28: the fifth-order pair is fourth order under stiffness, as they found.
Finer than 64 steps the fourth-order pairs flatten: Newton's tolerance, $10^{-14}$ per stage, accumulates to near
$10^{-12}$ in $y_2$ and $10^{-9}$ in $y_1$ (the recovered $K^{\mathrm I}$ carries the solve's error, D2).

**Van der Pol**, the error in $y_1$ at 128 steps over $\varepsilon = 1, 10^{-2}, 10^{-4}, 10^{-6}$: the first-order
pairs between $2\cdot10^{-4}$ and $9\cdot10^{-4}$, the second-order ones between $2\cdot10^{-8}$ and $2.4\cdot10^{-6}$
(`pr-ssp3-332` $3.7\cdot10^{-9}$ and `cn-rkw3` $3.2\cdot10^{-9}$ at $10^{-6}$), the third-order ones between
$4\cdot10^{-10}$ and $2.3\cdot10^{-7}$, the fourth- and fifth-order ones (`kc-ark-4`, `kc-ark-5`, `kc-ark-437`,
`kc-ark-548`, `cb-4`) between $2\cdot10^{-14}$ and $4.7\cdot10^{-10}$. The slopes from 64 to 128 steps are erratic
at the intermediate stiffness $\varepsilon = 10^{-2}, 10^{-4}$ (from $-1.4$ to 4.6), where the steps resolve the
boundary layers only in part: the order reduction Kennedy and Carpenter find at $\varepsilon \approx h$. Report data:
`imex-vdp.dat`.

**On PDEs.** Advection–diffusion at diffusion numbers from 819 to 102 and a stiff relaxation, the step set by the
transport alone:

![The IMEX pairs on advection-diffusion and on a stiff relaxation](/verification/imex-pde.png)

<!--@include: ../_tables/imex-pde.md-->

Every pair is stable and at its order on advection–diffusion, where the explicit tableau alone would need a step 160
to 1300 times smaller. On the relaxation in its limit ($\varepsilon = 10^{-12}$) every pair tested converges at least
at its order up to 3 (the check: at least $\min(p, 3)$ less 0.3): the order of the limit is the pair's on the
reduced problem, measured here, not predicted: `ars-232` shows 3 above its order 2, `kc-ark-4` keeps 4, `cb-4` falls
to 3. At $\varepsilon = 10^{-6}$, between the two regimes, the error takes Kennedy and Carpenter's form
$c_1h^p + c_2\varepsilon h^q$: for `kc-ark-4` the $\varepsilon$ term dominates over these steps and the slope is 2
(its errors are still below $10^{-8}$), for `pr-ssp3-433` and `pr-ssp3-332` the slope falls from 3 toward 1.5. The
reference is the relaxation system's own exact solution: the limit equation's differs from it by
$\varepsilon(1 - b^2)k^2t \approx 1.5\cdot10^{-5}$ at $\varepsilon = 10^{-6}$, more than the errors measured. The
tutorial runs the same advection–diffusion with a direct solve of its own: [16. An IMEX pair](/tutorial/16-imex).

## IMEX multistep schemes (#14)

The seven IMEX multistep schemes ([Schemes](/reference/schemes#imex-multistep)) through the stepper, by
`selah_test_imex_lmm`: on $u' = R^{\mathrm E} + R^{\mathrm I}$, $R^{\mathrm E} = \cos t\,(u - \varphi) + \varphi'$,
$R^{\mathrm I} = \lambda(u - \varphi)$, $\varphi = 2 + \sin(t + j/8)$ in cell $j$:

| Check | Result |
|---|---|
| Exact on $t^q$ (one step from an exact history, $\lambda = -40$, the caller's solve) | up to the order for every scheme, within 640 ε; not at the order + 1 |
| Observed order, $\lambda = -1$, 16 to 128 steps from the built-in start-up | `sbdf-1` 0.99, `sbdf-2` 2.00, `sbdf-3` 2.97, `sbdf-4` 3.97, `cnab` 2.00, `mcnab` 2.00, `cnlf` 2.00, by the caller's solve and by the fixed-point stages alike (R4P: SBDF-3 and -4 start below its floor) |
| The stiff limit (Ascher, Ruuth & Wetton, Section 3), $\lambda\Delta t = -10^6$, a history off the slow manifold by $(-1)^j$ | after 20 steps SBDF-1 to -4 within $1.4\cdot10^{-9}$ to $7.6\cdot10^{-13}$ of the solution; CNAB 1.00 off: the trapezoidal rule does not damp |
| Checkpoint | the history levels written back after a re-initialisation: 16 steps bitwise |

The plan named Kaps' problem for the stiff limit; the scalar relaxation shows the same property with the stage solved
exactly, which isolates it from the solver. From the built-in start-up no stiff layer survives the first step: the
start-up pair, `ars-111`, is L-stable, so CNAB's flaw shows only on a history that carries a layer.

## Findings

- **The two terms' time dependence is tested apart.** $g'$ is split $3/4$ and $1/4$: with half each, forward–backward
  Euler (`ars-111`)'s two local errors, $\tfrac{h^2}{2}(\tfrac{d}{dt}R^{\mathrm E} - \tfrac{d}{dt}R^{\mathrm I})$
  along the solution, cancel exactly and it shows order 2.
- **Fixed-point stages evaluate $R^{\mathrm E}$ once per row**, on the last iteration, at its state: the order stays
  $\min(p, m)$, $m$ the iterations (the default $p$).
- **Stiff, the algebraic variable mostly loses an order.** On Kaps' problem at $\varepsilon = 10^{-6}$ the
  differential variable keeps the pair's order for most pairs; `ars-232`, `pr-ssp3-332` and `cn-rkw3` reach one more
  (3.0, 3.0, 3.1) and `cb-3e` reaches 4.0, while `kc-ark-5` and `cb-4` fall to 4.1 and 3.0. The algebraic one falls
  to 2 for most third-order pairs and to 3 for `kc-ark-4`, `kc-ark-5`, `kc-ark-437` and `kc-ark-548`; `cb-3d` falls to
  1.0. The exceptions measured, not explained here: `ars-443`, `pr-ssp3-332` and `cb-3e` keep 3 in $y_1$, and
  `cn-rkw3` reaches 4.6. `kc-ark-548`'s 1.82 in $y_2$ is Newton's floor, not stiffness: its error is already
  $3.1\cdot10^{-12}$ at 64 steps.
- **The low-storage form keeps the orders.** Every pair of depth 2 or 3 runs in `FORM_IMEX_LOW_STORAGE`, 4 or 6
  registers, at the same observed orders as in the Butcher form, its steps within 64 ε of the Butcher form's
  ([C2](/verification/contracts/forms#the-low-storage-imex-form-13)).
- **Between the regimes, order reduction.** A relaxation at $\varepsilon = 10^{-6}$ shows the $\varepsilon h^q$ term
  of the pairs' error for steps near $\sqrt\varepsilon$; the plan's expectation, the pair's order at
  $\varepsilon = 10^{-6}$, holds for the ARS pairs, `kc-ark-3`, `cb-3a`, `cb-3c`, `cb-3e` and `cb-3f`, not for
  `kc-ark-4` (2.02), `kc-ark-437` (2.60), `cb-4` (3.01), `cb-3d` (1.81), the third-order SSP pairs (1.84, 1.48) and
  `cn-rkw3` (1.02), which reach it, or at least third order, in the limit $\varepsilon = 10^{-12}$.
- On a stiff relaxation, the order a pair keeps depends on its explicit tableau too: [IMEX pairs](/cookbook/imex#a-stiff-relaxation).
