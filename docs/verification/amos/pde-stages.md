---
title: AM1 3-D PDE stages & GCI
icon: stepper
---

# AM1 3-D PDE stages & GCI

| ID | Group | Type | Backends | Figure | Program |
|---|---|---|---|---|---|
| AM1 | AMOS Oracles | P | CPU (gfortran, nvfortran, ifx, LFortran); GPU (RTX 4070, OpenACC) | yes | `selah_vv_amos` |

## Case and scope

Cross-verifies SELAH's multi-block 3-D stage-wise `stepper` across three distinct PDE verification tasks sharing zero
code with the time integrator:

1. **AM1a (3-D oblique Maxwell–Whistler Code Verification):** 6-component electromagnetic field evolution
   $\mathbf{q} = (D_x, D_y, D_z, B_x, B_y, B_z)$ on an 8-block ($2\times 2\times 2$, $32^3$ cells, 5 ghost layers)
   periodic cube driven by the exact cold-plasma Whistler current $\mathbf{J}(\mathbf{x}, t_n + c_k\Delta t)$ from
   `amos_pic_whistler_state` along the oblique lattice wavevector $\mathbf{k} = (2\pi, 2\pi, 2\pi)$
   ($\alpha_{\text{rot}} = \pi/4$, $\beta_{\text{rot}} = \arccos(1/\sqrt{3})$), with spatial curls evaluated by
   `GIDEON`'s 10th-order `gideon_fd_curl_c10` (spatial floor $U_{\text{ref}} \approx 3.1\times 10^{-11}$).
2. **AM1b (Non-autonomous 3-D GLM-MHD stage-time forcing):** 9-component 3-D compressible visco-resistive GLM-MHD
   manufactured evolution (`amos_mms_mhd_state`, `amos_mms_mhd_source`) comparing evaluation at the true stage abscissa
   $t_n + c_k\Delta t$ (`st%stage_time(k)`) against a frozen step-start evaluation $t_n$ up to 5th order (`dopri-54`).
3. **AM1c (4-grid $r = 2$ Roache $\mathrm{GCI}_{21}$ Solution Verification & coverage):** 4-level temporal refinement on
   a 3-D nonlinear viscous Burgers evolution $\partial_t\mathbf{u} + (\mathbf{u}\cdot\nabla)\mathbf{u} = \nu\nabla^2\mathbf{u}$
   initialized from `amos_mms_ns_periodic_primitive` (`gideon_fd_gradient_c6` + `gideon_fd_laplacian_c6`, where no
   closed-form solution exists at $T_f = 0.20$), paired with an *a posteriori* Whistler point-probe coverage check
   $\mathrm{GCI}_{21} / \lvert E_{\text{true}}\rvert \ge 1.0$.

## Setup

| Item | Value |
|---|---|
| Multi-block layout | `NB = 8` ($2\times 2\times 2$) blocks in `LAYOUT_V_FIRST`, allocated via `FUNDAL` `dev_alloc` |
| AM1a grid & schemes | $16^3$ cells/block ($32^3$ total), `NGC = 5`, $T_f = 0.25$, $\omega_{ce} = 30$, $\omega_{pe} = 5$; `euler`, `ssp-22`, `leapfrog`, `ssp-33` (`Butcher` & `Shu-Osher 2R`), `lsrk-33` (`Williamson 2N`), `rk4`, `ssp-54`, `lsrk-54` (`Williamson 2N`), `ssp-104` (`Ketcheson 2R`) |
| AM1b grid & schemes | $4^3$ cells/block, 9-component `AMOS_MHD_MMS_GLM_TELEGRAPH`, $T_f = 0.35$, $N_t \in \{4, 8, 16, 32\}$; `ssp-33`, `rk4`, `ssp-54`, `dopri-54` |
| AM1c grid & QoIs | 3-D viscous Burgers ($\nu = 0.025$, $16^3$ cells, kinetic-energy QoI) and 3-D Whistler probe $D_x$; 4 dyadic temporal grids ($r = 2$, $F_s = 1.25$) |

## Program

```bash
./exe/selah_vv_amos
SELAH_VV_DIR=exe/vv-data ./exe/selah_vv_amos
```

## Results

![Observed convergence orders on 3-D oblique Maxwell-Whistler and 3-D GLM-MHD non-autonomous stage-time forcing](/verification/amos-pde-stages.png)

*Left: $L_2$ error against $\Delta t$ on the 8-block ($32^3$) 3-D oblique Maxwell–Whistler wave across orders 1 to 4 and five storage forms, bounded below by GIDEON's `c10` spatial floor. Right: 9-component 3-D GLM-MHD error with `st%stage_time(k)` (orders 3, 4, and 5) versus frozen step time $t_n$ (order reduction to $p = 1$).*

### AM1a — 3-D Oblique Maxwell–Whistler Code Verification

<!--@include: ../_tables/amos-maxwell-orders.md-->

### AM1b — Non-Autonomous Stage-Time Order-Reduction Audit

<!--@include: ../_tables/amos-stage-time.md-->

### AM1c — 4-Grid Roache $\mathrm{GCI}_{21}$ Solution Verification & Coverage

<!--@include: ../_tables/amos-roache-gci.md-->

## Findings

- Every tested explicit Runge–Kutta scheme and two-step `leapfrog` achieves its theoretical temporal order directly
  against the 3-D continuum `AMOS` oblique Maxwell–Whistler oracle (`euler` $1.04$, `ssp-22` $2.00$, `leapfrog` $2.00$,
  `ssp-33` & `lsrk-33` $3.00$, `rk4` & `lsrk-54` $4.00$, `ssp-104` $3.99$), with `ssp-33` `Butcher` and `Shu-Osher 2R`
  agreeing across all $6 \times 32^3$ degrees of freedom to $2.95\times 10^{-15}$ relative ($13\,\epsilon_{\text{mach}}$).
- Evaluating time-dependent PDE sources or boundary data at frozen step time $t_n$ instead of `t_n + st%stage_time(k)*dt`
  collapses `ssp-33`, `rk4`, `ssp-54`, and `dopri-54` alike to first order ($\hat{p} = 1.01$), losing up to
  $8.2\times 10^{9}\times$ accuracy at $N_t = 32$.
- On the 3-D nonlinear viscous Burgers evolution, 4-grid Roache Solution Verification recovers observed orders
  $2.01, 2.82, 4.08$ with non-tautological asymptotic ratios $R_{\text{asym}} \in [0.91, 1.03]$, and on the exact
  Whistler probe $\mathrm{GCI}_{21}$ bounds the true error conservatively ($1.29\times$ and $1.19\times$).
