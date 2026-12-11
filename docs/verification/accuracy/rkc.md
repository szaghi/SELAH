---
title: A13 Runge–Kutta–Chebyshev
icon: order-conditions
---

# A13 Runge–Kutta–Chebyshev

| ID | Group | Type | Backends | Figure | Program |
|---|---|---|---|---|---|
| A13 | Accuracy | P | CPU (gfortran, nvfortran, ifx; R8P and R4P); GPU (A30 and RTX 4070, [C5](/verification/contracts/device)) | yes | `selah_test_rkc`, `selah_vv_rkc` |

## Case and scope

The Runge–Kutta–Chebyshev schemes of #14 (`rkc1-<s>`, `rkc2-<s>`, $2 \le s \le 16$, [Schemes](/reference/schemes#rkc))
in their five-register form, `FORM_RKC`, on the problem they are for: diffusion. Their coefficients are typed constants,
checked before they reach the library by `notes/rkc-check.py` (the order of the recurrence's Butcher arrays, the
real-axis limit $\beta(s)$ against its closed form to $10^{-41}$); `selah_test_rkc` checks the form against the
Butcher form, the stage count, the estimate and a rejected step.

What the case catches:
- **a wrong coefficient set**: the observed order of a scheme, or its stability limit, off its theory;
- **a wrong stage recurrence** in the form: a register read for the wrong $Y_{j-1}$, $Y_{j-2}$ or $F(Y_0)$ (the form
  equals its Butcher form in `selah_test_rkc`; here the order and the limit would move);
- **a limit typed for the wrong s**: the bisected step against $\beta(s)$ of each s.

## Setup

| Item | Value |
|---|---|
| Space operator | GIDEON's centred second derivative (`gideon_fd_d2_c2`), $u = 0$ in the ghost cells |
| Orders | $u_t = u_{xx} + 2$ on $(0, 1)$, 63 cells, from $x(1 - x) + \frac12\sin\pi x + \frac14\sin 3\pi x$ to $t = 0.05$, against the exact solution of the semi-discrete system (both modes are its eigenvectors); `rkc1-<s>` and `rkc2-<s>` for $s = 4, 8, 16$, six step counts doubling from the first stable one ($\rho\Delta t \le \beta(s)/1.05$); the bound: the last halving whose finer error is above $10^{-12}$ (R4P: above $10^{-4}$ with the error still falling; `rkc2-4` and `rkc2-8` have none, their errors meet single precision's rounding) within 0.1 of the order (R4P 0.4) |
| Stability limit | $u_t = \Delta u$ on the unit cube, $16^3$ cells, from its highest mode (amplitude $10^{-3}$), whose eigenvalue $\lambda_{max} = \frac{12}{h^2}\sin^2\frac{16\pi h}{2}$ is the spectral radius; the largest $\Delta t$ keeping the mode below twice its amplitude over 100 steps, bisected 14 times in $[0.9, 1.1]\,\beta(s)/\lambda_{max}$; the bound: within 1 % of $\beta(s)/\lambda_{max}$, $s = 2, 5, 9, 16$ of both kinds |
| Cost (recorded) | the 1-D problem on 255 cells to $t = 0.01$: `rkc2-<s>`, $s$ from `rkc_stages`, at the fewest steps (doubling) meeting an error of $10^{-5}$ (R4P $10^{-3}$), against `lsrk-144` at 0.99 of its stable step |
| A30 = CPU | `selah_test_rkc` prints each scheme's checksum (the sum of its 100-step solution, 17 digits): the A30's log against the host's ([C5](/verification/contracts/device)) |

## Program

```bash
fobis build --mode tests-gnu && ./exe/selah_test_rkc && ./exe/selah_vv_rkc
SELAH_VV_DIR=exe/vv-data ./exe/selah_vv_rkc      # report mode: rkc-orders.dat, rkc-stability.dat, rkc-cost.dat
```

## Results

Observed orders and the largest stable step (gfortran, R8P):

![The RKC schemes: orders on the heat equation and the largest stable step](/verification/rkc.png)

<!--@include: ../_tables/rkc-orders.md-->

<!--@include: ../_tables/rkc-stability.md-->

The cost at an error of $10^{-5}$ (gfortran, R8P, the development machine): `rkc2-12`, 32 steps, 384 residuals, error
$4.9\cdot10^{-6}$; `lsrk-144` at its stable step, 143 steps, 2002 residuals, error $10^{-13}$: 5.2 times the
residuals, and 4 times the host time, for an accuracy the problem did not ask for.

On the A30 (medooza job 1372734, nvfortran 26.9) every scheme's checksum in `selah_test_rkc` equals the host's
(gfortran 16.2) within $2.8\times10^{-14}$ relative: the device and the CPU step the same scheme to rounding.
The A30 benchmark (`selah_bench_stepper`, job 1372740 on gnode01, against the base run 1372739 on the same node, every
earlier operation within 0.28 %): a `rkc2-16` step through the stepper, 16 passes of `selah_rkc_stage` (6 field
accesses each), runs at 803 GB/s, 0.99 of `lsrk-54`'s Williamson 2N step (808 GB/s): 0.320 ms a stage against 0.259,
1.24 times, the ratio of their accesses (6 against 5) to 3 %.

## Findings

- **The step follows the accuracy.** At 32 steps `rkc2-12` meets $10^{-5}$; `lsrk-144` is held to
  $\Delta t \le 0.99\,\beta/\rho$ by its stability and spends its residuals on a stiffness the solution no longer has.
- **The limit is the theory's.** Every bisected step sits within 0.35 % above $\beta(s)/\lambda_{max}$: the mode grows
  by less than a factor 2 in 100 steps just past the limit, so the bisection lands a hair beyond it (largest for
  `rkc2-2`, whose $|P_s|$ leaves 1 slowest).
- **First order at the edge of stability.** `rkc1-16` at its first stable step (2 steps) is pre-asymptotic (the slow
  mode's $\lambda\Delta t = -0.25$); from the next halving on every scheme is at its order.
