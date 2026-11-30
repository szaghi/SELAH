---
title: A9 Leapfrog
icon: order-conditions
---

# A9 Leapfrog

| ID | Group | Type | Backends | Figure | Program |
|---|---|---|---|---|---|
| A9 | Accuracy | P | CPU (gfortran, nvfortran, ifx; orders in R8P) | yes | `selah_vv_leapfrog` |

## Case and scope

The leapfrog form ([Schemes](/reference/schemes#leapfrog)) with four filters, every run through the stepper, its start-up
step included: the plain leapfrog ($\nu = 0$), Robert–Asselin (RA: $\nu = 0.2$, $\alpha = 1$), the mean-conserving RAW
($\nu = 0.2$, $\alpha = 1/2$) and `leapfrog-raw` ($\nu = 0.2$, $\alpha = 0.53$). The case checks the orders Williams
(2009, Table 1) states, the measured amplification factors, and the stability bound the stepper reports.

## Setup

| Item | Value |
|---|---|
| Oscillation | $y' = iy$ as the rotation $X' = -Y$, $Y' = X$; 32 to 512 steps per unit time; the amplitude drift $\lvert\,\lvert y(2)\rvert/\lvert y(1)\rvert - 1\rvert$ (the amplitude error per unit time, Williams's measure), the amplitude error $\lvert\,\lvert y(1)\rvert - 1\rvert$ and the phase error $\lvert\arg y(1) - 1\rvert$ |
| Advection | $u_t + u_x = 0$, periodic, 32 cells, GIDEON's centred first derivative; one Fourier mode, which moves at the semi-discrete speed $\sin(2\pi\Delta x)/(2\pi\Delta x)$ exactly: the reference has no space error; $t = 0.5$, 64 to 1024 steps |
| Damped oscillation | $y' = (i - 0.2)\,y$, the plain leapfrog, $t = 1$ |
| Bound | an observed order within 0.15 of the declared one on the finest halving (two-sided: a filter not applied, order 2 where 1 is declared, fails) |
| Amplification factors | history and state set to an eigenvector of the in-place step, one step through the stepper, at $\omega\Delta t = 0.1$, 0.3 and 0.9 of the bound: both multiplied by the root of Williams's eq. (11), to $10^{-12}$ |
| Stability | at 0.99 and 1.01 times `imag_axis_bound()`, over the steps (at least 2000) that the faster growth needs to reach 100: the peak $\lvert y\rvert$ against its peak over the first tenth; no growth at 0.99, at least tenfold at 1.01 |

## Program

```bash
./exe/selah_vv_leapfrog
SELAH_VV_DIR=exe/vv-data ./exe/selah_vv_leapfrog   # leapfrog-orders.dat, leapfrog-modes.dat
scripts/run_vv.sh --only selah_vv_leapfrog         # the data, then the table and the figures below
```

## Results

![Leapfrog orders](/verification/leapfrog-orders.png)

<!--@include: ../_tables/leapfrog-orders.md-->

![Amplification factors](/verification/leapfrog-modes.png)

*The roots of Williams's eq. (11) against $\omega\Delta t$: the physical mode is the root nearer 1. Where the two
roots meet (RA at $\omega\Delta t = 1 - \nu/2$; past the bound for the others) the labels swap.*

One step on the eigenvectors reproduces both roots to $5\cdot10^{-16}$ for every filter. Stability: the plain
leapfrog is bounded at $0.99$ (peak $\lvert y\rvert$ 3.6, reached in the first tenth: the two modes nearly coincide
near the double root at 1) and grows from $1.01$; RA's bound is 0.9045, `leapfrog-raw`'s 0.4371.

## Findings

- **Williams's orders hold through the stepper**: phase 2 for every filter; amplitude drift 1 with RA and 3 with the
  mean-conserving filter; `leapfrog-raw` drifts at first order but 17 times less than RA.
- **The error at a fixed time is second order for every $\alpha \ne 1$, even $\alpha = 1/2$.** The stored state is the
  singly filtered value, displaced from the solution by $(\alpha-1)d = O(\nu(1-\alpha)\Delta t^2)$. That bias does not
  grow, so it leaves the drift's third order intact but sets the error of the state at any time: RAW-1/2's amplitude
  error at $t = 1$ is $1.1\cdot10^{-7}$ at 512 steps, its drift $1.2\cdot10^{-10}$. Williams's third order is the order
  of the amplification factor, not of the stored value.
- **`leapfrog-raw` has no clean order on advection** (1.81 down to 1.06): its amplitude error is first order with a
  constant $\propto \nu(\alpha - 1/2)$, which overtakes the second-order phase error as the step decreases.
- **The start-up keeps the orders**: every run above begins with the `ssp-22` step.
- **A damped problem through the plain leapfrog** keeps order 2 on a short horizon: its computational mode, unstable
  for any decay, starts at the round-off of the start-up.
