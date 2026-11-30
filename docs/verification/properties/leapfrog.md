---
title: P6 Leapfrog filter
icon: ssp
---

# P6 Leapfrog filter

| ID | Group | Type | Backends | Figure | Program |
|---|---|---|---|---|---|
| P6 | Properties | P | CPU (gfortran, nvfortran, ifx; R8P, R4P); GPU for `selah_test_leapfrog` (A30 and RTX 4070, [C5](/verification/contracts/device)); `selah_vv_leapfrog` host only | no | `selah_vv_leapfrog`, `selah_test_leapfrog` |

## Case and scope

What the Robert–Asselin–Williams filter must guarantee besides accuracy ([A9](../accuracy/leapfrog)): it damps the
computational mode by the analytic factor, it conserves the three-level mean when $\alpha = 1/2$, and it leaves the
data it should not touch alone.

## Setup

| Property | How it is checked | Program |
|---|---|---|
| computational-mode damping | one step from the computational eigenvector multiplies history and state by the computational root of Williams's eq. (11), to $10^{-12}$, at three values of $\omega\Delta t$; at $\omega\Delta t \to 0$ the root is $\nu - 1$: a damping of $1 - \nu$ per step (0.8 for $\nu = 0.2$), none unfiltered | `selah_vv_leapfrog` |
| three-level mean, $\alpha = 1/2$ | $U^n + U^{n+1}$ (history plus state after the step) equals $U^n + (U^{n-1} + 2\Delta t R)$ to 10 ε at every one of 50 steps | `selah_vv_leapfrog` |
| a linear sequence is not filtered | 1, 2, 3 through one filtered step: unchanged; ADAM's filter, $\tfrac{\nu}{2}(U^n - U^{n+1})$, moves it by $-0.1$ | `selah_test_leapfrog` |
| $\nu = 0$ is the plain leapfrog | the kernel's unfiltered variant bitwise $h = q$, $q = h + 2\Delta t\,r$ | `selah_test_leapfrog` |

## Program

```bash
./exe/selah_vv_leapfrog ; ./exe/selah_test_leapfrog
```

## Results

The computational factors match the roots to $5\cdot10^{-16}$; the mean changes by at most $1.2\cdot10^{-16}$ relative
per step ($6.9\cdot10^{-8}$ in R4P, within 10 ε).

## Findings

- The filter damps the computational mode at once, at any $\omega\Delta t$: $1 - \nu$ per step near 0. The plain
  leapfrog never damps it; its only control is the start-up's small excitation ($\approx\Delta t^4/16$ on an
  oscillation) or a periodic `restart_history()`.
- The mean-conserving filter is the most accurate one but unconditionally unstable on the imaginary axis (bound 0):
  `leapfrog-raw` takes $\alpha = 0.53$, Williams's compromise, stable up to $\omega\Delta t = 0.4371$.
