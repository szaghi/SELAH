---
title: P8 Controller stability
icon: ssp
---

# P8 Controller stability

| ID | Group | Type | Backends | Figure | Program |
|---|---|---|---|---|---|
| P8 | Properties | P | CPU (gfortran, nvfortran, ifx; R8P and R4P) | yes | `selah_vv_controller` |

## Case and scope

When the step is limited by stability rather than accuracy (a stiff term, a CFL limit), the step-size controller and
the solution form a coupled map: a step slightly too long amplifies the stiff mode, the error estimate grows, the
controller shortens the step, and so on. Whether that map settles at the stability boundary or oscillates, with a
rejection every few steps, is a property of the pair and of the controller together (Hall 1985; Hall & Higham 1988;
Hairer & Wanner II, IV.2).

On Hall's model problem $y' = \lambda y$ with an absolute tolerance, $u_n = \log\lvert y_n\rvert$ and $v_n = \log\Delta t_n$ obey
$u_{n+1} = u_n + \log\lvert R(z_n)\rvert$, and the error is $\log e_n = \log\lvert E(z_n)\rvert + u_n + \text{const}$,
$E = R - \hat R$. SELAH's controllers are Söderlind's filter ([Step control](/reference/step-control#the-controllers)),
with $k = \hat p + 1$. The map's fixed point has $\lvert R(z^*)\rvert = 1$. Linearised there, with
$a = d\log\lvert R\rvert/d\log\Delta t$ and $b = d\log\lvert E\rvert/d\log\Delta t$ at $z^*$, it is a $6 \times 6$ matrix
(the filter reads three errors and two step ratios), and the fixed point is stable when its spectral radius is below 1.
`notes/analysis.py` computes it for every pair at the end of its stability interval on the negative real axis.
Not modelled: `dopri-853` (its estimate combines two), `bs-54` (two estimates, both must pass).

## Setup

| Item | Value |
|---|---|
| Problem | $y' = -L y$, $y(0)$ such that $\lvert E(z^*)\rvert\,\lvert y\rvert$ is half the tolerance, $L = 2000$, rtol = atol = $10^{-4}$ |
| Step | starts at $\Delta t^* = \lvert z^*\rvert / L$; 4000 steps of $\Delta t^*$ |
| Observed | the last 1000 accepted steps: settled when $\lvert\Delta t_{n+1}/\Delta t_n - 1\rvert < 0.05$ and no rejection |
| Asserted | every pair–controller predicted stable (radius $< 0.98$) settles, every one predicted unstable ($> 1.02$) does not; the marginal ones are listed |
| Also run | a cold start ($\Delta t^*/10$, $y = 1$): its agreement printed, not asserted |

## Program

```bash
./exe/selah_vv_controller
python3 -I notes/analysis-check.py --controller-fortran > src/tests/selah_vv_controller_points.INC   # the predictions
```

## Results

![Controller stability](/verification/controller-stability.png)
*The spectral radius of the linearised controller–solution map at the real-axis stability boundary, per pair and
controller: below 1 (blue) the step settles at the boundary, above 1 (red) it oscillates.*

<!--@include: ../_tables/controller.md-->

210 of 210 non-marginal predictions observed in R8P and in R4P, 54 pairs with 4 controllers each (6 marginal:
`heun-euler-21` with `elementary`, 1.000; `verner-87e` with `h211b`, 0.993; `zonneveld-43` with `h211b`, 1.008;
`higham-hall-54` with `h211b`, 1.020; `kcl-54-2r` with `pi42`, 1.001; `midpoint-ex-6` with `pi42`, 1.019).

## Findings

- **`pi` and `pi42` settle where `elementary` oscillates** for most pairs, as Hairer & Wanner's analysis of the PI
  controller predicts. Exceptions: `bs-32`, `verner-65r`, `fehlberg-78`, `verner-78a`, `verner-87e` and `verner-89`
  settle with `elementary` too.
- **`h211b` oscillates at the stability boundary** with every pair but `verner-87e` (radius 1.02 to 1.39): its filter is
  built to smooth the step sequence in the asymptotic range, not to damp the stiff mode.
- **Three pairs oscillate with every controller**, or nearly: `tsit-pap-86` (its error polynomial nearly vanishes at
  $z^*$, $b = 39$: radius 1.05 to 4.34), `enright-ver-87` ($b < 0$: the estimate shrinks as the step grows, radius 1.20
  to 1.59) and `ssp-43` (1.05 with `pi`, its best). On a stiff problem, choose another pair for them.
- **The extrapolation pairs (#18) settle with `pi`**: `euler-ex-3` to `-6` at 0.76 to 0.77, `midpoint-ex-6` and
  `-8` at 0.87 and 0.81. With `elementary` and `h211b` they oscillate (1.02 to 1.25). `midpoint-ex-4`, whose estimate
  is two orders below its solution, oscillates with every controller (1.07 to 1.47).
- **The analysis is local.** From a cold start ($\Delta t^*/10$, $y = 1$), `verner-89` with `elementary` (radius 0.95,
  but $a = 19.8$, $b = 20.8$: $\lvert R\rvert$ reaches 5.3 at $1.1\,z^*$) falls into a limit cycle instead of the fixed point.
- **A forced problem is not the model.** On $y' = -L(y - \cos t) - \sin t$ the error of the smooth solution adds to the
  stiff mode's, and where $\lvert E(z^*)\rvert$ is large (`tsitouras-98`: 247) it limits the step below $\Delta t^*$: the
  forced runs disagreed with the prediction for 4 of 130 combinations, the model problem's for none.
