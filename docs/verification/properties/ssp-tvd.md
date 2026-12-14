---
title: P1 Strong stability (TVD)
icon: ssp
---

# P1 Strong stability (TVD)

| ID | Group | Type | Backends | Figure | Program |
|---|---|---|---|---|---|
| P1 | Properties | P | CPU (gfortran, nvfortran, ifx; R8P and R4P); the downwind schemes also on the device | yes, and a cast | `selah_vv_ssp_tvd`, `selah_test_downwind` |

## Case and scope

Strong stability is the reason SSP schemes exist. If a spatial operator keeps a convex functional bounded under a
forward-Euler step up to $\Delta t_{FE}$ (total variation, positivity, a maximum principle), an SSP scheme with
coefficient $C$ keeps it bounded up to $C\,\Delta t_{FE}$ (Gottlieb, Shu & Tadmor, 2001). The case checks that SELAH's
schemes, run through the stepper, deliver that property, and measures where it actually breaks.

What the case catches:
- **a scheme or coefficient that is not SSP as claimed**: the total variation grows below $\nu = C$;
- **a wrong SSP coefficient**: the bound is checked at the value `butcher(scheme)` reports.

## Setup

| Item | Value |
|---|---|
| Operator | first-order upwind for $u_t + u_x = 0$, periodic, 100 cells: forward Euler is TVD for $\nu \le 1$ |
| Data | a square wave ($u = 1$ on $(1/4, 1/2]$, 0 elsewhere) |
| Integrator | every scheme through the stepper, Butcher form with stages on q, 60 steps per CFL |
| Sweep | $\nu = 0.05\,C, 0.10\,C, \ldots, 2\,C$ (in units of 1 for the schemes that are not SSP) |
| Bound | for every SSP scheme and every $\nu \le C$, no step increases $TV$ by more than $1000\,\varepsilon\,TV_0$ |
| Reported | the first swept $\nu$ at which the total variation grows |

## Program

```bash
./exe/selah_vv_ssp_tvd
SELAH_VV_DIR=exe/vv-data ./exe/selah_vv_ssp_tvd     # ssp-tvd-sweep.dat, ssp-tvd-summary.dat, ssp-tvd-frames-*.dat
```

## Results

![TVD sweep](/verification/ssp-tvd.png)

*The largest one-step growth of the total variation over 60 steps, against the CFL. Left: the SSP schemes, with the
CFL in units of their coefficient; the dashed line is $\nu = C$. Right: the schemes without an SSP coefficient.*

<!--@include: ../_tables/ssp-tvd.md-->

<div class="selah-casts">
<figure class="selah-cast selah-cast-wide" style="--ar: 2">
<video class="light-only" autoplay loop muted playsinline poster="/verification/casts/ssp-tvd-light.png" aria-label="SSP(5,4) at the SSP limit and above its threshold"><source src="/verification/casts/ssp-tvd-light.webm" type="video/webm"><source src="/verification/casts/ssp-tvd-light.mp4" type="video/mp4"></video>
<video class="dark-only" autoplay loop muted playsinline poster="/verification/casts/ssp-tvd-dark.png" aria-label="SSP(5,4) at the SSP limit and above its threshold"><source src="/verification/casts/ssp-tvd-dark.webm" type="video/webm"><source src="/verification/casts/ssp-tvd-dark.mp4" type="video/mp4"></video>
<figcaption>SSP(5,4), 60 steps. At ν = C (left) the total variation (bottom) only falls. At 1.15 times the measured threshold (right) it overshoots in the first steps, the new extrema of a non-TVD step.</figcaption>
</figure>
</div>

## With a downwind residual

Ruuth & Spiteri's `ssp-downwind-75`, `-85`, `-95` ([Schemes](/reference/schemes#downwind-ssp), #16) are SSP of order 5
when the caller writes the downwind residual $\tilde F$ on their stages of negative weight
([Stepper](/reference/stepper#downwind-stages)). `selah_test_downwind` runs them through the stepper, on the host and
on the device, as `notes/downwind-proto.F90` ran them outside the library:

| Item | Value |
|---|---|
| Operators | $F_j = -(u_j - u_{j-1})/h$, forward Euler TVD for $\Delta t \le h$; $\tilde F_j = -(u_{j+1} - u_j)/h$, $u - \Delta t\,\tilde F(u)$ TVD for $\Delta t \le h$; 200 periodic cells |
| Data | a square wave and a negative bump, $TV_0 = 3$ |
| Integrator | the stepper, Butcher form, $\tilde F$ where `stage_residual_is_downwind(k)`, 400 steps at $\Delta t = C\,h$ ($C$ = `ssp_coefficient()`) |
| Bound | no step raises $TV$ by more than $10^{-12}\,TV_0$ ($10^{-5}$ in R4P) |
| Also | $F$ written on every stage (the caller's mistake): $TV$ grows at $C$; the onset of growth with $\tilde F$, $\nu = f\,C$, $f = 1.01, 1.02, \ldots$ |

![TV per step with downwinding](/verification/downwind-tv.png)

*Each step's change of the total variation, relative to $TV_0$ (log steps, symmetric log values). With $\tilde F$ at
$\nu = C$ (solid) no step raises it; at the onset (dashed) and with $F$ on every stage (dotted) the first step does,
at the discontinuities.*

| Scheme | $C$ | Largest one-step growth at $C$, $\tilde F$ | the same, $F$ on every stage | TV first grows at | Observed order |
|---|---|---|---|---|---|
| `ssp-downwind-75` | 1.178508 | $1.5\cdot10^{-16}$ | $4.8\cdot10^{-3}$ | $1.05\,C$ | 5.056 |
| `ssp-downwind-85` | 1.875685 | 0 | $5.2\cdot10^{-3}$ | $1.01\,C$ | 5.041 |
| `ssp-downwind-95` | 2.695788 | $1.5\cdot10^{-16}$ | 0 | $1.08\,C$ | 5.015 |

The orders are those of $y' = y(1 - y)$, $y(0) = 1/2$, to $t = 2$ ($\tilde F = F$: no upwinding there), the last
halving from 4 to 64 steps whose error stays above $10^{-12}$; the bound is $5 \pm 0.1$ in R8P (in R4P every error
is at the rounding, $6\cdot10^{-8}$, from 4 steps on: printed, not checked). Every value equals the
prototype's (`notes/downwind-proto.txt`). With $F$ on every stage, SSP(9,5)'s total variation does not grow at $C$ on
this problem (its $\tilde F$ stage weighs $b_5 = -0.06$): only the other two show the mistake here, and the test
checks it for them. The checksums after the 400 steps at $C$ and the logistic error at 64 steps are printed to 16
digits: on the A30 (jobs 1373529 and 1373531, OpenACC and OpenMP offload) they equal the host's within
$2.2\cdot10^{-14}$ ([C5 Device](/verification/contracts/device)).

## Findings

- Every SSP scheme is TVD up to its coefficient, as the theorem promises.
- On this *linear* operator euler, ssp-22, ssp-33 and ssp-104 lose the property at the first swept CFL above $C$,
  1.05 C (the sweep's resolution): their bound is sharp here. ssp-54 holds up to 1.25 C. $C$ is the bound valid for
  *every* operator that is TVD under forward Euler; a particular operator can tolerate more. **Do not size a step on a
  measured threshold.**
- With the downwind residual on their negative stages, the three order-5 schemes are TVD at $C$; written with $F$
  everywhere, SSP(7,5) and SSP(8,5) lose it at once. Their onsets (1.01 to 1.08 C) are as sharp as the order-4 schemes'.
- rk4 and lsrk-33 lose the TVD property just above $\nu = 1$, lsrk-54 at 1.7: without an SSP coefficient there is
  no guarantee at any $\nu$ for a nonlinear operator.
