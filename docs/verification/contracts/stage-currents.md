---
title: C9 Stage currents
icon: selah
---

# C9 Stage currents

| ID | Group | Type | Backends | Figure | Program |
|---|---|---|---|---|---|
| C9 | Contracts | C | CPU (gfortran, nvfortran, ifx; R8P and R4P); GPU (A30 and RTX 4070, [C5](/verification/contracts/device)) | yes | `selah_test_stage_current` |

## Case and scope

`lookahead(k)` and `stage_current(k)` make the weighted sums of a field's stage currents the charge-conserving current
of the particles' displacement to each stage ([reference](/reference/particles#charge-conserving-stage-currents)), so that
Gauss's law holds at every stage and step. The case checks it on a stencil-free model, every Runge–Kutta scheme.

## Setup

| Item | Value |
|---|---|
| Model | a particle $x' = v$, $v' = -x$ (a companion), a field $D' = -J$ (one cell), the deposit $H(x^n \to X) = (\sin X - \sin x^n)/\Delta t$: a nonlinear stand-in for Esirkepov's current; the conserved charge is $D + \sin x$ |
| Stage $k$ | the particle's residual; `lookahead(k)` $\to X$; $H$; `stage_current(k)` $\to J_k$; the field's residual $-J_k$; `stage_current_in_place(k)` on $H$ copied into the $k$-th register gives $J_k$ bitwise (#15 5.2) |
| Steps | 10 of $\Delta t = 0.3$, $x_0 = 0.7$, $v_0 = 0.4$, $D_0 = 0.2$ |
| Admissibility | the catalogue; ssp-33 with $a_{32} = 0$; strang |

## Program

```bash
./exe/selah_test_stage_current
SELAH_VV_DIR=exe/vv-data ./exe/selah_test_stage_current   # stage-currents.dat
```

## Results

![Gauss residual per stage](/verification/stage-currents.png)

*The Gauss residual in every stage state and after every step: with the stage currents, and with the direct deposit of each stage state's own current $\cos x\,v$ (report mode only, not a check).*

| Check | Result | Bound |
|---|---|---|
| $\lvert D + \sin x - (D + \sin x)^0\rvert$ in every stage state and after every step | at most 3.8e-15 (zhang-10; shanks-7b 2.9e-15, lsrk-144 2.4e-15), 0 for euler | 64 ε |
| `lookahead(k)` against the state of stage $k+1$ | bitwise, every scheme | exact |
| `lookahead(s)` against the step's result | to round-off | 8 ε |
| admissibility | 75 of the 115 explicit schemes yes (no for 40: `dopri-54`, `calvo-65` and the others with a zero $b_s$ or $a_{k+1,k}$); $a_{32} = 0$ no; strang no; every DIRK and IMEX pair no | exact |

Four mutants each fail it: the row $k$ in place of $k+1$, the look-ahead without the current stage's residual, the
current not divided by $a_{k+1,k}$, one term of the sum dropped.

## Findings

- The construction keeps the discrete Gauss law to round-off at every stage, in every admissible scheme (75 of the
  115 explicit ones; a DIRK or an IMEX pair takes no stage currents), with a nonlinear deposit: it needs nothing of the deposit but that it be a function of the end points.
