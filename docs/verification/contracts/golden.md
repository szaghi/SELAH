---
title: C4 Golden regression
icon: selah
---

# C4 Golden regression

| ID | Group | Type | Backends | Figure | Program |
|---|---|---|---|---|---|
| C4 | Contracts | C | CPU (gfortran, nvfortran, ifx; debug and optimised; R8P and R4P; LFortran, R8P); GPU (NVIDIA A30 and RTX 4070, OpenACC; A30, OpenMP offload), the lines of the device kernels | no | `selah_test_golden`, `selah_test_golden_device` |

## Case and scope

The verification cases assert orders, properties and bounds. A change of a few ulp, or an error that grows inside its
bound, passes them. The golden test pins the values themselves: what every Runge–Kutta scheme in every form, every
splitting and every kernel computes on fixed inputs, since v3 the additions of v0.3.0 too: the leapfrog form, the
exact decay (`decay=`), the stage currents (`lookahead`, `stage_current`), each pusher and the kernels v0.3.0 added;
since v4 the Runge–Kutta schemes ported from FOODIE (#10), then the multistep schemes (v5, v6), the tableaux of #11
(v7), the Nordsieck form (v8), the second-order systems (v9), the Magnus schemes (v10), the diagonally implicit
schemes (v11), the IMEX pairs (v12), the low-storage IMEX form with the schemes added after v12 (v13), and the schemes
of #14's phase 2 with the KCL and 3S* forms (v14), the Runge–Kutta–Chebyshev schemes of its phase 3 (v15), and its IMEX multistep schemes (v16), the downwind SSP schemes of #16 (v17), the extrapolation and deferred-correction schemes of #18 (v18), and the fully implicit schemes of #17 with SELAH's solve (v19), and their four-stage members of #19 (v20); since v21 the per-cell Newton kernels at every block width, the Newton block update and `newton_firk_update`, which no earlier case reached.

## Setup

| Item | Value |
|---|---|
| Cases | 954: v2's 41, v3's 76, v4's 43, then those of v5 to v21 (the Findings say what each adds); by kind `rk` 219, `split` 4, `box` 28, `flat` 9, `leapfrog` 6, `decay` 20, `current` 36, `push` 24, `multistep` 97, `nordsieck` 17, `nystrom` 6, `stormer` 32, `magnus` 9, `dirk` 106, `imex` 106, `firk` 9, `newton` 226. v2's: every Runge–Kutta scheme in every form it has (3 steps of a periodic linear system, 32 values; its operator is 0.25 times GIDEON's centred second derivative plus 0.125 u); every splitting (3 steps of a partitioned linear system); every kernel, box V_FIRST unmasked and V_LAST masked, and flat. v3's: in the table below |
| Inputs | exact in binary: dyadic values $((37i + 11s) \bmod 61 - 30)/32$ and dyadic coefficients, rates and steps (no libm, no random numbers), so the inputs are the same bits on every compiler and option. The library's own constants (the tableaux, the leapfrog's $\nu = 0.2$, $\alpha = 0.53$) are part of what is pinned |
| Files | `src/tests/golden/selah_golden_v21.txt` (R8P) and `selah_golden_r4_v21.txt` (R4P), 30528 values each, written by gfortran 16.2 `-O3` (compiler and options in the header). v21 is a fresh write: v20's 728 lines are v21's first 728, byte for byte, but for the nine Magnus lines, which v19 and v20 had copied from v18 and which take today's values (one or two units in the last place, #12 2.4's rounding). Before v21, v19's 725 lines were v20's first 725, byte for byte (copied from v19, for the reason just given), as v18's 719 are v19's first 719, byte for byte (copied from v18: a fresh write of today's code moves the nine Magnus lines by one or two units in the last place, #12 2.4's rounding, within the tolerance), as v17's 710 are v18's first 710, byte for byte, as v16's 707 are v17's first 707, byte for byte, as v15's 693 are v16's first 693, byte for byte, as v14's 633 are v15's first 633, byte for byte, as v13's 474 are v14's first 474, byte for byte, as v12's 410 are v13's first 410, byte for byte, as v11's 378 are v12's first 378, as v10's 340 are v11's first 340, as v9's 331 are v10's first 331, as v8's 293 are v9's first 293, as v7's 276 are v8's first 276, v6's 230 v7's first 230, v5's 192 v6's first 192, v4's 160 v5's first 160, v3's 117 v4's first 117 and v2's 41 v3's first 41. The older files (`selah_golden_v20.txt`, `selah_golden_r4_v20.txt`, 23296 values; v19's, 23200; v18's, 23008; v17's, 22720; v16's, 22624; v15's, 22176; v14's, 20256; v13's, 15168; v12's, 13120; v11's, 12096; v10's, 10880; v9's, 10592; v8's, 9376; v7's, 8832; v6's, 7360; v5's, 6144; v4's, 5120; v3's, 3744; v2's, 1312) are kept, never edited, and no longer read |
| Tolerance | $1000\,\varepsilon(R_P)$ relative to $\max(|v|, 1)$; every computed case must be in the file and every line of the file computed |
| Rule | a golden file is never edited. `selah_test_golden write FILE` refuses to overwrite one. A deliberate change of results, or new cases, get a new file (the next is v22) and a new default path in the test |

The cases v3 adds, each a line of 32 values:

| Cases | Lines | What they pin | Inputs |
|---|---|---|---|
| `leapfrog <scheme>` | 6 | for `leapfrog` and `leapfrog-raw`: q after the start-up step (one `ssp-22` step), q after 3 more leapfrog steps (unfiltered, and filtered with the scheme's $\nu$, $\alpha$), and the history after them | the linear system of the Runge–Kutta cases, $\Delta t = 1/16$ |
| `decay <scheme>` | 8 | every Runge–Kutta scheme, Butcher form, with `decay=lambda` (selah_kernels_exp through the stepper): the stage exponents $e^{c_i z}$, $\varphi_1$ in both of its branches, and $\lambda = 0$ | the linear system, 3 steps of $\Delta t = 1/16$; $\lambda = 0$ on every 4th cell, else $2^{i \bmod 11}$ (up to 1024: $\lambda\Delta t$ up to 64) |
| `current <scheme>` | 24 | every Runge–Kutta scheme: the linear system is the companion of a field $D' = -J$; at each stage its `lookahead` $U$, the deposit $H = (U^2 - y^2)/\Delta t$, the field's `stage_current` $J_k$. The sum of the look-ahead states, the sum of the stage currents (a wrong look-ahead row moves the $J_k$, not their weighted sum) and $D$ after the steps ($D + y^2$ is conserved to round-off) | 3 steps of $\Delta t = 1/16$, $D^0$ dyadic |
| `push <pusher> <layout>` | 24 | each pusher (`PUSHER_BORIS`, `PUSHER_BORIS_RELATIVISTIC`, `PUSHER_VAY`, `PUSHER_HIGUERA_CARY`) in both layouts: the $(x, u)$ of 16 particles, 3 lines each | 3 steps of $\Delta t = 1/8$, $c = 2$, fixed fields; dyadic $x$, $u$, $E$, $B$, $q$, $m$, other values per layout |
| `box`, `flat` | 14 | the kernels v0.3.0 added: `selah_leapfrog_step` filtered ($\nu = 1/4$, $\alpha = 3/4$) and unfiltered, box V_FIRST, box V_LAST masked (the history of the masked cells kept) and flat; `selah_stage_current`; `stage_state_exp_box` ($c = 1/2$) and `step_update_exp_box`; `selah_stage_state` with `masked_q` | the inputs of the v2 kernel cases; $\lambda$ as for `decay` |

The cases v4 adds, each a line of 32 values, for the ten Runge–Kutta schemes of #10's phase 1 (`lsrk-64` to
`lsrk-144`, the five embedded pairs) and two members of the linear-SSP family (`lssp-5`, `lssp-13-1`):

| Cases | Lines | What they pin | Inputs |
|---|---|---|---|
| `rk <scheme> <form>` | 19 | every form each scheme has: Butcher, Williamson 2N (`lsrk-*`), linear-SSP two-register (`lssp-*`) | v2's linear system, 3 steps |
| `decay <scheme>` | 12 | the exact decay through each scheme's Butcher form | as v3's |
| `current <scheme>` | 12 | the stage currents of `lsrk-64`, `lsrk-74`, `heun-euler-21` and `cash-karp-54`. Each $J_k$ is divided by $a_{k+1,k}$, so the stage currents amplify a rounding, and between gfortran and nvfortran (#10, G1) the sums of the $J_k$ differed by 822, 266 and 72 ε for `lsrk-144`, `lsrk-134` and `lsrk-124`, beyond $1000\,\varepsilon$ for `feagin-108` in R4P and for `lssp-13-1` ($a_{k+1,k} = 1/2$: $2^s$), against at most 33 ε for the four kept. `dopri-54` and `calvo-65` have none ($b_s = 0$) | as v3's |

The cases v21 adds, the per-cell Newton kernels (`src/tests/selah_golden_newton.INC`, its fields through FUNDAL's
`dev_alloc`); every block width 1 to 16, both layouts, 2 cells of dyadic inputs:

| Cases | Lines | What they pin | Inputs |
|---|---|---|---|
| `newton block w<n> <layout>` | 32 | one `newton_solver` NEWTON_BLOCK update: $y - (I - \gamma J)^{-1}(y - E - \gamma R)$, $2n$ values. Widths 1 to 14 run the exact-width kernels, 15 and 16 the class | $\gamma = 1/2$; $J_{11} = 1/\gamma$, so the (1,1) entry of $I - \gamma J$ is 0 and column 1 grows with the row: the elimination pivots |
| `newton firk <scheme> w<n> <layout> <part>` | 194 | one `newton_firk_update` with `gauss-2`, `radau-iia-3` and `radau-iia-4` (the kernels of 2, 3 and 4 stages): $Z$ after it, $2sn$ values, 32 a line (`<part>` 1 to 4). Exact up to 13, 11 and 10, the class above | $\Delta t = 1/2$; column 1 of $J$ grows with the row (the complex blocks pivot); with 3 stages $J_{11} = \gamma/\Delta t$, so the real block's (1,1) entry is 0 |

## Program

```bash
./exe/selah_test_golden                                    # from the source root, or with SELAH_SRC set
./exe/selah_test_golden write src/tests/golden/selah_golden_v22.txt   # only for a deliberate change, new file
./exe-r4/selah_test_golden write src/tests/golden/selah_golden_r4_v22.txt   # its R4P twin, from a tests-*-r4 build
```

## Results

Measured on 2026-12-19, v21 (30528 values), optimised builds, the night gate of v21 on the development machine (every
build's suite passed, 74/74 in R8P and 70/70 in R4P):

| Build | Bitwise | Largest relative difference |
|---|---|---|
| gfortran 16.2 (the writer), R8P and R4P | 30528 / 30528 | 0 |
| gfortran 16.2, OpenMP, 4 threads | 30516 / 30528 (the two Krylov Magnus cases: their reductions' order) | $7.8\cdot10^{-16}$ |
| ifx 2026.2 | 24864 / 30528 | $4.3\cdot10^{-15}$ |
| nvfortran 26.9 | 20143 / 30528 | $2.2\cdot10^{-14}$ |
| ifx 2026.2, R4P | 24984 / 30528 | $2.2\cdot10^{-6}$ |
| nvfortran 26.9, R4P | 20240 / 30528 | $7.4\cdot10^{-6}$ |
| LFortran 0.71.0-165 (the `lfortran-0.71` image), R8P | 30501 / 30528 | $7.8\cdot10^{-16}$ |

On the device, `selah_test_golden_device` computes the file's 507 lines that run through the device kernels (every
`rk <scheme> <form>`, `dirk <scheme> fixed-point`, `firk <scheme> solve`, and the 226 `newton` lines: 16224 values)
with every field in device memory, and compares them with the same file to the same tolerance; the caller's residual
is computed on the host, as in `selah_test_golden`. In a host build its values are `selah_test_golden`'s, bit for bit
(gfortran: 16224 / 16224). 2026-12-19, the code of the night's step 3:

| Build | Bitwise | Largest relative difference |
|---|---|---|
| NVIDIA A30, OpenACC (job 1375357) and OpenMP offload (job 1375359), R8P | 10374 / 16224 | $2.2\cdot10^{-14}$ |
| NVIDIA A30, OpenACC, R4P (job 1375358) | 10332 / 16224 | $8.9\cdot10^{-6}$ |
| GeForce RTX 4070, OpenACC, R8P and R4P (`--varset wsl`) | the A30's counts | the A30's |

The GPU's worst values ($2.19\cdot10^{-14}$, $8.88\cdot10^{-6}$) sit at the level of nvfortran's host build on the
whole file ($2.18\cdot10^{-14}$, $7.42\cdot10^{-6}$), ten times inside the tolerance.

The fresh write ends the copied Magnus lines: gfortran is bitwise again on every line. v21's 226 Newton lines bring no
larger difference: each build's worst is the one it had on v20.

Measured on 2026-12-16, v20 (23296 values), optimised builds, the code of #19's G2 (its night's gate on the G2 tree;
every build's suite passed, 74/74 in R8P and 70/70 in R4P). As at v19, the nine Magnus lines are v18's, which today's
code moves within $1.7\cdot10^{-15}$:

| Build | Bitwise | Largest relative difference |
|---|---|---|
| gfortran 16.2 (the writer), R8P | 23050 / 23296 (the nine Magnus cases' 246 values) | $1.7\cdot10^{-15}$ |
| gfortran 16.2, R4P | 23059 / 23296 | $8.3\cdot10^{-7}$ |
| gfortran 16.2, OpenMP, the machine's threads | 23040 / 23296 (ten more in the two Krylov Magnus cases: their reductions' order) | $1.7\cdot10^{-15}$ |
| ifx 2026.2 | 20189 / 23296 | $4.3\cdot10^{-15}$ |
| nvfortran 26.9 | 16330 / 23296 | $2.2\cdot10^{-14}$ |
| ifx 2026.2, R4P | 20251 / 23296 | $2.2\cdot10^{-6}$ |
| nvfortran 26.9, R4P | 16406 / 23296 | $7.4\cdot10^{-6}$ |

v20's three new lines (96 values, SELAH's solve with two complex blocks per cell) are bitwise in 96 of 96 with gfortran
in both precisions, 86 (ifx) and 79 (nvfortran) of 96 in R8P, 86 and 76 in R4P; each build's worst difference is the
one it had on v19.

Measured on 2026-12-15, v19 (23200 values), optimised builds, the code of #17's G2 (its night's gate on the G2 tree;
every build's suite passed, 74/74 in R8P and 70/70 in R4P). The nine Magnus lines are v18's, written before #12 2.4's
rounding: today's code moves their 246 values within $1.7\cdot10^{-15}$, as in the first table below:

| Build | Bitwise | Largest relative difference |
|---|---|---|
| gfortran 16.2 (the writer), R8P | 22954 / 23200 (the nine Magnus cases' 246 values) | $1.7\cdot10^{-15}$ |
| gfortran 16.2, R4P | 22963 / 23200 | $8.3\cdot10^{-7}$ |
| gfortran 16.2, OpenMP, 4 threads | 22954 / 23200 | $1.7\cdot10^{-15}$ |
| ifx 2026.2 | 20103 / 23200 | $4.3\cdot10^{-15}$ |
| nvfortran 26.9 | 16251 / 23200 | $2.2\cdot10^{-14}$ |
| ifx 2026.2, R4P | 20165 / 23200 | $2.2\cdot10^{-6}$ |
| nvfortran 26.9, R4P | 16330 / 23200 | $7.4\cdot10^{-6}$ |

v19's six new lines (192 values, SELAH's solve with its complex blocks) are bitwise in 192 of 192 with gfortran in
both precisions, 177 (ifx) and 178 (nvfortran) of 192 in R8P, 179 and 160 in R4P; each build's worst difference is
the one it had on v18.

Measured on 2026-12-14, v18 (23008 values), optimised builds, the code of #12's G2 (its night's gate on the tree of
2.4; every build's suite passed, 69/69 in R8P and 65/65 in R4P). #12's Padé degree from the norm moved the nine Magnus
cases (dense and Krylov) at rounding level, within $1.7\cdot10^{-15}$ of v18 in R8P:

| Build | Bitwise | Largest relative difference |
|---|---|---|
| gfortran 16.2 (the writer), R8P | 22762 / 23008 (the nine Magnus cases' 246 values move) | $1.7\cdot10^{-15}$ |
| gfortran 16.2, R4P | 22771 / 23008 | $8.3\cdot10^{-7}$ |
| gfortran 16.2, OpenMP, 4 threads | 22761 / 23008 | $1.7\cdot10^{-15}$ |
| ifx 2026.2 | 19926 / 23008 | $4.3\cdot10^{-15}$ |
| nvfortran 26.9 | 16083 / 23008 | $2.2\cdot10^{-14}$ |
| ifx 2026.2, R4P | 20018 / 23008 | $2.2\cdot10^{-6}$ |
| nvfortran 26.9, R4P | 16254 / 23008 | $7.4\cdot10^{-6}$ |

Measured on 2026-12-14, v18 (23008 values), optimised builds, the code of #18's G1 (its night's gate on the tree of
1.4; every build's suite passed, 69/69 in R8P and 65/65 in R4P):

| Build | Bitwise | Largest relative difference |
|---|---|---|
| gfortran 16.2 (the writer), R8P and R4P | 23008 / 23008 | 0 |
| gfortran 16.2, OpenMP, 4 threads | 22954 / 23008 (the OpenMP reductions vary from run to run) | $7.8\cdot10^{-16}$ |
| ifx 2026.2 | 20147 / 23008 | $4.3\cdot10^{-15}$ |
| nvfortran 26.9 | 16166 / 23008 | $2.2\cdot10^{-14}$ |
| ifx 2026.2, R4P | 20223 / 23008 | $2.2\cdot10^{-6}$ |
| nvfortran 26.9, R4P | 16386 / 23008 | $7.4\cdot10^{-6}$ |

v18's nine new lines (288 values) are bitwise in 288 of 288 with ifx in both precisions and in 213 of 288 with
nvfortran in both (each count less v17's, on the same code for v17's lines); each build's worst difference is the one
it had on v17.

Measured on 2026-12-14, v17 (22720 values), optimised builds, the code of #16's G1 (its night's gate on the G1 tree;
every build's suite passed, 69/69 in R8P and 65/65 in R4P):

| Build | Bitwise | Largest relative difference |
|---|---|---|
| gfortran 16.2 (the writer), R8P and R4P | 22720 / 22720 | 0 |
| gfortran 16.2, OpenMP, 4 threads | 22665 / 22720 (the OpenMP reductions vary from run to run) | $7.8\cdot10^{-16}$ |
| ifx 2026.2 | 19859 / 22720 | $4.3\cdot10^{-15}$ |
| nvfortran 26.9 | 15953 / 22720 | $2.2\cdot10^{-14}$ |
| ifx 2026.2, R4P | 19935 / 22720 | $2.2\cdot10^{-6}$ |
| nvfortran 26.9, R4P | 16173 / 22720 | $7.4\cdot10^{-6}$ |

v17's three new lines (96 values) are bitwise in 96 of 96 with ifx in both precisions and in 94 of 96 (R8P) and 87 of
96 (R4P) with nvfortran; every worst value is v16's.

Measured on 2026-12-13, v16 (22624 values), optimised builds, the code of #15 (its G5 matrix on 9784c93; every build's
suite passed, 68/68 in R8P and 64/64 in R4P):

| Build | Bitwise | Largest relative difference |
|---|---|---|
| gfortran 16.2 (the writer), R8P and R4P | 22624 / 22624 | 0 |
| gfortran 16.2, OpenMP, 4 threads | 22572 / 22624 (22568 to 22596 from run to run: the OpenMP reductions) | $7.8\cdot10^{-16}$ |
| ifx 2026.2 | 19763 / 22624 | $4.3\cdot10^{-15}$ |
| nvfortran 26.9 | 15859 / 22624 | $2.2\cdot10^{-14}$ |
| ifx 2026.2, R4P | 19839 / 22624 | $2.2\cdot10^{-6}$ |
| nvfortran 26.9, R4P | 16086 / 22624 | $7.4\cdot10^{-6}$ |

Before #15, nvfortran's counts were 15868 and 16092. #15's 2.2 sums a Butcher row over its nonzero coefficients only.
nvfortran's host build rounds those sums differently from the full ones in 35 lines, the `rk <scheme> butcher` cases
of the tableaux with zeros. Each worst value is the one measured before. gfortran and ifx are unchanged. The owner
accepted the new counts on 2026-12-13: they are the counts nvfortran's builds now keep.

Measured on 2026-12-06, v13 (15168 values), optimised builds (#13's 4.3, the tree 21b11c3fbd90; every build's suite
passed, 62/62 in R8P and 58/58 in R4P):

| Build | Bitwise | Largest relative difference |
|---|---|---|
| gfortran 16.2 (the writer), R8P and R4P | 15168 / 15168 | 0 |
| gfortran 16.2, OpenMP, 4 threads | 15113 / 15168 | $7.8\cdot10^{-16}$ |
| ifx 2026.2 | 13283 / 15168 | $4.3\cdot10^{-15}$ |
| nvfortran 26.9 | 10897 / 15168 | $5.6\cdot10^{-15}$ |
| ifx 2026.2, R4P | 13509 / 15168 | $2.2\cdot10^{-6}$ |
| nvfortran 26.9, R4P | 11066 / 15168 | $3.9\cdot10^{-6}$ |

The 64 cases v13 adds bring no larger difference: each build's worst value is v12's, as v12's was v11's.

Measured on 2026-12-06, v12 (13120 values), optimised builds (#13's G3, the tree e75c24ac939d):

| Build | Bitwise | Largest relative difference |
|---|---|---|
| gfortran 16.2 (the writer), R8P and R4P | 13120 / 13120 | 0 |
| gfortran 16.2, OpenMP, 4 threads | 13068 / 13120 | $7.8\cdot10^{-16}$ |
| ifx 2026.2 | 11995 / 13120 | $4.3\cdot10^{-15}$ |
| nvfortran 26.9 | 9663 / 13120 | $5.6\cdot10^{-15}$ |
| ifx 2026.2, R4P | 12078 / 13120 | $2.2\cdot10^{-6}$ |
| nvfortran 26.9, R4P | 9814 / 13120 | $3.9\cdot10^{-6}$ |

The 32 IMEX cases v12 adds bring no larger difference: each build's worst value is v11's.

Measured on 2026-12-05, v11 (12096 values), optimised builds (#13's G2, the tree 1cba78bf5183):

| Build | Bitwise equal | Worst relative difference |
|---|---|---|
| gfortran 16.2 (the writer), R8P and R4P | 12096 / 12096 | 0 |
| gfortran 16.2, OpenMP, 4 threads | 12043 / 12096 | $7.8\cdot10^{-16}$ |
| ifx 2026.2 | 11289 / 12096 | $4.3\cdot10^{-15}$ |
| nvfortran 26.9 | 9010 / 12096 | $5.6\cdot10^{-15}$ |
| ifx 2026.2, R4P | 11371 / 12096 | $2.2\cdot10^{-6}$ |
| nvfortran 26.9, R4P | 9132 / 12096 | $3.9\cdot10^{-6}$ |

The 38 DIRK cases v11 adds bring ifx's largest differences, R8P $4.3\cdot10^{-15}$ (v10's: $8.9\cdot10^{-16}$) and R4P
$2.2\cdot10^{-6}$ ($5.4\cdot10^{-7}$): the stage solves divide by $1 + \Delta t\,a_{ii}\,4$ and the recovered derivative
by $\Delta t\,a_{ii}$, which the compilers contract differently; nvfortran's worst values are v10's. With OpenMP 53 values differ (v10: 52 or 54,
as the threads fall, all in the two Krylov cases; the DIRK cases' kernels are elementwise, with no reduction).

Measured on 2026-12-04, v10 (10880 values), optimised builds (#6's G2, the tree ff900e92ee3f):

| Build | Bitwise equal | Worst relative difference |
|---|---|---|
| gfortran 16.2 (the writer), R8P and R4P | 10880 / 10880 | 0 |
| gfortran 16.2, OpenMP, 4 threads | 10828 / 10880 | $7.8\cdot10^{-16}$ |
| ifx 2026.2 | 10507 / 10880 | $8.9\cdot10^{-16}$ |
| nvfortran 26.9 | 8234 / 10880 | $5.6\cdot10^{-15}$ |
| ifx 2026.2, R4P | 10476 / 10880 | $5.4\cdot10^{-7}$ |
| nvfortran 26.9, R4P | 8343 / 10880 | $3.9\cdot10^{-6}$ |

The 9 Magnus cases v10 adds bring no larger difference in R8P: each worst value is v9's. With OpenMP the file is no
longer bitwise (v9's run was): every value that differs is in the two Krylov cases (52 in this run, 54 in another, as
the threads fall), whose inner products are reductions over the threads.

Measured on 2026-12-04, v9 (10592 values), optimised builds (#11's G6, the tree 496847c8d3a3):

| Build | Bitwise equal | Worst relative difference |
|---|---|---|
| gfortran 16.2 (the writer), R8P and R4P; with OpenMP | 10592 / 10592 | 0 |
| ifx 2026.2 | 10248 / 10592 | $4.4\cdot10^{-16}$ |
| nvfortran 26.9 | 8116 / 10592 | $5.6\cdot10^{-15}$ |
| ifx 2026.2, R4P | 10218 / 10592 | $2.7\cdot10^{-7}$ |
| nvfortran 26.9, R4P | 8181 / 10592 | $3.9\cdot10^{-6}$ |

The 38 second-order cases v9 adds bring no larger difference: each worst value is v8's.

Measured on 2026-12-04, v8 (9376 values), optimised builds (#11's G5, the tree 61bbc27aef77):

| Build | Bitwise equal | Worst relative difference |
|---|---|---|
| gfortran 16.2 (the writer), R8P and R4P; with OpenMP | 9376 / 9376 | 0 |
| ifx 2026.2 | 9032 / 9376 | $4.4\cdot10^{-16}$ |
| nvfortran 26.9 | 7021 / 9376 | $5.6\cdot10^{-15}$ |
| ifx 2026.2, R4P | 9002 / 9376 | $2.7\cdot10^{-7}$ |
| nvfortran 26.9, R4P | 7088 / 9376 | $3.9\cdot10^{-6}$ |

The 17 Nordsieck cases v8 adds bring no larger difference: each worst value is v7's.

Measured on 2026-12-04, v7 (8832 values), optimised builds (#11's G2, the night's snapshot 09):

| Build | Bitwise equal | Worst relative difference |
|---|---|---|
| gfortran 16.2 (the writer), R8P and R4P; with OpenMP | 8832 / 8832 | 0 |
| ifx 2026.2 | 8493 / 8832 | $4.4\cdot10^{-16}$ |
| nvfortran 26.9 | 6558 / 8832 | $5.6\cdot10^{-15}$ |
| ifx 2026.2, R4P | 8464 / 8832 | $2.7\cdot10^{-7}$ |
| nvfortran 26.9, R4P | 6601 / 8832 | $3.9\cdot10^{-6}$ |

The 46 cases v7 adds, tableaux with entries in the hundreds among them, bring no larger difference: each worst value
is v6's.

Measured on 2026-12-03, v6 (7360 values), optimised builds (#10's G4, the tree 3de0e6bf2100):

| Build | Bitwise equal | Worst relative difference |
|---|---|---|
| gfortran 16.2 (the writer), R8P and R4P | 7360 / 7360 | 0 |
| ifx 2026.2 | 7021 / 7360 | $4.4\cdot10^{-16}$ |
| nvfortran 26.9 | 5263 / 7360 | $5.6\cdot10^{-15}$ |
| ifx 2026.2, R4P | 6992 / 7360 | $2.7\cdot10^{-7}$ |
| nvfortran 26.9, R4P | 5331 / 7360 | $3.9\cdot10^{-6}$ |

The 38 cases v6 adds bring no larger difference: each worst value is v5's.

Measured on 2026-12-03, v5 (6144 values), optimised builds (#10's G3, the tree d865e0647b84):

| Build | Bitwise equal | Worst relative difference |
|---|---|---|
| gfortran 16.2 (the writer), R8P and R4P | 6144 / 6144 | 0 |
| ifx 2026.2 | 5805 / 6144 | $4.4\cdot10^{-16}$ |
| nvfortran 26.9 | 4642 / 6144 | $5.6\cdot10^{-15}$ |
| ifx 2026.2, R4P | 5793 / 6144 | $2.7\cdot10^{-7}$ |
| nvfortran 26.9, R4P | 4669 / 6144 | $3.9\cdot10^{-6}$ |

Measured on 2026-12-01, v3 (3744 values; in brackets, v2's 1312 among them):

| Build | Bitwise equal | Worst relative difference |
|---|---|---|
| gfortran 16.2, optimised (the writer) and debug | 3744 / 3744 (1312) | 0 |
| ifx 2026.2, optimised | 3611 / 3744 (1312) | $4.1\cdot10^{-16}$ |
| ifx 2026.2, debug | 3708 / 3744 (1312) | $1.7\cdot10^{-18}$ |
| nvfortran 26.9, optimised | 3165 / 3744 (1247) | $1.7\cdot10^{-15}$ |
| nvfortran 26.9, debug | 3157 / 3744 (1247) | $1.7\cdot10^{-15}$ |
| gfortran 16.2, R4P (the writer of the R4P file) | 3744 / 3744 (1312) | 0 |
| ifx 2026.2, R4P | 3551 / 3744 (1312) | $1.8\cdot10^{-7}$ |
| nvfortran 26.9, R4P | 3138 / 3744 (1233) | $1.4\cdot10^{-6}$ |

The worst difference is about 8 $\varepsilon$ in R8P and 11 $\varepsilon$ in R4P (nvfortran, in the sums of the stage
currents, which amplify a rounding up to 25 times), two orders of magnitude inside the tolerance.

## Findings

- **v13 (2026-12-06).** New cases, not new results: the schemes added after v12 and every low-storage IMEX form
  (#13, 4.3). Kennedy and Carpenter's 2019 ESDIRKs (`kc-esdirk-437`, `kc-esdirk-548`) as v11's two cases; the nine
  pairs of 4.1 (`cb-2` to `cb-4`, `cn-rkw3`) and Kennedy and Carpenter's 2019 pairs (`kc-ark-437`, `kc-ark-548`) as
  v12's two cases; and each of the 19 pairs of depth 2 or 3 once more in `FORM_IMEX_LOW_STORAGE`, the same two cases
  (`imex <name> low-storage fixed-point`, `imex <name> low-storage solve`): 64 lines. The low-storage lines pin the
  ring of $K^{\mathrm E}$, $K^{\mathrm I}$ registers and the running sum themselves; `selah_test_imex` compares that
  form to the Butcher form within 64 $\varepsilon$, a check both forms pass if they drift together. v12's 410 lines are
  v13's first 410 byte for byte, in both precisions; gfortran reproduces v13 bitwise in both.
- **v12 (2026-12-06).** New cases, not new results: the IMEX pairs of #13 (`IMEX_SCHEMES`), two cases each, three
  steps of 1/16 of $y' = Ly - 4y$ with $L$ the linear system's operator taken explicitly (`rhs_register()`) and
  $-4y$ implicitly (`rhs_implicit_register()`): with the default fixed-point stages (the interleaved registers, the
  explicit residual on a row's last iteration) and with the caller's exact solve of every implicit stage, then
  $L$ at the solution (the recovered $K^{\mathrm I}$). v11's 378 lines are v12's first 378 byte for byte, in both
  precisions; gfortran reproduces v12 bitwise in both. The other builds' measurement of v12 is #13's G3.
- **v11 (2026-12-05).** New cases, not new results: the diagonally implicit Runge–Kutta schemes of #13
  (`DIRK_SCHEMES`), two cases each (kind `dirk`, 38 cases): three steps of 1/16 of the linear system with the default
  fixed-point stages, which pin the stage states $E_i$, the iterations and the update; and three steps of 1/16 of
  $y' = -4y$ per cell with the caller's exact solve of every implicit stage, $U = E/(1 + \Delta t\,a_{ii}\,4)$, which
  pins the recovered derivative $K_i = (Y_i - E_i)/(\Delta t\,a_{ii})$. v10's 340 lines are v11's first 340 byte for
  byte, in both precisions; gfortran reproduces v11 bitwise in both. The other builds' measurement of v11 is #13's G2.
- **v10 (2026-12-04).** New cases, not new results: the commutator-free Magnus schemes of #6 (`magnus_stepper`).
  Each scheme of `MAGNUS_SCHEMES` with the dense action on 16 cells of a $2 \times 2$ block,
  $A_k = \begin{pmatrix} -1/8 & 1/4 + i/64 + c_k/8 \\ -1/4 & 1/16 \end{pmatrix}$ at node $k$ in cell $i$ (dyadic but
  for the Gauss nodes $c_k$), three steps of 1/16, its $y$ (kind `magnus`, 7 cases); `cf4-2` and `cf8-11` with the
  Krylov action on $y' = (1 + t/2)\,Ly$, the linear system's operator, three steps of 1/16 (2 cases). The Padé
  approximant uses no libm: the dense cases pin the coefficients, the kernel's scaling and squaring and its solve; the
  Krylov cases pin the Arnoldi process, its estimate and the host exponential. v9's 331 lines are v10's first 331 byte
  for byte, in both precisions. The other builds' measurement of v10 is #6's G2.
- **v9 (2026-12-04).** New cases, not new results: the second-order systems of #11's phase 6 on $q'' = Lq$, the same
  operator. Each Runge–Kutta–Nyström scheme of `NYSTROM_SCHEMES`, three steps of 1/16 from $q_0$ and $p_0 = q_0/2$
  (its $q$ and its $p$: kind `nystrom`, 6 cases); each `stormer-<k>` and `cowell-<k>`, $k$ = 1 to 16, four steps of
  1/16 from the history $y_{-1} = q_0$, $f_{-j} = Lq_0$, Cowell's implicit stage through the default fixed-point
  stages (kind `stormer`, 32 cases). v8's 293 lines are v9's first 293 byte for byte, in both precisions.
- **v8 (2026-12-04).** New cases, not new results: the Nordsieck form of #11's phase 5 (`nordsieck_stepper`), Adams
  of orders 1 to 12 and BDF of orders 1 to 5 on the linear system, each started at its order from the exact Taylor
  columns ($z_j = h^j L^j y_0 / j!$), then four steps of the scripted sequence 1/16, 3/32, 1/16, 1/32 (the columns
  rescaled between steps) through the default fixed-point stages. v7's 276 lines are v8's first 276 byte for byte,
  in both precisions.
- **v7 (2026-12-04).** New cases, not new results: the explicit Runge–Kutta tableaux of #11's phase 2 (the 45 schemes
  after v4's in `RK_SCHEMES`, from `runge-2` to `bs-54`), three steps of the linear system in every form each has
  (`ssp-43` also in the two-register form). v6's 230 lines are v7's first 230 byte for byte, in both precisions: the
  catalogue's growth, the new kernels and the second estimate moved no value.
- **v6 (2026-12-03).** New cases, not new results: the implicit multistep schemes of #10's phase 4 (`am-0` to
  `am-15`, `abm-1` to `abm-16`, `bdf-1` to `bdf-6`), through `FORM_MULTISTEP` by fixed-point stages with their default
  iterations, as v5's cases: the start-up (or, for `am-12` to `am-15` and `abm-12` to `abm-16`, the history written),
  then three steps, at a dyadic step inside the bounds of the iterated step. v5's 192 lines are v6's first 192 byte for
  byte, in both precisions: the root machinery's generalisation and its Aberth fix moved no value.
- **v5 (2026-12-03).** New cases, not new results: the multistep schemes of #10's phases 2 and 3 (`ab-1` to `ab-16`,
  the eight SSP linear multistep schemes, the three multistep-multistage ones), each through `FORM_MULTISTEP` with its
  start-up and then three steps of its own, and the five variable-step ones again on a step alternating 1/16 and 3/32.
  v4's 160 lines are v5's first 160 byte for byte, in both precisions: no value of v4 moved, though the leapfrog's
  history went onto the multistep form's bookkeeping.
- **v4 (2026-12-03).** New cases, not new results: the ten Runge–Kutta schemes and the linear-SSP family ported from
  FOODIE (#10, phase 1). v3's 117 lines are v4's first 117 byte for byte, in both precisions: no value of v3 moved,
  although step 1.1 moved the axis bounds into R8P (they are not among the pinned values) and widened every list of
  scheme names. Until v4, the test kept its cases on v3's eight schemes, so that every step of #10's phase 1 was
  compared with v3 bitwise.
- **v3 (2026-12-01).** New cases, not new results: the additions of v0.3.0, which the audit of issue #7 found
  unpinned (its follow-up, issue #7, D4; done in issue #8, step 1.2). v2's 41 lines are v3's first 41 byte for byte,
  in both precisions (the same compiler and options wrote both): no value of v2 moved. The new cases check themselves
  as well as pin: in the `current` cases $D + y^2$ after the steps equals its initial value to $2.2\cdot10^{-16}$,
  the Gauss law of [C9](./stage-currents); the `leapfrog` start-up is the same for both schemes, as the filter waits
  for the first leapfrog step.
- **v2 (2026-11-19).** The linear system's operator became GIDEON's (issue #2): the same operator, written through
  `gideon_fd_d2_c2`, rounds differently. 12 of the 1312 R8P values moved by 1 ulp (worst relative difference
  1.11e-16) and 21 of the R4P values by about 1 ulp (1.49e-7), all in Runge–Kutta cases (the kernels and the
  splittings do not use the operator). Inside the tolerance, but a deliberate change of results: new files, v2,
  written by gfortran 16.2 `-O3`; v1 removed, nothing reads it.
- gfortran and ifx agree bit for bit on v2's 1312 values at every optimisation level: the kernels' private-sum-then-store
  order leaves the compilers nothing to reorder. On v3's new cases they differ in a few values: with ifx's debug build
  only where `exp` and `sinh` are called (`decay`, the exponential kernels: the two compilers' maths libraries); with
  its optimised build also in the stage currents and the relativistic pushers, which divide and take square roots.
  nvfortran contracts some products into fused multiply–adds, a rounding per affected value.
- In the mutation run of 2026-12-01 ([C6](./mutation)), on the 51 mutants of then, the golden test alone killed 40. The eleven it misses change
  what its cases do not record:
  - the SSP coefficient, the stage weight, the stages-on-q flags and the forward-Euler fractions;
  - a mask branch its masked case does not take;
  - a 13th-digit change of a 2N coefficient;
  - the unread Shu–Osher coefficient;
  - the leapfrog's `dt` check, what `initialize_companion` copies, the additive splitting's clocks.
- **v14 (2026-12-10, #14 phase 2).** New cases, not new results: the explicit schemes added after v13 (the classical
  tableaux and pairs, the SSP families, the Kennedy–Carpenter–Lewis and 3S* schemes) in every form each has, the KCL
  2R+/3R+ and 3S* forms included (68 `rk` cases), the 32 DIRKs added (tr-bdf2, norsett-sdirk-34, the sspirk families)
  as v11's two cases, and the Nyström and Milne–Simpson schemes as v5's multistep cases (27): 159 cases, 633 lines.
  v13's 474 lines are v14's first 474 byte for byte, in both precisions; gfortran reproduces v14 bitwise in both.
- **v15 (2026-12-11, #14 phase 3).** New cases, not new results: the 30 Runge–Kutta–Chebyshev schemes (`rkc1-<s>`,
  `rkc2-<s>`, $2 \le s \le 16$) as v2's `rk` case, in `FORM_RKC` and in the Butcher form (60 `rk` cases): 693 lines.
  v14's 633 lines are v15's first 633 byte for byte, in both precisions.
- **v16 (2026-12-11, #14 2.6).** New cases, not new results: the seven IMEX multistep schemes (`sbdf-1` to `sbdf-4`,
  `cnab`, `mcnab`, `cnlf`) as v12's two `imex` cases over 6 steps, the start-up pair's included, by the caller's solve
  and by the fixed-point stages (14 cases): 707 lines. v15's 693 lines are v16's first 693 byte for byte, in both
  precisions.
- **v17 (2026-12-14, #16 G1).** New cases, not new results: the three downwind SSP schemes (`ssp-downwind-75`,
  `-85`, `-95`) as v14's explicit schemes, in the one form each has (the Butcher form): 710 lines. The golden problem
  has no upwinding to reverse, so the caller's residual is written on every stage: a regression of the tableaux.
  v16's 707 lines are v17's first 707 byte for byte, in both precisions.
- **v18 (2026-12-14, #18 1.3).** New cases, not new results: the nine extrapolation and deferred-correction schemes
  (`euler-ex-3` to `-6`, `midpoint-ex-4`, `-6`, `-8`, `idc-3`, `idc-4`) as v14's explicit schemes, in the one form
  each has (the Butcher form): 719 lines. v17's 710 lines are v18's first 710 byte for byte, in both precisions.
- **v19 (2026-12-15, #17 G2).** New cases, not new results: the six fully implicit schemes of #17 (`gauss-2`, `-3`,
  `radau-iia-2`, `-3`, `lobatto-iiic-2`, `-3`) with SELAH's transformed solve (`solve_iteration`), on a linear system
  of two components per cell, $y' = B_i y$, $B_i = [[-1/8, 1/4 + i/64], [-1/4, -1/16]]$ on 16 cells (dyadic, its block
  the frozen Jacobian), 3 steps of 1/16 with two windows each (`iterations=2`, no convergence test: the same work on
  every compiler): 725 lines. v18's 719 lines are v19's first 719 byte for byte, in both precisions.
- **v20 (2026-12-16, #19 G2).** New cases, not new results: the four-stage fully implicit schemes of #19 (`gauss-4`,
  `radau-iia-4`, `lobatto-iiic-4`) with SELAH's solve, two complex blocks per cell, as v19's case: 728 lines. v19's 725
  lines are v20's first 725 byte for byte, in both precisions (a fresh write moves the same nine Magnus lines as at v19).

  It is the cheapest net, and the least explanatory one: the case pages say *what* broke.
