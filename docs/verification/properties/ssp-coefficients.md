---
title: P2 SSP coefficients
icon: ssp
---

# P2 SSP coefficients

| ID | Group | Type | Backends | Figure | Program |
|---|---|---|---|---|---|
| P2 | Properties | P | CPU (gfortran, nvfortran, ifx; R8P and R4P); the limiter also on the device | no | `selah_test_schemes`, `selah_test_tableau_forms`, `selah_vv_stability`, `selah_test_stage_euler`, `selah_test_downwind` |

## Case and scope

SELAH never types an SSP coefficient: `butcher(scheme)%ssp_coefficient` is computed from the scheme's Shu–Osher form,
$C = \min_{\beta_{ik} > 0} \alpha_{ik}/\beta_{ik}$, or 0 if any coefficient is negative. The case checks the computed
values against the published optimal ones. It also checks the function on hand-made forms, and the disc property
[A5](../accuracy/stability) derives from $C$.

## Setup

| Scheme | Published $C$ | Source | Effective $C/s$ |
|---|---|---|---|
| `euler`, `ssp-22`, `ssp-33` | 1 | Shu & Osher (1988); Gottlieb & Shu (1998) | 1, 0.5, 0.333 |
| `ssp-54` | 1.508 | Spiteri & Ruuth (2002) | 0.302 |
| `ssp-104` | 6 | Ketcheson (2008) | 0.6 |
| `ssprk-<s>2`, $3 \le s \le 16$ (#14) | $s - 1$ | Ketcheson (2008) | $1 - 1/s$ |
| `ssprk-93`, `ssprk-163` (#14) | 6, 12 | Ketcheson (2008) | 0.667, 0.75 |
| `ssp-63` (#14) | 3.51839230899685 | Ruuth (2006) | 0.586 |
| `rk4`, `lsrk-33`, `lsrk-54` | not SSP (0) | | |

Bounds: $|C - 1| \le 64\,\varepsilon$ for euler, ssp-22, ssp-33; $|C - 6| \le 64\,\varepsilon \cdot 6$ for ssp-104;
$|C - 1.508| < 5\cdot10^{-4}$ for ssp-54 (Spiteri & Ruuth publish $C$ to four digits; SELAH computes 1.5082 from their
15-digit coefficients); $|C - C_{\mathrm{published}}| \le 10^{-12} s$ for Ketcheson's families (`selah_test_schemes`; in
60 digits from the Butcher arrays they are exact, `notes/analysis-check.txt`), and within $10^{-12}$ of Ruuth's 15
digits for `ssp-63` (within $10^{-9}$ in 60 digits); exactly 0 for rk4 and the 2N schemes.

## The DIRK schemes

The same radius for the diagonally implicit schemes (their $A$ has a diagonal; $C$ can exceed what an explicit
scheme of the same stages reaches, and is unbounded for backward Euler):

| Scheme | $C$ | |
|---|---|---|
| `backward-euler` | ∞ (absolutely monotonic at $r = 10^{30}$) | every $r$ |
| `alexander-2` | $1 + \sqrt2 = 2.41421\ldots$ | within $10^{-30}$ |
| `trapezoid`, `gauss-1` | 2 | within $10^{-30}$ |
| `tr-bdf2` (#14) | $1 + \sqrt2$ | computed |
| `sspirk-<m>2`, $2 \le m \le 16$ (#14) | $2m$, as Ketcheson, Macdonald & Gottlieb (2009) publish | within $10^{-30}$ |
| `sspirk-<m>3`, $2 \le m \le 16$ (#14) | $m - 1 + \sqrt{m^2 - 1}$, as published | within $10^{-30}$ |
| every other DIRK of the catalogue | 0 | |

## The downwind SSP schemes

Ruuth & Spiteri's `ssp-downwind-75`, `-85`, `-95` (#16) have a negative weight, so their radius above is 0. With the
caller's downwind residual $\tilde F$ on the stages of negative weight their SSP coefficient is the radius of the
tableau of absolute values $|K|$ (a column has one sign: $K = K^+ - K^-$, $|K| = K^+ + K^-$, and the stages are a
convex combination of forward Euler steps with $F$ and backward ones with $\tilde F$; Ruuth & Spiteri 2004,
`notes/downwind.md`). The stepper's `ssp_coefficient()` reports it, computed at `initialize` by
`downwind_ssp_coefficient` from the typed tableau (never typed in), and `requires_downwind()` is true.

| Scheme | Printed $C$ | `notes/analysis-check.txt` (60 digits) | `ssp_coefficient()` (R8P) | $C/s$ |
|---|---|---|---|---|
| `ssp-downwind-75` | 1.178508348471858 | within $10^{-13}$ | within $2.1\cdot10^{-14}$ | 0.168 |
| `ssp-downwind-85` | 1.875684961641323 | within $10^{-13}$ | within $1.0\cdot10^{-14}$ | 0.234 |
| `ssp-downwind-95` | 2.695788289294857 | within $10^{-13}$ | within $4.1\cdot10^{-14}$ | 0.300 |

Bounds: within $10^{-13}$ of the printed 15 digits in R8P, $10^{-5}$ in R4P (`selah_test_downwind`). The library's
bisection does not count a violation below $16\,\varepsilon$, relative to the largest entry: the rounding of an entry
that vanishes at the optimum. The radius overshoots in proportion to that tolerance ($64\,\varepsilon$ gives
$1.7\cdot10^{-13}$ on SSP(9,5)), and $4\,\varepsilon$ reads the rounding as a violation ($C$ smaller by
$10^{-7}$). `stage_euler_fraction(k)` is $1/C$ on every stage of these schemes: their canonical Shu–Osher form at
$r = C$, $\beta = |K|(I + C|K|)^{-1}$, $\alpha = C\beta$, is nonnegative by the definition of $C$, and every ratio
$\beta_{ik}/\alpha_{ik}$ is $1/C$ (on a stage of $\tilde F$ the step is backward, $Y_k - f_k\Delta t\,\tilde F(Y_k)$).

The extrapolation and deferred-correction schemes of #18 have negative weights, so their radius is 0. None meets the
downwind condition either: `one_sign_columns` refuses each, for a column of both signs (`euler-ex-4` to `-6`,
`midpoint-ex-6`, `-8`, `idc-3`, `idc-4`) or a nonzero column with $b_k = 0$ (column 1 of `euler-ex-3` and
`midpoint-ex-4`).

## Program


```bash
./exe/selah_test_schemes ; ./exe/selah_test_tableau_forms
python3 -I notes/analysis-check.py > notes/analysis-check.txt   # C of every tableau, from its Butcher arrays
```

## Results

The values are those of the [stability table](../accuracy/stability) (column $C$), and every one matches.

## Per-stage forward-Euler steps

`stage_euler_fraction(k)` $= f_k = \max_{i>k} \beta_{ik}/\alpha_{ik}$, the forward-Euler step (a fraction of
$\Delta t$) that the residual of stage $k$ enters in the Shu–Osher form: the step a positivity limiter must make
admissible at stage $k$ ([reference](/reference/stepper#limiters-and-forward-euler-steps)). `selah_test_stage_euler` checks:

| Check | Bound |
|---|---|
| $f_k$ = 1 (euler, ssp-22, ssp-33), 1/6 (ssp-104), the row ratios of Spiteri & Ruuth's coefficients (ssp-54: 0.3918, 0.6631, 0.6631, 0.6631, 0.5844) | 100 ε |
| the same values in every storage form of the scheme (two-register, Ketcheson) | 100 ε |
| $\max_k f_k = 1/C$ | 100 ε |
| 0 for rk4, lsrk-33, lsrk-54; a planted form with a negative coefficient, or $\beta_{ik} > 0$ with $\alpha_{ik} = 0$ | exact |
| a stage entering two steps (planted: ratios 1 and 1/2) takes the larger | exact |
| $f_k = 1/C$ on every stage of the downwind schemes (`selah_test_downwind`) | 4 ε |
| the decay $u_i' = -\lambda_i u_i$, $\lambda_i \Delta t$ = 0.5, 2, 5, 20, the residual of stage $k$ scaled by $\min(1, 1/(\lambda \tau_k))$: every stage state $\ge 0$ with $\tau_k = f_k \Delta t$; some $< -0.1$ with $f_k \Delta t/2$; $\ge 0$ with $\Delta t$ | 100 ε |

Five mutants of the fractions (α/β for β/α; $f_k = 1$, ADAM's choice; the last row dropped; the last ratio instead of
the largest; $C = 1$) each fail the program.

## Findings

- **$C$ of a stored form is a lower bound; the tables print the scheme's.** `ssp_coefficient(so)` takes the minimum
  over the Shu–Osher coefficients SELAH stores, and another form of the same Butcher tableau can give a larger value.
  The tables print instead Kraaijevanger's radius of absolute monotonicity of the Butcher arrays (`notes/analysis.py`,
  `notes/analysis-check.txt`, #14), the scheme's SSP coefficient whatever its form: for every stored form of the
  catalogue the two agree within $1.4\cdot10^{-12}$ (the stored forms are the optimal ones), and the Butcher-form
  tableaux the stored function could not see are resolved: `heun-2` (and `heun-euler-21`, whose main tableau is
  Heun's) is SSP(2,2), $C = 1$; every other explicit tableau of the catalogue has $C = 0$.
- **The negativity test is scaled to the coefficients' precision.** At the optimum some entries of
  $K(I + rK)^{-1}$ are exactly 0 for the exact method; coefficients rounded to R8P (or published to 15 digits) leave
  them at $-10^{-17}$, and an absolute test at $10^{-40}$ read that as a violation: it lowered `ssp-54`'s radius by
  $4\cdot10^{-6}$ relative and `ssp-53`'s by $8\cdot10^{-9}$. The test is relative to the precision (exact: $10^{-40}$; $d$
  digits: $10 \cdot 10^{-d}$; R8P: $64\varepsilon$), and "not SSP" is decided at $r = \sqrt{\text{tol}}$, where a violation of
  order $r$ or $r^2$ (rk4's $-r/4$) is resolved.
- SSP(10,4) has the best effective coefficient in the catalogue: per residual evaluation it advances twice as far as
  SSP(5,4) at its strong-stability limit ([Cookbook](/cookbook/schemes#the-largest-strong-stability-preserving-time-step)).
