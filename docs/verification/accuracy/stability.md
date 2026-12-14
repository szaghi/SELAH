---
title: A5 Linear stability
icon: order-conditions
---

# A5 Linear stability

| ID | Group | Type | Backends | Figure | Program |
|---|---|---|---|---|---|
| A5 | Accuracy | P | CPU (gfortran, nvfortran, ifx; R8P and R4P); GPU (A30, `tests-nvf-oac`) | yes | `selah_vv_stability`, `selah_vv_internal` |

## Case and scope

For $y' = \lambda y$ a step multiplies $y$ by $R(z)$, $z = \lambda\Delta t$. For an explicit tableau $R$ is the
polynomial $R(z) = 1 + \sum_{j=1}^{s} b^T A^{j-1}\mathbf{1}\,z^j$. The case computes $R$ from `butcher(scheme)` itself,
so it verifies the library's coefficients, not a textbook's.

What the case catches:
- **a coefficient that breaks the order**: the first $p+1$ coefficients of $R$ must be $1/j!$;
- **a wrong scheme**: the limits on the axes must match the closed forms where they are known;
- **a wrong SSP coefficient**: an SSP scheme with coefficient $C$ must be stable on the disc $|z + C| \le C$.

## Setup

| Item | Value |
|---|---|
| Arithmetic | quadruple precision (R8P with nvfortran); the polynomial by Horner |
| Limits | bisection to $|R| = 1$ along the negative real and the imaginary axis, from 0 |
| Closed forms | euler, ssp-22: $-2$ and 0; ssp-33: $-2.512745$ and $\sqrt 3$; rk4: $-2.785294$ and $2\sqrt 2$ |
| 60-digit limits | the five 2N schemes ported from FOODIE (#10): the limits `notes/foodie-port-check.py` computes in 60 digits from the coefficients SELAH types, within $10^{-3}$ ($10^{-2}$ in R4P) |
| SSP disc | 720 points of the circle $|z + C| = C$ (the maximum principle covers its inside); real limit $\le -2C$ |
| Tolerance | coefficients and limits: $\max(10^{-9}, 1000\,\varepsilon(R_P))$; on the imaginary axis $|R| \le 1 + 64\,\varepsilon(R_P)$, the rounding of the coefficients; "no interval" (euler, ssp-22) allows the one this rounding opens, up to $(8 \cdot 64\,\varepsilon)^{1/4}$ |

## Program

```bash
./exe/selah_vv_stability
SELAH_VV_DIR=exe/vv-data ./exe/selah_vv_stability     # stability-<scheme>.dat (|R| on a grid), stability-summary.dat
```

## Results

![Stability regions](/verification/stability.png)

*The boundary $|R(z)| = 1$ of every scheme. Left: the SSP schemes; ssp-104's region is the largest by far. Middle: rk4
and the 2N schemes of Williamson and of Carpenter and Kennedy. Right: the optimised 2N schemes ported from FOODIE,
HALE-RK 6 and 7 and the schemes of Niegemann, Diehl and Busch; lsrk-124 stretches along the imaginary axis, lsrk-144
along the real one.*

<!--@include: ../_tables/stability.md-->

## The DIRK schemes

The diagonally implicit schemes' stability functions are rational, $R(z) = 1 + z\,b^T(I - zA)^{-1}\mathbf 1$: each
is stable everywhere outside a bounded set in the right half-plane (A-stable), and the L-stable ones have
$R(-\infty) = 0$. Drawn from the library's own coefficients (`selah_vv_dirk`'s report, `dirk-tableaux.dat`):

![The stability regions of the DIRK schemes](/verification/stability-dirk.png)

*$|R(z)| = 1$; unstable only inside each curve. `gauss-1` and `trapezoid`: $|R| = 1$ on the imaginary axis itself.*

## Internal amplification

A step writes registers (stage states, a Williamson increment, the new solution), and the rounding of each write
reaches the step's result multiplied by an internal stability function $\theta_w(z)$ (Ketcheson, Lóczi & Parsani 2014).
`notes/analysis.py` computes the $\theta_w$ of every explicit scheme in each storage form the stepper runs (Butcher; the
two-register Shu–Osher form; Williamson 2N), as the propagation of a unit perturbation through the form's own
recurrence: the first stage state of the Butcher form is a copy of $u^n$, exact, and is not a write. Their maximum
over the stability region is taken on its boundary (the $\theta_w$ are polynomials): the component of
$\{|R| \le 1\}$ that touches the origin, traced from $z = 0$ along the root of $R(z) = e^{i\varphi}$; the islands of
$|R| \le 1$ far from it, around the zeros of a high-order $R$, are left out (feagin-108's maximum sat at
$z = 11.5 - 11.1i$ otherwise).

The amplification bounds what one rounding costs; what a step costs is the first-order bound
$B(z) = \sum_w |\theta_w(z)|\,\sigma_w(z)$, in units of $\varepsilon\lvert u\rvert$, where $\sigma_w$ is the sum of the absolute values of
the terms the write combines: a Butcher stage state $u + \Delta t\sum_j a_{ij}R_j$ with large coefficients that
cancel rounds far more than $\varepsilon\lvert Y_i\rvert$ (41 times more for `lsrk-144`). `selah_vv_internal` takes one step of the
stepper itself at each scheme's $z^*$, on $u' = \lambda u$ as a real $2 \times 2$ system, from 4096 random values, and
measures its error against the same form stepped exactly (QP, the same coefficients): at all 140 points the measured
error lies between $0.039\,B$ and $1.23\,B$ in R8P ($0.040\,B$ to $1.42\,B$ in R4P), and the two rank the points
alike (Spearman 0.95). The gate: $B/30 \le$ error $\le 2B$ at every point, Spearman $\ge 0.8$. The low end is the
Butcher form of Ketcheson's SSPRK(s,2) (#14): its rows sum up to $s - 1$ equal terms, whose roundings partly cancel
where $B$ adds their worst cases (0.10 at 9 stages, 0.039 at 16); before them the range was $0.18\,B$ to
$1.23\,B$ and the gate $B/10$.

![Internal amplification](/verification/internal-amplification.png)
*The largest $|\theta_w|$ over the stability region, per scheme and form. The optimised low-storage schemes of 12 to
14 stages and the high-order pairs amplify most; the two-register Shu–Osher forms least.*

<!--@include: ../_tables/internal.md-->

- **The form matters.** `lsrk-144` in the Butcher form has $B = 2.5\cdot10^6$ at $z^*$ (measured $1.5\cdot10^6$): a step
  at its stability limit loses 0.09 of $\lvert u\rvert$ in R4P; in its Williamson 2N form, the one SELAH runs it in, $B = 9.1\cdot10^4$
  (measured $6.8\cdot10^4$), 28 times less. `ssp-104`'s Shu–Osher coefficients amplify 2.4 where its Butcher arrays
  amplify 4.2 (its Ketcheson 2R form is not modelled; its Butcher row stands for it).
- **The R4P floor.** The column *R4P floor per step* is the amplification times R4P's unit roundoff; $B(z^*)$ times it
  is the worst step's rounding. Fourteen scheme–form pairs have $B > 1678$, a rounding of $10^{-4}$ per step or more in
  R4P at their stability limit ([Precision](/reference/precision#what-single-precision-changes)); `euler-ex-6` (#18) is
  the latest, $B = 2.9\cdot10^3$.
- **Extrapolation in the Butcher form** (#18). Its chains' combination, weights of both signs and up to 26 in magnitude (`euler-ex-6`), amplifies
  the rounding of the stage states: $\max|\theta_w|$ grows from 5.1 (`euler-ex-3`) to 98 (`euler-ex-6`) and from 5.5
  to 57 (`midpoint-ex-4` to `-8`); `idc-3` and `idc-4` stay at 2.2 and 3.8. A chain form, which would write each
  chain's state once per substep, is not modelled.

## The library's bounds

`imag_axis_bound()` and `real_axis_bound()` (selah_tableaux, the stepper) compute the two limits in R8P from the
tableau's $R_P$ coefficients, in every build: the imaginary one from $P(w) = |R(iy)|^2 - 1$ as a polynomial in
$w = y^2$, its coefficients of $w^j$, $2j \le p$, set to the exact 0 the order gives them for $y \le 1$ (so that the
rounding of the tableau's digits does not open or close an interval at the origin), and evaluated as computed beyond. They agree with this case's quadruple-precision bisection to $10^{-6}$ for every
scheme (`selah_vv_stability`), and with the closed forms ($\sqrt 3$, $2\sqrt 2$, 0) in `selah_test_rk_particles`.
PRISM's hard-coded imaginary-axis bound of SSP(5,4), 3.278, is the table's 3.278356.

**The leapfrog.** For the leapfrog form the two bounds are the first crossings of $\max|A_\pm| = 1$, $A_\pm$ the roots of
the filtered leapfrog's quadratic (Williams 2009, eq. (11); selah_leapfrog), by the same scan and bisection. They agree
with an 80-digit computation (`notes/integrators-adam-move-check.txt`) to $10^{-9}$ (`selah_test_leapfrog`; in R4P to
$5\cdot10^{-3}$: the crossing of $|A| = 1$ is shallow, so the rounding tolerance moves it, and 0.53 itself rounds):

| Scheme | $\nu$ | $\alpha$ | `imag_axis_bound()` | `real_axis_bound()` |
|---|---|---|---|---|
| `leapfrog` | 0 | — | 1 | 0 |
| `leapfrog-raw` | 0.2 | 0.53 | 0.4371414817 | 0.1988071571 |
| Robert–Asselin | 0.2 | 1 | 0.9045340337 | 0.1818181818 |
| mean-conserving RAW | 0.2 | 0.5 | 0 (unconditionally unstable) | 0.2 |

The unfiltered leapfrog is stable on the imaginary axis up to $\omega\Delta t = 1$ and for no decay; the filter trades a
part of the imaginary interval for a real one of length about $\nu$.

## Findings

- Every polynomial agrees with $e^z$ up to $z^p$, every closed-form limit matches, and every SSP scheme is stable on
  its disc.
- lsrk-33 has the stability polynomial of ssp-33: three stages of third order leave no freedom.
- **In single precision the library's bounds were wrong for the 12- to 14-stage schemes, before #10 step 1.1 fixed
  them.** Computed in $R_P$, the stability polynomial of an R4P tableau of 12 stages loses its small coefficients to
  cancellation; and the zeroed coefficients, exact in R8P, shift $P$ by their rounding times $w^j$ at large $y$
  ($10^{-3}$ at $y = 10.5$ for lsrk-124, against a margin of $1.5\cdot10^{-4}$ in $|R|^2$). The bounds came out at 7.06
  (lsrk-124, imaginary) and 17.49 (lsrk-144, real) for limits of 10.95 and 18.51: safe, but a third and a twentieth
  of the step lost. They are now computed in R8P, the zeroing kept to $y \le 1$; this case's check of the library
  against its bisection is what found it, and R8P results did not change by more than the bisection's resolution.
- **The optimised 2N schemes have no interior near-tangency on the axes.** Their regions are wavy, so a scan that
  stops at the first $|R| > 1$ could stop before the true limit if $|R|$ came close to 1 inside the interval. In 60
  digits the smallest margin $1 - |R|^2$ over the outer half of each interval is $8\cdot10^{-5}$ (lsrk-74, imaginary
  axis) and at least $10^{-2}$ elsewhere (`notes/foodie-port-check.txt`): far above the rounding of $R_P$, and the
  library's bounds agree with the 60-digit limits.
- **In single precision the imaginary axis is a matter of rounding.** rk4 is tangent to $|R| = 1$ at the origin, and its
  R4P coefficients cross that line by about $10^{-8}$: strictly, no interval is left. Conversely, euler and ssp-22, which
  have no interval, gain one at the rounding scale (0.004 and 0.088 in R4P). Measured with the tolerance of the
  coefficients' rounding, the R4P limits agree with the R8P ones to $3\cdot10^{-6}$ ([C7](../contracts/precision)).
