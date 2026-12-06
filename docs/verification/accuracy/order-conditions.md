---
title: A1 Order conditions
icon: order-conditions
---

# A1 Order conditions

| ID | Group | Type | Backends | Figure | Program |
|---|---|---|---|---|---|
| A1 | Accuracy | P | CPU (gfortran, nvfortran, ifx; debug and optimised; R8P and R4P) | yes | `selah_test_schemes`, `selah_test_dirk`, `selah_test_imex` |

## Case and scope

A Runge–Kutta scheme has order $p$ when its Butcher coefficients satisfy one algebraic condition per rooted tree of up
to $p$ nodes. SELAH's coefficients come from several sources:
- typed literals (euler, ssp-22, ssp-33, rk4, the embedded pairs);
- Shu–Osher coefficients converted at run time (ssp-54, ssp-104);
- 2N coefficients converted at run time (lsrk-33 to lsrk-144);
- the tableaux of issue #11, generated from their papers' coefficients by `notes/methods-check.py`, which checks each
  in 100-digit arithmetic before it writes the literals ([Schemes](/reference/schemes#the-tableaux-of-issue-11)).

A digit lost in any of them shows up here first.

What the case catches:
- **a wrong coefficient**: a residual far above round-off, up to the declared order;
- **a scheme better than declared**: some condition of order $p+1$ must fail. Otherwise the declared order is not the
  scheme's order;
- **an embedded pair whose weights are mixed up**: its embedded weights $\hat b$ meet their own order $\hat p$, and fail
  the next one;
- **an inconsistent tableau**: $c = A\mathbf{1}$, and A strictly lower triangular (explicit).

## Setup

| Item | Value |
|---|---|
| Conditions | every rooted tree up to $p + 1$ nodes, $b \cdot \Phi(t) = 1/\gamma(t)$ (1, 1, 2, 4, 9, 20, 48, 115, 286, 719 trees for orders 1 to 10), generated as level sequences (Beyer & Hedetniemi 1980); the same for $\hat b$ up to $\hat p + 1$; the 8 trees of 1–4 nodes ($\sum b = 1$, $\sum bc = 1/2$, ..., $\sum bAAc = 1/24$) are also written to the report |
| Arithmetic | the stored coefficients converted to quadruple precision (`selected_real_kind(33)`; R8P with nvfortran, which has none) |
| Bound | 64 ε(R_P) on every condition up to $p$, times the condition's absolute sum where it exceeds 1 (lsrk-144: $b_{14} = 5.5$); at least one condition of order $p+1$ missed by more than $10^{-6}$ of its target, $\lvert\gamma(t)\, b \cdot \Phi(t) - 1\rvert > 10^{-6}$ (relative: the targets of order 10 reach $1/10! \approx 2.8\cdot10^{-7}$, and a scheme tuned for a small error misses them by less than $10^{-6}$ absolute) |
| Code | `tree_residuals` and `order_residuals` in [`selah_test_tools.F90`](https://github.com/szaghi/SELAH/blob/main/src/tests/selah_test_tools.F90) |

## Program

```bash
fobis build --mode tests-gnu && ./exe/selah_test_schemes
SELAH_VV_DIR=exe/vv-data ./exe/selah_test_schemes      # report mode: order-conditions.dat
```

## Results

![Order conditions](/verification/order-conditions.png)

*The largest residual of the conditions up to the declared order (coloured), and of the first conditions of the next
order (grey).*

<!--@include: ../_tables/order-conditions.md-->

## Findings

- Every scheme satisfies its conditions to round-off of the stored coefficients. The coefficients converted at run
  time (ssp-54, ssp-104, the 2N schemes) are within a few ε, the literal ones exact.
- No scheme is accidentally of higher order, and every embedded pair's $\hat b$ has exactly its order.
- **The 2N tableaux of many stages need the scaled bound.** lsrk-144's Butcher form, derived in $R_P$ from 60-digit
  exact 2N coefficients, misses its conditions by $3.7\cdot10^{-14}$: its weights reach 5.5, so the rounding of the
  derivation exceeds 64 ε; scaled by the absolute sum of each condition, the bound holds.
- Calvo's pair is typed as its published rationals, which meet its conditions to $1.1\cdot10^{-15}$; Feagin's to
  FOODIE's 21 digits, to about $10^{-16}$ once rounded to R8P (`notes/foodie-port-check.txt`).
- The same program also checks the SSP coefficients ([P2](../properties/ssp-coefficients)), the equivalence of the
  coefficient forms, the consistency of the Shu–Osher forms (each row of α sums to 1) and the published values.

## Implicit and additive tableaux (#13)

The diagonally implicit and IMEX tableaux of issue #13 are checked before they reach the library by
`notes/dirk-imex-check.py`, in 100-digit arithmetic, each as its source prints it (`notes/methods/dirk/`,
`notes/methods/imex/`; the method and the sources are in `notes/dirk-imex.md`):

- **a DIRK** against the rooted trees, as above, its diagonal included;
- **an IMEX pair** against the two-coloured trees: every vertex takes the explicit or the implicit tableau, the condition
  is $b^{[\text{root}]} \cdot \Phi(t) = 1/\gamma(t)$. There are 2, 4, 14, 52, 214, 916 such trees at orders 1 to 6;
  with the weights and the abscissae shared, 2, 13, 63 and 272 of them couple the two tableaux at orders 4 to 7, the
  counts of Kennedy and Carpenter (2003, Table 4), which the checker reproduces (`--trees`);
- **what decides the stiff behaviour**: the stage order, the weak stage order, stiff accuracy, $R(-\infty)$,
  A-stability by the E-polynomial, the stages' internal stability at $-\infty$, and for a pair $R(z_E, -\infty)$ and
  the type-II limit $R_\infty$; each against what the source states.

Three printed tableaux are kept as their sources print them, with `"expect": "fail"`: the checker must reject them,
and does. Orlando and Bonaventura (2025, Table 1) print one entry of Kennedy and Carpenter's third-order pair with the
wrong sign (a row sum of 0.787 instead of 3/5); Nurkhametova et al. (2026) print embedded weights of SDIRK32 that sum
to about 0.379; and the checker found a third: Kennedy and Carpenter's review (2016, §7.1.3) prints the SDIRK4M entry
$a_{42} = +201/2990$, with which the method is not even of order 3, while $-201/2990$ gives order 4 exactly (the
corrected tableau is the one SELAH uses, `notes/dirk-imex.md` §5). The checker's report is `notes/dirk-imex-check.txt`. The library's own test of these tableaux, in
quadruple precision as above, is `selah_test_dirk` (every DIRK's order conditions and embedded weights, as stored) and
`selah_test_imex` (each pair's two tableaux, their own trees).

