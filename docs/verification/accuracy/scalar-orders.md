---
title: A2 Orders on scalar ODEs
icon: order-conditions
---

# A2 Orders on scalar ODEs

| ID | Group | Type | Backends | Figure | Program |
|---|---|---|---|---|---|
| A2 | Accuracy | P | CPU (gfortran, nvfortran, ifx; R8P) | yes | `selah_test_schemes` |

## Case and scope

The order conditions hold for the coefficients; this case checks the order of the *integrator*. Every scheme of order
6 or less integrates two problems to $t = 1$ with 8, 16, 32, 64 and 128 steps (2 to 32 for orders 5 and 6, whose
finer errors would sit at the rounding of their coefficients), and the observed order must reach the declared one.
The schemes of order 7 and more are skipped here: on these steps their order is below the R8P rounding of their
coefficients, and the order conditions ([A1](./order-conditions)) and the polynomial exactness of
`selah_test_nonautonomous` check them. The nonlinear problem catches a scheme that is only of order $p$ on linear problems: its
linear order can exceed its order.

## Setup

| Item | Value |
|---|---|
| Problems | $y' = -y$, $y(0) = 1$ (exact $e^{-t}$); $y' = -y^2$, $y(0) = 1$ (exact $1/(1+t)$) |
| Integration | the Butcher tableau, in quadruple precision (`integrate_scalar`) |
| Bound | observed order at least $p - 0.2$ on the finest halving whose errors are above $10^{-13}$; or, for a pair whose error constant changes sign on these steps, at least $p - 0.2$ on some halving and $p - 1.5$ on the finest |
| Precision | R8P builds only: R4P coefficients cannot show the order of the exact ones |

## Program

```bash
./exe/selah_test_schemes
SELAH_VV_DIR=exe/vv-data ./exe/selah_test_schemes      # scalar-orders.dat
```

## Results

![Scalar orders, nonlinear problem](/verification/scalar-orders-2.png)

*The error at $t = 1$ of every scheme on $y' = -y^2$. The linear problem: [figure](/verification/scalar-orders-1.png).*

<!--@include: ../_tables/scalar-orders.md-->

## Findings

- Every scheme of order 6 or less reaches its declared order on both problems, by the bound above; `tsit-pap-64` and `bs-54`
  on $y' = -y^2$ by its second clause: their error constants change sign on these steps, and their finest halvings
  above the floor show 5.66 and 3.59.
