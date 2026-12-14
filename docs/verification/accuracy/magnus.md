---
title: A10 Magnus schemes
icon: order-conditions
---

# A10 Magnus schemes

| ID | Group | Type | Backends | Figure | Program |
|---|---|---|---|---|---|
| A10 | Accuracy | P | CPU (gfortran, nvfortran, ifx), GPU (OpenACC); orders in R8P | yes | `selah_vv_magnus` |

## Case and scope

The commutator-free Magnus schemes of `magnus_stepper` ([Schemes](/reference/schemes#commutator-free-magnus-schemes)),
run with the dense per-cell action, on two linear non-autonomous systems $y' = A(t)\,y$ with a skew-symmetric $A$.
In both, $A(t)$ and $A(t')$ do not commute, so the order is the scheme's, not the quadrature's: on a commuting $A$ the
product of exponentials is the exponential of the Gauss quadrature of $A$, exact to the quadrature's order
(`selah_test_magnus` checks that case). ADAM's CFM-4 runs alongside as the defect it was: each exponential a
forward-Euler step, an explicit Runge–Kutta of order 2 (`notes/magnus.md` §4).

## Setup

| Item | Value |
|---|---|
| Rotation | $y \in \mathbb{R}^3$, $A = [\omega(t)\times]$, $\omega(t) = s\,(\cos 2t, \sin 2t, 1 + \tfrac12\cos t)$: the axis turns |
| Two-level system | $i\psi' = H\psi$, $H = \tfrac12\sigma_z + s\cos(2t)\,\sigma_x$, in real form $y = (u, v)$, $\psi = u + iv$: $A = \begin{pmatrix} 0 & H \\ -H & 0 \end{pmatrix}$ |
| Cells | three per system, $s$ = 1, 1.5, 0.7, one block per cell (the components first) |
| Reference | `feagin-108` (order 10) at 32 sub-steps per step |
| Error | the largest over the run, $t \in [0, 4]$, at every step point and every cell |
| Orders | 8 to 256 steps; the bound: within 0.15 of the declared order at 32 → 64 steps (order 4) and 16 → 32 (orders 6 and 8: below $10^{-13}$ from 64 steps on, R8P's round-off), the finer error above $10^{-13}$ |
| Norm | 1000 steps of 0.05: $\lvert\,\lVert y^n\rVert - \lVert y^0\rVert\,\rvert \le 64\,\varepsilon\, n$ at every step |

## Program

```bash
./exe/selah_vv_magnus
scripts/run_vv.sh --only selah_vv_magnus   # magnus-orders.dat, then the table and the figure below
```

## Results

![The largest error of every Magnus scheme and of ADAM's CFM-4 against the steps, on both systems](/verification/magnus-orders.png)

<!--@include: ../_tables/magnus-orders.md-->

**The norm.** Over 1000 steps of 0.05, every scheme keeps $\lVert y\rVert$ within 2.5 ε per step of its start (the
largest drift $1.3\cdot 10^{-14}$, `cf4-4`; the most per step, 2.5 ε, `cf6-5b` on the two-level system, since #12's
degree selection: within 2 ε before), on both systems. Over the same run ADAM's CFM-4 drifts by $7\cdot 10^{-3}$ and
`rk4` by $4\cdot 10^{-6}$: a Runge–Kutta polynomial is not orthogonal, the Padé approximant of a skew-symmetric block
is ([Cookbook: Magnus schemes](/cookbook/magnus)).

## Findings

- **Every scheme has its order on both systems**: 4 from 16 steps on, 6 from 8 (5.98 to 6.02), 8 for `cf8-11` (8.00
  and 8.08 at 16 → 32 steps), down to R8P's round-off, $2\cdot 10^{-14}$. `cf4-3opt` and `cf4-4` are 25 to 40 times
  more accurate than `cf4-2` at the same steps, `cf6-5opt` 15 times more than `cf6-5`: the optimised sets earn their
  extra exponential or node.
- **The cost at a given error.** `cf8-11` makes 11 exponentials a step, 5.5 times `cf4-2`'s. At an error of
  $10^{-10}$ on the rotation (interpolated in the table's errors) it needs 18 steps, 198 exponentials; `cf6-5opt` 42
  steps, 210; `cf4-2` about 480, 960. Below $10^{-10}$ the eighth order gains; above it `cf6-5opt` is as cheap.
- **ADAM's CFM-4 has order 2**, as its Runge–Kutta tableau says ($b \cdot c^2 \ne 1/3$): $2\cdot 10^{-4}$ at 256
  steps where `cf4-2`, with half its exponentials, reaches $8\cdot 10^{-10}$.
- **The norm is kept to rounding** by the dense action, whatever the scheme: the property the Magnus form exists for.
