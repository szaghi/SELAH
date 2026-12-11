---
title: C2 Storage forms
icon: selah
---

# C2 Storage forms

| ID | Group | Type | Backends | Figure | Program |
|---|---|---|---|---|---|
| C2 | Contracts | C | CPU (gfortran, nvfortran, ifx; R8P and R4P) | yes | `selah_vv_forms`, `selah_test_imex`, `selah_vv_imex` |

## Case and scope

A scheme with a low-storage form computes the same step in two registers. The two-register, Williamson 2N and
Ketcheson forms store other coefficients and add the stage terms in another order. Over a run they must stay on the
Butcher form's solution to round-off: otherwise a coefficient of the low-storage form, or the form's recipe in the
stepper, is wrong. `selah_vv_forms` compares the twenty-two schemes of the Setup; `ssp-43` in its two-register form and
`lsrk-64` to `lsrk-144` are not compared with their Butcher form, only checked at their order in every form
([A3](/verification/accuracy/stepper-orders)); the linear-SSP family's two forms agree within $10^{-14}$ in
`selah_test_lssp`, and every low-storage IMEX pair is compared with its Butcher form
([below](#the-low-storage-imex-form-13)).

## Setup

| Item | Value |
|---|---|
| Pairs | euler, ssp-22, ssp-33, ssprk-32, ssprk-162: two-register; lsrk-33, lsrk-54: Williamson 2N; ssp-104, ssprk-93, ssprk-163: Ketcheson; kcl-32-2r, kcl-43-2r, kcl-54-2r: KCL 2R+; kcl-43-3r, kcl-54-3r: KCL 3R+; the seven `*-3s`: 3S* (#14) |
| Problem | periodic advection, 64 cells, central residual, CFL 0.5, a sine plus a jump |
| Steps | 40, through the stepper |
| Bound | $\max |q_{form} - q_{Butcher}| \le 1000\,\varepsilon \max|q|$ at every step |

## Program

```bash
./exe/selah_vv_forms
SELAH_VV_DIR=exe/vv-data ./exe/selah_vv_forms      # forms.dat
```

## Results

![Forms](/verification/forms.png)

*The relative difference between each low-storage form and the Butcher form of the same scheme, step by step.*

<!--@include: ../_tables/forms.md-->


### The Kennedy–Carpenter–Lewis forms (#14) {#kcl-forms}

The five low-storage pairs of Kennedy, Carpenter & Lewis (2000) run in `FORM_KCL_2R` and `FORM_KCL_3R`: per stage
one fused pass, `selah_kcl_stage`, writes the next stage's state $X = q + \Delta t\,a_{k+1,k}R$ (3R: $+ T$, the part
$\Delta t(a_{k+2,k} - b_k)F_{k-1}$ of the residual before), advances $q$ by $\Delta t\,b_kR$ and accumulates the
estimate $\Delta t(b_k - \hat b_k)R$; $u^n$ is kept for a rejected step and the estimate's relative tolerance (the
paper's "+" registers). In `selah_vv_forms` each stays on its Butcher form within 0.9 to 1.5e-15 over 40 steps; in
`selah_test_embedded` the estimate's `emax` and `esum` equal the Butcher form's within their rounding, `reject_step`
puts $q^n$ back bitwise, and the step done again equals the Butcher form's within 64 ε. 4 registers (2R+) and 5 (3R+)
against 5 to 10 in the Butcher form. The seven 3S* schemes (`FORM_KETCHESON_3S`, 3 registers, 4 for a pair) stay
within 0.4 to 3.3e-14 of their Butcher form, which the generator computes from their printed coefficients; their
pairs' estimates and `reject_step` behave as above. The 30 Runge–Kutta–Chebyshev schemes (`FORM_RKC`, 5 registers for
every s, against s + 1 = 3 to 17) are diffusion schemes, unstable on this central advection: `selah_test_rkc` compares
them with their Butcher form on the forced 1-D heat equation, 100 steps at $0.9\,\beta(s)/\rho$, within 500 ε
($2.9\times10^{-14}$ measured), masked too.

## Findings

- Every low-storage form stays within $10^{-14}$ of its Butcher form. The Ketcheson form, with 10 stages, is the
  furthest at $8\cdot10^{-15}$. euler's two forms are bitwise identical.
- The golden file pins every form's values separately ([C4](./golden)), so a change that kept the forms equal but
  moved both is caught there.

## The low-storage IMEX form (#13)

An IMEX pair whose tableaux satisfy $a_{ij} = b_j$ for $j < i - r + 1$ in both (Cavaglieri and Bewley's [$r$R]
structure, `imex_low_storage_depth`) needs, besides the running sum $q^n + \Delta t\sum_{j<i}(b^{\mathrm E}_jK^{\mathrm E}_j
+ b^{\mathrm I}_jK^{\mathrm I}_j)$ that `q` holds, only the derivatives of the $r - 1$ stages before each stage:
$E_i = q + \Delta t\sum_{j\ge i-r+1}\left((a^{\mathrm E}_{ij} - b^{\mathrm E}_j)K^{\mathrm E}_j + (a^{\mathrm I}_{ij} -
b^{\mathrm I}_j)K^{\mathrm I}_j\right)$. `FORM_IMEX_LOW_STORAGE` keeps $2r$ registers, whatever the stages: the stage state,
$E_i$ (the solver's `explicit_part()` and the recovery's input) and a ring of $r - 1$ pairs $K^{\mathrm E}, K^{\mathrm I}$;
`q` advances at the end of each row. Cavaglieri and Bewley count 2 registers for [2R] besides the solution (3 for
[3R]), solving a linear stiff term in place; the stage contract, in which your solver writes $Y_i$ while $E_i$ stays, takes
two more.

| Item | Value |
|---|---|
| Pairs | every pair of depth 2 or 3: the `cb-*` pairs and `cn-rkw3`, and the `ars-*` and `pr-*` pairs whose structure has it (19 of `IMEX_SCHEMES`) |
| Registers | `registers_needed(name, FORM_IMEX_LOW_STORAGE)` $= 2r$: 4 for [2R], 6 for [3R]; $-1$ for the other pairs |
| Steps | 40 of $u' = -u/2 - 2u$ per cell, the stage solved exactly ($\Delta t = 1/8$) and by the default fixed-point stages ($1/32$) |
| Bound | the solution within 64 ε of the Butcher form's (R4P $2\cdot10^{-6}$); the observed order with `newton_solver` within 0.1 (`selah_vv_imex`) |

Every pair's 40 steps agree with its Butcher form within $8.3\cdot10^{-15}$ (`cb-3f`, solved stages) and at its order:
`cb-2` 2.00, the third-order `cb-3*` 3.00, `cb-4` 4.00 in 6 registers where its Butcher form keeps 14. Not with
`step_error` (the form has no accumulator of the embedded estimate; `cb-2`, `cb-3c`, `cb-3d`, `cb-3f` and `cb-4` give
theirs in the Butcher form) nor `reject_step` (it advances `q` in place).

