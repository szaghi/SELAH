---
title: C3 Stage contract
icon: selah
---

# C3 Stage contract

| ID | Group | Type | Backends | Figure | Program |
|---|---|---|---|---|---|
| C3 | Contracts | C | CPU (gfortran, nvfortran, ifx; R8P and R4P); GPU (A30) | no | `selah_test_stepper`, `selah_test_stepper_options`, `selah_test_stepper_ranks`, `selah_test_kernels`, `selah_test_leapfrog`, `selah_test_xfail_*` |

## Case and scope

A solver programs against the [stage contract](/guide/concepts#the-stage-contract). This case checks every clause, and
the options around it, as a solver would use them:

1. Between `begin_stage(k)` and `end_stage(k)` the stage state holds stage $k$: `q` when `stage_state_is_q(k)`,
   else `stage_state()`.
2. The stepper never writes a ghost cell.
3. The caller may write the ghost cells of the stage state.
4. `rhs_register()` is distinct from the stage state, and null outside the window, as `stage_state()` is.
5. After `finish_step` the registers are scratch, except the history of the leapfrog and multistep forms (and the
   Nordsieck form's columns).

## Setup

| Clause or option | How it is checked | Program |
|---|---|---|
| no ghost cell written (2) | every register and `q` start with a sentinel in their ghost layers; the layers the caller never fills keep it bit for bit through whole steps, every scheme and form | `selah_test_stepper` |
| a kernel writes its box only | every kernel, both layouts, masked and unmasked, on a component range: every cell outside the box (ghosts, pool slots past the active blocks, other components, inactive cells) bitwise untouched | `selah_test_kernels` (348 checks) |
| residual register distinct (4) | `associated(rhs_register(), stage_state)` false at every stage | `selah_test_stepper` |
| no register outside a window (4) | `rhs_register()` and `stage_state()` not associated after `begin_step` and after every `end_stage`, every scheme and form | `selah_test_stepper` |
| `state_aliases_q`, `stage_state_is_q` (1) | true exactly for the aliasing forms, and for the zero rows of A with `stages_on_q`; `stage_state()` null on such a stage | `selah_test_stepper` |
| `stages_on_q` | the solution bitwise that of the plain Butcher form, every scheme | `selah_test_stepper` |
| `registers=` | NaN-filled caller registers give the solution of the own registers bitwise, in the Butcher, two-register, 2N and Ketcheson forms: no form reads a register before writing it | `selah_test_stepper_options` |
| masks | solid blocks of `q` bitwise untouched through whole steps in four forms; `mask_comp` absent = the last component | `selah_test_stepper_options`, `selah_test_kernels` |
| the mask policy (`masked_q`) | the solid cells of every stage state are $q^n$ bitwise, every Runge–Kutta scheme in the Butcher form (with and without `stages_on_q`, registers filled with NaN) and every other form; every stage state and the solution bitwise those of a caller that copies $q^n$ into the solid cells itself; the stage-state kernel with `masked_q`, both layouts, both mask components, 0 and 3 registers: inactive box cells $= q$, active cells the stage state, every other cell untouched | `selah_test_stepper_options`, `selah_test_kernels` |
| `fused_start` (#15 2.5) | the two-register form with $q^n$ stored by its first stage gives the unfused solution bit for bit (ssp-33, the pair ssp-43 with its estimate; with and without a mask); a caller writing `q`'s interior inside stage 1's window makes the two differ: the option is an opt-in, the stage contract of the default form unchanged | `selah_test_stepper_options` |
| `stage_time`, `finish_step(dq=)` | $c_k$; for a splitting the other partition's fractions before flow $k$; $dq = (q^{n+1} - q^n)/\Delta t$ to round-off | `selah_test_stepper_options` |
| ADAM's forest | two steppers (realms) driven stage by stage together: `begin_stage(k)` on every realm, the seam fill of every stage state from the neighbours', the residuals, `end_stage(k)` on every realm; per-stage seams give the single-block solution bitwise; lagged seams (#113: the ghosts of $q$ kept through the step, copied into the stage state in the Butcher form) the lagged scheme's definition to 1000 ε; $\sum_k$ `stage_weight(k)` $F_k$ telescopes every block's mass change; end-of-step reflux (on $q$ after `finish_step`) and per-stage reflux (on `rhs_register()` before `end_stage`) conserve the mass to round-off; the caller's registers written or NaN-filled between steps (ADAM's D_flux diagnostic) leave the solution bitwise | `selah_test_forest` |
| time-dependent residuals | through the stepper, every scheme and form: $u' = q\,t^{q-1}$ exact to round-off for $q \le p$ (Runge–Kutta stage times and weights; for a splitting, with either partition time-dependent); the observed order $p$ on a nonlinear non-autonomous problem (the Riccati equation; a forced oscillator for the splittings) | `selah_test_nonautonomous` |
| fields of rank 1 to 4 | seven shapes, every scheme and form: bitwise the rank-5 run; ghost cells of `q` and of every register untouched; both views null outside every window, `rhs_register_view` associated inside it, `stage_state_view` exactly when the stage is not on q; the stage coefficients; masks of q's rank with their own components (solid cells untouched, fluid cells bitwise the unmasked run) | `selah_test_stepper_ranks` |
| stage coefficients | stage $k$ of every form is stage $k$ of the Butcher tableau, measured: with the residual 1 at every stage the stage state is $q^n + \Delta t\,$`stage_time(k)`; with the residual the indicator of stage $j$ the step adds $\Delta t\,$`stage_weight(j)` (64 ε), every scheme and form | `selah_test_stepper` |
| the leapfrog's history (5) | the first step bitwise one `ssp-22` step in the two-register form, the history then $U^0$ bitwise; `restart_history()` mid-run (with a new `dt`) bitwise a fresh stepper from the same state; a checkpoint of `q` and `history_view`, written back into a new stepper with `resume_history(dt)`, bitwise the uninterrupted run; `history()` null in the other forms; the leapfrog kernel against its formulas (both layouts, masked or not, filtered or not; ghost and masked cells untouched; the flat kernel bitwise the box kernel); the stepper bitwise the same arithmetic on the host; a companion takes the field's filter | `selah_test_leapfrog` |
| implicit and IMEX stages | every DIRK and IMEX pair, with the caller's solve (`iterations=0`) and with fixed-point stages: `registers_needed` ($s + 2$, $2s + 2$), `stages()`, `stage_gamma` ($a_{ii}$), `explicit_part()` ($E_i$, from the derivatives held), `stage_time`, `stage_time_implicit`, `stage_weight`, `stage_weight_implicit`, `stage_needs_residual`, `stage_needs_explicit_residual`, `rhs_implicit_register()` (null outside a window and for a non-pair); the recovered derivative; the step against $R(z)$ by forward substitution | `selah_test_dirk`, `selah_test_imex` |
| the iteration window of the fully implicit schemes (#17) | every scheme of `FIRK_SCHEMES`: `registers_needed` $3s$ (and $-1$ for an explicit scheme and a DIRK), `stages()`, `stage_time(i)`, `stage_weight(i)`; `stage_increment(i)` zero after `begin_step`, `stage_state(i)` and `rhs_register(i)` null outside a window, `stage_state()` null always; window 1's $Y_i = q$, window 2's $Y_i = q + Z_i$ bit for bit after the test writes the exact linear stages; `finish_step` gives each family's Padé approximant of $e^z$ (computed from its closed form, not from the tableau) at $z = -1/2, -10, -10^6$ within 64 ε of the cell's scale; the ghost cells of $q$ untouched | `selah_test_firk_window` (163 checks) |
| error stops | `dq` for a non-Butcher form; registers numbered from 0; rk4 in a two-register form; a leapfrog step with a changed `dt`; an iteration window on ssp-54; `finish_step` inside an open window: each program must stop with its message | `selah_test_xfail_dq_form`, `_registers`, `_form`, `_leapfrog_dt`, `_firk_window`, `_firk_finish` |

## Program

```bash
./exe/selah_test_stepper ; ./exe/selah_test_stepper_options ; ./exe/selah_test_stepper_ranks ; ./exe/selah_test_kernels
bash scripts/run_tests.sh       # runs the xfail programs and passes them when they exit with an error
```

## Results

All checks pass on every compiler, in both precisions, and on the GPU: 1935 in `selah_test_stepper` (1297 in R4P),
214 in `selah_test_stepper_options`, 4955 in `selah_test_stepper_ranks` (4353 in R4P), 376 in `selah_test_dirk` and
670 in `selah_test_imex` (gfortran 16.2, 2026-12-06). The four expected failures of the error-stops row stop with
their messages. The latest A30 jobs, 1372750 and 1372751 ([C5](./device)), ran every program of the device build.

## Findings

- No form reads a register before writing it: the stepper accepts uninitialised registers. Before the documentation
  audit of 2026-11-17 the 2N form's first stage computed $0 \cdot \Delta Q$, and a NaN in a caller's register poisoned
  the step. The 2N stage with $A = 0$ now writes $\Delta Q = \Delta t R$ without reading it.
- `initialize(registers=)` now refuses registers whose slots are not numbered from 1 or whose bounds are not the
  field's. Such registers used to be indexed one slot off without a message.
- Before 2026-11-18, `rhs_register()` outside a stage window returned, in the Butcher form, the stage-state register
  (slot `k_active + 1` with no stage active), against clause 4, without a message. Both pointers are now null there.
- Before 2026-11-18, `stage_time` was checked against the tableau it returns, in the Butcher form only: a stage of
  another form evaluated at another abscissa would have passed. The stage coefficients are now measured in every
  form. A swap of two abscissae (stages 5 and 6) fails the check in 8 scheme-form pairs, `ssp-104 ket` among them. A
  swap of two weights fails it in every pair where the two weights differ. Where they are equal (ssp-22, ssp-33,
  ssp-104: SSP(10,4)'s ten weights are all 1/10) the swap changes nothing a caller can observe.
