---
title: Porting from ADAM
---

# Porting from ADAM

SELAH was carved from ADAM's Runge–Kutta layer. Its FNL path computes exactly what ADAM's FNL kernels compute, bit for
bit ([C1](/verification/contracts/adam-equivalence)), so a port can be checked against ADAM's own regression goldens.
ADAM has run on SELAH since szaghi/adam#132 (closed 2026-11-20), and since szaghi/adam#134 (closed 2026-12-01) SELAH is
ADAM's only source of time integration: ADAM's `check_time_separation.py` finds no update rule of its own, four
statements declared exempt with their reasons. This page maps ADAM's former calls to SELAH's: what the wiring replaced, and the map for porting other code
written against ADAM's Runge–Kutta layer.

## The step

ADAM's FNL backend (`adam_fnl_rk_kernels`, the version copied verbatim into `src/tests/adam_fnl_rk_kernels.F90`) runs
an SSP step as follows:

```fortran
call rk_initialize_stages_dev(ni, nj, nk, ngc, nv, nb, q_gpu, q_rk_gpu)            ! q copied into every stage buffer
do s=1, nrk
   call rk_compute_stage_dev(ni, nj, nk, ngc, nv, nb, s, dt, alph, q_rk_gpu=q_rk_gpu)  ! stage s in place
   ! ... ghost fill, residual into dq_gpu ...
   call rk_assign_stage_dev(ni, nj, nk, ngc, nv, nb, s, q_gpu=dq_gpu, q_rk_gpu=q_rk_gpu) ! copy the residual in
enddo
call rk_update_q_dev(ni, nj, nk, ngc, nv, nb, nrk, dt, beta, q_rk_gpu=q_rk_gpu, q_gpu=q_gpu)
call compute_rk_ssp_residual_dev(ni, nj, nk, ngc, nv, nb, nrk, beta, q_rk_gpu, dq_gpu)  ! FLUME: rereads the stages
```

The same step with SELAH:

```fortran
call st%initialize(SCHEME_SSP_54, FORM_BUTCHER, lb=lbound(q_gpu), ub=ubound(q_gpu), stages_on_q=.true.)
! ... every step:
call st%begin_step(bx, q_gpu)
do k=1, st%stages()
   call st%begin_stage(k, bx, dt, q_gpu)
   u => q_gpu ; if (.not. st%stage_state_is_q(k)) u => st%stage_state()
   ! ... ghost fill of u, residual of u into st%rhs_register() ...
   call st%end_stage(k, bx, dt, q_gpu)
enddo
call st%finish_step(bx, dt, q_gpu, dq=dq_gpu)
```

| ADAM | SELAH | What changes |
|---|---|---|
| `q_rk_gpu(..., 1:nrk)`, allocated by the RK object | `registers_needed(scheme, form)` registers, the stepper's or `registers=` | one more slot (the stage state is separate from the residuals), or 2 in a low-storage form |
| `rk_initialize_stages_dev` | nothing | the copy of q into every buffer is gone: each stage state is built from q |
| `rk_compute_stage_dev(s)` (in place) | `begin_stage(k)` | builds the state from q and the earlier residuals; with `stages_on_q`, stage 1 is q itself |
| `rk_assign_stage_dev(s)` | nothing | the residual is written directly into `rhs_register()` |
| `rk_update_q_dev` | `finish_step` | the same sum, the same order, bitwise |
| `compute_rk_ssp_residual_dev` (FLUME) | `finish_step(dq=)` | fused into the update: no reread of the stages |
| `rk_compute_stage_ls_dev` (2-register SSP) | `FORM_SHU_OSHER_2R`, `end_stage(k)` | the same `ark`, `brk`, `crk` coefficients, bitwise |
| `phi_gpu` (IB distance, last component) | `mask=`, `mask_comp=` | the same sign convention (active where < 0) and the same default component |
| the ghost fill into the stage buffers (seams) | the ghost fill of `stage_state()` or `q` | inside the stage window: the [stage contract](/guide/concepts#the-stage-contract) |

The memory traffic per SSP(5,4) step falls from 53 field accesses to 26, and the measured time to 0.52 of FLUME's on an
A30 ([Performance](/reference/performance)).

## The other integrators and options

| ADAM | SELAH | What changes |
|---|---|---|
| the leapfrog, `[leapfrog] is_filtered, nu, alpha` (removed in szaghi/adam#134) | `FORM_LEAPFROG` with `leapfrog` (unfiltered) or `leapfrog-raw` (the Robert–Asselin–Williams filter); `nu=`, `alpha=` of `initialize` | ADAM's filter, $\tfrac{\nu}{2}(U^n - U^{n+1})$, is not ported: SELAH filters the second difference, as Williams (2009) does ([Schemes](/reference/schemes#leapfrog)); the start-up and a change of `dt` are the stepper's ([Stepper](/reference/stepper#leapfrog)) |
| `blanes-moan4`, `blanes-moan6` (removed in szaghi/adam#134) | `blanes-moan-s6`, `blanes-moan-s10`, `FORM_SPLITTING` | the same digits; SELAH runs the whole palindrome, where ADAM's loop ran half of it ([A4](/verification/accuracy/splittings)) |
| the adapter's copy of $q^n$ into the masked cells of each stage state, after `begin_stage` | `initialize(..., masked_q=.true.)` | bitwise the same, written by the stage-state kernel in the pass that builds the active cells: no extra pass over the field ([Masks](/reference/stepper#masks)) |

## ADAM's applications on SELAH v0.3.0

szaghi/adam#134 moved what FLUME and PRISM still integrated themselves onto the stepper's v0.3.0 features. The map, for code written against the same ADAM layers:

| ADAM, before | SELAH | What changes |
|---|---|---|
| FLUME's positivity limiter: every stage admissible for a forward-Euler step of the whole `dt` | the stage's own step, `stage_euler_fraction(k) * dt` ([Limiters](./limiters)) | bitwise for SSP-11/22/33 ($f_k = 1$); SSP-54's stages are limited less ($f_k$ from 0.392 to 0.663), so its limiter regression results move |
| lists of scheme names choosing the integrator and the admissibility checks | the stepper's queries: its form, `ssp_coefficient() > 0`, `stage_current_admissible()` | two inputs refused by the lists only are accepted: the cell limiter with runge-kutta-1/2/3, PIC with runge-kutta-ssp-11 |
| FLUME's cooling, Lie-split after the field step by FLUME itself | `additive_splitting`, `lie` with the field first; the flow over `substep_fraction(m) * dt` ([Splittings](./splittings)) | bitwise |
| FLUME's sink kick-drift-kick, Strang's 1/2 typed in | a `strang` splitting stepper on the sinks packed as a field `p(6, n)`: velocities partition 1, positions partition 2 | bitwise |
| PRISM's imaginary-axis bound typed per scheme ($\sqrt 3$, 3.278) | `imag_axis_bound()` ([A stable step](./stable-step)) | 3.2783556 for SSP-54 (the typed value was right to its four digits); 0 for Euler and SSP-22 |
| PRISM's PML auxiliary fields on stage storage of their own (`prism_rk_pml_object`) | one companion per face (`initialize_companion`); with `[PML] exact_decay`, `decay=` ([An absorbing layer](./absorbing-layer)) | the default is the former explicit step; the exact decay is opt-in |
| PRISM's particles on stage storage of their own (`prism_rk_pic_object`), the look-ahead state and the stage currents built from the tableau's rows in PRISM, 8 stages at most on the FNL | the particles a companion of the field stepper; `lookahead`; `stage_current` ([Particles](./particles)) | the 8-stage cap is gone |
| PRISM's fWLayer, a filter applied once per step: the returning characteristic of the layer multiplied by $f$ | a relaxation flow composed with the field step by `additive_splitting`, `lie` with the field first, over the time `[fWLayer] tau` ([Splittings](./splittings)) | bitwise with the former filter at the inputs' own step; refining the step, the relaxation converges at first order, where the filter absorbed more the smaller the step |
| the PIC leapfrog and the commutator-free Magnus integrator (CFM-4), deleted by szaghi/adam#134 | not ported: the two-level pushers are SELAH's own kernels (`selah_push`); the commutator-free Magnus schemes are SELAH's `magnus_stepper` ([Magnus schemes](./magnus)) | — |

## The layout and the box

ADAM's device fields are `(b, i, j, k, v)`, allocated `(1:nb, 1-ngc:ni+ngc, 1-ngc:nj+ngc, 1-ngc:nk+ngc, 1:nv)`: that is
`LAYOUT_V_LAST`, and `box_interior(LAYOUT_V_LAST, nv, ni, nj, nk, ngc, blocks_number)` describes it. The box's block
range is the *active* prefix of the pool (`blocks_number`), so a pool larger than the active set costs nothing.

## Summation order on the CPU

ADAM's CPU backend (`rk_object`) sums the stage terms in a different order from its FNL backend (ADAM#128, D6). SELAH
follows the FNL order everywhere. Ported CPU results therefore move by round-off, within the envelope SELAH measures
against ADAM's CPU loops (4 ε asserted, 1.00 ε observed; [C1](/verification/contracts/adam-equivalence)). The FNL
results do not move.
