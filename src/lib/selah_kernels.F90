!< SELAH, L1: the kernels, one generic name per operation over a box (rank 5) or a flat array (rank 1).
module selah_kernels
!< SELAH, L1: the kernels, one generic name per operation over a box (rank 5) or a flat array (rank 1).
!<
!<| Generic | Operation | Box (selah_kernels_box) | Flat (selah_kernels_flat) |
!<|---------|-----------|-------------------------|---------------------------|
!<| `selah_copy`                | y = x                                   | masked | unmasked |
!<| `selah_axpy`                | y = y + alpha x                         | masked | unmasked |
!<| `selah_lincomb`             | y = alpha x + beta y                    | masked | unmasked |
!<| `selah_lincomb_to`          | z = alpha x + beta y (out of place)     | masked | — |
!<| `selah_axpy_to`             | z = y + alpha x (out of place)          | masked | — |
!<| `selah_scale_to`            | z = alpha x (out of place)              | masked | — |
!<| `selah_stage_state`         | u = q + sum_k dt coef(k) regs(k)        | masked [, inactive u = q] | unmasked |
!<| `selah_step_update`         | q = q + dt sum_k coef(k) regs(k) [, dq] | masked, dq = 0 inactive | unmasked |
!<| `selah_step_error`          | the scaled error of an embedded pair: max and sum of squares over the box | masked | — |
!<| `selah_step_error_acc`      | the same, of an error accumulated during the stages, scaled by q^n and q^{n+1} | masked | — |
!<| `selah_shu_osher_2r_stage`  | q = a q0 + b q + dt c r                 | masked | unmasked |
!<| `selah_shu_osher_2r_stage_err` | q = a q0 + b q + dt c r; e = e + dt w r (e = dt w r first) | masked | — |
!<| `selah_williamson_2n_stage` | dqr = a dqr + dt r; q = q + b dqr       | masked | unmasked |
!<| `selah_rkc_stage` | y = c0 y0 + mu ym1 + nu ym2 + dt (mut r + gamt r0), out of place or over ym2 | masked | — |
!<| `selah_ketcheson_3s_stage` | s2 = s2 + delta q; q = g1 q + g2 s2 + g3 s3 + dt beta r; e = e + dt w r (a pair) | masked | — |
!<| `selah_kcl_stage` | x = q + dt a r (+ t); t = dt c r (3R); q = q + dt b r; e = e + dt w r (a pair) | masked | — |
!<| `selah_stage_current`       | y = (h - sum_k coef(k) regs(k)) / coef(n) | unmasked | — |
!<| `selah_leapfrog_step`       | w = h + 2 dt r; d = nu/2 (h - 2q + w); h = q + alpha d; q = w + (alpha - 1) d | masked | unmasked |
!<| `selah_history`             | q = c0 q + sum coef(m) regs(slot(m)) + dt sum coef(m) regs(slot(m)), the old q saved into a slot | masked | — |
!<| `selah_history_stage`       | regs(sout) = c0 q + sum coef(m) regs(slot(m)) + dt sum coef(m) regs(slot(m)) | masked | — |
!<
!< The box form takes the box first; the flat form has no box and no mask.
use selah_kernels_box
use selah_kernels_flat
implicit none
private
public :: selah_copy, selah_axpy, selah_lincomb, selah_stage_state, selah_step_update
public :: selah_lincomb_to, selah_axpy_to, selah_scale_to
public :: selah_step_error, selah_step_error_acc
public :: selah_shu_osher_2r_stage_err
public :: selah_kcl_stage, selah_ketcheson_3s_stage, selah_rkc_stage
public :: selah_shu_osher_2r_stage, selah_williamson_2n_stage, selah_stage_current, selah_leapfrog_step
public :: selah_history, selah_history_stage

interface selah_copy !< y = x.
   module procedure copy_box, copy_flat
endinterface selah_copy

interface selah_axpy !< y = y + alpha x.
   module procedure axpy_box, axpy_flat
endinterface selah_axpy

interface selah_lincomb !< y = alpha x + beta y.
   module procedure lincomb_box, lincomb_flat
endinterface selah_lincomb

interface selah_lincomb_to !< z = alpha x + beta y, out of place (#15 2.1; box only).
   module procedure lincomb_to_box
endinterface selah_lincomb_to

interface selah_axpy_to !< z = y + alpha x, out of place (#15 2.1; box only).
   module procedure axpy_to_box
endinterface selah_axpy_to

interface selah_scale_to !< z = alpha x, out of place (#15 2.1; box only).
   module procedure scale_to_box
endinterface selah_scale_to

interface selah_stage_state !< Stage state: u = q + sum_k dt coef(k) regs(k), k = 1..n (a copy for n = 0).
   module procedure stage_state_box, stage_state_flat
endinterface selah_stage_state

interface selah_step_update !< Step update: q = q + dt sum_k coef(k) regs(k), and the step residual dq if present.
   module procedure step_update_box, step_update_flat
endinterface selah_step_update

interface selah_step_error !< The error estimate of an embedded pair, reduced over the box (box only).
   module procedure step_error_box, step_error_box_tol
endinterface selah_step_error

interface selah_step_error_acc !< The error estimate of a pair run in a low-storage form, its accumulator reduced (box only).
   module procedure step_error_acc_box, step_error_acc_box_tol
endinterface selah_step_error_acc

interface selah_shu_osher_2r_stage !< Two-register Shu–Osher stage: q = a q0 + b q + dt c r.
   module procedure shu_osher_2r_stage_box, shu_osher_2r_stage_flat
endinterface selah_shu_osher_2r_stage

interface selah_shu_osher_2r_stage_err !< Two-register Shu–Osher stage with the error accumulator (box only).
   module procedure shu_osher_2r_stage_err_box
endinterface selah_shu_osher_2r_stage_err

interface selah_ketcheson_3s_stage !< Ketcheson 3S* stage (#14; box only).
   module procedure ketcheson_3s_stage_box
endinterface selah_ketcheson_3s_stage
interface selah_rkc_stage !< Runge-Kutta-Chebyshev stage (#14; box only).
   module procedure rkc_stage_box
endinterface selah_rkc_stage

interface selah_kcl_stage !< Kennedy–Carpenter–Lewis low-storage stage (#14; box only).
   module procedure kcl_stage_box
endinterface selah_kcl_stage

interface selah_williamson_2n_stage !< Williamson 2N stage: dqr = a dqr + dt r; q = q + b dqr.
   module procedure williamson_2n_stage_box, williamson_2n_stage_flat
endinterface selah_williamson_2n_stage

interface selah_stage_current !< Stage current: y = (h - sum_{k<n} coef(k) regs(k)) / coef(n).
   module procedure stage_current_box
endinterface selah_stage_current

interface selah_leapfrog_step !< Leapfrog step with the RAW filter, in place (selah_leapfrog).
   module procedure leapfrog_box, leapfrog_flat
endinterface selah_leapfrog_step
interface selah_history !< A multistep update of q through the slots of the history rings (box only).
   module procedure history_box
endinterface selah_history

interface selah_history_stage !< A multistep stage state into a register, through the ring slots (box only).
   module procedure history_reg_box
endinterface selah_history_stage
endmodule selah_kernels
