!< SELAH, L1: the box kernels, the stage operations over the box of a rank-5 field.

#include "fundal.H"
#include "selah_loop.H"

! the dummy arrays carry the lower bounds of the allocation (ghosts included): no rebasing to 1
#define SELAH_BOUNDS bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):
! the mask joins the data clauses of the directives only on the masked loops; dq only when it is computed
#define SELAH_MASK_ARG
#define SELAH_DQ_ARG
! the tolerance arrays join them on the step_error variants with a tolerance per component
#define SELAH_TOL_ARG
! the register of term k: k, or slot(k) in the indexed variants (#15 2.2), which add slot to the dummies and clauses
#define SELAH_SLOT(k) k
#define SELAH_SLOT_ARG
#define SELAH_IX_DUMMY

module selah_kernels_box
!< SELAH, L1: the box kernels, the stage operations over the box of a rank-5 field.
!<
!< Every kernel is a pointwise update of the cells of the box (selah_box): never a ghost cell, never a pool slot past
!< the active blocks. One source serves the host (plain loops, OpenMP with `-fopenmp`), OpenACC and OpenMP offload, by
!< the backend macros of FUNDAL (`fundal.H`) in the directive style of ADAM's FNL kernels; in a device build every array
!< argument, the coefficients included, must be device resident.
!<
!< **Mask.** With `mask` present, a cell is active where `mask(..., mask_comp) < 0` (ADAM's immersed-boundary distance,
!< negative in the fluid; `mask_comp` defaults to the last component, ADAM's all-solids summary). The mask has the
!< field's shape with its own number of components. Inactive cells are left untouched, except the step residual `dq`,
!< which is 0 there, and the stage state with `masked_q` (`stage_state_box`), which is q there.
!<
!< **Summation order.** The sums over registers form a private sum and store once, as ADAM's FNL kernels do, so the
!< results are bitwise those of ADAM's device path (src/tests: the parity test).
!<
!< **Aliasing.** The output arrays must not alias the inputs (Fortran's rule on dummy arguments).
!<
!< **One procedure per variant.** The loop of a kernel is an include file (`selah_kernel_<name>.INC`), compiled once per
!< variant: masked or not, once per layout, with the step residual or not, with the stage-state fill, with `a = 0`. Each
!< variant is a private procedure of its own, made from the wrapper `selah_kernel_<name>_proc.INC` under the name given
!< by the macro `SELAH_PROC` (the block of private procedures at the end of the module), and the public routines only
!< dispatch to them. The reason is a defect of AMD's flang (AFAR 23.2.1 and 24.4.0): it pairs the host launch of an
!< OpenMP target region with the device kernel of ANOTHER region when several regions of one procedure come from the
!< same line of an included file, so that on an AMD GPU a call ran the kernel of an arbitrary variant: the time
!< integrator did not advance the state (ADAM issue #155). The same included line in different procedures is
!< not affected. Do not include one kernel file more than once in a procedure.
use penf, only : I4P, I8P
use selah_kind_parameters, only : R_P
use selah_box, only : box, LAYOUT_V_FIRST, component_dim
implicit none
private
public :: copy_box
public :: axpy_box
public :: lincomb_box
public :: lincomb_to_box, axpy_to_box, scale_to_box
public :: axpy_chain_box
public :: stage_state_box
public :: step_update_box
public :: step_error_box
public :: step_error_box_tol
public :: step_error_acc_box
public :: step_error_acc_box_tol
public :: shu_osher_2r_stage_box
public :: shu_osher_2r_stage_err_box
public :: shu_osher_2r_start_box, shu_osher_2r_start_err_box
public :: williamson_2n_stage_box
public :: kcl_stage_box
public :: ketcheson_3s_stage_box
public :: rkc_stage_box
public :: stage_current_box, stage_current_inplace_box
public :: leapfrog_box
public :: history_box
public :: history_reg_box

contains
   ! ---- the kernels: each dispatches to the private procedure of its variant (the end of the module)
   subroutine leapfrog_box(bx, dt, nu, alpha, h, r, q, mask, mask_comp)
   !< One leapfrog step with the Robert–Asselin–Williams filter over the box, in place (selah_leapfrog): w = h + 2 dt r;
   !< d = nu/2 (h - 2 q + w); h = q + alpha d; q = w + (alpha - 1) d. nu = 0: h = q, q = w (the plain leapfrog).
   type(box),    intent(in)           :: bx                  !< Box.
   real(R_P),    intent(in)           :: dt                  !< Time step.
   real(R_P),    intent(in)           :: nu                  !< Filter strength (0: no filter).
   real(R_P),    intent(in)           :: alpha               !< Filter share on U^n.
   real(R_P),    intent(inout)        :: h(SELAH_BOUNDS)     !< History: filtered U^{n-1} in, filtered U^n out.
   real(R_P),    intent(in)           :: r(SELAH_BOUNDS)     !< Residual at U^n.
   real(R_P),    intent(inout)        :: q(SELAH_BOUNDS)     !< U^n in, U^{n+1} out.
   real(R_P),    intent(in), optional :: mask(SELAH_BOUNDS)  !< Active where mask(..., mask_comp) < 0.
   integer(I4P), intent(in), optional :: mask_comp           !< Mask component (default: the last).

   if (nu == 0._R_P) then
      if (present(mask)) then
         if (bx%layout == LAYOUT_V_FIRST) then
            call leapfrog_box_unfiltered_masked_first(bx, dt, nu, alpha, h, r, q, mask, mask_comp)
         else
            call leapfrog_box_unfiltered_masked_last(bx, dt, nu, alpha, h, r, q, mask, mask_comp)
         endif
      else
         call leapfrog_box_unfiltered_plain(bx, dt, nu, alpha, h, r, q)
      endif
   else
      if (present(mask)) then
         if (bx%layout == LAYOUT_V_FIRST) then
            call leapfrog_box_masked_first(bx, dt, nu, alpha, h, r, q, mask, mask_comp)
         else
            call leapfrog_box_masked_last(bx, dt, nu, alpha, h, r, q, mask, mask_comp)
         endif
      else
         call leapfrog_box_plain(bx, dt, nu, alpha, h, r, q)
      endif
   endif
   endsubroutine leapfrog_box

   subroutine history_box(bx, n, na, c0, coef, slot, dt, regs, q, ws, mask, mask_comp)
   !< A multistep update over the box (selah_stepper, FORM_MULTISTEP): q = c0 q + sum_{m<=na} coef(m) regs(slot(m))
   !< + dt sum_{na<m<=n} coef(m) regs(slot(m)), each sum in the order of the list, in place, the old q first stored in
   !< regs(ws) when ws > 0. The slots read never include ws.
   type(box),    intent(in)              :: bx                    !< Box.
   integer(I4P), intent(in)              :: n                     !< Terms.
   integer(I4P), intent(in)              :: na                    !< Terms of the first sum (not scaled by dt).
   real(R_P),    intent(in)              :: c0                    !< Weight of q.
   real(R_P),    intent(in)              :: coef(1:)              !< Weights [n or more].
   integer(I4P), intent(in)              :: slot(1:)              !< Register slots [n or more].
   real(R_P),    intent(in)              :: dt                    !< Time step.
   real(R_P),    intent(inout)           :: regs(SELAH_BOUNDS,1:) !< Registers.
   real(R_P),    intent(inout)           :: q(SELAH_BOUNDS)       !< Solution, advanced.
   integer(I4P), intent(in)              :: ws                    !< Slot that takes the old q, 0 for none.
   real(R_P),    intent(in),    optional :: mask(SELAH_BOUNDS)    !< Active where mask(..., mask_comp) < 0.
   integer(I4P), intent(in),    optional :: mask_comp             !< Mask component (default: the last).
   integer(I4P), parameter               :: sout = 0_I4P          !< Unused by these variants.

   if (ws > 0_I4P) then
      if (present(mask)) then
         if (bx%layout == LAYOUT_V_FIRST) then
            call history_box_save_masked_first(bx, n, na, c0, coef, slot, dt, regs, q, ws, sout, mask, mask_comp)
         else
            call history_box_save_masked_last(bx, n, na, c0, coef, slot, dt, regs, q, ws, sout, mask, mask_comp)
         endif
      else
         call history_box_save_plain(bx, n, na, c0, coef, slot, dt, regs, q, ws, sout)
      endif
   else
      if (present(mask)) then
         if (bx%layout == LAYOUT_V_FIRST) then
            call history_box_q_masked_first(bx, n, na, c0, coef, slot, dt, regs, q, ws, sout, mask, mask_comp)
         else
            call history_box_q_masked_last(bx, n, na, c0, coef, slot, dt, regs, q, ws, sout, mask, mask_comp)
         endif
      else
         call history_box_q_plain(bx, n, na, c0, coef, slot, dt, regs, q, ws, sout)
      endif
   endif
   endsubroutine history_box

   subroutine history_reg_box(bx, n, na, c0, coef, slot, dt, regs, q, sout, mask, mask_comp)
   !< A multistep stage state over the box (selah_stepper, FORM_MULTISTEP): regs(sout) = c0 q + sum_{m<=na} coef(m)
   !< regs(slot(m)) + dt sum_{na<m<=n} coef(m) regs(slot(m)), each sum in the order of the list. The slots read never
   !< include sout.
   type(box),    intent(in)              :: bx                    !< Box.
   integer(I4P), intent(in)              :: n                     !< Terms.
   integer(I4P), intent(in)              :: na                    !< Terms of the first sum (not scaled by dt).
   real(R_P),    intent(in)              :: c0                    !< Weight of q.
   real(R_P),    intent(in)              :: coef(1:)              !< Weights [n or more].
   integer(I4P), intent(in)              :: slot(1:)              !< Register slots [n or more].
   real(R_P),    intent(in)              :: dt                    !< Time step.
   real(R_P),    intent(inout)           :: regs(SELAH_BOUNDS,1:) !< Registers.
   real(R_P),    intent(in)              :: q(SELAH_BOUNDS)       !< Solution.
   integer(I4P), intent(in)              :: sout                  !< The slot written.
   real(R_P),    intent(in),    optional :: mask(SELAH_BOUNDS)    !< Active where mask(..., mask_comp) < 0.
   integer(I4P), intent(in),    optional :: mask_comp             !< Mask component (default: the last).
   integer(I4P), parameter               :: ws = 0_I4P            !< Unused by these variants.

   if (present(mask)) then
      if (bx%layout == LAYOUT_V_FIRST) then
         call history_box_reg_masked_first(bx, n, na, c0, coef, slot, dt, regs, q, ws, sout, mask, mask_comp)
      else
         call history_box_reg_masked_last(bx, n, na, c0, coef, slot, dt, regs, q, ws, sout, mask, mask_comp)
      endif
   else
      call history_box_reg_plain(bx, n, na, c0, coef, slot, dt, regs, q, ws, sout)
   endif
   endsubroutine history_reg_box

   subroutine copy_box(bx, x, y, mask, mask_comp)
   !< y = x over the box.
   type(box),    intent(in)           :: bx                  !< Box.
   real(R_P),    intent(in)           :: x(SELAH_BOUNDS)     !< Source.
   real(R_P),    intent(inout)        :: y(SELAH_BOUNDS)     !< Destination.
   real(R_P),    intent(in), optional :: mask(SELAH_BOUNDS)  !< Active where mask(..., mask_comp) < 0.
   integer(I4P), intent(in), optional :: mask_comp           !< Mask component (default: the last).

   if (present(mask)) then
      if (bx%layout == LAYOUT_V_FIRST) then
         call copy_box_masked_first(bx, x, y, mask, mask_comp)
      else
         call copy_box_masked_last(bx, x, y, mask, mask_comp)
      endif
   else
      call copy_box_plain(bx, x, y)
   endif
   endsubroutine copy_box

   subroutine axpy_box(bx, alpha, x, y, mask, mask_comp)
   !< y = y + alpha x over the box (a partition update of a splitting scheme, a forward-Euler step).
   type(box),    intent(in)           :: bx                  !< Box.
   real(R_P),    intent(in)           :: alpha               !< Coefficient.
   real(R_P),    intent(in)           :: x(SELAH_BOUNDS)     !< Increment.
   real(R_P),    intent(inout)        :: y(SELAH_BOUNDS)     !< Updated field.
   real(R_P),    intent(in), optional :: mask(SELAH_BOUNDS)  !< Active where mask(..., mask_comp) < 0.
   integer(I4P), intent(in), optional :: mask_comp           !< Mask component (default: the last).

   if (present(mask)) then
      if (bx%layout == LAYOUT_V_FIRST) then
         call axpy_box_masked_first(bx, alpha, x, y, mask, mask_comp)
      else
         call axpy_box_masked_last(bx, alpha, x, y, mask, mask_comp)
      endif
   else
      call axpy_box_plain(bx, alpha, x, y)
   endif
   endsubroutine axpy_box

   subroutine lincomb_box(bx, alpha, x, beta, y, mask, mask_comp)
   !< y = alpha x + beta y over the box.
   type(box),    intent(in)           :: bx                  !< Box.
   real(R_P),    intent(in)           :: alpha               !< Coefficient of x.
   real(R_P),    intent(in)           :: x(SELAH_BOUNDS)     !< First field.
   real(R_P),    intent(in)           :: beta                !< Coefficient of y.
   real(R_P),    intent(inout)        :: y(SELAH_BOUNDS)     !< Second field, overwritten.
   real(R_P),    intent(in), optional :: mask(SELAH_BOUNDS)  !< Active where mask(..., mask_comp) < 0.
   integer(I4P), intent(in), optional :: mask_comp           !< Mask component (default: the last).

   if (present(mask)) then
      if (bx%layout == LAYOUT_V_FIRST) then
         call lincomb_box_masked_first(bx, alpha, x, beta, y, mask, mask_comp)
      else
         call lincomb_box_masked_last(bx, alpha, x, beta, y, mask, mask_comp)
      endif
   else
      call lincomb_box_plain(bx, alpha, x, beta, y)
   endif
   endsubroutine lincomb_box

   subroutine lincomb_to_box(bx, alpha, x, beta, y, z, mask, mask_comp)
   !< z = alpha x + beta y over the box, out of place (#15 2.1): lincomb_box after a copy of y into z, in one pass.
   type(box),    intent(in)           :: bx                  !< Box.
   real(R_P),    intent(in)           :: alpha               !< Coefficient of x.
   real(R_P),    intent(in)           :: x(SELAH_BOUNDS)     !< First field.
   real(R_P),    intent(in)           :: beta                !< Coefficient of y.
   real(R_P),    intent(in)           :: y(SELAH_BOUNDS)     !< Second field.
   ! Result (inactive cells untouched).
   real(R_P),    intent(inout)        :: z(SELAH_BOUNDS)
   ! Active where mask(..., mask_comp) < 0.
   real(R_P),    intent(in), optional :: mask(SELAH_BOUNDS)
   integer(I4P), intent(in), optional :: mask_comp           !< Mask component (default: the last).

   if (present(mask)) then
      if (bx%layout == LAYOUT_V_FIRST) then
         call lincomb_to_box_masked_first(bx, alpha, x, beta, y, z, mask, mask_comp)
      else
         call lincomb_to_box_masked_last(bx, alpha, x, beta, y, z, mask, mask_comp)
      endif
   else
      call lincomb_to_box_plain(bx, alpha, x, beta, y, z)
   endif
   endsubroutine lincomb_to_box

   subroutine axpy_to_box(bx, alpha, x, y, z, mask, mask_comp)
   !< z = y + alpha x over the box, out of place (#15 2.1): axpy_box after a copy of y into z, in one pass.
   type(box),    intent(in)           :: bx                  !< Box.
   real(R_P),    intent(in)           :: alpha               !< Coefficient of x.
   real(R_P),    intent(in)           :: x(SELAH_BOUNDS)     !< Increment.
   real(R_P),    intent(in)           :: y(SELAH_BOUNDS)     !< Base field.
   ! Result (inactive cells untouched).
   real(R_P),    intent(inout)        :: z(SELAH_BOUNDS)
   ! Active where mask(..., mask_comp) < 0.
   real(R_P),    intent(in), optional :: mask(SELAH_BOUNDS)
   integer(I4P), intent(in), optional :: mask_comp           !< Mask component (default: the last).

   if (present(mask)) then
      if (bx%layout == LAYOUT_V_FIRST) then
         call axpy_to_box_masked_first(bx, alpha, x, y, z, mask, mask_comp)
      else
         call axpy_to_box_masked_last(bx, alpha, x, y, z, mask, mask_comp)
      endif
   else
      call axpy_to_box_plain(bx, alpha, x, y, z)
   endif
   endsubroutine axpy_to_box

   subroutine scale_to_box(bx, alpha, x, z, mask, mask_comp)
   !< z = alpha x over the box, out of place (#15 2.1): a copy of x into z then lincomb_box(0, x, alpha, z), in one
   !< pass (equal for a finite x: the 0 x term is +-0).
   type(box),    intent(in)           :: bx                  !< Box.
   real(R_P),    intent(in)           :: alpha               !< Coefficient.
   real(R_P),    intent(in)           :: x(SELAH_BOUNDS)     !< Field.
   ! Result (inactive cells untouched).
   real(R_P),    intent(inout)        :: z(SELAH_BOUNDS)
   ! Active where mask(..., mask_comp) < 0.
   real(R_P),    intent(in), optional :: mask(SELAH_BOUNDS)
   integer(I4P), intent(in), optional :: mask_comp           !< Mask component (default: the last).

   if (present(mask)) then
      if (bx%layout == LAYOUT_V_FIRST) then
         call scale_to_box_masked_first(bx, alpha, x, z, mask, mask_comp)
      else
         call scale_to_box_masked_last(bx, alpha, x, z, mask, mask_comp)
      endif
   else
      call scale_to_box_plain(bx, alpha, x, z)
   endif
   endsubroutine scale_to_box

   subroutine axpy_chain_box(bx, n, coef, slot, regs, q, u, mask, mask_comp)
   !< u = q, then u = u + coef(m) regs(slot(m)), m = 1..n, term by term over the box in one pass (#15 2.4): the copy and
   !< the n selah_axpy it replaces (ab-k's dense output), bitwise. coef and slot device-resident in a device build.
   type(box),    intent(in)           :: bx                    !< Box.
   integer(I4P), intent(in)           :: n                     !< Terms.
   real(R_P),    intent(in)           :: coef(1:)              !< Their coefficients, dt included [n or more].
   integer(I4P), intent(in)           :: slot(1:)              !< Their registers [n or more].
   real(R_P),    intent(in)           :: regs(SELAH_BOUNDS,1:) !< Registers.
   real(R_P),    intent(in)           :: q(SELAH_BOUNDS)       !< The start, q.
   ! Result (inactive cells untouched).
   real(R_P),    intent(inout)        :: u(SELAH_BOUNDS)
   ! Active where mask(..., mask_comp) < 0.
   real(R_P),    intent(in), optional :: mask(SELAH_BOUNDS)
   integer(I4P), intent(in), optional :: mask_comp             !< Mask component (default: the last).

   if (present(mask)) then
      if (bx%layout == LAYOUT_V_FIRST) then
         call axpy_chain_box_masked_first(bx, n, coef, slot, regs, q, u, mask, mask_comp)
      else
         call axpy_chain_box_masked_last(bx, n, coef, slot, regs, q, u, mask, mask_comp)
      endif
   else
      call axpy_chain_box_plain(bx, n, coef, slot, regs, q, u)
   endif
   endsubroutine axpy_chain_box

   subroutine stage_state_box(bx, n, dt, coef, q, regs, u, mask, mask_comp, masked_q, slot)
   !< u = q + sum_{k=1..n} dt coef(k) regs(k) over the box: the state of a stage of a Butcher form, from the solution and
   !< the residuals of the previous stages (coef = row s of A, n = s - 1). n = 0 gives u = q, through the copy kernel:
   !< the summing loop with nothing to sum ran at 0.57 of the copy's speed on the A30 (M5, job 1368098). With
   !< `masked_q`, the inactive cells of u take q (the stepper's mask policy) in the same pass, instead of being left
   !< untouched.
   type(box),    intent(in)           :: bx                   !< Box.
   integer(I4P), intent(in)           :: n                    !< Registers summed.
   real(R_P),    intent(in)           :: dt                   !< Time step.
   real(R_P),    intent(in)           :: coef(1:)             !< Coefficients [n or more].
   real(R_P),    intent(in)           :: q(SELAH_BOUNDS)      !< Solution.
   real(R_P),    intent(in)           :: regs(SELAH_BOUNDS,1:) !< Residual registers [..., n or more].
   real(R_P),    intent(inout)        :: u(SELAH_BOUNDS)      !< Stage state.
   real(R_P),    intent(in), optional :: mask(SELAH_BOUNDS)   !< Active where mask(..., mask_comp) < 0.
   integer(I4P), intent(in), optional :: mask_comp            !< Mask component (default: the last).
   logical,      intent(in), optional :: masked_q             !< The inactive cells of u take q (default .false.).
   integer(I4P), intent(in), optional :: slot(1:)             !< Register of each term (#15 2.2): term m reads regs(slot(m)).
   logical                            :: fill                 !< The inactive cells take q.

   fill = .false.
   if (present(masked_q)) fill = masked_q
   if (n == 0_I4P) then
      if (fill) then ! every cell of the box takes q
         call copy_box(bx, q, u)
      else
         call copy_box(bx, q, u, mask, mask_comp)
      endif
      return
   endif
   if (present(mask) .and. fill) then
      if (bx%layout == LAYOUT_V_FIRST) then
         if (present(slot)) then
            call stage_state_box_fill_first_ix(bx, n, dt, coef, slot, q, regs, u, mask, mask_comp)
         else
            call stage_state_box_fill_first(bx, n, dt, coef, q, regs, u, mask, mask_comp)
         endif
      else
         if (present(slot)) then
            call stage_state_box_fill_last_ix(bx, n, dt, coef, slot, q, regs, u, mask, mask_comp)
         else
            call stage_state_box_fill_last(bx, n, dt, coef, q, regs, u, mask, mask_comp)
         endif
      endif
   elseif (present(mask)) then
      if (bx%layout == LAYOUT_V_FIRST) then
         if (present(slot)) then
            call stage_state_box_masked_first_ix(bx, n, dt, coef, slot, q, regs, u, mask, mask_comp)
         else
            call stage_state_box_masked_first(bx, n, dt, coef, q, regs, u, mask, mask_comp)
         endif
      else
         if (present(slot)) then
            call stage_state_box_masked_last_ix(bx, n, dt, coef, slot, q, regs, u, mask, mask_comp)
         else
            call stage_state_box_masked_last(bx, n, dt, coef, q, regs, u, mask, mask_comp)
         endif
      endif
   else
      if (present(slot)) then
         call stage_state_box_plain_ix(bx, n, dt, coef, slot, q, regs, u)
      else
         call stage_state_box_plain(bx, n, dt, coef, q, regs, u)
      endif
   endif
   endsubroutine stage_state_box

   subroutine step_update_box(bx, n, dt, coef, regs, q, dq, mask, mask_comp, slot)
   !< q = q + dt sum_{k=1..n} coef(k) regs(k) over the box: the end of a step of a Butcher form (coef = b, n = s), fused
   !< with the step residual dq = sum_k coef(k) regs(k) when dq is present (0 where the mask is inactive).
   type(box),    intent(in)              :: bx                    !< Box.
   integer(I4P), intent(in)              :: n                     !< Registers summed.
   real(R_P),    intent(in)              :: dt                    !< Time step.
   real(R_P),    intent(in)              :: coef(1:)              !< Weights [n or more].
   real(R_P),    intent(in)              :: regs(SELAH_BOUNDS,1:) !< Residual registers [..., n or more].
   real(R_P),    intent(inout)           :: q(SELAH_BOUNDS)       !< Solution, advanced.
   real(R_P),    intent(inout), optional :: dq(SELAH_BOUNDS)      !< Step residual.
   real(R_P),    intent(in),    optional :: mask(SELAH_BOUNDS)    !< Active where mask(..., mask_comp) < 0.
   integer(I4P), intent(in),    optional :: mask_comp             !< Mask component (default: the last).
   integer(I4P), intent(in), optional :: slot(1:)             !< Register of each term (#15 2.2): term m reads regs(slot(m)).

   if (present(dq)) then
      if (present(mask)) then
         if (bx%layout == LAYOUT_V_FIRST) then
            if (present(slot)) then
               call step_update_box_dq_masked_first_ix(bx, n, dt, coef, slot, regs, q, dq, mask, mask_comp)
            else
               call step_update_box_dq_masked_first(bx, n, dt, coef, regs, q, dq, mask, mask_comp)
            endif
         else
            if (present(slot)) then
               call step_update_box_dq_masked_last_ix(bx, n, dt, coef, slot, regs, q, dq, mask, mask_comp)
            else
               call step_update_box_dq_masked_last(bx, n, dt, coef, regs, q, dq, mask, mask_comp)
            endif
         endif
      else
         if (present(slot)) then
            call step_update_box_dq_plain_ix(bx, n, dt, coef, slot, regs, q, dq)
         else
            call step_update_box_dq_plain(bx, n, dt, coef, regs, q, dq)
         endif
      endif
   else
      if (present(mask)) then
         if (bx%layout == LAYOUT_V_FIRST) then
            if (present(slot)) then
               call step_update_box_masked_first_ix(bx, n, dt, coef, slot, regs, q, mask, mask_comp)
            else
               call step_update_box_masked_first(bx, n, dt, coef, regs, q, mask, mask_comp)
            endif
         else
            if (present(slot)) then
               call step_update_box_masked_last_ix(bx, n, dt, coef, slot, regs, q, mask, mask_comp)
            else
               call step_update_box_masked_last(bx, n, dt, coef, regs, q, mask, mask_comp)
            endif
         endif
      else
         if (present(slot)) then
            call step_update_box_plain_ix(bx, n, dt, coef, slot, regs, q)
         else
            call step_update_box_plain(bx, n, dt, coef, regs, q)
         endif
      endif
   endif
   endsubroutine step_update_box

   subroutine step_error_box(bx, n, dt, coef, coef_e, regs, q, atol, rtol, emax, esum, ncells, mask, mask_comp, slot)
   !< The error estimate of an embedded pair over the box, at the end of the stages of a step of the Butcher form:
   !< e = dt sum_k coef_e(k) regs(k) (coef_e = b - b_hat), scaled by atol + rtol max(|q|, |q + dt sum_k coef(k)
   !< regs(k)|) (coef = b: the step's result, not written), reduced to its largest magnitude emax and its sum of
   !< squares esum over the ncells cells visited. Nothing is written: q and the registers are only read.
   type(box),    intent(in)           :: bx                    !< Box.
   integer(I4P), intent(in)           :: n                     !< Registers summed.
   real(R_P),    intent(in)           :: dt                    !< Time step.
   real(R_P),    intent(in)           :: coef(1:)              !< Weights b [n or more].
   real(R_P),    intent(in)           :: coef_e(1:)            !< Error weights b - b_hat [n or more].
   real(R_P),    intent(in)           :: regs(SELAH_BOUNDS,1:) !< Residual registers [..., n or more].
   real(R_P),    intent(in)           :: q(SELAH_BOUNDS)       !< Solution at the start of the step.
   real(R_P),    intent(in)           :: atol                  !< Absolute tolerance.
   real(R_P),    intent(in)           :: rtol                  !< Relative tolerance.
   real(R_P),    intent(out)          :: emax                  !< max |e| / sc over the box.
   real(R_P),    intent(out)          :: esum                  !< sum (e / sc)^2 over the box.
   integer(I8P), intent(out)          :: ncells                !< Cells visited.
   real(R_P),    intent(in), optional :: mask(SELAH_BOUNDS)    !< Active where mask(..., mask_comp) < 0.
   integer(I4P), intent(in), optional :: mask_comp             !< Mask component (default: the last).
   integer(I4P), intent(in), optional :: slot(1:)             !< Register of each term (#15 2.2): term m reads regs(slot(m)).

   if (present(mask)) then
      if (bx%layout == LAYOUT_V_FIRST) then
         if (present(slot)) then
            call step_error_box_masked_first_ix(bx, n, dt, coef, coef_e, slot, regs, q, atol, rtol, emax, esum, &
                                       ncells, mask, mask_comp)
         else
            call step_error_box_masked_first(bx, n, dt, coef, coef_e, regs, q, atol, rtol, emax, esum, ncells, &
                                       mask, mask_comp)
         endif
      else
         if (present(slot)) then
            call step_error_box_masked_last_ix(bx, n, dt, coef, coef_e, slot, regs, q, atol, rtol, emax, esum, &
                                       ncells, mask, mask_comp)
         else
            call step_error_box_masked_last(bx, n, dt, coef, coef_e, regs, q, atol, rtol, emax, esum, ncells, &
                                       mask, mask_comp)
         endif
      endif
   else
      if (present(slot)) then
         call step_error_box_plain_ix(bx, n, dt, coef, coef_e, slot, regs, q, atol, rtol, emax, esum, ncells)
      else
         call step_error_box_plain(bx, n, dt, coef, coef_e, regs, q, atol, rtol, emax, esum, ncells)
      endif
   endif
   endsubroutine step_error_box

   subroutine step_error_box_tol(bx, n, dt, coef, coef_e, regs, q, atol, rtol, emax, esum, ncells, mask, mask_comp, slot)
   !< step_error_box with a tolerance per component: the cell of component v is scaled by atol(v') + rtol(v') max(|q|,
   !< |q + dt sum_k coef(k) regs(k)|), v' = v - lb + 1 counted from the lower bound lb of the field's component dimension
   !< (bx%lb(component_dim(bx))): atol and rtol hold at least every component up to the box's last. A scalar field has
   !< one. Uniform arrays give step_error_box's result: emax bitwise on the host with gfortran and ifx, otherwise to the
   !< rounding of e's cancelling sum (each loop body may contract its products differently).
   type(box),    intent(in)           :: bx                    !< Box.
   integer(I4P), intent(in)           :: n                     !< Registers summed.
   real(R_P),    intent(in)           :: dt                    !< Time step.
   real(R_P),    intent(in)           :: coef(1:)              !< Weights b [n or more].
   real(R_P),    intent(in)           :: coef_e(1:)            !< Error weights b - b_hat [n or more].
   real(R_P),    intent(in)           :: regs(SELAH_BOUNDS,1:) !< Residual registers [..., n or more].
   real(R_P),    intent(in)           :: q(SELAH_BOUNDS)       !< Solution at the start of the step.
   real(R_P),    intent(in)           :: atol(1:)              !< Absolute tolerance of each component.
   real(R_P),    intent(in)           :: rtol(1:)              !< Relative tolerance of each component.
   real(R_P),    intent(out)          :: emax                  !< max |e| / sc over the box.
   real(R_P),    intent(out)          :: esum                  !< sum (e / sc)^2 over the box.
   integer(I8P), intent(out)          :: ncells                !< Cells visited.
   real(R_P),    intent(in), optional :: mask(SELAH_BOUNDS)    !< Active where mask(..., mask_comp) < 0.
   integer(I4P), intent(in), optional :: mask_comp             !< Mask component (default: the last).
   integer(I4P), intent(in), optional :: slot(1:)             !< Register of each term (#15 2.2): term m reads regs(slot(m)).
   integer(I4P)                       :: nv                    !< Components the tolerances must cover.

   nv = bx%hi(component_dim(bx)) - bx%lb(component_dim(bx)) + 1_I4P
   if (size(atol) < nv .or. size(rtol) < nv) error stop 'selah step_error: a tolerance per component, up to the box''s last'
   if (present(mask)) then
      if (bx%layout == LAYOUT_V_FIRST) then
         if (present(slot)) then
            call step_error_box_tol_masked_first_ix(bx, n, dt, coef, coef_e, slot, regs, q, atol, rtol, emax, esum, &
                                       ncells, mask, mask_comp)
         else
            call step_error_box_tol_masked_first(bx, n, dt, coef, coef_e, regs, q, atol, rtol, emax, esum, ncells, &
                                       mask, mask_comp)
         endif
      else
         if (present(slot)) then
            call step_error_box_tol_masked_last_ix(bx, n, dt, coef, coef_e, slot, regs, q, atol, rtol, emax, esum, &
                                       ncells, mask, mask_comp)
         else
            call step_error_box_tol_masked_last(bx, n, dt, coef, coef_e, regs, q, atol, rtol, emax, esum, ncells, &
                                       mask, mask_comp)
         endif
      endif
   else
      if (present(slot)) then
         call step_error_box_tol_plain_ix(bx, n, dt, coef, coef_e, slot, regs, q, atol, rtol, emax, esum, ncells)
      else
         call step_error_box_tol_plain(bx, n, dt, coef, coef_e, regs, q, atol, rtol, emax, esum, ncells)
      endif
   endif
   endsubroutine step_error_box_tol

   subroutine step_error_acc_box(bx, e, q0, q, atol, rtol, emax, esum, ncells, mask, mask_comp)
   !< The error estimate of an embedded pair run in a low-storage form, over the box: e, accumulated during the stages
   !< (dt sum_k (b_k - b_hat_k) R_k, shu_osher_2r_stage_err_box), scaled by atol + rtol max(|q0|, |q|) (q0 = u^n,
   !< q = u^{n+1}), reduced to its largest magnitude emax and its sum of squares esum over the ncells cells visited.
   !< Nothing is written.
   type(box),    intent(in)           :: bx                    !< Box.
   real(R_P),    intent(in)           :: e(SELAH_BOUNDS)       !< Error accumulator.
   real(R_P),    intent(in)           :: q0(SELAH_BOUNDS)      !< Solution at the start of the step.
   real(R_P),    intent(in)           :: q(SELAH_BOUNDS)       !< Solution at the end of the step.
   real(R_P),    intent(in)           :: atol                  !< Absolute tolerance.
   real(R_P),    intent(in)           :: rtol                  !< Relative tolerance.
   real(R_P),    intent(out)          :: emax                  !< max |e| / sc over the box.
   real(R_P),    intent(out)          :: esum                  !< sum (e / sc)^2 over the box.
   integer(I8P), intent(out)          :: ncells                !< Cells visited.
   real(R_P),    intent(in), optional :: mask(SELAH_BOUNDS)    !< Active where mask(..., mask_comp) < 0.
   integer(I4P), intent(in), optional :: mask_comp             !< Mask component (default: the last).

   if (present(mask)) then
      if (bx%layout == LAYOUT_V_FIRST) then
         call step_error_acc_box_masked_first(bx, e, q0, q, atol, rtol, emax, esum, ncells, mask, mask_comp)
      else
         call step_error_acc_box_masked_last(bx, e, q0, q, atol, rtol, emax, esum, ncells, mask, mask_comp)
      endif
   else
      call step_error_acc_box_plain(bx, e, q0, q, atol, rtol, emax, esum, ncells)
   endif
   endsubroutine step_error_acc_box

   subroutine step_error_acc_box_tol(bx, e, q0, q, atol, rtol, emax, esum, ncells, mask, mask_comp)
   !< step_error_acc_box with a tolerance per component, counted as step_error_box_tol's.
   type(box),    intent(in)           :: bx                    !< Box.
   real(R_P),    intent(in)           :: e(SELAH_BOUNDS)       !< Error accumulator.
   real(R_P),    intent(in)           :: q0(SELAH_BOUNDS)      !< Solution at the start of the step.
   real(R_P),    intent(in)           :: q(SELAH_BOUNDS)       !< Solution at the end of the step.
   real(R_P),    intent(in)           :: atol(1:)              !< Absolute tolerance of each component.
   real(R_P),    intent(in)           :: rtol(1:)              !< Relative tolerance of each component.
   real(R_P),    intent(out)          :: emax                  !< max |e| / sc over the box.
   real(R_P),    intent(out)          :: esum                  !< sum (e / sc)^2 over the box.
   integer(I8P), intent(out)          :: ncells                !< Cells visited.
   real(R_P),    intent(in), optional :: mask(SELAH_BOUNDS)    !< Active where mask(..., mask_comp) < 0.
   integer(I4P), intent(in), optional :: mask_comp             !< Mask component (default: the last).
   integer(I4P)                       :: nv                    !< Components the tolerances must cover.

   nv = bx%hi(component_dim(bx)) - bx%lb(component_dim(bx)) + 1_I4P
   if (size(atol) < nv .or. size(rtol) < nv) error stop 'selah step_error: a tolerance per component, up to the box''s last'
   if (present(mask)) then
      if (bx%layout == LAYOUT_V_FIRST) then
         call step_error_acc_box_tol_masked_first(bx, e, q0, q, atol, rtol, emax, esum, ncells, mask, mask_comp)
      else
         call step_error_acc_box_tol_masked_last(bx, e, q0, q, atol, rtol, emax, esum, ncells, mask, mask_comp)
      endif
   else
      call step_error_acc_box_tol_plain(bx, e, q0, q, atol, rtol, emax, esum, ncells)
   endif
   endsubroutine step_error_acc_box_tol

   subroutine shu_osher_2r_stage_box(bx, dt, a, b, c, q0, r, q, mask, mask_comp)
   !< q = a q0 + b q + dt c r over the box: a stage of a two-register Shu–Osher form (q0 = u^n, r = F(q)).
   type(box),    intent(in)           :: bx                  !< Box.
   real(R_P),    intent(in)           :: dt                  !< Time step.
   real(R_P),    intent(in)           :: a, b, c             !< Stage coefficients.
   real(R_P),    intent(in)           :: q0(SELAH_BOUNDS)    !< Solution at the start of the step.
   real(R_P),    intent(in)           :: r(SELAH_BOUNDS)     !< Residual of the current stage.
   real(R_P),    intent(inout)        :: q(SELAH_BOUNDS)     !< Current stage, advanced.
   real(R_P),    intent(in), optional :: mask(SELAH_BOUNDS)  !< Active where mask(..., mask_comp) < 0.
   integer(I4P), intent(in), optional :: mask_comp           !< Mask component (default: the last).

   if (present(mask)) then
      if (bx%layout == LAYOUT_V_FIRST) then
         call shu_osher_2r_stage_box_masked_first(bx, dt, a, b, c, q0, r, q, mask, mask_comp)
      else
         call shu_osher_2r_stage_box_masked_last(bx, dt, a, b, c, q0, r, q, mask, mask_comp)
      endif
   else
      call shu_osher_2r_stage_box_plain(bx, dt, a, b, c, q0, r, q)
   endif
   endsubroutine shu_osher_2r_stage_box

   subroutine shu_osher_2r_start_box(bx, dt, a, b, c, q0, r, q, mask, mask_comp)
   !< The first stage of a two-register Shu-Osher form with its u^n copy (#15 2.5): q0 = q, then q = a q0 + b q + dt c r,
   !< in one pass: bitwise begin_step's copy then shu_osher_2r_stage_box, if q is unchanged in between.
   type(box),    intent(in)           :: bx                  !< Box.
   real(R_P),    intent(in)           :: dt                  !< Time step.
   real(R_P),    intent(in)           :: a, b, c             !< Stage coefficients.
   real(R_P),    intent(inout)        :: q0(SELAH_BOUNDS)    !< u^n, written (q).
   real(R_P),    intent(in)           :: r(SELAH_BOUNDS)     !< Residual of the stage.
   real(R_P),    intent(inout)        :: q(SELAH_BOUNDS)     !< Current stage, advanced.
   ! Active where mask(..., mask_comp) < 0.
   real(R_P),    intent(in), optional :: mask(SELAH_BOUNDS)
   integer(I4P), intent(in), optional :: mask_comp           !< Mask component (default: the last).

   if (present(mask)) then
      if (bx%layout == LAYOUT_V_FIRST) then
         call shu_osher_2r_stage_box_save_masked_first(bx, dt, a, b, c, q0, r, q, mask, mask_comp)
      else
         call shu_osher_2r_stage_box_save_masked_last(bx, dt, a, b, c, q0, r, q, mask, mask_comp)
      endif
   else
      call shu_osher_2r_stage_box_save_plain(bx, dt, a, b, c, q0, r, q)
   endif
   endsubroutine shu_osher_2r_start_box

   subroutine shu_osher_2r_start_err_box(bx, dt, a, b, c, w, q0, r, q, e, mask, mask_comp)
   !< shu_osher_2r_start_box with a pair's error accumulator, e = dt w r (the first stage: e not read) (#15 2.5).
   type(box),    intent(in)           :: bx                  !< Box.
   real(R_P),    intent(in)           :: dt                  !< Time step.
   real(R_P),    intent(in)           :: a, b, c             !< Stage coefficients.
   real(R_P),    intent(in)           :: w                   !< Error weight of the stage, b_1 - b_hat_1.
   real(R_P),    intent(inout)        :: q0(SELAH_BOUNDS)    !< u^n, written (q).
   real(R_P),    intent(in)           :: r(SELAH_BOUNDS)     !< Residual of the stage.
   real(R_P),    intent(inout)        :: q(SELAH_BOUNDS)     !< Current stage, advanced.
   real(R_P),    intent(inout)        :: e(SELAH_BOUNDS)     !< Error accumulator, written.
   ! Active where mask(..., mask_comp) < 0.
   real(R_P),    intent(in), optional :: mask(SELAH_BOUNDS)
   integer(I4P), intent(in), optional :: mask_comp           !< Mask component (default: the last).

   if (present(mask)) then
      if (bx%layout == LAYOUT_V_FIRST) then
         call shu_osher_2r_stage_err_box_e0_save_masked_first(bx, dt, a, b, c, w, q0, r, q, e, mask, mask_comp)
      else
         call shu_osher_2r_stage_err_box_e0_save_masked_last(bx, dt, a, b, c, w, q0, r, q, e, mask, mask_comp)
      endif
   else
      call shu_osher_2r_stage_err_box_e0_save_plain(bx, dt, a, b, c, w, q0, r, q, e)
   endif
   endsubroutine shu_osher_2r_start_err_box

   subroutine shu_osher_2r_stage_err_box(bx, dt, a, b, c, w, first, q0, r, q, e, mask, mask_comp)
   !< q = a q0 + b q + dt c r and e = e + dt w r over the box (e = dt w r at the first stage, e not read): a stage of a
   !< two-register Shu–Osher form that accumulates the error estimate of its embedded pair (w = b_k - b_hat_k).
   type(box),    intent(in)           :: bx                  !< Box.
   real(R_P),    intent(in)           :: dt                  !< Time step.
   real(R_P),    intent(in)           :: a, b, c             !< Stage coefficients.
   real(R_P),    intent(in)           :: w                   !< Error weight of the stage.
   logical,      intent(in)           :: first               !< The first stage: e is overwritten.
   real(R_P),    intent(in)           :: q0(SELAH_BOUNDS)    !< Solution at the start of the step.
   real(R_P),    intent(in)           :: r(SELAH_BOUNDS)     !< Residual of the current stage.
   real(R_P),    intent(inout)        :: q(SELAH_BOUNDS)     !< Current stage, advanced.
   real(R_P),    intent(inout)        :: e(SELAH_BOUNDS)     !< Error accumulator.
   real(R_P),    intent(in), optional :: mask(SELAH_BOUNDS)  !< Active where mask(..., mask_comp) < 0.
   integer(I4P), intent(in), optional :: mask_comp           !< Mask component (default: the last).

   if (first) then
      if (present(mask)) then
         if (bx%layout == LAYOUT_V_FIRST) then
            call shu_osher_2r_stage_err_box_e0_masked_first(bx, dt, a, b, c, w, q0, r, q, e, mask, mask_comp)
         else
            call shu_osher_2r_stage_err_box_e0_masked_last(bx, dt, a, b, c, w, q0, r, q, e, mask, mask_comp)
         endif
      else
         call shu_osher_2r_stage_err_box_e0_plain(bx, dt, a, b, c, w, q0, r, q, e)
      endif
   else
      if (present(mask)) then
         if (bx%layout == LAYOUT_V_FIRST) then
            call shu_osher_2r_stage_err_box_masked_first(bx, dt, a, b, c, w, q0, r, q, e, mask, mask_comp)
         else
            call shu_osher_2r_stage_err_box_masked_last(bx, dt, a, b, c, w, q0, r, q, e, mask, mask_comp)
         endif
      else
         call shu_osher_2r_stage_err_box_plain(bx, dt, a, b, c, w, q0, r, q, e)
      endif
   endif
   endsubroutine shu_osher_2r_stage_err_box

   subroutine rkc_stage_box(bx, dt, c0, mu, nu, mut, gamt, r, r0, y0, ym1, y, ym2, mask, mask_comp)
   !< A stage of the Runge-Kutta-Chebyshev form over the box (#14 3.2): y = c0 y0 + mu ym1 + nu ym2 + dt (mut r + gamt r0),
   !< out of place with ym2 present, else in place over Y_{j-2} (y on entry). Masked: the inactive cells' y take y0.
   type(box),    intent(in)              :: bx                 !< Box.
   real(R_P),    intent(in)              :: dt                 !< Time step.
   real(R_P),    intent(in)              :: c0, mu, nu         !< 1 - mu_j - nu_j, mu_j, nu_j.
   real(R_P),    intent(in)              :: mut, gamt          !< mut_j, gamt_j.
   real(R_P),    intent(in)              :: r(SELAH_BOUNDS)    !< F(Y_{j-1}).
   real(R_P),    intent(in)              :: r0(SELAH_BOUNDS)   !< F(Y_0).
   real(R_P),    intent(in)              :: y0(SELAH_BOUNDS)   !< Y_0 = u^n.
   real(R_P),    intent(in)              :: ym1(SELAH_BOUNDS)  !< Y_{j-1}.
   real(R_P),    intent(inout)           :: y(SELAH_BOUNDS)    !< Y_j (in place: Y_{j-2} on entry).
   real(R_P),    intent(in),    optional :: ym2(SELAH_BOUNDS)  !< Y_{j-2}, out of place.
   real(R_P),    intent(in),    optional :: mask(SELAH_BOUNDS) !< Active where mask(..., mask_comp) < 0.
   integer(I4P), intent(in),    optional :: mask_comp          !< Mask component (default: the last).

   if (present(ym2)) then
      if (present(mask)) then
         if (bx%layout == LAYOUT_V_FIRST) then
            call rkc_stage_box_masked_first(bx, dt, c0, mu, nu, mut, gamt, r, r0, y0, ym1, ym2, y, mask, mask_comp)
         else
            call rkc_stage_box_masked_last(bx, dt, c0, mu, nu, mut, gamt, r, r0, y0, ym1, ym2, y, mask, mask_comp)
         endif
      else
         call rkc_stage_box_plain(bx, dt, c0, mu, nu, mut, gamt, r, r0, y0, ym1, ym2, y)
      endif
   else
      if (present(mask)) then
         if (bx%layout == LAYOUT_V_FIRST) then
            call rkc_stage_box_inplace_masked_first(bx, dt, c0, mu, nu, mut, gamt, r, r0, y0, ym1, y, mask, mask_comp)
         else
            call rkc_stage_box_inplace_masked_last(bx, dt, c0, mu, nu, mut, gamt, r, r0, y0, ym1, y, mask, mask_comp)
         endif
      else
         call rkc_stage_box_inplace_plain(bx, dt, c0, mu, nu, mut, gamt, r, r0, y0, ym1, y)
      endif
   endif
   endsubroutine rkc_stage_box

   subroutine ketcheson_3s_stage_box(bx, dt, g1, g2, g3, beta, delta, w, first, r, s2, s3, q, e, mask, mask_comp)
   !< A stage of Ketcheson's 3S* form over the box (#14 2.4): s2 = s2 + delta q; q = g1 q + g2 s2 + g3 s3 + dt beta r;
   !< e = e + dt w r with e present (a pair's error accumulator). The first stage reads neither s2 nor e.
   type(box),    intent(in)              :: bx                 !< Box.
   real(R_P),    intent(in)              :: dt                 !< Time step.
   real(R_P),    intent(in)              :: g1, g2, g3, beta   !< gamma1_k, gamma2_k, gamma3_k, beta_k.
   real(R_P),    intent(in)              :: delta, w           !< delta_k, b_k - b_hat_k.
   logical,      intent(in)              :: first              !< The first stage: s2 and e overwritten, not read.
   real(R_P),    intent(in)              :: r(SELAH_BOUNDS)    !< Residual of the stage.
   real(R_P),    intent(inout)           :: s2(SELAH_BOUNDS)   !< S2.
   real(R_P),    intent(in)              :: s3(SELAH_BOUNDS)   !< S3 = u^n.
   real(R_P),    intent(inout)           :: q(SELAH_BOUNDS)    !< S1, advanced.
   real(R_P),    intent(inout), optional :: e(SELAH_BOUNDS)    !< Error accumulator.
   real(R_P),    intent(in),    optional :: mask(SELAH_BOUNDS) !< Active where mask(..., mask_comp) < 0.
   integer(I4P), intent(in),    optional :: mask_comp          !< Mask component (default: the last).
   character(:), allocatable             :: v                  !< The variant.

   v = ''
   if (present(e)) v = '_err'
   if (first) v = v//'_first'
   if (present(mask)) then
      v = v//merge('_masked_first', '_masked_last ', bx%layout == LAYOUT_V_FIRST)
   else
      v = v//'_plain'
   endif
   select case(trim(v))
   case('_masked_first')
      call ketcheson_3s_stage_box_masked_first(bx, dt, g1, g2, g3, beta, delta, r, s2, s3, q, mask, mask_comp)
   case('_masked_last')
      call ketcheson_3s_stage_box_masked_last(bx, dt, g1, g2, g3, beta, delta, r, s2, s3, q, mask, mask_comp)
   case('_plain')
      call ketcheson_3s_stage_box_plain(bx, dt, g1, g2, g3, beta, delta, r, s2, s3, q)
   case('_first_masked_first')
      call ketcheson_3s_stage_box_first_masked_first(bx, dt, g1, g2, g3, beta, delta, r, s2, s3, q, mask, mask_comp)
   case('_first_masked_last')
      call ketcheson_3s_stage_box_first_masked_last(bx, dt, g1, g2, g3, beta, delta, r, s2, s3, q, mask, mask_comp)
   case('_first_plain')
      call ketcheson_3s_stage_box_first_plain(bx, dt, g1, g2, g3, beta, delta, r, s2, s3, q)
   case('_err_masked_first')
      call ketcheson_3s_stage_box_err_masked_first(bx, dt, g1, g2, g3, beta, delta, r, s2, s3, q, w, e, mask, mask_comp)
   case('_err_masked_last')
      call ketcheson_3s_stage_box_err_masked_last(bx, dt, g1, g2, g3, beta, delta, r, s2, s3, q, w, e, mask, mask_comp)
   case('_err_plain')
      call ketcheson_3s_stage_box_err_plain(bx, dt, g1, g2, g3, beta, delta, r, s2, s3, q, w, e)
   case('_err_first_masked_first')
      call ketcheson_3s_stage_box_err_first_masked_first(bx, dt, g1, g2, g3, beta, delta, r, s2, s3, q, w, e, mask, mask_comp)
   case('_err_first_masked_last')
      call ketcheson_3s_stage_box_err_first_masked_last(bx, dt, g1, g2, g3, beta, delta, r, s2, s3, q, w, e, mask, mask_comp)
   case('_err_first_plain')
      call ketcheson_3s_stage_box_err_first_plain(bx, dt, g1, g2, g3, beta, delta, r, s2, s3, q, w, e)
   endselect
   endsubroutine ketcheson_3s_stage_box

   subroutine kcl_stage_box(bx, dt, a, c, b, w, first, r, x, q, t, e, mask, mask_comp)
   !< A stage of the Kennedy–Carpenter–Lewis low-storage forms over the box (#14 2.3): x = q + dt a r (+ t, 3R), the
   !< next stage's state; t = dt c r (3R, with t present); q = q + dt b r; e = e + dt w r (with e present, the error
   !< accumulator of the pair). The first stage reads neither t nor e. Masked: the inactive cells' x take q.
   type(box),    intent(in)              :: bx                 !< Box.
   real(R_P),    intent(in)              :: dt                 !< Time step.
   real(R_P),    intent(in)              :: a, c, b, w         !< a_{k+1,k}, a_{k+2,k} - b_k, b_k, b_k - b_hat_k.
   logical,      intent(in)              :: first              !< The first stage: t and e overwritten, not read.
   real(R_P),    intent(in)              :: r(SELAH_BOUNDS)    !< Residual of the stage.
   real(R_P),    intent(inout)           :: x(SELAH_BOUNDS)    !< The next stage's state.
   real(R_P),    intent(inout)           :: q(SELAH_BOUNDS)    !< Solution, advanced.
   real(R_P),    intent(inout), optional :: t(SELAH_BOUNDS)    !< 3R: the carried part of the residual.
   real(R_P),    intent(inout), optional :: e(SELAH_BOUNDS)    !< Error accumulator.
   real(R_P),    intent(in),    optional :: mask(SELAH_BOUNDS) !< Active where mask(..., mask_comp) < 0.
   integer(I4P), intent(in),    optional :: mask_comp          !< Mask component (default: the last).
   character(:), allocatable             :: v                  !< The variant.

   v = merge('3r', '2r', present(t))
   if (present(e)) v = v//'_err'
   if (first .and. (present(t) .or. present(e))) v = v//'_first'
   if (present(mask)) then
      v = v//merge('_masked_first', '_masked_last ', bx%layout == LAYOUT_V_FIRST)
   else
      v = v//'_plain'
   endif
   select case(trim(v))
   case('2r_masked_first')
      call kcl_stage_box_2r_masked_first(bx, dt, a, b, r, x, q, mask, mask_comp)
   case('2r_masked_last')
      call kcl_stage_box_2r_masked_last(bx, dt, a, b, r, x, q, mask, mask_comp)
   case('2r_plain')
      call kcl_stage_box_2r_plain(bx, dt, a, b, r, x, q)
   case('2r_err_masked_first')
      call kcl_stage_box_2r_err_masked_first(bx, dt, a, b, r, x, q, w, e, mask, mask_comp)
   case('2r_err_masked_last')
      call kcl_stage_box_2r_err_masked_last(bx, dt, a, b, r, x, q, w, e, mask, mask_comp)
   case('2r_err_plain')
      call kcl_stage_box_2r_err_plain(bx, dt, a, b, r, x, q, w, e)
   case('2r_err_first_masked_first')
      call kcl_stage_box_2r_err_first_masked_first(bx, dt, a, b, r, x, q, w, e, mask, mask_comp)
   case('2r_err_first_masked_last')
      call kcl_stage_box_2r_err_first_masked_last(bx, dt, a, b, r, x, q, w, e, mask, mask_comp)
   case('2r_err_first_plain')
      call kcl_stage_box_2r_err_first_plain(bx, dt, a, b, r, x, q, w, e)
   case('3r_masked_first')
      call kcl_stage_box_3r_masked_first(bx, dt, a, b, r, x, q, c, t, mask, mask_comp)
   case('3r_masked_last')
      call kcl_stage_box_3r_masked_last(bx, dt, a, b, r, x, q, c, t, mask, mask_comp)
   case('3r_plain')
      call kcl_stage_box_3r_plain(bx, dt, a, b, r, x, q, c, t)
   case('3r_first_masked_first')
      call kcl_stage_box_3r_first_masked_first(bx, dt, a, b, r, x, q, c, t, mask, mask_comp)
   case('3r_first_masked_last')
      call kcl_stage_box_3r_first_masked_last(bx, dt, a, b, r, x, q, c, t, mask, mask_comp)
   case('3r_first_plain')
      call kcl_stage_box_3r_first_plain(bx, dt, a, b, r, x, q, c, t)
   case('3r_err_masked_first')
      call kcl_stage_box_3r_err_masked_first(bx, dt, a, b, r, x, q, c, t, w, e, mask, mask_comp)
   case('3r_err_masked_last')
      call kcl_stage_box_3r_err_masked_last(bx, dt, a, b, r, x, q, c, t, w, e, mask, mask_comp)
   case('3r_err_plain')
      call kcl_stage_box_3r_err_plain(bx, dt, a, b, r, x, q, c, t, w, e)
   case('3r_err_first_masked_first')
      call kcl_stage_box_3r_err_first_masked_first(bx, dt, a, b, r, x, q, c, t, w, e, mask, mask_comp)
   case('3r_err_first_masked_last')
      call kcl_stage_box_3r_err_first_masked_last(bx, dt, a, b, r, x, q, c, t, w, e, mask, mask_comp)
   case('3r_err_first_plain')
      call kcl_stage_box_3r_err_first_plain(bx, dt, a, b, r, x, q, c, t, w, e)
   endselect
   endsubroutine kcl_stage_box

   subroutine williamson_2n_stage_box(bx, dt, a, b, r, dqr, q, mask, mask_comp)
   !< dqr = a dqr + dt r; q = q + b dqr over the box: a stage of a Williamson 2N form (r = F(q)). With a = 0 dqr is not
   !< read (dqr = dt r): the first stage needs no prior content of the register.
   type(box),    intent(in)           :: bx                  !< Box.
   real(R_P),    intent(in)           :: dt                  !< Time step.
   real(R_P),    intent(in)           :: a, b                !< Stage coefficients A_i, B_i.
   real(R_P),    intent(in)           :: r(SELAH_BOUNDS)     !< Residual of the current stage.
   real(R_P),    intent(inout)        :: dqr(SELAH_BOUNDS)   !< The Delta Q register.
   real(R_P),    intent(inout)        :: q(SELAH_BOUNDS)     !< Current stage, advanced.
   real(R_P),    intent(in), optional :: mask(SELAH_BOUNDS)  !< Active where mask(..., mask_comp) < 0.
   integer(I4P), intent(in), optional :: mask_comp           !< Mask component (default: the last).

   if (a == 0._R_P) then
      if (present(mask)) then
         if (bx%layout == LAYOUT_V_FIRST) then
            call williamson_2n_stage_box_a0_masked_first(bx, dt, b, r, dqr, q, mask, mask_comp)
         else
            call williamson_2n_stage_box_a0_masked_last(bx, dt, b, r, dqr, q, mask, mask_comp)
         endif
      else
         call williamson_2n_stage_box_a0_plain(bx, dt, b, r, dqr, q)
      endif
   else
      if (present(mask)) then
         if (bx%layout == LAYOUT_V_FIRST) then
            call williamson_2n_stage_box_masked_first(bx, dt, a, b, r, dqr, q, mask, mask_comp)
         else
            call williamson_2n_stage_box_masked_last(bx, dt, a, b, r, dqr, q, mask, mask_comp)
         endif
      else
         call williamson_2n_stage_box_plain(bx, dt, a, b, r, dqr, q)
      endif
   endif
   endsubroutine williamson_2n_stage_box

   subroutine stage_current_box(bx, n, coef, h, regs, y)
   !< y = (h - sum_{r=1..n-1} coef(r) regs(r)) / coef(n) over the box: the stage current that makes the weighted sum of
   !< the stage currents equal a given one (coef = row n+1 of A, or b at the last stage; selah_stepper `stage_current`).
   !< One variant, so one loop: it needs no procedure of its own.
   type(box),    intent(in)    :: bx                    !< Box.
   integer(I4P), intent(in)    :: n                     !< Stage (coef(n) /= 0).
   real(R_P),    intent(in)    :: coef(1:)              !< Coefficients [n or more].
   real(R_P),    intent(in)    :: h(SELAH_BOUNDS)       !< The weighted sum wanted.
   real(R_P),    intent(in)    :: regs(SELAH_BOUNDS,1:) !< The previous stage currents [..., n-1 or more].
   real(R_P),    intent(inout) :: y(SELAH_BOUNDS)       !< Stage current n.
   real(R_P)                   :: d                     !< Private sum.
   integer(I4P)                :: k                     !< Counter.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5) ! no mask: the setup's range only
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
#include "selah_kernel_stage_current.INC"
   endsubroutine stage_current_box

   subroutine stage_current_inplace_box(bx, n, coef, regs)
   !< stage_current_box in place (#15 5.2): regs(n) holds h on entry and stage current n on exit, h read before it is
   !< overwritten in each cell; no scratch array. The same arithmetic: bitwise the out-of-place result.
   type(box),    intent(in)    :: bx                    !< Box.
   integer(I4P), intent(in)    :: n                     !< Stage (coef(n) /= 0).
   real(R_P),    intent(in)    :: coef(1:)              !< Coefficients [n or more].
   ! The previous stage currents, then h -> stage current n.
   real(R_P),    intent(inout) :: regs(SELAH_BOUNDS,1:)
   real(R_P)                   :: d                     !< Private sum.
   integer(I4P)                :: k                     !< Counter.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5) ! no mask: the setup's range only
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
#define SELAH_SC_INPLACE
#include "selah_kernel_stage_current.INC"
#undef SELAH_SC_INPLACE
   endsubroutine stage_current_inplace_box

   ! ---- the private procedures: one per variant of a kernel (see the module documentation, "One procedure per
   ! variant"). SELAH_PROC names the procedure; SELAH_ACTIVE is the mask condition of a masked variant per layout (first
   ! = LAYOUT_V_FIRST, last = LAYOUT_V_LAST); SELAH_MASK_ARG adds the mask to the data clauses; SELAH_FILL, SELAH_WITH_DQ
   ! and SELAH_A_ZERO select the other variants of their kernels.

   ! copy: masked per layout, unmasked
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC copy_box_masked_first
#include "selah_kernel_copy_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC copy_box_masked_last
#include "selah_kernel_copy_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC copy_box_plain
#include "selah_kernel_copy_proc.INC"

   ! axpy: masked per layout, unmasked
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC axpy_box_masked_first
#include "selah_kernel_axpy_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC axpy_box_masked_last
#include "selah_kernel_axpy_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC axpy_box_plain
#include "selah_kernel_axpy_proc.INC"

   ! lincomb: masked per layout, unmasked
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC lincomb_box_masked_first
#include "selah_kernel_lincomb_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC lincomb_box_masked_last
#include "selah_kernel_lincomb_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC lincomb_box_plain
#include "selah_kernel_lincomb_proc.INC"

   ! lincomb_to: masked per layout, unmasked (#15 2.1)
#define SELAH_LT_BETA
#define SELAH_LT_Y
#define SELAH_LT_Y_ARG y,
#define SELAH_LT_EXPR alpha * x(i1,i2,i3,i4,i5) + beta * y(i1,i2,i3,i4,i5)
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC lincomb_to_box_masked_first
#include "selah_kernel_lincomb_to_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC lincomb_to_box_masked_last
#include "selah_kernel_lincomb_to_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC lincomb_to_box_plain
#include "selah_kernel_lincomb_to_proc.INC"
#undef SELAH_LT_EXPR
#undef SELAH_LT_BETA
#undef SELAH_LT_Y
#undef SELAH_LT_Y_ARG

   ! axpy_to: masked per layout, unmasked (#15 2.1)
#define SELAH_LT_Y
#define SELAH_LT_Y_ARG y,
#define SELAH_LT_EXPR y(i1,i2,i3,i4,i5) + alpha * x(i1,i2,i3,i4,i5)
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC axpy_to_box_masked_first
#include "selah_kernel_lincomb_to_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC axpy_to_box_masked_last
#include "selah_kernel_lincomb_to_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC axpy_to_box_plain
#include "selah_kernel_lincomb_to_proc.INC"
#undef SELAH_LT_EXPR
#undef SELAH_LT_Y
#undef SELAH_LT_Y_ARG

   ! scale_to: masked per layout, unmasked (#15 2.1)
#define SELAH_LT_Y_ARG
#define SELAH_LT_EXPR alpha * x(i1,i2,i3,i4,i5)
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC scale_to_box_masked_first
#include "selah_kernel_lincomb_to_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC scale_to_box_masked_last
#include "selah_kernel_lincomb_to_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC scale_to_box_plain
#include "selah_kernel_lincomb_to_proc.INC"
#undef SELAH_LT_EXPR
#undef SELAH_LT_Y_ARG

   ! axpy_chain: masked per layout, unmasked (#15 2.4)
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC axpy_chain_box_masked_first
#include "selah_kernel_axpy_chain_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC axpy_chain_box_masked_last
#include "selah_kernel_axpy_chain_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC axpy_chain_box_plain
#include "selah_kernel_axpy_chain_proc.INC"

   ! stage_state: masked with the fill of the inactive cells per layout, masked per layout, unmasked
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_FILL
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC stage_state_box_fill_first
#include "selah_kernel_stage_state_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC stage_state_box_fill_last
#include "selah_kernel_stage_state_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_FILL
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC stage_state_box_masked_first
#include "selah_kernel_stage_state_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC stage_state_box_masked_last
#include "selah_kernel_stage_state_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC stage_state_box_plain
#include "selah_kernel_stage_state_proc.INC"
#define SELAH_IX
#undef SELAH_SLOT
#define SELAH_SLOT(k) slot(k)
#undef SELAH_SLOT_ARG
#define SELAH_SLOT_ARG , slot
#undef SELAH_IX_DUMMY
#define SELAH_IX_DUMMY , slot
   ! stage_state: masked with the fill of the inactive cells per layout, masked per layout, unmasked -- indexed (#15 2.2)
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_FILL
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC stage_state_box_fill_first_ix
#include "selah_kernel_stage_state_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC stage_state_box_fill_last_ix
#include "selah_kernel_stage_state_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_FILL
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC stage_state_box_masked_first_ix
#include "selah_kernel_stage_state_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC stage_state_box_masked_last_ix
#include "selah_kernel_stage_state_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC stage_state_box_plain_ix
#include "selah_kernel_stage_state_proc.INC"
#undef SELAH_IX
#undef SELAH_SLOT
#define SELAH_SLOT(k) k
#undef SELAH_SLOT_ARG
#define SELAH_SLOT_ARG
#undef SELAH_IX_DUMMY
#define SELAH_IX_DUMMY

   ! step_update: with the step residual dq (masked per layout, unmasked), without it (masked per layout, unmasked)
#define SELAH_WITH_DQ
#undef SELAH_DQ_ARG
#define SELAH_DQ_ARG , dq
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC step_update_box_dq_masked_first
#include "selah_kernel_step_update_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC step_update_box_dq_masked_last
#include "selah_kernel_step_update_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC step_update_box_dq_plain
#include "selah_kernel_step_update_proc.INC"
#undef SELAH_WITH_DQ
#undef SELAH_DQ_ARG
#define SELAH_DQ_ARG
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC step_update_box_masked_first
#include "selah_kernel_step_update_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC step_update_box_masked_last
#include "selah_kernel_step_update_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC step_update_box_plain
#include "selah_kernel_step_update_proc.INC"
#define SELAH_IX
#undef SELAH_SLOT
#define SELAH_SLOT(k) slot(k)
#undef SELAH_SLOT_ARG
#define SELAH_SLOT_ARG , slot
#undef SELAH_IX_DUMMY
#define SELAH_IX_DUMMY , slot
   ! step_update: with the step residual dq (masked per layout, unmasked), without it (masked per layout, unmasked)
   ! (the indexed copies, #15 2.2)
#define SELAH_WITH_DQ
#undef SELAH_DQ_ARG
#define SELAH_DQ_ARG , dq
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC step_update_box_dq_masked_first_ix
#include "selah_kernel_step_update_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC step_update_box_dq_masked_last_ix
#include "selah_kernel_step_update_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC step_update_box_dq_plain_ix
#include "selah_kernel_step_update_proc.INC"
#undef SELAH_WITH_DQ
#undef SELAH_DQ_ARG
#define SELAH_DQ_ARG
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC step_update_box_masked_first_ix
#include "selah_kernel_step_update_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC step_update_box_masked_last_ix
#include "selah_kernel_step_update_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC step_update_box_plain_ix
#include "selah_kernel_step_update_proc.INC"
#undef SELAH_IX
#undef SELAH_SLOT
#define SELAH_SLOT(k) k
#undef SELAH_SLOT_ARG
#define SELAH_SLOT_ARG
#undef SELAH_IX_DUMMY
#define SELAH_IX_DUMMY

   ! step_error: masked per layout, unmasked
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC step_error_box_masked_first
#include "selah_kernel_step_error_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC step_error_box_masked_last
#include "selah_kernel_step_error_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC step_error_box_plain
#include "selah_kernel_step_error_proc.INC"
   ! step_error with a tolerance per component: the same three variants
#define SELAH_TOL_ARRAY
#undef SELAH_TOL_ARG
#define SELAH_TOL_ARG , atol, rtol
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC step_error_box_tol_masked_first
#include "selah_kernel_step_error_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC step_error_box_tol_masked_last
#include "selah_kernel_step_error_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC step_error_box_tol_plain
#include "selah_kernel_step_error_proc.INC"
#define SELAH_IX
#undef SELAH_SLOT
#define SELAH_SLOT(k) slot(k)
#undef SELAH_SLOT_ARG
#define SELAH_SLOT_ARG , slot
#undef SELAH_IX_DUMMY
#define SELAH_IX_DUMMY , slot
#undef SELAH_TOL_ARRAY
#undef SELAH_TOL_ARG
#define SELAH_TOL_ARG
   ! step_error: masked per layout, unmasked -- indexed (#15 2.2)
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC step_error_box_masked_first_ix
#include "selah_kernel_step_error_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC step_error_box_masked_last_ix
#include "selah_kernel_step_error_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC step_error_box_plain_ix
#include "selah_kernel_step_error_proc.INC"
   ! step_error with a tolerance per component: the same three variants
#define SELAH_TOL_ARRAY
#undef SELAH_TOL_ARG
#define SELAH_TOL_ARG , atol, rtol
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC step_error_box_tol_masked_first_ix
#include "selah_kernel_step_error_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC step_error_box_tol_masked_last_ix
#include "selah_kernel_step_error_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC step_error_box_tol_plain_ix
#include "selah_kernel_step_error_proc.INC"
#undef SELAH_IX
#undef SELAH_SLOT
#define SELAH_SLOT(k) k
#undef SELAH_SLOT_ARG
#define SELAH_SLOT_ARG
#undef SELAH_IX_DUMMY
#define SELAH_IX_DUMMY
   ! step_error_acc: masked per layout, unmasked; then with a tolerance per component
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC step_error_acc_box_tol_masked_first
#include "selah_kernel_step_error_acc_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC step_error_acc_box_tol_masked_last
#include "selah_kernel_step_error_acc_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC step_error_acc_box_tol_plain
#include "selah_kernel_step_error_acc_proc.INC"
#undef SELAH_TOL_ARRAY
#undef SELAH_TOL_ARG
#define SELAH_TOL_ARG
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC step_error_acc_box_masked_first
#include "selah_kernel_step_error_acc_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC step_error_acc_box_masked_last
#include "selah_kernel_step_error_acc_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC step_error_acc_box_plain
#include "selah_kernel_step_error_acc_proc.INC"

   ! ketcheson_3s_stage (#14 2.4): with and without the error accumulator, the first stage, masked per layout, unmasked
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_3S_ERR
#undef SELAH_FIRST
#undef SELAH_E_ARG
#define SELAH_E_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC ketcheson_3s_stage_box_masked_first
#include "selah_kernel_ketcheson_3s_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_3S_ERR
#undef SELAH_FIRST
#undef SELAH_E_ARG
#define SELAH_E_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC ketcheson_3s_stage_box_masked_last
#include "selah_kernel_ketcheson_3s_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_3S_ERR
#undef SELAH_FIRST
#undef SELAH_E_ARG
#define SELAH_E_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC ketcheson_3s_stage_box_plain
#include "selah_kernel_ketcheson_3s_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_3S_ERR
#undef SELAH_FIRST
#undef SELAH_E_ARG
#define SELAH_E_ARG
#define SELAH_FIRST
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC ketcheson_3s_stage_box_first_masked_first
#include "selah_kernel_ketcheson_3s_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_3S_ERR
#undef SELAH_FIRST
#undef SELAH_E_ARG
#define SELAH_E_ARG
#define SELAH_FIRST
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC ketcheson_3s_stage_box_first_masked_last
#include "selah_kernel_ketcheson_3s_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_3S_ERR
#undef SELAH_FIRST
#undef SELAH_E_ARG
#define SELAH_E_ARG
#define SELAH_FIRST
#define SELAH_MASK_ARG
#define SELAH_PROC ketcheson_3s_stage_box_first_plain
#include "selah_kernel_ketcheson_3s_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_3S_ERR
#undef SELAH_FIRST
#undef SELAH_E_ARG
#define SELAH_3S_ERR
#define SELAH_E_ARG , e
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC ketcheson_3s_stage_box_err_masked_first
#include "selah_kernel_ketcheson_3s_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_3S_ERR
#undef SELAH_FIRST
#undef SELAH_E_ARG
#define SELAH_3S_ERR
#define SELAH_E_ARG , e
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC ketcheson_3s_stage_box_err_masked_last
#include "selah_kernel_ketcheson_3s_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_3S_ERR
#undef SELAH_FIRST
#undef SELAH_E_ARG
#define SELAH_3S_ERR
#define SELAH_E_ARG , e
#define SELAH_MASK_ARG
#define SELAH_PROC ketcheson_3s_stage_box_err_plain
#include "selah_kernel_ketcheson_3s_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_3S_ERR
#undef SELAH_FIRST
#undef SELAH_E_ARG
#define SELAH_3S_ERR
#define SELAH_E_ARG , e
#define SELAH_FIRST
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC ketcheson_3s_stage_box_err_first_masked_first
#include "selah_kernel_ketcheson_3s_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_3S_ERR
#undef SELAH_FIRST
#undef SELAH_E_ARG
#define SELAH_3S_ERR
#define SELAH_E_ARG , e
#define SELAH_FIRST
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC ketcheson_3s_stage_box_err_first_masked_last
#include "selah_kernel_ketcheson_3s_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_3S_ERR
#undef SELAH_FIRST
#undef SELAH_E_ARG
#define SELAH_3S_ERR
#define SELAH_E_ARG , e
#define SELAH_FIRST
#define SELAH_MASK_ARG
#define SELAH_PROC ketcheson_3s_stage_box_err_first_plain
#include "selah_kernel_ketcheson_3s_stage_proc.INC"
   ! rkc_stage (#14 3.2): out of place and in place, masked per layout, unmasked
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_RKC_INPLACE
#undef SELAH_YM2_ARG
#define SELAH_YM2_ARG , ym2
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC rkc_stage_box_masked_first
#include "selah_kernel_rkc_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_RKC_INPLACE
#undef SELAH_YM2_ARG
#define SELAH_YM2_ARG , ym2
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC rkc_stage_box_masked_last
#include "selah_kernel_rkc_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_RKC_INPLACE
#undef SELAH_YM2_ARG
#define SELAH_YM2_ARG , ym2
#define SELAH_MASK_ARG
#define SELAH_PROC rkc_stage_box_plain
#include "selah_kernel_rkc_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_RKC_INPLACE
#undef SELAH_YM2_ARG
#define SELAH_RKC_INPLACE
#define SELAH_YM2_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC rkc_stage_box_inplace_masked_first
#include "selah_kernel_rkc_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_RKC_INPLACE
#undef SELAH_YM2_ARG
#define SELAH_RKC_INPLACE
#define SELAH_YM2_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC rkc_stage_box_inplace_masked_last
#include "selah_kernel_rkc_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_RKC_INPLACE
#undef SELAH_YM2_ARG
#define SELAH_RKC_INPLACE
#define SELAH_YM2_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC rkc_stage_box_inplace_plain
#include "selah_kernel_rkc_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_RKC_INPLACE
#undef SELAH_YM2_ARG

#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_3S_ERR
#undef SELAH_FIRST
#undef SELAH_E_ARG

   ! kcl_stage (#14 2.3): 2R and 3R, with and without the error accumulator, the first stage, masked per layout,
   ! unmasked
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_KCL_3R
#undef SELAH_KCL_ERR
#undef SELAH_FIRST
#undef SELAH_T_ARG
#undef SELAH_E_ARG
#define SELAH_T_ARG
#define SELAH_E_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC kcl_stage_box_2r_masked_first
#include "selah_kernel_kcl_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_KCL_3R
#undef SELAH_KCL_ERR
#undef SELAH_FIRST
#undef SELAH_T_ARG
#undef SELAH_E_ARG
#define SELAH_T_ARG
#define SELAH_E_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC kcl_stage_box_2r_masked_last
#include "selah_kernel_kcl_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_KCL_3R
#undef SELAH_KCL_ERR
#undef SELAH_FIRST
#undef SELAH_T_ARG
#undef SELAH_E_ARG
#define SELAH_T_ARG
#define SELAH_E_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC kcl_stage_box_2r_plain
#include "selah_kernel_kcl_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_KCL_3R
#undef SELAH_KCL_ERR
#undef SELAH_FIRST
#undef SELAH_T_ARG
#undef SELAH_E_ARG
#define SELAH_T_ARG
#define SELAH_KCL_ERR
#define SELAH_E_ARG , e
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC kcl_stage_box_2r_err_masked_first
#include "selah_kernel_kcl_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_KCL_3R
#undef SELAH_KCL_ERR
#undef SELAH_FIRST
#undef SELAH_T_ARG
#undef SELAH_E_ARG
#define SELAH_T_ARG
#define SELAH_KCL_ERR
#define SELAH_E_ARG , e
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC kcl_stage_box_2r_err_masked_last
#include "selah_kernel_kcl_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_KCL_3R
#undef SELAH_KCL_ERR
#undef SELAH_FIRST
#undef SELAH_T_ARG
#undef SELAH_E_ARG
#define SELAH_T_ARG
#define SELAH_KCL_ERR
#define SELAH_E_ARG , e
#define SELAH_MASK_ARG
#define SELAH_PROC kcl_stage_box_2r_err_plain
#include "selah_kernel_kcl_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_KCL_3R
#undef SELAH_KCL_ERR
#undef SELAH_FIRST
#undef SELAH_T_ARG
#undef SELAH_E_ARG
#define SELAH_T_ARG
#define SELAH_KCL_ERR
#define SELAH_E_ARG , e
#define SELAH_FIRST
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC kcl_stage_box_2r_err_first_masked_first
#include "selah_kernel_kcl_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_KCL_3R
#undef SELAH_KCL_ERR
#undef SELAH_FIRST
#undef SELAH_T_ARG
#undef SELAH_E_ARG
#define SELAH_T_ARG
#define SELAH_KCL_ERR
#define SELAH_E_ARG , e
#define SELAH_FIRST
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC kcl_stage_box_2r_err_first_masked_last
#include "selah_kernel_kcl_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_KCL_3R
#undef SELAH_KCL_ERR
#undef SELAH_FIRST
#undef SELAH_T_ARG
#undef SELAH_E_ARG
#define SELAH_T_ARG
#define SELAH_KCL_ERR
#define SELAH_E_ARG , e
#define SELAH_FIRST
#define SELAH_MASK_ARG
#define SELAH_PROC kcl_stage_box_2r_err_first_plain
#include "selah_kernel_kcl_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_KCL_3R
#undef SELAH_KCL_ERR
#undef SELAH_FIRST
#undef SELAH_T_ARG
#undef SELAH_E_ARG
#define SELAH_KCL_3R
#define SELAH_T_ARG , t
#define SELAH_E_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC kcl_stage_box_3r_masked_first
#include "selah_kernel_kcl_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_KCL_3R
#undef SELAH_KCL_ERR
#undef SELAH_FIRST
#undef SELAH_T_ARG
#undef SELAH_E_ARG
#define SELAH_KCL_3R
#define SELAH_T_ARG , t
#define SELAH_E_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC kcl_stage_box_3r_masked_last
#include "selah_kernel_kcl_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_KCL_3R
#undef SELAH_KCL_ERR
#undef SELAH_FIRST
#undef SELAH_T_ARG
#undef SELAH_E_ARG
#define SELAH_KCL_3R
#define SELAH_T_ARG , t
#define SELAH_E_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC kcl_stage_box_3r_plain
#include "selah_kernel_kcl_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_KCL_3R
#undef SELAH_KCL_ERR
#undef SELAH_FIRST
#undef SELAH_T_ARG
#undef SELAH_E_ARG
#define SELAH_KCL_3R
#define SELAH_T_ARG , t
#define SELAH_E_ARG
#define SELAH_FIRST
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC kcl_stage_box_3r_first_masked_first
#include "selah_kernel_kcl_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_KCL_3R
#undef SELAH_KCL_ERR
#undef SELAH_FIRST
#undef SELAH_T_ARG
#undef SELAH_E_ARG
#define SELAH_KCL_3R
#define SELAH_T_ARG , t
#define SELAH_E_ARG
#define SELAH_FIRST
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC kcl_stage_box_3r_first_masked_last
#include "selah_kernel_kcl_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_KCL_3R
#undef SELAH_KCL_ERR
#undef SELAH_FIRST
#undef SELAH_T_ARG
#undef SELAH_E_ARG
#define SELAH_KCL_3R
#define SELAH_T_ARG , t
#define SELAH_E_ARG
#define SELAH_FIRST
#define SELAH_MASK_ARG
#define SELAH_PROC kcl_stage_box_3r_first_plain
#include "selah_kernel_kcl_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_KCL_3R
#undef SELAH_KCL_ERR
#undef SELAH_FIRST
#undef SELAH_T_ARG
#undef SELAH_E_ARG
#define SELAH_KCL_3R
#define SELAH_T_ARG , t
#define SELAH_KCL_ERR
#define SELAH_E_ARG , e
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC kcl_stage_box_3r_err_masked_first
#include "selah_kernel_kcl_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_KCL_3R
#undef SELAH_KCL_ERR
#undef SELAH_FIRST
#undef SELAH_T_ARG
#undef SELAH_E_ARG
#define SELAH_KCL_3R
#define SELAH_T_ARG , t
#define SELAH_KCL_ERR
#define SELAH_E_ARG , e
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC kcl_stage_box_3r_err_masked_last
#include "selah_kernel_kcl_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_KCL_3R
#undef SELAH_KCL_ERR
#undef SELAH_FIRST
#undef SELAH_T_ARG
#undef SELAH_E_ARG
#define SELAH_KCL_3R
#define SELAH_T_ARG , t
#define SELAH_KCL_ERR
#define SELAH_E_ARG , e
#define SELAH_MASK_ARG
#define SELAH_PROC kcl_stage_box_3r_err_plain
#include "selah_kernel_kcl_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_KCL_3R
#undef SELAH_KCL_ERR
#undef SELAH_FIRST
#undef SELAH_T_ARG
#undef SELAH_E_ARG
#define SELAH_KCL_3R
#define SELAH_T_ARG , t
#define SELAH_KCL_ERR
#define SELAH_E_ARG , e
#define SELAH_FIRST
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC kcl_stage_box_3r_err_first_masked_first
#include "selah_kernel_kcl_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_KCL_3R
#undef SELAH_KCL_ERR
#undef SELAH_FIRST
#undef SELAH_T_ARG
#undef SELAH_E_ARG
#define SELAH_KCL_3R
#define SELAH_T_ARG , t
#define SELAH_KCL_ERR
#define SELAH_E_ARG , e
#define SELAH_FIRST
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC kcl_stage_box_3r_err_first_masked_last
#include "selah_kernel_kcl_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_KCL_3R
#undef SELAH_KCL_ERR
#undef SELAH_FIRST
#undef SELAH_T_ARG
#undef SELAH_E_ARG
#define SELAH_KCL_3R
#define SELAH_T_ARG , t
#define SELAH_KCL_ERR
#define SELAH_E_ARG , e
#define SELAH_FIRST
#define SELAH_MASK_ARG
#define SELAH_PROC kcl_stage_box_3r_err_first_plain
#include "selah_kernel_kcl_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#undef SELAH_KCL_3R
#undef SELAH_KCL_ERR
#undef SELAH_FIRST
#undef SELAH_T_ARG
#undef SELAH_E_ARG

   ! shu_osher_2r_stage_err: the first stage (e not read) and the others, masked per layout, unmasked
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_E_FIRST
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC shu_osher_2r_stage_err_box_e0_masked_first
#include "selah_kernel_shu_osher_2r_stage_err_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC shu_osher_2r_stage_err_box_e0_masked_last
#include "selah_kernel_shu_osher_2r_stage_err_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC shu_osher_2r_stage_err_box_e0_plain
#include "selah_kernel_shu_osher_2r_stage_err_proc.INC"
#undef SELAH_E_FIRST
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC shu_osher_2r_stage_err_box_masked_first
#include "selah_kernel_shu_osher_2r_stage_err_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC shu_osher_2r_stage_err_box_masked_last
#include "selah_kernel_shu_osher_2r_stage_err_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC shu_osher_2r_stage_err_box_plain
#include "selah_kernel_shu_osher_2r_stage_err_proc.INC"

   ! shu_osher_2r_stage: masked per layout, unmasked
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC shu_osher_2r_stage_box_masked_first
#include "selah_kernel_shu_osher_2r_stage_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC shu_osher_2r_stage_box_masked_last
#include "selah_kernel_shu_osher_2r_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC shu_osher_2r_stage_box_plain
#include "selah_kernel_shu_osher_2r_stage_proc.INC"
   ! the first stage with the u^n copy (#15 2.5): shu_osher_2r_stage and its e0 error variant, each masked per layout
   ! and unmasked, with SELAH_2R_SAVE
#define SELAH_2R_SAVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC shu_osher_2r_stage_box_save_masked_first
#include "selah_kernel_shu_osher_2r_stage_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC shu_osher_2r_stage_box_save_masked_last
#include "selah_kernel_shu_osher_2r_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC shu_osher_2r_stage_box_save_plain
#include "selah_kernel_shu_osher_2r_stage_proc.INC"
#define SELAH_E_FIRST
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC shu_osher_2r_stage_err_box_e0_save_masked_first
#include "selah_kernel_shu_osher_2r_stage_err_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC shu_osher_2r_stage_err_box_e0_save_masked_last
#include "selah_kernel_shu_osher_2r_stage_err_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC shu_osher_2r_stage_err_box_e0_save_plain
#include "selah_kernel_shu_osher_2r_stage_err_proc.INC"
#undef SELAH_E_FIRST
#undef SELAH_2R_SAVE

   ! williamson_2n_stage: a = 0 (masked per layout, unmasked), a /= 0 (masked per layout, unmasked)
#define SELAH_A_ZERO
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC williamson_2n_stage_box_a0_masked_first
#include "selah_kernel_williamson_2n_stage_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC williamson_2n_stage_box_a0_masked_last
#include "selah_kernel_williamson_2n_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC williamson_2n_stage_box_a0_plain
#include "selah_kernel_williamson_2n_stage_proc.INC"
#undef SELAH_A_ZERO
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC williamson_2n_stage_box_masked_first
#include "selah_kernel_williamson_2n_stage_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC williamson_2n_stage_box_masked_last
#include "selah_kernel_williamson_2n_stage_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC williamson_2n_stage_box_plain
#include "selah_kernel_williamson_2n_stage_proc.INC"
   ! leapfrog: unfiltered (masked per layout, unmasked), filtered (masked per layout, unmasked)
#define SELAH_UNFILTERED
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC leapfrog_box_unfiltered_masked_first
#include "selah_kernel_leapfrog_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC leapfrog_box_unfiltered_masked_last
#include "selah_kernel_leapfrog_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC leapfrog_box_unfiltered_plain
#include "selah_kernel_leapfrog_proc.INC"
#undef SELAH_UNFILTERED
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC leapfrog_box_masked_first
#include "selah_kernel_leapfrog_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC leapfrog_box_masked_last
#include "selah_kernel_leapfrog_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC leapfrog_box_plain
#include "selah_kernel_leapfrog_proc.INC"
   ! history: into q saving the old q (masked per layout, unmasked), into q, into a register
#define SELAH_TO_Q
#define SELAH_SAVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC history_box_save_masked_first
#include "selah_kernel_history_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC history_box_save_masked_last
#include "selah_kernel_history_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC history_box_save_plain
#include "selah_kernel_history_proc.INC"
#undef SELAH_SAVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC history_box_q_masked_first
#include "selah_kernel_history_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC history_box_q_masked_last
#include "selah_kernel_history_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC history_box_q_plain
#include "selah_kernel_history_proc.INC"
#undef SELAH_TO_Q
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG , mask
#define SELAH_ACTIVE mask(mc,i2,i3,i4,i5) < 0._R_P
#define SELAH_PROC history_box_reg_masked_first
#include "selah_kernel_history_proc.INC"
#undef SELAH_ACTIVE
#define SELAH_ACTIVE mask(i1,i2,i3,i4,mc) < 0._R_P
#define SELAH_PROC history_box_reg_masked_last
#include "selah_kernel_history_proc.INC"
#undef SELAH_ACTIVE
#undef SELAH_MASK_ARG
#define SELAH_MASK_ARG
#define SELAH_PROC history_box_reg_plain
#include "selah_kernel_history_proc.INC"
endmodule selah_kernels_box
