   ! One variant of the box kernel step_error of SELAH (selah_kernels_box) as a procedure of its own: selah_proc is its
   ! name (undefined at the end), selah_active and selah_mask_arg select the variant, selah_tol_array the tolerances
   ! per component. The dummy arguments are those of step_error_box (step_error_box_tol with selah_tol_array).
   subroutine SELAH_PROC(bx, n, dt, coef, coef_e SELAH_IX_DUMMY, regs, q, atol, rtol, emax, esum, ncells, &
                         mask, mask_comp)
   type(box),    intent(in)           :: bx                    !< Box.
   integer(I4P), intent(in)           :: n                     !< Registers summed.
   real(R_P),    intent(in)           :: dt                    !< Time step.
   real(R_P),    intent(in)           :: coef(1:)              !< Weights b [n or more].
   real(R_P),    intent(in)           :: coef_e(1:)            !< Error weights b - b_hat [n or more].
#ifdef SELAH_IX
   integer(I4P), intent(in)           :: slot(1:)              !< Register of each term (#15 2.2) [n or more].
#endif
   ! Residual registers [..., n or more].
   real(R_P),    intent(in)           :: regs(SELAH_BOUNDS,1:)
   ! Solution at the start of the step.
   real(R_P),    intent(in)           :: q(SELAH_BOUNDS)
#ifdef SELAH_TOL_ARRAY
   real(R_P),    intent(in)           :: atol(1:)              !< Absolute tolerance of each component.
   real(R_P),    intent(in)           :: rtol(1:)              !< Relative tolerance of each component.
#else
   real(R_P),    intent(in)           :: atol                  !< Absolute tolerance.
   real(R_P),    intent(in)           :: rtol                  !< Relative tolerance.
#endif
   real(R_P),    intent(out)          :: emax                  !< max |e| / sc over the box.
   real(R_P),    intent(out)          :: esum                  !< sum (e / sc)^2 over the box.
   integer(I8P), intent(out)          :: ncells                !< Cells visited.
   ! Active where mask(..., mask_comp) < 0.
   real(R_P),    intent(in), optional :: mask(SELAH_BOUNDS)
   integer(I4P), intent(in), optional :: mask_comp             !< Mask component (default: the last).
   real(R_P)                          :: d, e, w               !< Private sums and the scaled error.
   integer(I4P)                       :: k                     !< Counter.
#ifdef SELAH_TOL_ARRAY
   integer(I4P)                       :: vl, off               !< Component map: iv = i1 + (i5 - i1) vl + off.
#endif
#include "selah_kernel_decl.INC"

#include "selah_kernel_setup.INC"
   emax = 0._R_P ; esum = 0._R_P ; ncells = 0_I8P
#ifdef SELAH_TOL_ARRAY
   vl = merge(1_I4P, 0_I4P, component_dim(bx) == 5_I4P)
   off = 1_I4P - bx%lb(component_dim(bx))
#endif
#include "selah_kernel_step_error.INC"
   if (bx%on_device .and. bx%queue /= -1_I4P) then ! the reduction read on the host: its queue first (#15 D7)
      !$acc wait(bx%queue)
   endif
   endsubroutine SELAH_PROC
#undef SELAH_PROC
