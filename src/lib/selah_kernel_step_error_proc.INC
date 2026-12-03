   ! One variant of the box kernel step_error of SELAH (selah_kernels_box) as a procedure of its own: SELAH_PROC is its
   ! name (undefined at the end), SELAH_ACTIVE and SELAH_MASK_ARG select the variant. The dummy arguments are those of
   ! step_error_box.
   subroutine SELAH_PROC(bx, n, dt, coef, coef_e, regs, q, atol, rtol, emax, esum, ncells, mask, mask_comp)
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
   real(R_P)                          :: d, e, w               !< Private sums and the scaled error.
   integer(I4P)                       :: k                     !< Counter.
#include "selah_kernel_decl.INC"

#include "selah_kernel_setup.INC"
   emax = 0._R_P ; esum = 0._R_P ; ncells = 0_I8P
#include "selah_kernel_step_error.INC"
   endsubroutine SELAH_PROC
#undef SELAH_PROC
