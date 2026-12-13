   ! One variant of the out-of-place box kernels of SELAH (selah_kernels_box, #15 2.1) as a procedure of its own:
   ! selah_proc is its name (undefined at the end), selah_lt_expr the expression, selah_lt_beta and selah_lt_y defined
   ! when it reads beta and y, selah_active and selah_mask_arg the variant (see the private procedures of
   ! selah_kernels_box). The dummy arguments are those of the public routine of the form.
#if defined SELAH_LT_BETA
   subroutine SELAH_PROC(bx, alpha, x, beta, y, z, mask, mask_comp)
#elif defined SELAH_LT_Y
   subroutine SELAH_PROC(bx, alpha, x, y, z, mask, mask_comp)
#else
   subroutine SELAH_PROC(bx, alpha, x, z, mask, mask_comp)
#endif
   type(box),    intent(in)           :: bx                  !< Box.
   real(R_P),    intent(in)           :: alpha               !< Coefficient of x.
   real(R_P),    intent(in)           :: x(SELAH_BOUNDS)     !< First field.
#if defined SELAH_LT_BETA
   real(R_P),    intent(in)           :: beta                !< Coefficient of y.
#endif
#if defined SELAH_LT_Y
   real(R_P),    intent(in)           :: y(SELAH_BOUNDS)     !< Second field.
#endif
   ! Result (inactive cells untouched).
   real(R_P),    intent(inout)        :: z(SELAH_BOUNDS)
   ! Active where mask(..., mask_comp) < 0.
   real(R_P),    intent(in), optional :: mask(SELAH_BOUNDS)
   integer(I4P), intent(in), optional :: mask_comp           !< Mask component (default: the last).
#include "selah_kernel_decl.INC"

#include "selah_kernel_setup.INC"
#include "selah_kernel_lincomb_to.INC"
   endsubroutine SELAH_PROC
#undef SELAH_PROC
