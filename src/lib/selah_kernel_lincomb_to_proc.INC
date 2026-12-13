   ! One variant of the out-of-place box kernels of SELAH (selah_kernels_box, #15 2.1) as a procedure of its own:
   ! SELAH_PROC is its name (undefined at the end), SELAH_LT_EXPR the expression, SELAH_LT_BETA and SELAH_LT_Y defined
   ! when it reads beta and y, SELAH_ACTIVE and SELAH_MASK_ARG the variant (see the private procedures of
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
   real(R_P),    intent(inout)        :: z(SELAH_BOUNDS)     !< Result (inactive cells untouched).
   real(R_P),    intent(in), optional :: mask(SELAH_BOUNDS)  !< Active where mask(..., mask_comp) < 0.
   integer(I4P), intent(in), optional :: mask_comp           !< Mask component (default: the last).
#include "selah_kernel_decl.INC"

#include "selah_kernel_setup.INC"
#include "selah_kernel_lincomb_to.INC"
   endsubroutine SELAH_PROC
#undef SELAH_PROC
