   ! One variant of the box kernel kcl_stage of SELAH (selah_kernels_box) as a procedure of its own: SELAH_PROC is its
   ! name (undefined at the end); SELAH_ACTIVE, SELAH_MASK_ARG, SELAH_KCL_3R, SELAH_KCL_ERR, SELAH_FIRST, SELAH_T_ARG and
   ! SELAH_E_ARG select the variant (see the private procedures of selah_kernels_box). The dummy arguments are those of
   ! kcl_stage_box: c and t with SELAH_KCL_3R, w and e with SELAH_KCL_ERR.
#ifdef SELAH_KCL_3R
#define SELAH_KCL_3R_DUMMIES , c, t
#else
#define SELAH_KCL_3R_DUMMIES
#endif
#ifdef SELAH_KCL_ERR
#define SELAH_KCL_ERR_DUMMIES , w, e
#else
#define SELAH_KCL_ERR_DUMMIES
#endif
   subroutine SELAH_PROC(bx, dt, a, b, r, x, q SELAH_KCL_3R_DUMMIES SELAH_KCL_ERR_DUMMIES, mask, mask_comp)
   type(box),    intent(in)           :: bx                  !< Box.
   real(R_P),    intent(in)           :: dt                  !< Time step.
   real(R_P),    intent(in)           :: a                   !< a_{k+1,k}: the next stage's weight of r.
   real(R_P),    intent(in)           :: b                   !< b_k.
   real(R_P),    intent(in)           :: r(SELAH_BOUNDS)     !< Residual of the stage.
   real(R_P),    intent(inout)        :: x(SELAH_BOUNDS)     !< The next stage's state.
   real(R_P),    intent(inout)        :: q(SELAH_BOUNDS)     !< Solution, advanced.
#ifdef SELAH_KCL_3R
   real(R_P),    intent(in)           :: c                   !< a_{k+2,k} - b_k.
   real(R_P),    intent(inout)        :: t(SELAH_BOUNDS)     !< The carried part of F_k.
#endif
#ifdef SELAH_KCL_ERR
   real(R_P),    intent(in)           :: w                   !< Error weight b_k - b_hat_k.
   real(R_P),    intent(inout)        :: e(SELAH_BOUNDS)     !< Error accumulator.
#endif
   real(R_P),    intent(in), optional :: mask(SELAH_BOUNDS)  !< Active where mask(..., mask_comp) < 0.
   integer(I4P), intent(in), optional :: mask_comp           !< Mask component (default: the last).
#include "selah_kernel_decl.INC"

#include "selah_kernel_setup.INC"
#include "selah_kernel_kcl_stage.INC"
   endsubroutine SELAH_PROC
#undef SELAH_PROC
#undef SELAH_KCL_3R_DUMMIES
#undef SELAH_KCL_ERR_DUMMIES
