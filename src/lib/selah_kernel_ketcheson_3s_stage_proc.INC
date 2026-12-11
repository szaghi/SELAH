   ! One variant of the box kernel ketcheson_3s_stage of SELAH (selah_kernels_box) as a procedure of its own: SELAH_PROC
   ! is its name (undefined at the end); SELAH_ACTIVE, SELAH_MASK_ARG, SELAH_3S_ERR, SELAH_FIRST and SELAH_E_ARG select
   ! the variant (see the private procedures of selah_kernels_box). w and e are dummies with SELAH_3S_ERR only.
#ifdef SELAH_3S_ERR
#define SELAH_3S_ERR_DUMMIES , w, e
#else
#define SELAH_3S_ERR_DUMMIES
#endif
   subroutine SELAH_PROC(bx, dt, g1, g2, g3, beta, delta, r, s2, s3, q SELAH_3S_ERR_DUMMIES, mask, mask_comp)
   type(box),    intent(in)           :: bx                  !< Box.
   real(R_P),    intent(in)           :: dt                  !< Time step.
   real(R_P),    intent(in)           :: g1, g2, g3          !< gamma1_k, gamma2_k, gamma3_k.
   real(R_P),    intent(in)           :: beta, delta         !< beta_k, delta_k.
   real(R_P),    intent(in)           :: r(SELAH_BOUNDS)     !< Residual of the stage.
   real(R_P),    intent(inout)        :: s2(SELAH_BOUNDS)    !< S2.
   real(R_P),    intent(in)           :: s3(SELAH_BOUNDS)    !< S3 = u^n.
   real(R_P),    intent(inout)        :: q(SELAH_BOUNDS)     !< S1: the stage state, then the next one, then u^{n+1}.
#ifdef SELAH_3S_ERR
   real(R_P),    intent(in)           :: w                   !< Error weight b_k - b_hat_k.
   real(R_P),    intent(inout)        :: e(SELAH_BOUNDS)     !< Error accumulator.
#endif
   real(R_P),    intent(in), optional :: mask(SELAH_BOUNDS)  !< Active where mask(..., mask_comp) < 0.
   integer(I4P), intent(in), optional :: mask_comp           !< Mask component (default: the last).
   real(R_P)                          :: t2                  !< The new S2 of the cell.
#include "selah_kernel_decl.INC"

#include "selah_kernel_setup.INC"
#include "selah_kernel_ketcheson_3s_stage.INC"
   endsubroutine SELAH_PROC
#undef SELAH_PROC
#undef SELAH_3S_ERR_DUMMIES
