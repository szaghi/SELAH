   ! One variant of the box kernel rkc_stage of SELAH (selah_kernels_box) as a procedure of its own: SELAH_PROC is its
   ! name (undefined at the end); SELAH_ACTIVE, SELAH_MASK_ARG, SELAH_RKC_INPLACE and SELAH_YM2_ARG select the variant
   ! (see the private procedures of selah_kernels_box). ym2 is a dummy out of place only.
#ifdef SELAH_RKC_INPLACE
#define SELAH_RKC_YM2_DUMMY
#else
#define SELAH_RKC_YM2_DUMMY , ym2
#endif
   subroutine SELAH_PROC(bx, dt, c0, mu, nu, mut, gamt, r, r0, y0, ym1 SELAH_RKC_YM2_DUMMY, y, mask, mask_comp)
   type(box),    intent(in)           :: bx                  !< Box.
   real(R_P),    intent(in)           :: dt                  !< Time step.
   real(R_P),    intent(in)           :: c0, mu, nu          !< 1 - mu_j - nu_j, mu_j, nu_j.
   real(R_P),    intent(in)           :: mut, gamt           !< mut_j, gamt_j.
   real(R_P),    intent(in)           :: r(SELAH_BOUNDS)     !< F(Y_{j-1}).
   real(R_P),    intent(in)           :: r0(SELAH_BOUNDS)    !< F(Y_0).
   real(R_P),    intent(in)           :: y0(SELAH_BOUNDS)    !< Y_0 = u^n.
   real(R_P),    intent(in)           :: ym1(SELAH_BOUNDS)   !< Y_{j-1}.
#ifndef SELAH_RKC_INPLACE
   real(R_P),    intent(in)           :: ym2(SELAH_BOUNDS)   !< Y_{j-2}.
#endif
   real(R_P),    intent(inout)        :: y(SELAH_BOUNDS)     !< Y_j (in place: Y_{j-2} on entry).
   real(R_P),    intent(in), optional :: mask(SELAH_BOUNDS)  !< Active where mask(..., mask_comp) < 0.
   integer(I4P), intent(in), optional :: mask_comp           !< Mask component (default: the last).
#include "selah_kernel_decl.INC"

#include "selah_kernel_setup.INC"
#include "selah_kernel_rkc_stage.INC"
   endsubroutine SELAH_PROC
#undef SELAH_PROC
#undef SELAH_RKC_YM2_DUMMY
