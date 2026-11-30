   ! One variant of the box kernel leapfrog of SELAH (selah_kernels_box) as a procedure of its own: SELAH_PROC is its
   ! name (undefined at the end), SELAH_ACTIVE, SELAH_MASK_ARG and SELAH_UNFILTERED select the variant (see the private
   ! procedures of selah_kernels_box). The dummy arguments are those of leapfrog_box.
   subroutine SELAH_PROC(bx, dt, nu, alpha, h, r, q, mask, mask_comp)
   type(box),    intent(in)           :: bx                  !< Box.
   real(R_P),    intent(in)           :: dt                  !< Time step.
   real(R_P),    intent(in)           :: nu                  !< Filter strength.
   real(R_P),    intent(in)           :: alpha               !< Filter share on U^n.
   real(R_P),    intent(inout)        :: h(SELAH_BOUNDS)     !< History: filtered U^{n-1} in, filtered U^n out.
   real(R_P),    intent(in)           :: r(SELAH_BOUNDS)     !< Residual at U^n.
   real(R_P),    intent(inout)        :: q(SELAH_BOUNDS)     !< U^n in, U^{n+1} out.
   real(R_P),    intent(in), optional :: mask(SELAH_BOUNDS)  !< Active where mask(..., mask_comp) < 0.
   integer(I4P), intent(in), optional :: mask_comp           !< Mask component (default: the last).
   real(R_P)                          :: two_dt, half_nu, am1 !< 2 dt, nu/2, alpha - 1.
#ifdef SELAH_UNFILTERED
   real(R_P)                          :: w                    !< Unfiltered U^{n+1} (private).
#else
   real(R_P)                          :: w, d                 !< Unfiltered U^{n+1}, displacement (private).
#endif
#include "selah_kernel_decl.INC"

#include "selah_kernel_setup.INC"
   two_dt = 2._R_P * dt ; half_nu = 0.5_R_P * nu ; am1 = alpha - 1._R_P
#include "selah_kernel_leapfrog.INC"
   endsubroutine SELAH_PROC
#undef SELAH_PROC
