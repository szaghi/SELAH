   ! One variant of the box kernel history of SELAH (selah_kernels_box) as a procedure of its own: SELAH_PROC is its
   ! name (undefined at the end), SELAH_ACTIVE, SELAH_MASK_ARG, SELAH_TO_Q and SELAH_SAVE select the variant (see the
   ! private procedures of selah_kernels_box). The dummy arguments are those of history_box.
   subroutine SELAH_PROC(bx, n, na, c0, coef, slot, dt, regs, q, ws, sout, mask, mask_comp)
   type(box),    intent(in)              :: bx                    !< Box.
   integer(I4P), intent(in)              :: n                     !< Terms.
   integer(I4P), intent(in)              :: na                    !< Terms of the first sum (not scaled by dt).
   real(R_P),    intent(in)              :: c0                    !< Weight of q.
   real(R_P),    intent(in)              :: coef(1:)              !< Weights [n or more].
   integer(I4P), intent(in)              :: slot(1:)              !< Register slots [n or more].
   real(R_P),    intent(in)              :: dt                    !< Time step.
   real(R_P),    intent(inout)           :: regs(SELAH_BOUNDS,1:) !< Registers.
#ifdef SELAH_TO_Q
   real(R_P),    intent(inout)           :: q(SELAH_BOUNDS)       !< Solution, advanced in place.
#else
   real(R_P),    intent(in)              :: q(SELAH_BOUNDS)       !< Solution.
#endif
   integer(I4P), intent(in)              :: ws                    !< Slot that takes the old q (SELAH_SAVE).
   integer(I4P), intent(in)              :: sout                  !< Slot written (without SELAH_TO_Q).
   real(R_P),    intent(in),    optional :: mask(SELAH_BOUNDS)    !< Active where mask(..., mask_comp) < 0.
   integer(I4P), intent(in),    optional :: mask_comp             !< Mask component (default: the last).
   real(R_P)                             :: s1, s2                !< Private sums.
   integer(I4P)                          :: m                     !< Counter.
#include "selah_kernel_decl.INC"

#include "selah_kernel_setup.INC"
#include "selah_kernel_history.INC"
   endsubroutine SELAH_PROC
#undef SELAH_PROC
