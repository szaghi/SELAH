   ! One variant of the box kernel axpy_chain of SELAH (selah_kernels_box, #15 2.4) as a procedure of its own: SELAH_PROC
   ! is its name (undefined at the end), SELAH_ACTIVE and SELAH_MASK_ARG select the variant (see the private procedures
   ! of selah_kernels_box). The dummy arguments are those of axpy_chain_box.
   subroutine SELAH_PROC(bx, n, coef, slot, regs, q, u, mask, mask_comp)
   type(box),    intent(in)           :: bx                    !< Box.
   integer(I4P), intent(in)           :: n                     !< Terms.
   real(R_P),    intent(in)           :: coef(1:)              !< Their coefficients, dt included [n or more].
   integer(I4P), intent(in)           :: slot(1:)              !< Their registers [n or more].
   real(R_P),    intent(in)           :: regs(SELAH_BOUNDS,1:) !< Registers.
   real(R_P),    intent(in)           :: q(SELAH_BOUNDS)       !< The start, q.
   real(R_P),    intent(inout)        :: u(SELAH_BOUNDS)       !< Result (inactive cells untouched).
   real(R_P),    intent(in), optional :: mask(SELAH_BOUNDS)    !< Active where mask(..., mask_comp) < 0.
   integer(I4P), intent(in), optional :: mask_comp             !< Mask component (default: the last).
   real(R_P)                          :: d                     !< The running value.
   integer(I4P)                       :: m                     !< Term.
#include "selah_kernel_decl.INC"

#include "selah_kernel_setup.INC"
#include "selah_kernel_axpy_chain.INC"
   endsubroutine SELAH_PROC
#undef SELAH_PROC
