   ! The body of a block-diagonal Newton step of SELAH (selah_newton), once per layout: NW_CELL(v) names the element of
   ! component v of the cell (ia, ib, ic, id), NW_LAST is defined when the components are the last dimension.
   type(box), intent(in)    :: bx                    !< Box.
   real(R_P), intent(in)    :: gam, atol, rtol       !< gamma, tolerances.
   real(R_P), intent(in)    :: e(SELAH_BOUNDS)       !< Explicit part.
   real(R_P), intent(in)    :: r(SELAH_BOUNDS)       !< R(y).
   real(R_P), intent(inout) :: y(SELAH_BOUNDS)       !< Iterate.
   real(R_P), intent(in)    :: jac(SELAH_BOUNDS,1:)  !< Blocks.
   real(R_P)                :: dmax                  !< Largest scaled correction.
   real(R_P)                :: m(NEWTON_MAX_BLOCK,NEWTON_MAX_BLOCK) !< I - gam J, eliminated in place.
   real(R_P)                :: d(NEWTON_MAX_BLOCK)   !< Residual, then correction.
   real(R_P)                :: p, t                  !< Multiplier, swap.
   integer(I4P)             :: piv, v, w, l          !< Pivot, counters.
   integer(I4P)             :: loa, lob, loc, lod, hia, hib, hic, hid !< The cells' range.
   integer(I4P)             :: ia, ib, ic, id        !< Cell counters.
   integer(I4P)             :: vlo, nc               !< First component, components.

#ifdef NW_LAST
   loa = bx%lo(1) ; lob = bx%lo(2) ; loc = bx%lo(3) ; lod = bx%lo(4)
   hia = bx%hi(1) ; hib = bx%hi(2) ; hic = bx%hi(3) ; hid = bx%hi(4)
   vlo = bx%lo(5) ; nc = bx%hi(5) - bx%lo(5) + 1_I4P
#else
   loa = bx%lo(2) ; lob = bx%lo(3) ; loc = bx%lo(4) ; lod = bx%lo(5)
   hia = bx%hi(2) ; hib = bx%hi(3) ; hic = bx%hi(4) ; hid = bx%hi(5)
   vlo = bx%lo(1) ; nc = bx%hi(1) - bx%lo(1) + 1_I4P
#endif
   if (nc > NEWTON_MAX_BLOCK) error stop 'selah_newton: more components than NEWTON_MAX_BLOCK'
   if (size(jac, dim=6) < nc) error stop 'selah_newton: jac needs one column per component of the box'
   dmax = 0._R_P
#include "selah_kernel_newton_block.INC"
