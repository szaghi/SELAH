   ! The body of a block-diagonal Newton step of SELAH (selah_newton), once per layout and block width: nw_cell(v) names
   ! the element of component v of the cell (ia, ib, ic, id), nw_last is defined when the components are the last
   ! dimension, nw_w is the width of the private block (#15 3.1: 1 to 5 exact, nw_exact defined and every loop to nw_w,
   ! the elimination unrolled; 8 and 16 the classes above, the loops to the box's nc).
   type(box), intent(in)    :: bx                    !< Box.
   real(R_P), intent(in)    :: gam, atol, rtol       !< gamma, tolerances.
   real(R_P), intent(in)    :: e(SELAH_BOUNDS)       !< Explicit part.
   real(R_P), intent(in)    :: r(SELAH_BOUNDS)       !< R(y).
   real(R_P), intent(inout) :: y(SELAH_BOUNDS)       !< Iterate.
   real(R_P), intent(in)    :: jac(SELAH_BOUNDS,1:)  !< Blocks.
   real(R_P)                :: dmax                  !< Largest scaled correction.
   real(R_P)                :: m(NW_W,NW_W)          !< I - gam J, eliminated in place.
   real(R_P)                :: d(NW_W)               !< Residual, then correction.
#if NW_W > 1 || !defined NW_EXACT
   real(R_P)                :: p, t, pm              !< Multiplier, swap, the pivot's magnitude.
   integer(I4P)             :: piv                   !< Pivot row.
#endif
#ifndef NW_EXACT
   integer(I4P)             :: l                     !< Column, row of the elimination.
#endif
   integer(I4P)             :: v, w                  !< Counters.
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
   if (nc > NW_W) error stop 'selah_newton: more components than the block kernel''s width'
#ifdef NW_EXACT
   if (nc /= NW_W) error stop 'selah_newton: the exact-width block kernel called with another width'
#endif
   if (size(jac, dim=6) < nc) error stop 'selah_newton: jac needs one column per component of the box'
   dmax = 0._R_P
#if NW_W > 1 || !defined NW_EXACT
#define NW_LU , p, piv, t, pm
#else
#define NW_LU
#endif
#ifdef NW_EXACT
#define NW_LC
#else
#define NW_LC , l
#endif
#include "selah_kernel_newton_block.INC"
#undef NW_LC
#undef NW_LU
   if (bx%on_device .and. bx%queue /= -1_I4P) then ! the reduction read on the host: its queue first (#15 D7)
      !$acc wait(bx%queue)
   endif
