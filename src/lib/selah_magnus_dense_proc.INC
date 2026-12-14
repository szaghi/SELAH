   ! The body of a dense per-cell Magnus step of SELAH (selah_magnus), once per layout: MG_CELL(v) names the element of
   ! component v of the cell (ia, ib, ic, id), MG_LAST is defined when the components are the last dimension.
   type(box),    intent(in)    :: bx                   !< Box.
   integer(I4P), intent(in)    :: nj, nk, ncol         !< Exponentials, nodes, columns per node.
   real(R_P),    intent(in)    :: h                    !< Step.
   real(R_P),    intent(in)    :: a(1:,1:)             !< a(j, k) (device).
   real(R_P),    intent(in)    :: blk(SELAH_BOUNDS,1:) !< The blocks at the nodes.
   real(R_P),    intent(inout) :: q(SELAH_BOUNDS)      !< State.
   real(R_P)                   :: y(MX_MAX), z(MX_MAX) !< The cell's state, its product.
   real(R_P)                   :: mx_x(MX_MAX,MX_MAX), mx_f(MX_MAX,MX_MAX), mx_x2(MX_MAX,MX_MAX) !< exp's work.
   real(R_P)                   :: mx_x4(MX_MAX,MX_MAX), mx_x6(MX_MAX,MX_MAX), mx_v(MX_MAX,MX_MAX) !< exp's work.
   real(R_P)                   :: mx_nrm, mx_t, mx_p   !< Norm, sum, multiplier.
   real(R_P)                   :: mx_b2, mx_b3, mx_b4, mx_b5, mx_b6, mx_b7, mx_b8, mx_b9 !< The degree's coefficients.
   integer                     :: mx_n, mx_s, mx_m, mx_i, mx_j, mx_l, mx_piv !< Order, squarings, degree, counters, pivot.
   integer(I4P)                :: j, k, v, w           !< Exponential, node, components.
   integer(I4P)                :: loa, lob, loc, lod, hia, hib, hic, hid !< The cells' range.
   integer(I4P)                :: ia, ib, ic, id       !< Cell counters.
   integer(I4P)                :: vlo, nc              !< First component, components.

#ifdef MG_LAST
   loa = bx%lo(1) ; lob = bx%lo(2) ; loc = bx%lo(3) ; lod = bx%lo(4)
   hia = bx%hi(1) ; hib = bx%hi(2) ; hic = bx%hi(3) ; hid = bx%hi(4)
   vlo = bx%lo(5) ; nc = bx%hi(5) - bx%lo(5) + 1_I4P
#else
   loa = bx%lo(2) ; lob = bx%lo(3) ; loc = bx%lo(4) ; lod = bx%lo(5)
   hia = bx%hi(2) ; hib = bx%hi(3) ; hic = bx%hi(4) ; hid = bx%hi(5)
   vlo = bx%lo(1) ; nc = bx%hi(1) - bx%lo(1) + 1_I4P
#endif
#include "selah_kernel_magnus_dense.INC"
