   ! The body of a dense per-cell Magnus step of SELAH (selah_magnus), once per layout and block class: MG_CELL(v) names
   ! the element of component v of the cell (ia, ib, ic, id), MG_LAST is defined when the components are the last
   ! dimension, MX_DIM is the class's largest block (4, 8, 16: #12 2.2, the thread's work sized to the block); with
   ! MX_EXACT defined (#12 2.4, the OpenACC device build), MX_DIM = MX_EXACT is the block's size itself, a constant.
   type(box),    intent(in)    :: bx                   !< Box.
   integer(I4P), intent(in)    :: nj, nk, ncol         !< Exponentials, nodes, columns per node.
   real(R_P),    intent(in)    :: h                    !< Step.
   real(R_P),    intent(in)    :: a(1:,1:)             !< a(j, k) (device).
   real(R_P),    intent(in)    :: blk(SELAH_BOUNDS,1:) !< The blocks at the nodes.
   real(R_P),    intent(inout) :: q(SELAH_BOUNDS)      !< State.
   real(R_P)                   :: y(MX_DIM), z(MX_DIM) !< The cell's state, its product.
   real(R_P)                   :: mx_x(MX_DIM,MX_DIM), mx_f(MX_DIM,MX_DIM), mx_x2(MX_DIM,MX_DIM) !< exp's work.
   real(R_P)                   :: mx_x4(MX_DIM,MX_DIM), mx_v(MX_DIM,MX_DIM) !< exp's work.
   real(R_P)                   :: mx_nrm, mx_t, mx_p   !< Norm, sum, multiplier.
   real(R_P)                   :: mx_b2, mx_b3, mx_b4, mx_b5, mx_b6, mx_b7, mx_b8, mx_b9 !< The degree's coefficients.
#ifdef MX_EXACT
   integer,      parameter     :: mx_n = MX_EXACT      !< Order, a constant (#12 2.4).
   integer(I4P), parameter     :: nc = MX_EXACT        !< Components, a constant.
   integer                     :: mx_s, mx_m, mx_i, mx_j, mx_l, mx_piv !< Squarings, degree, counters, pivot.
#else
   integer                     :: mx_n, mx_s, mx_m, mx_i, mx_j, mx_l, mx_piv !< Order, squarings, degree, counters, pivot.
#endif
   integer(I4P)                :: j, k, v, w           !< Exponential, node, components.
   integer(I4P)                :: loa, lob, loc, lod, hia, hib, hic, hid !< The cells' range.
   integer(I4P)                :: ia, ib, ic, id       !< Cell counters.
#ifdef MX_EXACT
   integer(I4P)                :: vlo                  !< First component.
#else
   integer(I4P)                :: vlo, nc              !< First component, components.
#endif

#ifdef MG_LAST
   loa = bx%lo(1) ; lob = bx%lo(2) ; loc = bx%lo(3) ; lod = bx%lo(4)
   hia = bx%hi(1) ; hib = bx%hi(2) ; hic = bx%hi(3) ; hid = bx%hi(4)
   vlo = bx%lo(5)
#ifndef MX_EXACT
   nc = bx%hi(5) - bx%lo(5) + 1_I4P
#endif
#else
   loa = bx%lo(2) ; lob = bx%lo(3) ; loc = bx%lo(4) ; lod = bx%lo(5)
   hia = bx%hi(2) ; hib = bx%hi(3) ; hic = bx%hi(4) ; hid = bx%hi(5)
   vlo = bx%lo(1)
#ifndef MX_EXACT
   nc = bx%hi(1) - bx%lo(1) + 1_I4P
#endif
#endif
#include "selah_kernel_magnus_dense.INC"
