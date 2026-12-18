   ! The body of a transformed per-cell Newton step of a fully implicit scheme (selah_newton, #17 2.2), once per layout,
   ! stage count and block width: nw_cell(v) names the element of component v of the cell (ia, ib, ic, id), nw_last is
   ! defined when the components are the last dimension, FK_S is the stages (2: one complex pair; 3: one real eigenvalue
   ! and one pair; 4: two pairs, #19 2.2), nw_w the width of the private blocks (exact up to 10 for 2 stages and up to 8
   ! for 3 and 4 since 2026-12-17, nw_exact defined and every loop to nw_w, the elimination unrolled; 16 the class above,
   ! the loops to the box's nc).
   type(box),    intent(in)    :: bx                     !< Box.
   real(R_P),    intent(in)    :: dt                     !< Time step.
   real(R_P),    intent(in)    :: t(FIRK_MAX_STAGES,FIRK_MAX_STAGES)  !< T (the leading FK_S x FK_S part).
   real(R_P),    intent(in)    :: ti(FIRK_MAX_STAGES,FIRK_MAX_STAGES) !< T^-1.
   real(R_P),    intent(in)    :: gam                    !< Lambda's real eigenvalue.
   real(R_P),    intent(in)    :: alp(FIRK_MAX_STAGES/2), bet(FIRK_MAX_STAGES/2) !< Its complex pairs.
   real(R_P),    intent(in)    :: atol, rtol             !< Tolerances of the correction's scale.
   real(R_P),    intent(inout) :: z(SELAH_BOUNDS,1:)     !< Stage increments Z_j, updated.
   real(R_P),    intent(in)    :: r(SELAH_BOUNDS,1:)     !< Residuals R(Y_j).
   real(R_P),    intent(in)    :: y(SELAH_BOUNDS,1:)     !< Stage states Y_j (the correction's scale).
   real(R_P),    intent(in)    :: jac(SELAH_BOUNDS,1:)   !< Blocks dR_v/dy_w.
   real(R_P)                   :: dmax                   !< Largest scaled correction.
   complex(R_P)                :: mc(NW_W,NW_W)          !< (alp - i bet)/dt - J, eliminated in place.
   complex(R_P)                :: bc(NW_W)               !< The pair's right-hand side, then its solution.
#if NW_W > 1 || !defined NW_EXACT
   complex(R_P)                :: tc, pc                 !< Swap, multiplier (complex block).
   real(R_P)                   :: pm                     !< The pivot's magnitude.
   integer(I4P)                :: piv                    !< Pivot row.
#endif
#ifndef NW_EXACT
   integer(I4P)                :: l                      !< Column, row of the elimination.
#endif
#if FK_S == 4
   real(R_P)                   :: mj(NW_W,NW_W)          !< -J, kept for the second pair's block (D3 = A).
   complex(R_P)                :: bc2(NW_W)              !< The second pair's right-hand side, then its solution.
   real(R_P)                   :: z3, r3, d3, z4, r4, d4 !< Third and fourth stages' increment, residual, solution.
   real(R_P)                   :: t13, t14, t23, t24, t31, t32, t33, t34, t41, t42, t43, t44 !< T's other entries.
   real(R_P)                   :: ti13, ti14, ti23, ti24, ti31, ti32, ti33, ti34, ti41, ti42, ti43, ti44 !< T^-1's.
   real(R_P)                   :: p13, p14, p23, p24, p31, p32, p33, p34, p41, p42, p43, p44 !< Lambda T^-1 / dt's.
   real(R_P)                   :: adt2, bdt2             !< alp(2)/dt, bet(2)/dt.
#endif
#if FK_S == 3
   real(R_P)                   :: mr(NW_W,NW_W)          !< gam/dt - J, eliminated in place.
   real(R_P)                   :: br(NW_W)               !< The real eigenvalue's right-hand side, then its solution.
#if NW_W > 1 || !defined NW_EXACT
   real(R_P)                   :: tr, pr                 !< Swap, multiplier (real block).
#endif
   real(R_P)                   :: z3, r3, d3             !< Third stage's increment, residual, solution.
   real(R_P)                   :: t13, t23, t31, t32, t33, ti13, ti23, ti31, ti32, ti33, p13, p23, p31, p32, p33
#endif
   real(R_P)                   :: t11, t12, t21, t22, ti11, ti12, ti21, ti22, p11, p12, p21, p22 !< Coefficients.
   real(R_P)                   :: gdt, adt, bdt          !< gam/dt, alp/dt, bet/dt.
   real(R_P)                   :: z1, z2, r1, r2, jv, d1, d2, dz !< Cell values.
   integer(I4P)                :: v, w, vv               !< Counters.
   integer(I4P)                :: loa, lob, loc, lod, hia, hib, hic, hid !< The cells' range.
   integer(I4P)                :: ia, ib, ic, id         !< Cell counters.
   integer(I4P)                :: vlo, nc                !< First component, components.

#ifdef NW_LAST
   loa = bx%lo(1) ; lob = bx%lo(2) ; loc = bx%lo(3) ; lod = bx%lo(4)
   hia = bx%hi(1) ; hib = bx%hi(2) ; hic = bx%hi(3) ; hid = bx%hi(4)
   vlo = bx%lo(5) ; nc = bx%hi(5) - bx%lo(5) + 1_I4P
#else
   loa = bx%lo(2) ; lob = bx%lo(3) ; loc = bx%lo(4) ; lod = bx%lo(5)
   hia = bx%hi(2) ; hib = bx%hi(3) ; hic = bx%hi(4) ; hid = bx%hi(5)
   vlo = bx%lo(1) ; nc = bx%hi(1) - bx%lo(1) + 1_I4P
#endif
   if (nc > NW_W) error stop 'selah_newton: more components than the fully implicit kernel''s width'
#ifdef NW_EXACT
   if (nc /= NW_W) error stop 'selah_newton: the exact-width fully implicit kernel called with another width'
#endif
   if (size(jac, dim=6) < nc) error stop 'selah_newton: jac needs one column per component of the box'
   if (size(z, dim=6) < FK_S .or. size(r, dim=6) < FK_S .or. size(y, dim=6) < FK_S) &
      error stop 'selah_newton: z, r and y need one register per stage'
   ! p = Lambda T^-1 / dt; the pair's rows of Lambda are [alp bet; -bet alp], the real eigenvalue's [gam 0 0]
   gdt = gam / dt ; adt = alp(1) / dt ; bdt = bet(1) / dt
#if FK_S == 4
   ! two pairs: the rows of Lambda are [alp1 bet1 0 0; -bet1 alp1 0 0; 0 0 alp2 bet2; 0 0 -bet2 alp2] (#19 2.2)
   adt2 = alp(2) / dt ; bdt2 = bet(2) / dt
   t11 = t(1,1) ; t12 = t(1,2) ; t13 = t(1,3) ; t14 = t(1,4) ; t21 = t(2,1) ; t22 = t(2,2) ; t23 = t(2,3) ; t24 = t(2,4)
   t31 = t(3,1) ; t32 = t(3,2) ; t33 = t(3,3) ; t34 = t(3,4) ; t41 = t(4,1) ; t42 = t(4,2) ; t43 = t(4,3) ; t44 = t(4,4)
   ti11 = ti(1,1) ; ti12 = ti(1,2) ; ti13 = ti(1,3) ; ti14 = ti(1,4)
   ti21 = ti(2,1) ; ti22 = ti(2,2) ; ti23 = ti(2,3) ; ti24 = ti(2,4)
   ti31 = ti(3,1) ; ti32 = ti(3,2) ; ti33 = ti(3,3) ; ti34 = ti(3,4)
   ti41 = ti(4,1) ; ti42 = ti(4,2) ; ti43 = ti(4,3) ; ti44 = ti(4,4)
   p11 = adt * ti11 + bdt * ti21 ; p12 = adt * ti12 + bdt * ti22 ; p13 = adt * ti13 + bdt * ti23
   p14 = adt * ti14 + bdt * ti24
   p21 = adt * ti21 - bdt * ti11 ; p22 = adt * ti22 - bdt * ti12 ; p23 = adt * ti23 - bdt * ti13
   p24 = adt * ti24 - bdt * ti14
   p31 = adt2 * ti31 + bdt2 * ti41 ; p32 = adt2 * ti32 + bdt2 * ti42 ; p33 = adt2 * ti33 + bdt2 * ti43
   p34 = adt2 * ti34 + bdt2 * ti44
   p41 = adt2 * ti41 - bdt2 * ti31 ; p42 = adt2 * ti42 - bdt2 * ti32 ; p43 = adt2 * ti43 - bdt2 * ti33
   p44 = adt2 * ti44 - bdt2 * ti34
#elif FK_S == 3
   t11 = t(1,1) ; t12 = t(1,2) ; t13 = t(1,3) ; t21 = t(2,1) ; t22 = t(2,2) ; t23 = t(2,3)
   t31 = t(3,1) ; t32 = t(3,2) ; t33 = t(3,3)
   ti11 = ti(1,1) ; ti12 = ti(1,2) ; ti13 = ti(1,3) ; ti21 = ti(2,1) ; ti22 = ti(2,2) ; ti23 = ti(2,3)
   ti31 = ti(3,1) ; ti32 = ti(3,2) ; ti33 = ti(3,3)
   p11 = gdt * ti11 ; p12 = gdt * ti12 ; p13 = gdt * ti13
   p21 = adt * ti21 + bdt * ti31 ; p22 = adt * ti22 + bdt * ti32 ; p23 = adt * ti23 + bdt * ti33
   p31 = adt * ti31 - bdt * ti21 ; p32 = adt * ti32 - bdt * ti22 ; p33 = adt * ti33 - bdt * ti23
#else
   t11 = t(1,1) ; t12 = t(1,2) ; t21 = t(2,1) ; t22 = t(2,2)
   ti11 = ti(1,1) ; ti12 = ti(1,2) ; ti21 = ti(2,1) ; ti22 = ti(2,2)
   p11 = adt * ti11 + bdt * ti21 ; p12 = adt * ti12 + bdt * ti22
   p21 = adt * ti21 - bdt * ti11 ; p22 = adt * ti22 - bdt * ti12
#endif
   dmax = 0._R_P
   ! the elimination's private scalars, which a width-1 block does not have (FK_LU) and the exact widths' unrolled
   ! loops do not count (FK_LC)
#if NW_W > 1 || !defined NW_EXACT
#if FK_S == 3
#define FK_LU , pm, piv, tc, pc, tr, pr
#else
#define FK_LU , pm, piv, tc, pc
#endif
#else
#define FK_LU
#endif
#ifdef NW_EXACT
#define FK_LC
#else
#define FK_LC , l
#endif
#include "selah_kernel_newton_firk.INC"
#undef FK_LC
#undef FK_LU
   if (bx%on_device .and. bx%queue /= -1_I4P) then ! the reduction read on the host: its queue first (#15 D7)
      !$acc wait(bx%queue)
   endif
