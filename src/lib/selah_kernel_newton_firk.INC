   ! Loop of the transformed per-cell Newton step of a fully implicit Runge–Kutta scheme (selah_newton, #17 2.2): at each
   ! cell, with the stage increments Z_j (z), the residuals F_j = R(Y_j) (r) and the frozen block J (jac, dR_v/dy_w),
   ! the right-hand sides b = T^-1 F - (Lambda T^-1 / dt) Z (p = Lambda T^-1 / dt), the real block (gam/dt - J) for the
   ! real eigenvalue (FK_S = 3) and the complex block ((alp - i bet)/dt - J) for the pair, each solved by Gaussian
   ! elimination with partial pivoting (selah_kernel_newton_lu.INC), the back-transformation dZ = T dW, Z = Z + dZ and
   ! the reduction dmax = max |dZ| / (atol + rtol |Y|). nw_cell(v) is the element of component v of the cell (ia, ib,
   ! ic, id), nw_n the loops' width (nw_w in an exact-width instance), FK_S the stages (2, 3 or 4), all defined by the
   ! including procedure. The coefficients are scalars (t<ij>, ti<ij>, p<ij>, gdt, adt, bdt, adt2, bdt2): no array
   ! copied per launch. Four stages (#19 2.2, D3 = A): two pairs and no real eigenvalue; -J is kept in mj, read once,
   ! and the two complex blocks are formed from it one after the other in mc, each eliminated before the next, so that
   ! the live blocks are those of three stages (m^2 + 2 m^2 reals), both right-hand sides (bc, bc2) kept to the end.
#if FK_S == 4
   !$acc parallel loop independent collapse(4) DEVICEVAR(z, r, y, jac) &
   !$acc private(mj, mc, bc, bc2, v, w, vv, z1, z2, z3, z4, r1, r2, r3, r4, jv, d1, d2, d3, d4, dz FK_LU FK_LC) &
   !$acc reduction(max:dmax) SELAH_ACC_DEV
   !$omp OMPLOOP collapse(4) DEVICEPTR(z, r, y, jac) &
   !$omp private(mj, mc, bc, bc2, v, w, vv, z1, z2, z3, z4, r1, r2, r3, r4, jv, d1, d2, d3, d4, dz FK_LU FK_LC) &
   !$omp reduction(max:dmax) SELAH_OMP_DEV
#elif FK_S == 3
   !$acc parallel loop independent collapse(4) DEVICEVAR(z, r, y, jac) &
   !$acc private(mr, mc, br, bc, v, w, vv, z1, z2, z3, r1, r2, r3, jv, d1, d2, d3, dz FK_LU FK_LC) &
   !$acc reduction(max:dmax) SELAH_ACC_DEV
   !$omp OMPLOOP collapse(4) DEVICEPTR(z, r, y, jac) &
   !$omp private(mr, mc, br, bc, v, w, vv, z1, z2, z3, r1, r2, r3, jv, d1, d2, d3, dz FK_LU FK_LC) &
   !$omp reduction(max:dmax) SELAH_OMP_DEV
#else
   !$acc parallel loop independent collapse(4) DEVICEVAR(z, r, y, jac) &
   !$acc private(mc, bc, v, w, vv, z1, z2, r1, r2, jv, d1, d2, dz FK_LU FK_LC) reduction(max:dmax) SELAH_ACC_DEV
   !$omp OMPLOOP collapse(4) DEVICEPTR(z, r, y, jac) &
   !$omp private(mc, bc, v, w, vv, z1, z2, r1, r2, jv, d1, d2, dz FK_LU FK_LC) reduction(max:dmax) SELAH_OMP_DEV
#endif
   do id=lod, hid
      do ic=loc, hic
         do ib=lob, hib
            do ia=loa, hia
               !$acc loop seq
               do v=1, NW_N
                  vv = vlo + v - 1_I4P
#if FK_S == 4
                  z1 = z(NW_CELL(vv),1) ; z2 = z(NW_CELL(vv),2) ; z3 = z(NW_CELL(vv),3) ; z4 = z(NW_CELL(vv),4)
                  r1 = r(NW_CELL(vv),1) ; r2 = r(NW_CELL(vv),2) ; r3 = r(NW_CELL(vv),3) ; r4 = r(NW_CELL(vv),4)
                  bc(v) = cmplx((ti11 * r1 + ti12 * r2 + ti13 * r3 + ti14 * r4) - &
                                (p11 * z1 + p12 * z2 + p13 * z3 + p14 * z4), &
                                (ti21 * r1 + ti22 * r2 + ti23 * r3 + ti24 * r4) - &
                                (p21 * z1 + p22 * z2 + p23 * z3 + p24 * z4), R_P)
                  bc2(v) = cmplx((ti31 * r1 + ti32 * r2 + ti33 * r3 + ti34 * r4) - &
                                 (p31 * z1 + p32 * z2 + p33 * z3 + p34 * z4), &
                                 (ti41 * r1 + ti42 * r2 + ti43 * r3 + ti44 * r4) - &
                                 (p41 * z1 + p42 * z2 + p43 * z3 + p44 * z4), R_P)
#elif FK_S == 3
                  z1 = z(NW_CELL(vv),1) ; z2 = z(NW_CELL(vv),2) ; z3 = z(NW_CELL(vv),3)
                  r1 = r(NW_CELL(vv),1) ; r2 = r(NW_CELL(vv),2) ; r3 = r(NW_CELL(vv),3)
                  br(v) = (ti11 * r1 + ti12 * r2 + ti13 * r3) - (p11 * z1 + p12 * z2 + p13 * z3)
                  bc(v) = cmplx((ti21 * r1 + ti22 * r2 + ti23 * r3) - (p21 * z1 + p22 * z2 + p23 * z3), &
                                (ti31 * r1 + ti32 * r2 + ti33 * r3) - (p31 * z1 + p32 * z2 + p33 * z3), R_P)
#else
                  z1 = z(NW_CELL(vv),1) ; z2 = z(NW_CELL(vv),2)
                  r1 = r(NW_CELL(vv),1) ; r2 = r(NW_CELL(vv),2)
                  bc(v) = cmplx((ti11 * r1 + ti12 * r2) - (p11 * z1 + p12 * z2), &
                                (ti21 * r1 + ti22 * r2) - (p21 * z1 + p22 * z2), R_P)
#endif
                  !$acc loop seq
                  do w=1, NW_N
                     jv = jac(NW_CELL(vv), w)
#if FK_S == 4
                     mj(v,w) = -jv
#endif
#if FK_S == 3
                     mr(v,w) = -jv
#endif
                     mc(v,w) = cmplx(-jv, 0._R_P, R_P)
                  enddo
#if FK_S == 3
                  mr(v,v) = mr(v,v) + gdt
#endif
                  mc(v,v) = mc(v,v) + cmplx(adt, -bdt, R_P)
               enddo
#if FK_S == 3
#define NL_M mr
#define NL_D br
#define NL_T tr
#define NL_P pr
#define NL_ABS(x) abs(x)
#define NL_N NW_N
#include "selah_kernel_newton_lu.INC"
#undef NL_N
#undef NL_ABS
#undef NL_P
#undef NL_T
#undef NL_D
#undef NL_M
#endif
#define NL_M mc
#define NL_D bc
#define NL_T tc
#define NL_P pc
#define NL_ABS(x) (abs(real(x, R_P)) + abs(aimag(x)))
#define NL_N NW_N
#include "selah_kernel_newton_lu.INC"
#undef NL_N
#undef NL_ABS
#undef NL_P
#undef NL_T
#undef NL_D
#undef NL_M
#if FK_S == 4
               ! the second pair: its block from -J again, ((alp2 - i bet2)/dt - J), eliminated in the same mc
               !$acc loop seq
               do v=1, NW_N
                  !$acc loop seq
                  do w=1, NW_N
                     mc(v,w) = cmplx(mj(v,w), 0._R_P, R_P)
                  enddo
                  mc(v,v) = mc(v,v) + cmplx(adt2, -bdt2, R_P)
               enddo
#define NL_M mc
#define NL_D bc2
#define NL_T tc
#define NL_P pc
#define NL_ABS(x) (abs(real(x, R_P)) + abs(aimag(x)))
#define NL_N NW_N
#include "selah_kernel_newton_lu.INC"
#undef NL_N
#undef NL_ABS
#undef NL_P
#undef NL_T
#undef NL_D
#undef NL_M
#endif
               !$acc loop seq
               do v=1, NW_N
                  vv = vlo + v - 1_I4P
#if FK_S == 4
                  d1 = real(bc(v), R_P) ; d2 = aimag(bc(v)) ; d3 = real(bc2(v), R_P) ; d4 = aimag(bc2(v))
                  dz = t11 * d1 + t12 * d2 + t13 * d3 + t14 * d4
                  z(NW_CELL(vv),1) = z(NW_CELL(vv),1) + dz
                  dmax = max(dmax, abs(dz) / (atol + rtol * abs(y(NW_CELL(vv),1))))
                  dz = t21 * d1 + t22 * d2 + t23 * d3 + t24 * d4
                  z(NW_CELL(vv),2) = z(NW_CELL(vv),2) + dz
                  dmax = max(dmax, abs(dz) / (atol + rtol * abs(y(NW_CELL(vv),2))))
                  dz = t31 * d1 + t32 * d2 + t33 * d3 + t34 * d4
                  z(NW_CELL(vv),3) = z(NW_CELL(vv),3) + dz
                  dmax = max(dmax, abs(dz) / (atol + rtol * abs(y(NW_CELL(vv),3))))
                  dz = t41 * d1 + t42 * d2 + t43 * d3 + t44 * d4
                  z(NW_CELL(vv),4) = z(NW_CELL(vv),4) + dz
                  dmax = max(dmax, abs(dz) / (atol + rtol * abs(y(NW_CELL(vv),4))))
#elif FK_S == 3
                  d1 = br(v) ; d2 = real(bc(v), R_P) ; d3 = aimag(bc(v))
                  dz = t11 * d1 + t12 * d2 + t13 * d3
                  z(NW_CELL(vv),1) = z(NW_CELL(vv),1) + dz
                  dmax = max(dmax, abs(dz) / (atol + rtol * abs(y(NW_CELL(vv),1))))
                  dz = t21 * d1 + t22 * d2 + t23 * d3
                  z(NW_CELL(vv),2) = z(NW_CELL(vv),2) + dz
                  dmax = max(dmax, abs(dz) / (atol + rtol * abs(y(NW_CELL(vv),2))))
                  dz = t31 * d1 + t32 * d2 + t33 * d3
                  z(NW_CELL(vv),3) = z(NW_CELL(vv),3) + dz
                  dmax = max(dmax, abs(dz) / (atol + rtol * abs(y(NW_CELL(vv),3))))
#else
                  d1 = real(bc(v), R_P) ; d2 = aimag(bc(v))
                  dz = t11 * d1 + t12 * d2
                  z(NW_CELL(vv),1) = z(NW_CELL(vv),1) + dz
                  dmax = max(dmax, abs(dz) / (atol + rtol * abs(y(NW_CELL(vv),1))))
                  dz = t21 * d1 + t22 * d2
                  z(NW_CELL(vv),2) = z(NW_CELL(vv),2) + dz
                  dmax = max(dmax, abs(dz) / (atol + rtol * abs(y(NW_CELL(vv),2))))
#endif
               enddo
            enddo
         enddo
      enddo
   enddo
