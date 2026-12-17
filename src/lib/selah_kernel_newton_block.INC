   ! Loop of the block-diagonal Newton update of SELAH (selah_newton): at each cell, the components lo..hi of the
   ! nonlinear residual f = y - e - gam r, the matrix m = I - gam J (J the cell's block, jac(cell, v, w) = dR_v/dy_w),
   ! the solve m d = f by Gaussian elimination with partial pivoting, y = y - d, and the reduction dmax = max over the
   ! components of |d| / (atol + rtol |y|). nw_cell(v) is the element of component v of the cell (ia, ib, ic, id):
   ! the component dimension first or last (the box's layout), defined by the including procedure. nw_n is the loops'
   ! width: nw_w for an exact-width instance (#15 3.1: constant trip counts, the pivot row swapped by comparison; the
   ! elimination's columns and rows unrolled by the preprocessor, #12 2.4's form, so that every index of m and d is a
   ! constant and the block stays in registers), nc otherwise. The same operations in the same order in every
   ! instance: bitwise with gfortran. nvfortran and ifx (contraction, reassociation by default) round the unrolled and
   ! the run-time-bound loops differently: widths 6 to 8 against the class kernel, at most 24 and 48 ulp (2026-12-17).
   !$acc parallel loop independent collapse(4) DEVICEVAR(y, e, r, jac) private(m, d, v, w NW_LU NW_LC) &
   !$acc reduction(max:dmax) SELAH_ACC_DEV
   !$omp OMPLOOP collapse(4) DEVICEPTR(y, e, r, jac) private(m, d, v, w NW_LU NW_LC) reduction(max:dmax) SELAH_OMP_DEV
   do id=lod, hid
      do ic=loc, hic
         do ib=lob, hib
            do ia=loa, hia
               !$acc loop seq
               do v=1, NW_N
                  d(v) = y(NW_CELL(vlo + v - 1)) - e(NW_CELL(vlo + v - 1)) - gam * r(NW_CELL(vlo + v - 1))
                  !$acc loop seq
                  do w=1, NW_N
                     m(v,w) = -gam * jac(NW_CELL(vlo + v - 1), w)
                  enddo
                  m(v,v) = m(v,v) + 1._R_P
               enddo
               ! m d = f by Gaussian elimination with partial pivoting, d over f (selah_kernel_newton_lu.INC: in the
               ! exact-width instances every pivot column and back-substitution row unrolled by the preprocessor)
#define NL_M m
#define NL_D d
#define NL_T t
#define NL_P p
#define NL_ABS(x) abs(x)
#define NL_N NW_N
#include "selah_kernel_newton_lu.INC"
#undef NL_N
#undef NL_ABS
#undef NL_P
#undef NL_T
#undef NL_D
#undef NL_M
               !$acc loop seq
               do v=1, NW_N
                  y(NW_CELL(vlo + v - 1)) = y(NW_CELL(vlo + v - 1)) - d(v)
                  dmax = max(dmax, abs(d(v)) / (atol + rtol * abs(y(NW_CELL(vlo + v - 1)))))
               enddo
            enddo
         enddo
      enddo
   enddo
