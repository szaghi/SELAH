   ! Loop of the dense per-cell Magnus step of SELAH (selah_magnus): at each cell, y = the components lo..hi of q, then
   ! for each exponential j = 1 .. nj in order, X = h sum_k a(j,k) A_k (A_k the cell's block at node k, columns
   ! (k - 1) ncol + w of blk), F = exp(X) (selah_magnus_expm.INC) and y = F y; q = y. MG_CELL(v) is the element of
   ! component v of the cell (ia, ib, ic, id): the component dimension first or last (the box's layout), defined by
   ! the including procedure.
   !$acc parallel loop independent collapse(4) DEVICEVAR(q, blk, a) &
   !$acc private(y, z, mx_x, mx_f, mx_x2, mx_x4, mx_x6, mx_v, mx_n, mx_s, mx_i, mx_j, mx_l, mx_piv, mx_nrm, mx_t, mx_p) &
   !$acc private(mx_m, mx_b2, mx_b3, mx_b4, mx_b5, mx_b6, mx_b7, mx_b8, mx_b9) &
   !$acc private(j, k, v, w) SELAH_ACC_DEV
   !$omp OMPLOOP collapse(4) DEVICEPTR(q, blk, a) &
   !$omp private(y, z, mx_x, mx_f, mx_x2, mx_x4, mx_x6, mx_v, mx_n, mx_s, mx_i, mx_j, mx_l, mx_piv, mx_nrm, mx_t, mx_p) &
   !$omp private(mx_m, mx_b2, mx_b3, mx_b4, mx_b5, mx_b6, mx_b7, mx_b8, mx_b9) &
   !$omp private(j, k, v, w) SELAH_OMP_DEV
   do id=lod, hid
      do ic=loc, hic
         do ib=lob, hib
            do ia=loa, hia
               !$acc loop seq
               do v=1, nc
                  y(v) = q(MG_CELL(vlo + v - 1))
               enddo
               !$acc loop seq
               do j=1, nj
                  mx_n = nc
                  !$acc loop seq
                  do w=1, nc
                     !$acc loop seq
                     do v=1, nc
                        mx_t = 0._R_P
                        !$acc loop seq
                        do k=1, nk
                           mx_t = mx_t + a(j,k) * blk(MG_CELL(vlo + v - 1), (k - 1) * ncol + w)
                        enddo
                        mx_x(v,w) = h * mx_t
                     enddo
                  enddo
#include "selah_magnus_expm.INC"
                  !$acc loop seq
                  do v=1, nc
                     mx_t = 0._R_P
                     !$acc loop seq
                     do w=1, nc
                        mx_t = mx_t + mx_f(v,w) * y(w)
                     enddo
                     z(v) = mx_t
                  enddo
                  !$acc loop seq
                  do v=1, nc
                     y(v) = z(v)
                  enddo
               enddo
               !$acc loop seq
               do v=1, nc
                  q(MG_CELL(vlo + v - 1)) = y(v)
               enddo
            enddo
         enddo
      enddo
   enddo
