   ! Loop of the dense per-cell Magnus step of SELAH (selah_magnus), cooperative (#12 2.3, OpenACC on the device only):
   ! a gang of 32 vector lanes per cell, the cell's state and every matrix of its exponentials gang-private, the entries
   ! across the lanes (selah_magnus_expm_coop.INC). Otherwise as selah_kernel_magnus_dense.INC: y = the components
   ! lo..hi of the cell, for each exponential j in order X = h sum_k a(j,k) A_k, F = exp(X), y = F y; q = y.
   !$acc parallel loop gang collapse(4) vector_length(32) DEVICEVAR(q, blk, a) &
   !$acc private(y, z, mx_x, mx_f, mx_x2, mx_x4, mx_v, mx_n, mx_s, mx_l, mx_piv, mx_nrm, mx_t, mx_p) &
   !$acc private(mx_m, mx_b2, mx_b3, mx_b4, mx_b5, mx_b6, mx_b7, mx_b8, mx_b9, j) SELAH_ACC_DEV
   do id=lod, hid
      do ic=loc, hic
         do ib=lob, hib
            do ia=loa, hia
               !$acc loop vector
               do v=1, nc
                  y(v) = q(MG_CELL(vlo + v - 1))
               enddo
               !$acc loop seq
               do j=1, nj
                  mx_n = nc
                  !$acc loop vector collapse(2) private(mx_t, k)
                  do w=1, nc
                     do v=1, nc
                        mx_t = 0._R_P
                        !$acc loop seq
                        do k=1, nk
                           mx_t = mx_t + a(j,k) * blk(MG_CELL(vlo + v - 1), (k - 1) * ncol + w)
                        enddo
                        mx_x(v,w) = h * mx_t
                     enddo
                  enddo
#include "selah_magnus_expm_coop.INC"
                  !$acc loop vector private(mx_t, w)
                  do v=1, nc
                     mx_t = 0._R_P
                     !$acc loop seq
                     do w=1, nc
                        mx_t = mx_t + mx_f(v,w) * y(w)
                     enddo
                     z(v) = mx_t
                  enddo
                  !$acc loop vector
                  do v=1, nc
                     y(v) = z(v)
                  enddo
               enddo
               !$acc loop vector
               do v=1, nc
                  q(MG_CELL(vlo + v - 1)) = y(v)
               enddo
            enddo
         enddo
      enddo
   enddo
