   ! The exponent of the dense per-cell Magnus step (selah_magnus): X = h sum_k a(j,k) A_k, A_k the cell's block at node
   ! k (columns (k - 1) ncol + w of blk). Included by selah_kernel_magnus_dense.INC, and by selah_magnus_expm.INC in the
   ! exact-N kernels (#12 2.4), where X is formed again before U = X W instead of being kept live through the powers.
#ifdef MX_EXACT
   ! the nodes' loop (a run-time count) outside the entries' loops, so that those unroll and X stays in registers; the
   ! same sums in the same order as below
   !$acc loop seq
   do w=1, nc
      !$acc loop seq
      do v=1, nc
         mx_x(v,w) = 0._R_P
      enddo
   enddo
   !$acc loop seq
   do k=1, nk
      !$acc loop seq
      do w=1, nc
         !$acc loop seq
         do v=1, nc
            mx_x(v,w) = mx_x(v,w) + a(j,k) * blk(MG_CELL(vlo + v - 1), (k - 1) * ncol + w)
         enddo
      enddo
   enddo
   !$acc loop seq
   do w=1, nc
      !$acc loop seq
      do v=1, nc
         mx_x(v,w) = h * mx_x(v,w)
      enddo
   enddo
#else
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
#endif
