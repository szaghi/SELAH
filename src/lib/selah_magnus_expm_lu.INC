   ! One column of selah_magnus_expm.INC's elimination in the exact-N kernels (#12 2.4): the pivot column MX_L, a
   ! preprocessor constant, so that every loop below has constant bounds and unrolls (the matrices then stay in
   ! registers); the largest |entry| kept in mx_p, the swap predicated row by row. The same operations as the loop over
   ! the columns of the generic kernels.
   mx_piv = MX_L
   mx_p = abs(mx_v(MX_L,MX_L))
   !$acc loop seq
   do mx_i=MX_L + 1, mx_n
      if (abs(mx_v(mx_i,MX_L)) > mx_p) then
         mx_p = abs(mx_v(mx_i,MX_L)) ; mx_piv = mx_i
      endif
   enddo
   !$acc loop seq
   do mx_i=MX_L + 1, mx_n
      if (mx_i == mx_piv) then
         !$acc loop seq
         do mx_j=1, mx_n
            mx_t = mx_v(MX_L,mx_j) ; mx_v(MX_L,mx_j) = mx_v(mx_i,mx_j) ; mx_v(mx_i,mx_j) = mx_t
            mx_t = mx_f(MX_L,mx_j) ; mx_f(MX_L,mx_j) = mx_f(mx_i,mx_j) ; mx_f(mx_i,mx_j) = mx_t
         enddo
      endif
   enddo
   !$acc loop seq
   do mx_i=MX_L + 1, mx_n
      mx_p = mx_v(mx_i,MX_L) / mx_v(MX_L,MX_L)
      !$acc loop seq
      do mx_j=MX_L + 1, mx_n
         mx_v(mx_i,mx_j) = mx_v(mx_i,mx_j) - mx_p * mx_v(MX_L,mx_j)
      enddo
      !$acc loop seq
      do mx_j=1, mx_n
         mx_f(mx_i,mx_j) = mx_f(mx_i,mx_j) - mx_p * mx_f(MX_L,mx_j)
      enddo
   enddo
