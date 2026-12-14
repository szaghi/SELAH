   ! The exponential of selah_magnus_expm.INC, cooperative (#12 2.3): one gang per cell, the matrix entries across its
   ! vector lanes, the work arrays gang-private (the gang's shared memory on the device). The same degrees, thresholds,
   ! scaling, products, elimination and squarings, in the same order per entry; the multipliers of the elimination kept
   ! in mx_v's strict lower triangle (the back substitution reads only its upper one). Gang-redundant scalars: mx_n,
   ! mx_s, mx_m, mx_l, mx_piv, mx_nrm, mx_b2 .. mx_b9; vector-private: mx_i, mx_j, mx_k, mx_t, mx_p.
   mx_nrm = 0._R_P
   !$acc loop vector reduction(max:mx_nrm) private(mx_t, mx_i)
   do mx_j=1, mx_n
      mx_t = 0._R_P
      !$acc loop seq
      do mx_i=1, mx_n
         mx_t = mx_t + abs(mx_x(mx_i,mx_j))
      enddo
      mx_nrm = max(mx_nrm, mx_t)
   enddo
   if (mx_nrm <= MX_THETA3) then                   ! the degree from the norm
      mx_m = 3
      mx_b2 = MX_P3(2) ; mx_b3 = MX_P3(3)
   elseif (mx_nrm <= MX_THETA5) then
      mx_m = 5
      mx_b2 = MX_P5(2) ; mx_b3 = MX_P5(3) ; mx_b4 = MX_P5(4) ; mx_b5 = MX_P5(5)
   elseif (mx_nrm <= MX_THETA7) then
      mx_m = 7
      mx_b2 = MX_P7(2) ; mx_b3 = MX_P7(3) ; mx_b4 = MX_P7(4) ; mx_b5 = MX_P7(5) ; mx_b6 = MX_P7(6) ; mx_b7 = MX_P7(7)
   else
      mx_m = 9
      mx_b2 = MX_P9(2) ; mx_b3 = MX_P9(3) ; mx_b4 = MX_P9(4) ; mx_b5 = MX_P9(5) ; mx_b6 = MX_P9(6) ; mx_b7 = MX_P9(7)
      mx_b8 = MX_P9(8) ; mx_b9 = MX_P9(9)
   endif
   mx_s = 0
   mx_t = 1._R_P
   do while (mx_nrm > MX_THETA9)                   ! X / 2^s, the powers of two exact
      mx_nrm = 0.5_R_P * mx_nrm
      mx_t = 0.5_R_P * mx_t
      mx_s = mx_s + 1
   enddo
   if (mx_s > 0) then
      mx_p = mx_t
      !$acc loop vector collapse(2)
      do mx_j=1, mx_n
         do mx_i=1, mx_n
            mx_x(mx_i,mx_j) = mx_p * mx_x(mx_i,mx_j)
         enddo
      enddo
   endif
   ! X2; V = I + b2 X2 (+ b4 X4 + b6 X6 + b8 X8), W = b1 I + b3 X2 (+ b5 X4 + b7 X6 + b9 X8), up to the degree's terms
   !$acc loop vector collapse(2) private(mx_t, mx_k)
   do mx_j=1, mx_n
      do mx_i=1, mx_n
         mx_t = 0._R_P
         !$acc loop seq
         do mx_k=1, mx_n
            mx_t = mx_t + mx_x(mx_i,mx_k) * mx_x(mx_k,mx_j)
         enddo
         mx_x2(mx_i,mx_j) = mx_t
         mx_v(mx_i,mx_j) = mx_b2 * mx_t
         mx_f(mx_i,mx_j) = mx_b3 * mx_t
         if (mx_i == mx_j) then
            mx_v(mx_i,mx_j) = mx_v(mx_i,mx_j) + 1._R_P
            mx_f(mx_i,mx_j) = mx_f(mx_i,mx_j) + 0.5_R_P
         endif
      enddo
   enddo
   if (mx_m >= 5) then
      !$acc loop vector collapse(2) private(mx_t, mx_k)
      do mx_j=1, mx_n                               ! X4 = X2 X2
         do mx_i=1, mx_n
            mx_t = 0._R_P
            !$acc loop seq
            do mx_k=1, mx_n
               mx_t = mx_t + mx_x2(mx_i,mx_k) * mx_x2(mx_k,mx_j)
            enddo
            mx_x4(mx_i,mx_j) = mx_t
            mx_v(mx_i,mx_j) = mx_v(mx_i,mx_j) + mx_b4 * mx_t
            mx_f(mx_i,mx_j) = mx_f(mx_i,mx_j) + mx_b5 * mx_t
         enddo
      enddo
   endif
   if (mx_m >= 7) then
      !$acc loop vector collapse(2) private(mx_t, mx_k)
      do mx_j=1, mx_n                               ! X6 = X4 X2
         do mx_i=1, mx_n
            mx_t = 0._R_P
            !$acc loop seq
            do mx_k=1, mx_n
               mx_t = mx_t + mx_x4(mx_i,mx_k) * mx_x2(mx_k,mx_j)
            enddo
            mx_v(mx_i,mx_j) = mx_v(mx_i,mx_j) + mx_b6 * mx_t
            mx_f(mx_i,mx_j) = mx_f(mx_i,mx_j) + mx_b7 * mx_t
         enddo
      enddo
   endif
   if (mx_m >= 9) then
      !$acc loop vector collapse(2) private(mx_t, mx_k)
      do mx_j=1, mx_n                               ! X8 = X4 X4, each entry into V and W
         do mx_i=1, mx_n
            mx_t = 0._R_P
            !$acc loop seq
            do mx_k=1, mx_n
               mx_t = mx_t + mx_x4(mx_i,mx_k) * mx_x4(mx_k,mx_j)
            enddo
            mx_v(mx_i,mx_j) = mx_v(mx_i,mx_j) + mx_b8 * mx_t
            mx_f(mx_i,mx_j) = mx_f(mx_i,mx_j) + mx_b9 * mx_t
         enddo
      enddo
   endif
   ! U = X W into X2; then N = V + U into F and D = V - U into V
   !$acc loop vector collapse(2) private(mx_t, mx_k)
   do mx_j=1, mx_n
      do mx_i=1, mx_n
         mx_t = 0._R_P
         !$acc loop seq
         do mx_k=1, mx_n
            mx_t = mx_t + mx_x(mx_i,mx_k) * mx_f(mx_k,mx_j)
         enddo
         mx_x2(mx_i,mx_j) = mx_t
      enddo
   enddo
   !$acc loop vector collapse(2)
   do mx_j=1, mx_n
      do mx_i=1, mx_n
         mx_f(mx_i,mx_j) = mx_v(mx_i,mx_j) + mx_x2(mx_i,mx_j)
         mx_v(mx_i,mx_j) = mx_v(mx_i,mx_j) - mx_x2(mx_i,mx_j)
      enddo
   enddo
   ! D F = N: Gaussian elimination with partial pivoting on D, the n right-hand sides carried along
   !$acc loop seq
   do mx_l=1, mx_n - 1
      mx_piv = mx_l
      !$acc loop seq
      do mx_i=mx_l + 1, mx_n
         if (abs(mx_v(mx_i,mx_l)) > abs(mx_v(mx_piv,mx_l))) mx_piv = mx_i
      enddo
      if (mx_piv /= mx_l) then
         !$acc loop vector private(mx_t)
         do mx_j=1, mx_n
            mx_t = mx_v(mx_l,mx_j) ; mx_v(mx_l,mx_j) = mx_v(mx_piv,mx_j) ; mx_v(mx_piv,mx_j) = mx_t
            mx_t = mx_f(mx_l,mx_j) ; mx_f(mx_l,mx_j) = mx_f(mx_piv,mx_j) ; mx_f(mx_piv,mx_j) = mx_t
         enddo
      endif
      !$acc loop vector
      do mx_i=mx_l + 1, mx_n                        ! the multipliers, kept below the diagonal
         mx_v(mx_i,mx_l) = mx_v(mx_i,mx_l) / mx_v(mx_l,mx_l)
      enddo
      !$acc loop vector collapse(2)
      do mx_j=mx_l + 1, mx_n
         do mx_i=mx_l + 1, mx_n
            mx_v(mx_i,mx_j) = mx_v(mx_i,mx_j) - mx_v(mx_i,mx_l) * mx_v(mx_l,mx_j)
         enddo
      enddo
      !$acc loop vector collapse(2)
      do mx_j=1, mx_n
         do mx_i=mx_l + 1, mx_n
            mx_f(mx_i,mx_j) = mx_f(mx_i,mx_j) - mx_v(mx_i,mx_l) * mx_f(mx_l,mx_j)
         enddo
      enddo
   enddo
   !$acc loop vector private(mx_t, mx_i, mx_k)
   do mx_j=1, mx_n                                  ! the back substitution, a column per lane
      !$acc loop seq
      do mx_i=mx_n, 1, -1
         mx_t = mx_f(mx_i,mx_j)
         !$acc loop seq
         do mx_k=mx_i + 1, mx_n
            mx_t = mx_t - mx_v(mx_i,mx_k) * mx_f(mx_k,mx_j)
         enddo
         mx_f(mx_i,mx_j) = mx_t / mx_v(mx_i,mx_i)
      enddo
   enddo
   ! the squarings: F = F F, s times (through X4)
   !$acc loop seq
   do mx_l=1, mx_s
      !$acc loop vector collapse(2) private(mx_t, mx_k)
      do mx_j=1, mx_n
         do mx_i=1, mx_n
            mx_t = 0._R_P
            !$acc loop seq
            do mx_k=1, mx_n
               mx_t = mx_t + mx_f(mx_i,mx_k) * mx_f(mx_k,mx_j)
            enddo
            mx_x4(mx_i,mx_j) = mx_t
         enddo
      enddo
      !$acc loop vector collapse(2)
      do mx_j=1, mx_n
         do mx_i=1, mx_n
            mx_f(mx_i,mx_j) = mx_x4(mx_i,mx_j)
         enddo
      enddo
   enddo
