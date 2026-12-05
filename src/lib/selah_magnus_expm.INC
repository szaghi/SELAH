   ! The exponential of a small dense matrix for SELAH (selah_magnus): mx_f(1:mx_n,1:mx_n) = exp(mx_x(1:mx_n,1:mx_n)), by
   ! the diagonal Pade approximant of degree 8, r(X) = p(X) / p(-X), with scaling and squaring (||X/2^s||_1 <= 1, where
   ! the approximant's relative error bound (8!)^2 / (16! 17!) ~ 2e-19 is below double precision's unit roundoff). For a
   ! skew-symmetric X, r(X)^T = p(-X) / p(X) = r(X)^-1: the result is orthogonal in exact arithmetic, and the squarings
   ! keep it so. The including procedure declares, as locals (device-private in a kernel): mx_n, mx_x, mx_f, mx_x2,
   ! mx_x4, mx_x6, mx_v (all mx_* arrays MX_MAX x MX_MAX), mx_s, mx_i, mx_j, mx_l, mx_piv, mx_nrm, mx_t, mx_p; mx_x is
   ! overwritten. Every loop is sequential (one cell's matrix per thread).
   mx_nrm = 0._R_P
   !$acc loop seq
   do mx_j=1, mx_n
      mx_t = 0._R_P
      !$acc loop seq
      do mx_i=1, mx_n
         mx_t = mx_t + abs(mx_x(mx_i,mx_j))
      enddo
      mx_nrm = max(mx_nrm, mx_t)
   enddo
   mx_s = 0
   mx_t = 1._R_P
   do while (mx_nrm > 1._R_P)                      ! X / 2^s, the powers of two exact
      mx_nrm = 0.5_R_P * mx_nrm
      mx_t = 0.5_R_P * mx_t
      mx_s = mx_s + 1
   enddo
   !$acc loop seq
   do mx_j=1, mx_n
      !$acc loop seq
      do mx_i=1, mx_n
         mx_x(mx_i,mx_j) = mx_t * mx_x(mx_i,mx_j)
      enddo
   enddo
   ! X2 = X X; the even part V = c0 I + c2 X2 + c4 X4 + c6 X6 + c8 X8 and the odd one W = c1 I + c3 X2 + c5 X4 + c7 X6
   !$acc loop seq
   do mx_j=1, mx_n
      !$acc loop seq
      do mx_i=1, mx_n
         mx_t = 0._R_P
         !$acc loop seq
         do mx_l=1, mx_n
            mx_t = mx_t + mx_x(mx_i,mx_l) * mx_x(mx_l,mx_j)
         enddo
         mx_x2(mx_i,mx_j) = mx_t
         mx_v(mx_i,mx_j) = MX_C2 * mx_t
         mx_f(mx_i,mx_j) = MX_C3 * mx_t
      enddo
      mx_v(mx_j,mx_j) = mx_v(mx_j,mx_j) + 1._R_P
      mx_f(mx_j,mx_j) = mx_f(mx_j,mx_j) + MX_C1
   enddo
   !$acc loop seq
   do mx_j=1, mx_n                                  ! X4 = X2 X2
      !$acc loop seq
      do mx_i=1, mx_n
         mx_t = 0._R_P
         !$acc loop seq
         do mx_l=1, mx_n
            mx_t = mx_t + mx_x2(mx_i,mx_l) * mx_x2(mx_l,mx_j)
         enddo
         mx_x4(mx_i,mx_j) = mx_t
         mx_v(mx_i,mx_j) = mx_v(mx_i,mx_j) + MX_C4 * mx_t
         mx_f(mx_i,mx_j) = mx_f(mx_i,mx_j) + MX_C5 * mx_t
      enddo
   enddo
   !$acc loop seq
   do mx_j=1, mx_n                                  ! X6 = X4 X2
      !$acc loop seq
      do mx_i=1, mx_n
         mx_t = 0._R_P
         !$acc loop seq
         do mx_l=1, mx_n
            mx_t = mx_t + mx_x4(mx_i,mx_l) * mx_x2(mx_l,mx_j)
         enddo
         mx_v(mx_i,mx_j) = mx_v(mx_i,mx_j) + MX_C6 * mx_t
         mx_f(mx_i,mx_j) = mx_f(mx_i,mx_j) + MX_C7 * mx_t
      enddo
   enddo
   !$acc loop seq
   do mx_j=1, mx_n                                  ! X8 = X4 X4, into X6
      !$acc loop seq
      do mx_i=1, mx_n
         mx_t = 0._R_P
         !$acc loop seq
         do mx_l=1, mx_n
            mx_t = mx_t + mx_x4(mx_i,mx_l) * mx_x4(mx_l,mx_j)
         enddo
         mx_x6(mx_i,mx_j) = mx_t
      enddo
   enddo
   !$acc loop seq
   do mx_j=1, mx_n
      !$acc loop seq
      do mx_i=1, mx_n
         mx_v(mx_i,mx_j) = mx_v(mx_i,mx_j) + MX_C8 * mx_x6(mx_i,mx_j)
      enddo
   enddo
   ! U = X W into X2; then N = V + U into F and D = V - U into V
   !$acc loop seq
   do mx_j=1, mx_n
      !$acc loop seq
      do mx_i=1, mx_n
         mx_t = 0._R_P
         !$acc loop seq
         do mx_l=1, mx_n
            mx_t = mx_t + mx_x(mx_i,mx_l) * mx_f(mx_l,mx_j)
         enddo
         mx_x2(mx_i,mx_j) = mx_t
      enddo
   enddo
   !$acc loop seq
   do mx_j=1, mx_n
      !$acc loop seq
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
         !$acc loop seq
         do mx_j=1, mx_n
            mx_t = mx_v(mx_l,mx_j) ; mx_v(mx_l,mx_j) = mx_v(mx_piv,mx_j) ; mx_v(mx_piv,mx_j) = mx_t
            mx_t = mx_f(mx_l,mx_j) ; mx_f(mx_l,mx_j) = mx_f(mx_piv,mx_j) ; mx_f(mx_piv,mx_j) = mx_t
         enddo
      endif
      !$acc loop seq
      do mx_i=mx_l + 1, mx_n
         mx_p = mx_v(mx_i,mx_l) / mx_v(mx_l,mx_l)
         !$acc loop seq
         do mx_j=mx_l + 1, mx_n
            mx_v(mx_i,mx_j) = mx_v(mx_i,mx_j) - mx_p * mx_v(mx_l,mx_j)
         enddo
         !$acc loop seq
         do mx_j=1, mx_n
            mx_f(mx_i,mx_j) = mx_f(mx_i,mx_j) - mx_p * mx_f(mx_l,mx_j)
         enddo
      enddo
   enddo
   !$acc loop seq
   do mx_j=1, mx_n
      !$acc loop seq
      do mx_i=mx_n, 1, -1
         mx_t = mx_f(mx_i,mx_j)
         !$acc loop seq
         do mx_l=mx_i + 1, mx_n
            mx_t = mx_t - mx_v(mx_i,mx_l) * mx_f(mx_l,mx_j)
         enddo
         mx_f(mx_i,mx_j) = mx_t / mx_v(mx_i,mx_i)
      enddo
   enddo
   ! the squarings: F = F F, s times (through X4)
   !$acc loop seq
   do mx_l=1, mx_s
      !$acc loop seq
      do mx_j=1, mx_n
         !$acc loop seq
         do mx_i=1, mx_n
            mx_t = 0._R_P
            !$acc loop seq
            do mx_piv=1, mx_n
               mx_t = mx_t + mx_f(mx_i,mx_piv) * mx_f(mx_piv,mx_j)
            enddo
            mx_x4(mx_i,mx_j) = mx_t
         enddo
      enddo
      !$acc loop seq
      do mx_j=1, mx_n
         !$acc loop seq
         do mx_i=1, mx_n
            mx_f(mx_i,mx_j) = mx_x4(mx_i,mx_j)
         enddo
      enddo
   enddo
