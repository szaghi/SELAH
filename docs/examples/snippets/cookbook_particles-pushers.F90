real(R_P), parameter :: PI=acos(-1._R_P), VE=0.5_R_P
real(R_P)            :: p(8,1), e(3,1), b(3,1), dt, g, u0, ue
integer(I4P)         :: k, n

b(:,1) = [0._R_P, 0._R_P, 1._R_P]
print '(A)', 'pusher         gyration: angle error   |u| error   drift: |u - u_E| / u_E   x / t - v_E'
do k=1, size(PUSHERS)
   ! one gyration: u = (1, 0, 0) at t^{-1/2}, at the origin; the exact period is 2 pi gamma (2 pi for Boris's v)
   g = merge(1._R_P, sqrt(2._R_P), PUSHERS(k) == PUSHER_BORIS)
   dt = 2 * PI * g / 32
   p(:,1) = [0._R_P, 0._R_P, 0._R_P, 1._R_P, 0._R_P, 0._R_P, 1._R_P, 1._R_P] ! x 1:3, u 4:6, q 7, m 8
   e = 0._R_P
   do n=1, 32
      call selah_push(PUSHERS(k), LAYOUT_V_FIRST, 1_I4P, dt, 1_I4P, 4_I4P, 7_I4P, 8_I4P, p, e, b, c=1._R_P)
   enddo
   u0 = norm2(p(4:6,1))
   write(*, '(A14,ES22.3,A12)', advance='no') NAMES(k), atan2(p(5,1), p(4,1)), small(u0 - 1._R_P)
   ! the drift: E + v x B = 0 at v = v_E
   ue = VE ; if (PUSHERS(k) /= PUSHER_BORIS) ue = VE / sqrt(1._R_P - VE**2)      ! u_E = gamma_E v_E
   p(:,1) = [0._R_P, 0._R_P, 0._R_P, ue, 0._R_P, 0._R_P, 1._R_P, 1._R_P]
   e(:,1) = [0._R_P, VE, 0._R_P]
   do n=1, 100
      call selah_push(PUSHERS(k), LAYOUT_V_FIRST, 1_I4P, 1._R_P, 1_I4P, 4_I4P, 7_I4P, 8_I4P, p, e, b, c=1._R_P)
   enddo
   print '(A21,A16)', small(norm2(p(4:6,1) - [ue, 0._R_P, 0._R_P]) / ue), small(p(1,1) / 100 - VE)
enddo
