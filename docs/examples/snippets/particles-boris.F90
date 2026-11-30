call gather(e, p(1,:), eg)                                ! E at the particles, x^n
bg = 0._R_P ; bg(3,:) = B0                                ! B = B0 z
pn = p
call selah_push(PUSHER_BORIS, LAYOUT_V_FIRST, NP, DT, 1_I4P, 4_I4P, 7_I4P, 8_I4P, p, eg, bg)
call deposit(pn(1,:), p(1,:), p(7,:), h)                  ! the current that moves x^n to x^{n+1}
e = e - DT * h
