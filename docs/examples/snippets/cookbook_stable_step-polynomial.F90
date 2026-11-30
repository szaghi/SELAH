function largest_stable_dt(g) result(dt)
!< The largest dt with |R(dt lambda(theta))| <= 1 at every theta: a scan by DX/1000, then bisection.
real(R_P), intent(in) :: g(0:)                               ! R(z) = sum_k g(k) z^k
real(R_P)             :: dt, lo, hi
integer(I4P)          :: it

dt = 0._R_P
do while (stable(g, dt + 1.e-3_R_P * DX))
   dt = dt + 1.e-3_R_P * DX
enddo
lo = dt ; hi = dt + 1.e-3_R_P * DX
do it=1, 60
   dt = 0.5_R_P * (lo + hi)
   if (stable(g, dt)) then ; lo = dt ; else ; hi = dt ; endif
enddo
dt = lo
endfunction largest_stable_dt

logical function stable(g, dt)
!< |R(dt lambda(theta))| <= 1 at 1024 angles theta in (0, pi] (the ellipse is symmetric about the real axis).
real(R_P), intent(in) :: g(0:), dt
complex(R_P)          :: z, r
integer(I4P)          :: j, k

stable = .true.
do j=1, 1024
   z = dt * cmplx(-2 * NU / DX**2 * (1 - cos(j * acos(-1._R_P) / 1024)), &
                  -A / DX * sin(j * acos(-1._R_P) / 1024), R_P)
   r = g(ubound(g, 1))
   do k=ubound(g, 1) - 1, 0, -1                              ! Horner
      r = r * z + g(k)
   enddo
   if (abs(r) > 1._R_P + 1.e-12_R_P) then
      stable = .false.
      return
   endif
enddo
endfunction stable
