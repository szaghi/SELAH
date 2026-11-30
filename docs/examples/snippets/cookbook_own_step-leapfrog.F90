! the start-up, one step of euler or ssp-22 in the two-register form; then h holds U^0 and y U^1
if (method == 4) then ; r2 = shu_osher_2r(SCHEME_EULER) ; else ; r2 = shu_osher_2r(SCHEME_SSP_22) ; endif
call selah_copy(y, h)
do k=1, r2%stages
   r = f(y)
   call selah_shu_osher_2r_stage(dt, r2%a(k), r2%b(k), r2%c(k), h, r, y)
enddo
lf = leapfrog(SCHEME_LEAPFROG)                              ! nu = 0: no filter (leapfrog-raw: nu, alpha)
do step=2, nsteps                                           ! U^{n+1} = U^{n-1} + 2 dt F(U^n), filtered
   r = f(y)
   call selah_leapfrog_step(dt, lf%nu, lf%alpha, h, r, y)   ! h: filtered U^{n-1} in, U^n out
enddo
