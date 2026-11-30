!run -s own-step cookbook_own_step
program cookbook_own_step
!< Cookbook, a step of your own from the flat kernels: the oscillator x' = v, v' = -x as a flat array y = (x, v),
!< advanced to t = 1 by four hand-written steps; the error against (sin t, cos t) and the observed order.
use selah
implicit none
character(*), parameter :: METHODS(5)=[character(24) :: 'ssp-22 (axpy, lincomb)', 'SSP(4,3) (two-register)', &
                                        'lsrk-33 (Williamson 2N)', 'leapfrog, euler start', 'leapfrog, ssp-22 start']
real(R_P),    parameter :: ORDERS(5)=[2._R_P, 3._R_P, 3._R_P, 2._R_P, 2._R_P]
real(R_P)               :: err(3)
integer(I4P)            :: m, l

print '(A)', 'method                  error, 16 steps    32 steps    64 steps  observed orders'
do m=1, size(METHODS)
   do l=1, 3
      err(l) = run(m, 16 * 2**(l-1))
   enddo
   print '(A24,3ES12.3,2F7.2)', METHODS(m), err, log(err(1:2) / err(2:3)) / log(2._R_P)
   if (abs(log(err(2) / err(3)) / log(2._R_P) - ORDERS(m)) > 0.1_R_P) error stop 'own step: '//trim(METHODS(m))
enddo

contains
   function run(method, nsteps) result(err)
   integer(I4P), intent(in) :: method, nsteps
   real(R_P)                :: err
   real(R_P)                :: y(2), y0(2), u(2), r(2), dqr(2), h(2), dt
   type(shu_osher_2r_form)  :: r2
   type(williamson_2n_form) :: w
   type(leapfrog_filter)    :: lf
   integer(I4P)             :: step, k

   y = [0._R_P, 1._R_P] ; dt = 1._R_P / nsteps
   select case(method)
   case(1)
      !region heun
      do step=1, nsteps                                           ! ssp-22: u = y + dt F(y); y = (y + u + dt F(u)) / 2
         call selah_copy(y, u)
         call selah_axpy(dt, f(y), u)
         call selah_axpy(dt, f(u), u)
         call selah_lincomb(0.5_R_P, u, 0.5_R_P, y)               ! y = 0.5 u + 0.5 y
      enddo
      !endregion heun
   case(2)
      !region ssp43
      r2 = shu_osher_2r_form(stages=4, a=[0._R_P, 0._R_P, 2._R_P/3, 0._R_P], b=[1._R_P, 1._R_P, 1._R_P/3, 1._R_P], &
                             c=[0.5_R_P, 0.5_R_P, 1._R_P/6, 0.5_R_P])  ! the SSP(4,3) of the forms recipe
      do step=1, nsteps
         call selah_copy(y, y0)                                   ! u^n: the second register
         do k=1, r2%stages
            r = f(y)                                              ! the residual of the current stage, y itself
            call selah_shu_osher_2r_stage(dt, r2%a(k), r2%b(k), r2%c(k), y0, r, y)
         enddo
      enddo
      !endregion ssp43
   case(3)
      !region lsrk
      w = williamson_2n(SCHEME_LSRK_33)
      do step=1, nsteps
         do k=1, w%stages                                         ! dqr = A_k dqr + dt F(y); y = y + B_k dqr
            r = f(y)
            call selah_williamson_2n_stage(dt, w%a(k), w%b(k), r, dqr, y)  ! A_1 = 0: dqr not read at stage 1
         enddo
      enddo
      !endregion lsrk
   case(4, 5)
      !region leapfrog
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
      !endregion leapfrog
   endselect
   err = maxval(abs(y - [sin(1._R_P), cos(1._R_P)]))
   endfunction run

   pure function f(y) result(r)
   !< The residual: (x, v)' = (v, -x).
   real(R_P), intent(in) :: y(2)
   real(R_P)             :: r(2)

   r = [y(2), -y(1)]
   endfunction f
endprogram cookbook_own_step
