!run diffusion-rkc cookbook_diffusion_rkc
program cookbook_diffusion_rkc
!< Cookbook, diffusion with RKC: the 1-D heat equation stepped by RKC2, its stage count from the caller's spectral
!< radius at every step and its step from its own error estimate.
use selah
use gideon, only : gideon_fd_d2_c2   ! the space operator: GIDEON's centred second derivative
implicit none
integer(I4P), parameter :: M=63                              ! u_t = u_xx + 2 on (0, 1), u = 0 at both ends
real(R_P),    parameter :: H=1._R_P / (M + 1), T_END=0.1_R_P, TOL=1.e-5_R_P
real(R_P),    parameter :: PI=acos(-1._R_P)
real(R_P),    parameter :: RHO=4._R_P / (H * H)              ! bounds the central difference's spectrum (Gershgorin)
type(stepper)           :: st
type(box)               :: bx
type(step_controller)   :: ctl
real(R_P), allocatable, target :: u(:)
real(R_P), pointer      :: us(:), r(:)
real(R_P)               :: t, dt, dt_try, emax, esum, err
integer(I8P)            :: ncells
integer(I4P)            :: k, s, nres, nsteps, nrej, smin, smax
logical                 :: accept

allocate(u(0:M+1)) ; call exact(0._R_P, u)
bx = box_interior(lb=[0_I4P], ub=[M+1], ngc=1_I4P, components=.false.)
call st%initialize('rkc2-2', FORM_RKC, lb=[0_I4P], ub=[M+1], components=.false., fsal=.true.) ! the estimate on
call ctl%initialize(CONTROL_PI, 2_I4P)                 ! the estimate is O(dt^3): an embedded order of 2
t = 0._R_P ; dt = 1.e-4_R_P ; nres = 0 ; nsteps = 0 ; nrej = 0 ; smin = huge(1_I4P) ; smax = 0
!region loop
do while (t < T_END)
   dt_try = min(dt, T_END - t)
   s = rkc_stages(2_I4P, RHO * dt_try, safety=1.05_R_P)      ! the fewest stages stable at this step
   if (s == 0) then                                          ! beyond rkc2-16: a shorter step
      dt = 0.5_R_P * dt ; cycle
   endif
   call st%rkc_set_stages(s)                                 ! the coefficients change, the registers do not
   call st%begin_step(bx, u)
   do k=1, st%stages()                                       ! s stages and F(Y_s), the next step's F(Y_0)
      call st%begin_stage(k, bx, dt_try, u)
      if (st%stage_needs_residual(k)) then                   ! stage 1 after an accepted step: F(q^n) is in place
         if (st%stage_state_is_q(k)) then
            us => u
         else
            call st%stage_state_view(us)
         endif
         call st%rhs_register_view(r)
         call heat(us, r) ; nres = nres + 1
      endif
      call st%end_stage(k, bx, dt_try, u)
   enddo
   call st%step_error(bx, dt_try, u, TOL, TOL, emax, esum, ncells)
   call ctl%propose(dt_try, sqrt(esum / real(ncells, R_P)), dt, accept)
   if (accept) then
      call st%finish_step(bx, dt_try, u)
      t = t + dt_try ; nsteps = nsteps + 1 ; smin = min(smin, s) ; smax = max(smax, s)
   else
      call st%reject_step(bx, u) ; nrej = nrej + 1           ! q^n back; F(q^n) kept for the step again
   endif
enddo
!endregion loop
err = error_norm(t, u)
print '(A,I0,A,I0,A)', 'rkc2 to t = 0.1: ', nsteps, ' steps (', nrej, ' rejected)'
print '(A,I0,A,I0)', 'stages per step from rho dt: ', smin, ' to ', smax
print '(A,I0)', 'residuals evaluated: ', nres
print '(A,ES9.2)', 'max error against the exact solution of the semi-discrete system: ', err
print '(A,I0)', 'rk4 at its stable step would evaluate: ', &
      4_I4P * ceiling(T_END * RHO / real_axis_bound(butcher(SCHEME_RK4)))

contains
   subroutine heat(us, r)
   !< r = u_xx + 2, u = 0 in the ghost cells (the boundary values).
   real(R_P), intent(in)    :: us(0:)
   real(R_P), intent(inout) :: r(0:)
   real(R_P)                :: w(3), d
   integer(I4P)             :: j
   do j=1, M
      w(1) = us(j-1) ; w(2) = us(j) ; w(3) = us(j+1) ; call gideon_fd_d2_c2(w, H, d)
      r(j) = d + 2._R_P
   enddo
   endsubroutine heat

   subroutine exact(t, v)
   !< The semi-discrete system's solution: x (1 - x) + sin(pi x) e^{l_1 t} / 2 + sin(9 pi x) e^{l_9 t} / 4, l_k its
   !< eigenvalues -4/h^2 sin^2(k pi h / 2) (x (1 - x) is its steady state: central differences are exact on it).
   real(R_P), intent(in)  :: t
   real(R_P), intent(out) :: v(0:)
   real(R_P)              :: x, l1, l9
   integer(I4P)           :: j
   l1 = -RHO * sin(PI * H / 2._R_P)**2 ; l9 = -RHO * sin(9._R_P * PI * H / 2._R_P)**2
   v = 0._R_P
   do j=1, M
      x = j * H
      v(j) = x * (1._R_P - x) + 0.5_R_P * sin(PI * x) * exp(l1 * t) + 0.25_R_P * sin(9._R_P * PI * x) * exp(l9 * t)
   enddo
   endsubroutine exact

   function error_norm(t, v) result(e)
   !< max |v - exact(t)| over the cells.
   real(R_P), intent(in) :: t, v(0:)
   real(R_P)             :: e, w(0:M+1)
   call exact(t, w)
   e = maxval(abs(v(1:M) - w(1:M)))
   endfunction error_norm
endprogram cookbook_diffusion_rkc
