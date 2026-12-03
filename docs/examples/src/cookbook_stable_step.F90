!run stable-step-bounds cookbook_stable_step bounds
!run stable-step-spectrum cookbook_stable_step spectrum
program cookbook_stable_step
!< Cookbook, a stable step: the axis bounds of every scheme (the free functions on a tableau, the stepper's methods,
!< the leapfrog's filter); the largest stable step of a spectrum off the axes, from the stability polynomial.
use selah
implicit none
real(R_P), parameter :: A=1._R_P, NU=4.e-3_R_P, DX=1._R_P/64  ! spectrum: the advection speed, the diffusivity, the cell
character(16)        :: recipe

call get_command_argument(1, recipe)
select case(trim(recipe))
case('bounds')   ; call bounds
case('spectrum') ; call spectrum
case default     ; error stop 'usage: cookbook_stable_step bounds|spectrum'
endselect

contains
   subroutine bounds
   !< The largest step of an oscillation of frequency OMEGA and of a decay of rate LAMBDA, per scheme.
   !region bounds
   real(R_P), parameter  :: OMEGA=100._R_P, LAMBDA=1000._R_P   ! your fastest oscillation and fastest decay
   type(butcher_tableau) :: bt
   type(leapfrog_filter) :: lf
   type(stepper)         :: st
   real(R_P)             :: bi, br
   integer(I4P)          :: s
   character(14)         :: label

   print '(A)', 'scheme          imag bound  real bound   dt_max, oscillation   dt_max, decay   stepper agrees'
   do s=1, size(RK_SCHEMES)                                       ! the free functions, on the tableau
      bt = butcher(trim(RK_SCHEMES(s)))
      bi = imag_axis_bound(bt) ; br = real_axis_bound(bt)
      call st%initialize(trim(RK_SCHEMES(s)), FORM_BUTCHER, lb=[1], ub=[1], components=.false.)
      label = RK_SCHEMES(s)
      print '(A14,2F12.4,ES22.3,ES16.3,L10)', label, bi, br, bi / OMEGA, br / LAMBDA, &
            st%imag_axis_bound() == bi .and. st%real_axis_bound() == br
      call st%destroy
   enddo
   do s=1, size(LEAPFROG_SCHEMES)                                 ! the leapfrog's bounds are its filter's
      lf = leapfrog(trim(LEAPFROG_SCHEMES(s)))
      bi = leapfrog_imag_axis_bound(lf) ; br = leapfrog_real_axis_bound(lf)
      call st%initialize(trim(LEAPFROG_SCHEMES(s)), FORM_LEAPFROG, lb=[1], ub=[1], components=.false.)
      label = LEAPFROG_SCHEMES(s)
      print '(A14,2F12.4,ES22.3,ES16.3,L10)', label, bi, br, bi / OMEGA, br / LAMBDA, &
            st%imag_axis_bound() == bi .and. st%real_axis_bound() == br
      call st%destroy
   enddo
   lf = leapfrog_filter(nu=0.1_R_P, alpha=1._R_P)                 ! a filter of your own: Robert–Asselin, nu = 0.1
   bi = leapfrog_imag_axis_bound(lf) ; br = leapfrog_real_axis_bound(lf)
   call st%initialize(SCHEME_LEAPFROG, FORM_LEAPFROG, lb=[1], ub=[1], components=.false., nu=lf%nu, alpha=lf%alpha)
   label = 'RA, nu = 0.1'
   print '(A14,2F12.4,ES22.3,ES16.3,L10)', label, bi, br, bi / OMEGA, br / LAMBDA, &
         st%imag_axis_bound() == bi .and. st%real_axis_bound() == br
   call st%destroy
   !endregion bounds
   endsubroutine bounds

   subroutine spectrum
   !< Advection-diffusion u_t + a u_x = nu u_xx, central differences on a periodic grid: the eigenvalues
   !< lambda(theta) = -(2 nu / dx^2)(1 - cos theta) - i (a / dx) sin theta fill an ellipse, off both axes. The step
   !< the two axis bounds allow, against the largest step with |R(dt lambda)| <= 1 for every theta.
   !region spectrum
   type(butcher_tableau) :: bt
   real(R_P)             :: dt_axes, dt_true
   integer(I4P)          :: s

   print '(A)', 'scheme          dt from the axis bounds   largest stable dt   ratio'
   do s=1, size(RK_SCHEMES)
      bt = butcher(trim(RK_SCHEMES(s)))
      dt_axes = min(imag_axis_bound(bt) * DX / A, real_axis_bound(bt) * DX**2 / (4 * NU)) ! each axis on its own
      dt_true = largest_stable_dt(stability_polynomial(bt))                              ! the whole ellipse
      print '(A14,ES22.4,ES20.4,F8.3)', RK_SCHEMES(s), dt_axes, dt_true, dt_axes / dt_true
   enddo
   !endregion spectrum
   endsubroutine spectrum

   !region polynomial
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
   !endregion polynomial
endprogram cookbook_stable_step
