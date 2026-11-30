!< SELAH verification: the leapfrog and its Robert–Asselin–Williams filter through the stepper (SELAH #3, 3.4).
program selah_vv_leapfrog
!< SELAH verification: the leapfrog and its Robert–Asselin–Williams filter through the stepper (SELAH #3, 3.4).
!<
!< Four filters: the plain leapfrog (nu = 0), Robert–Asselin (RA: nu = 0.2, alpha = 1), the mean-conserving RAW
!< (nu = 0.2, alpha = 1/2) and `leapfrog-raw` (nu = 0.2, alpha = 0.53). Every run goes through the stepper, start-up
!< included (one ssp-22 step). The declared orders are those of notes/integrators-adam-move.md §2 (Williams 2009,
!< Table 1); an observed order passes within 0.15 of the declared one, on the finest halving (SELAH #3, D8: two-sided,
!< so that a filter not applied, order 2 where 1 is declared, fails).
!<
!<+ **Oscillation** y' = i y (the real rotation X' = -Y, Y' = X), 32..512 steps per unit time: the amplitude drift
!<  ||y(2)|/|y(1)| - 1| (the amplitude error per unit time, Williams's measure) and the phase error |arg y(1) - 1|.
!<  Plain: phase 2 (no drift); RA: drift 1, phase 2; RAW 1/2: drift 3, phase 2. Also the amplitude error at t = 1,
!<  ||y(1)| - 1|, reported: second order for every alpha /= 1, because the stored value is the singly filtered one,
!<  displaced by (alpha - 1) d = O(nu (1 - alpha) dt^2) from the solution (a bias that does not grow).
!<+ **Advection** u_t + u_x = 0, periodic, 32 cells, GIDEON's centred first derivative (issue #2): one Fourier mode moves
!<  at the semi-discrete speed sin(2 pi dx)/(2 pi dx) exactly, so the reference has no space error and the measured
!<  error is the time error; t = 0.5, 64..1024 steps. Plain 2, RA 1, RAW 1/2 2 (the global error).
!<+ **Damped oscillation** y' = (i - 0.2) y through the plain leapfrog, t = 1: order 2 (on this short horizon the
!<  computational mode, unstable for any decay, stays at the round-off of the start-up).
!<+ **Amplification factors.** With the history and the state set to an eigenvector of the in-place step, one step
!<  through the stepper multiplies both by the root of Williams's eq. (11) (selah_leapfrog `leapfrog_roots`), physical
!<  and computational, to 1e-12, at omega dt = 0.1, 0.3, 0.9 beta: the computational mode's damping per step measured.
!<+ **Mean.** With alpha = 1/2 the filter conserves U^n + U^{n+1} (the three-level mean) to 10 eps per step.
!<+ **Stability.** 0.99 beta: bounded over the steps that 1.01 beta needs to grow 100 times (beta the stepper's
!<  `imag_axis_bound`); 1.01 beta: grows at least 10 times. Plain, RA and leapfrog-raw.
use penf, only : I4P, R8P
use selah
use selah_test_tools, only : check, failures, observed_orders
use selah_vv_cases, only : vv_report, vv_open
use gideon, only : gideon_fd_d1_c2
implicit none
integer               :: u_ord, u_amp       !< Report files: leapfrog-orders.dat, leapfrog-modes.dat.
character(16)         :: vname(4) = [character(16) :: 'leapfrog', 'RA', 'RAW-1/2', 'leapfrog-raw'] !< Variants.
real(R_P)             :: vnu(4) = [0._R_P, 0.2_R_P, 0.2_R_P, 0.2_R_P]  !< Their nu.
real(R_P)             :: valpha(4) = [1._R_P, 1._R_P, 0.5_R_P, 0.53_R_P] !< Their alpha.
integer(I4P)          :: v

if (vv_report()) then
   call vv_open('leapfrog-orders.dat', u_ord, 'variant problem(1 oscillation, 2 advection, 3 damped) quantity(1 '// &
                'amplitude drift, 2 phase, 3 global, 4 amplitude at t = 1) then 5 x (steps error)')
   call vv_open('leapfrog-modes.dat', u_amp, 'variant omega_dt |A_phys| |A_comp| (roots of Williams eq. 11)')
endif
#if defined _R_P_IS_R4P
print '(A)', 'skip  observed orders and amplification factors to 1e-12 (R8P only); mean and stability run'
#else
do v=1, 4
   call oscillation(v)
   call advection(v)
enddo
call damped
do v=1, 4
   call factors(v)
enddo
#endif
call mean
do v=1, 4
   if (v /= 3) call stability(v)
enddo
if (vv_report()) then
   call modes_table
   close(u_ord) ; close(u_amp)
endif
if (failures > 0) error stop 'selah_vv_leapfrog: failed'
print '(A)', 'selah_vv_leapfrog: ok'

contains
   subroutine init(st, v, n)
   !< A leapfrog stepper of variant v for a field of n cells of 2 components (X, Y).
   type(stepper), intent(inout) :: st
   integer(I4P),  intent(in)    :: v, n

   call st%initialize(SCHEME_LEAPFROG_RAW, FORM_LEAPFROG, lb=[1_I4P, 1_I4P], ub=[2_I4P, n], components=.true., &
                      nu=vnu(v), alpha=valpha(v))
   endsubroutine init

   subroutine osc_residual(w, lam, q, r)
   !< y' = (i w - lam) y on (X, Y): r = (-lam X - w Y, w X - lam Y).
   real(R_P), intent(in)    :: w, lam
   real(R_P), intent(in)    :: q(:,:)
   real(R_P), intent(inout) :: r(:,:)

   r(1,:) = -lam * q(1,:) - w * q(2,:)
   r(2,:) =  w * q(1,:) - lam * q(2,:)
   endsubroutine osc_residual

   subroutine osc_steps(st, q, w, lam, dt, nsteps)
   !< nsteps steps of y' = (i w - lam) y.
   type(stepper), intent(inout) :: st
   real(R_P),     intent(inout) :: q(:,:)
   real(R_P),     intent(in)    :: w, lam, dt
   integer(I4P),  intent(in)    :: nsteps
   type(box)                    :: bx
   real(R_P), pointer           :: r(:,:)
   integer(I4P)                 :: step, k

   bx = box_interior(lb=[1_I4P, 1_I4P], ub=[2_I4P, size(q, 2, kind=I4P)], ngc=0_I4P, components=.true.)
   do step=1, nsteps
      call st%begin_step(bx, q)
      do k=1, st%stages()
         call st%begin_stage(k, bx, dt, q)
         call st%rhs_register_view(r)
         call osc_residual(w, lam, q, r)
         call st%end_stage(k, bx, dt, q)
      enddo
      call st%finish_step(bx, dt, q)
   enddo
   endsubroutine osc_steps

   subroutine report_orders(v, problem, quantity, steps, errors, declared, label)
   !< Write the row, print the orders, check the finest one (declared < 0: no check).
   integer(I4P), intent(in) :: v, problem, quantity, steps(5)
   real(R8P),    intent(in) :: errors(5)
   real(R8P),    intent(in) :: declared
   character(*), intent(in) :: label
   real(R8P)                :: o(4)
   integer(I4P)             :: k

   o = observed_orders(errors)
   if (vv_report()) write(u_ord, '(A16,2I3,5(I6,ES14.6))') vname(v), problem, quantity, &
                                                            (steps(k), errors(k), k=1, 5)
   print '(A,4F7.3,A,ES9.2)', '        '//trim(vname(v))//', '//label//': orders', o, '  finest error', errors(5)
   if (declared >= 0._R8P) call check(abs(o(4) - declared) <= 0.15_R8P, &
                                      trim(vname(v))//', '//label//': observed order within 0.15 of the declared')
   endsubroutine report_orders

   subroutine oscillation(v)
   !< The amplitude drift between t = 1 and t = 2, the amplitude and phase errors at t = 1, of y' = i y.
   integer(I4P), intent(in) :: v
   real(R8P),    parameter  :: DRIFT(4) = [-1._R8P, 1._R8P, 3._R8P, -1._R8P]
   real(R8P),    parameter  :: PHA(4) = [2._R8P, 2._R8P, 2._R8P, 2._R8P]
   real(R8P),    parameter  :: AMP(4) = [-1._R8P, 1._R8P, 2._R8P, -1._R8P]
   type(stepper)            :: st
   real(R_P)                :: q(2,1)
   real(R8P)                :: ed(5), ea(5), ep(5), a1
   integer(I4P)             :: k, n(5)

   do k=1, 5
      n(k) = 32_I4P * 2_I4P**(k-1)
      call init(st, v, 1_I4P)
      q(:,1) = [1._R_P, 0._R_P]
      call osc_steps(st, q, 1._R_P, 0._R_P, 1._R_P / real(n(k), R_P), n(k))
      a1 = hypot(real(q(1,1), R8P), real(q(2,1), R8P))
      ea(k) = abs(a1 - 1._R8P)
      ep(k) = abs(atan2(real(q(2,1), R8P), real(q(1,1), R8P)) - 1._R8P)
      call osc_steps(st, q, 1._R_P, 0._R_P, 1._R_P / real(n(k), R_P), n(k))
      ed(k) = abs(hypot(real(q(1,1), R8P), real(q(2,1), R8P)) / a1 - 1._R8P)
      call st%destroy
   enddo
   if (v /= 1) then
      call report_orders(v, 1_I4P, 1_I4P, n, ed, DRIFT(v), 'oscillation, amplitude drift')
      call report_orders(v, 1_I4P, 4_I4P, n, ea, AMP(v), 'oscillation, amplitude at t = 1')
   endif
   call report_orders(v, 1_I4P, 2_I4P, n, ep, PHA(v), 'oscillation, phase')
   endsubroutine oscillation

   subroutine fill_ghosts(u, m)
   !< Periodic ghost cells of u(0:m+1).
   real(R_P),    intent(inout) :: u(0:)
   integer(I4P), intent(in)    :: m

   u(0) = u(m) ; u(m+1) = u(1)
   endsubroutine fill_ghosts

   subroutine advection(v)
   !< u_t + u_x = 0 on [0, 1), 32 cells, centred differences: the time error at t = 0.5 against the semi-discrete solution.
   integer(I4P), intent(in) :: v
   integer(I4P), parameter  :: M = 32_I4P
   real(R8P),    parameter  :: GLB(4) = [2._R8P, 1._R8P, 2._R8P, -1._R8P]
   real(R8P),    parameter  :: PI = 4._R8P * atan(1._R8P)
   type(stepper)            :: st
   type(box)                :: bx
   real(R_P), pointer       :: r(:)
   real(R_P)                :: u(0:M+1), dx, dt, d
   real(R8P)                :: err(5), cs, x
   integer(I4P)             :: k, n(5), step, s, i

   dx = 1._R_P / real(M, R_P)
   cs = sin(2._R8P * PI * real(dx, R8P)) / (2._R8P * PI * real(dx, R8P)) ! the semi-discrete speed of the mode
   bx = box_interior(lb=[0_I4P], ub=[M+1_I4P], ngc=1_I4P, components=.false.)
   do k=1, 5
      n(k) = 64_I4P * 2_I4P**(k-1)
      dt = 0.5_R_P / real(n(k), R_P)
      call st%initialize(SCHEME_LEAPFROG_RAW, FORM_LEAPFROG, lb=[0_I4P], ub=[M+1_I4P], components=.false., &
                         nu=vnu(v), alpha=valpha(v))
      do i=1, M
         u(i) = real(sin(2._R8P * PI * (real(i, R8P) - 0.5_R8P) / real(M, R8P)), R_P)
      enddo
      do step=1, n(k)
         call st%begin_step(bx, u)
         do s=1, st%stages()
            call st%begin_stage(s, bx, dt, u)
            call fill_ghosts(u, M)
            call st%rhs_register_view(r)
            do i=1, M
               call gideon_fd_d1_c2([u(i-1), u(i), u(i+1)], dx, d)
               r(i) = -d
            enddo
            call st%end_stage(s, bx, dt, u)
         enddo
         call st%finish_step(bx, dt, u)
      enddo
      err(k) = 0._R8P
      do i=1, M
         x = (real(i, R8P) - 0.5_R8P) / real(M, R8P)
         err(k) = max(err(k), abs(real(u(i), R8P) - sin(2._R8P * PI * (x - cs * 0.5_R8P))))
      enddo
      call st%destroy
   enddo
   call report_orders(v, 2_I4P, 3_I4P, n, err, GLB(v), 'advection, global')
   endsubroutine advection

   subroutine damped()
   !< y' = (i - 0.2) y through the plain leapfrog, error at t = 1 against e^((i - 0.2) t).
   type(stepper) :: st
   real(R_P)     :: q(2,1)
   real(R8P)     :: err(5)
   integer(I4P)  :: k, n(5)

   do k=1, 5
      n(k) = 32_I4P * 2_I4P**(k-1)
      call init(st, 1_I4P, 1_I4P)
      q(:,1) = [1._R_P, 0._R_P]
      call osc_steps(st, q, 1._R_P, 0.2_R_P, 1._R_P / real(n(k), R_P), n(k))
      err(k) = hypot(real(q(1,1), R8P) - exp(-0.2_R8P) * cos(1._R8P), real(q(2,1), R8P) - exp(-0.2_R8P) * sin(1._R8P))
      call st%destroy
   enddo
   call report_orders(1_I4P, 3_I4P, 3_I4P, n, err, 2._R8P, 'damped oscillation, global')
   endsubroutine damped

   subroutine factors(v)
   !< One step from an eigenvector of the in-place map multiplies the history and the state by the root.
   integer(I4P), intent(in) :: v
   type(stepper)            :: st
   type(leapfrog_filter)    :: f
   real(R_P), pointer       :: h(:,:)
   real(R_P)                :: q(2,1), wdt(3), dt, beta, worst
   complex(R_P)             :: ap, ac, a, x, z, hn, qn
   integer(I4P)             :: j, mode

   f = leapfrog_filter(nu=vnu(v), alpha=valpha(v))
   dt = 0.1_R_P
   call init(st, v, 1_I4P)
   beta = st%imag_axis_bound()
   if (beta == 0._R_P) beta = 1._R_P ! RAW 1/2: unconditionally unstable, the factors are still the roots
   wdt = [0.1_R_P, 0.3_R_P, 0.9_R_P * beta]
   worst = 0._R_P
   do j=1, 3
      z = cmplx(0._R_P, wdt(j), kind=R_P)
      call leapfrog_roots(f, z, ap, ac)
      do mode=1, 2
         a = merge(ap, ac, mode == 1)
         ! the eigenvector (1, x): first row of the map, alpha nu + (1 + alpha nu (z - 1)) x = a
         x = (a - f%alpha * f%nu) / (1._R_P + f%alpha * f%nu * (z - 1._R_P))
         call st%history_view(h)
         h(:,1) = [1._R_P, 0._R_P]
         q(:,1) = [real(x), aimag(x)]
         call st%resume_history(dt)
         call osc_steps(st, q, wdt(j) / dt, 0._R_P, dt, 1_I4P)
         hn = cmplx(h(1,1), h(2,1), kind=R_P) ; qn = cmplx(q(1,1), q(2,1), kind=R_P)
         worst = max(worst, abs(hn - a), abs(qn - a * x) / max(abs(a * x), 1._R_P))
      enddo
   enddo
   print '(A,ES10.2)', '        '//trim(vname(v))//', one step on the eigenvectors vs the roots:', worst
   call check(worst <= 1.e-12_R_P, trim(vname(v))//': physical and computational factors as the roots (1e-12)')
   call st%destroy
   endsubroutine factors

   subroutine mean()
   !< alpha = 1/2: h' + q' = q + w (w = h + 2 dt R(q)) at every step, to 10 eps.
   type(stepper)      :: st
   real(R_P), pointer :: h(:,:)
   real(R_P)          :: q(2,1), w(2), worst, dt
   integer(I4P)       :: step

   dt = 0.05_R_P
   call init(st, 3_I4P, 1_I4P)
   q(:,1) = [1._R_P, 0._R_P]
   call osc_steps(st, q, 1._R_P, 0._R_P, dt, 1_I4P) ! the start-up
   call st%history_view(h)
   worst = 0._R_P
   do step=1, 50
      w = h(:,1) + 2._R_P * dt * [-q(2,1), q(1,1)]
      w = w + q(:,1) ! the sum the filter must conserve
      call osc_steps(st, q, 1._R_P, 0._R_P, dt, 1_I4P)
      worst = max(worst, maxval(abs(h(:,1) + q(:,1) - w)) / max(maxval(abs(w)), 1._R_P))
   enddo
   print '(A,ES10.2)', '        RAW-1/2, U^n + U^{n+1} conserved by the filter, worst relative change:', worst
   call check(worst <= 10._R_P * epsilon(1._R_P), 'RAW-1/2: the filter conserves the three-level mean (10 eps per step)')
   call st%destroy
   endsubroutine mean

   subroutine stability(v)
   !< No secular growth at 0.99 beta, growth at 1.01 beta, over the steps 1.01 beta needs to grow 100 times (at most
   !< 2e5): the peak of |y| over all the steps against its peak over the first tenth (the transient of the start-up and
   !< of the modes' non-normality, large near a double root, is not growth).
   integer(I4P), intent(in) :: v
   type(stepper)            :: st
   type(leapfrog_filter)    :: f
   real(R_P)                :: q(2,1), beta, g, dt, peak(2), early(2)
   complex(R_P)             :: ap, ac
   integer(I4P)             :: nsteps, j, step

   f = leapfrog_filter(nu=vnu(v), alpha=valpha(v))
   call init(st, v, 1_I4P)
   beta = st%imag_axis_bound()
   call st%destroy
   call leapfrog_roots(f, cmplx(0._R_P, 1.01_R_P * beta, kind=R_P), ap, ac)
   g = max(abs(ap), abs(ac))
   nsteps = max(int(min(log(100._R_P) / log(g), 2.e5_R_P), I4P), 2000_I4P)
   dt = 0.1_R_P
   do j=1, 2
      call init(st, v, 1_I4P)
      q(:,1) = [1._R_P, 0._R_P]
      peak(j) = 1._R_P
      do step=1, nsteps
         call osc_steps(st, q, merge(0.99_R_P, 1.01_R_P, j == 1) * beta / dt, 0._R_P, dt, 1_I4P)
         peak(j) = max(peak(j), hypot(q(1,1), q(2,1)))
         if (step == nsteps / 10_I4P) early(j) = peak(j)
         if (peak(j) > 1.e30_R_P) exit ! grown enough (and below the R4P overflow)
      enddo
      call st%destroy
   enddo
   print '(A,F10.6,A,I7,A,2F8.3,A,2ES10.2)', '        '//trim(vname(v))//', beta =', beta, ', steps', nsteps, &
         ', peak/early peak at 0.99 beta:', peak(1), early(1), '; at 1.01 beta:', peak(2), early(2)
   call check(peak(1) <= 1.05_R_P * early(1), trim(vname(v))//': no growth at 0.99 imag_axis_bound')
   call check(peak(2) >= 10._R_P * early(2), trim(vname(v))//': growth at 1.01 imag_axis_bound')
   endsubroutine stability

   subroutine modes_table()
   !< |A_phys|, |A_comp| against omega dt, for the figure.
   type(leapfrog_filter) :: f
   complex(R_P)          :: ap, ac
   integer(I4P)          :: vv, j

   do vv=1, 4
      f = leapfrog_filter(nu=vnu(vv), alpha=valpha(vv))
      do j=0, 120
         call leapfrog_roots(f, cmplx(0._R_P, 0.01_R_P * j, kind=R_P), ap, ac)
         write(u_amp, '(A16,3ES16.8)') vname(vv), 0.01_R_P * j, abs(ap), abs(ac)
      enddo
   enddo
   endsubroutine modes_table
endprogram selah_vv_leapfrog
