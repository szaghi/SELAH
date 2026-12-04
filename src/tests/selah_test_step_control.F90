!< SELAH test: the step-size controllers of an embedded pair.

#include "fundal.H"
program selah_test_step_control
!< SELAH test: the step-size controllers of an embedded pair.
!<
!<+ **Closed form.** On a scripted sequence of errors (accepted and rejected steps, one step shortened by the caller)
!<  each controller's proposals equal the filter written out with its published coefficients, within 4 eps.
!<+ **Limits.** An error of 0 gives fac_max; a huge one fac_min; no growth after a rejection; dt_min and dt_max hold, a
!<  rejection below dt_min sets `stalled`; the counters count.
!<+ **The stability boundary.** dopri-54 on y' = lambda (y - cos t) - sin t (lambda = -500, t <= 2, rtol = atol =
!<  1e-4): the step is limited by stability, not accuracy; the PI controller rejects at most half the steps the
!<  elementary one does (Hairer & Wanner, Solving ODEs II, IV.2). R8P only.
!<+ **Tolerance proportionality.** dopri-54 on the logistic equation u' = u (1 - u), u(0) = 1/2 (u = 1/(1 + e^-t)),
!<  t <= 10, atol = tol, rtol = 0: for every controller the largest global error over the accepted steps against tol,
!<  1e-4 to 1e-10, has a log-log slope within 0.15 of 1 (error per step with local extrapolation: Hairer, Nørsett &
!<  Wanner, Solving ODEs I, II.4). R8P only.
!<+ **The starting step.** dopri-54 through the stepper, a rank-1 field of M cells, on y' = -y, u' = t u^2 from
!<  t = 1/2 and the logistic equation: stage 1's residual, initial_step_norms, the probe and its one residual,
!<  initial_step_difference (RMS norms), then the first step begun again (stage 1 reused: s + 1 residuals for the probe
!<  and the first step) is accepted at tol = 1e-6 (1e-4 in R4P), and lies within a factor 20 of the largest first step
!<  accepted (found by trial steps begun again: doubling, 30 bisections). The rule is conservative by design (it aims at
!<  an error of 0.01 from the first two derivatives): 10 to 19 times below that largest step here. u' = t u^2 from t = 0
!<  (F^0 = 0): the rule's branch, the probe 1e-6 and the first step 100 h0. The host rules against their formulas.
use penf, only : I4P, I8P, R8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
implicit none
real(R_P), parameter :: EPS4 = 4._R_P * epsilon(1._R_P) !< Closed-form tolerance.
integer(I4P), parameter :: M = 8                         !< Cells of the starting-step field.
integer(I4P), parameter :: P_DECAY = 1, P_RICCATI = 2, P_LOGISTIC = 3 !< The starting-step problems.

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif

call closed_form(CONTROL_ELEMENTARY, [1._R_P, 0._R_P, 0._R_P], [0._R_P, 0._R_P])
call closed_form(CONTROL_PI, [0.7_R_P, -0.4_R_P, 0._R_P], [0._R_P, 0._R_P])
call closed_form(CONTROL_H211B, [0.25_R_P, 0.25_R_P, 0._R_P], [0.25_R_P, 0._R_P])
call closed_form(CONTROL_PI42, [0.6_R_P, -0.2_R_P, 0._R_P], [0._R_P, 0._R_P])
call closed_form(CONTROL_CUSTOM, [0.5_R_P, 0.25_R_P, 0.125_R_P], [0.25_R_P, 0.1_R_P])
call limits
call two_estimates
call starting_rules
call starting_step(P_DECAY, 0._R_P, "y' = -y")
call starting_step(P_RICCATI, 0.5_R_P, "u' = t u^2 from t = 1/2")
call starting_step(P_LOGISTIC, 0._R_P, "u' = u (1 - u)")
call starting_step(P_RICCATI, 0._R_P, "u' = t u^2 from t = 0")
if (R_P == R8P) then
   call stability_boundary
   call proportionality
endif

if (failures > 0) error stop 'selah_test_step_control: failed'
print '(A)', 'selah_test_step_control: ok'

contains
   subroutine two_estimates
   !< dop853_error: DOP853's combination of its two sums, against the closed form; 0 when both are 0.
   real(R_P), parameter :: E5(3) = [2.5e-3_R_P, 7._R_P, 0._R_P], E3(3) = [4.e-1_R_P, 3._R_P, 0._R_P]
   integer(I8P)         :: n
   integer              :: j
   real(R_P)            :: closed

   n = 1000_I8P
   do j=1, 3
      closed = 0._R_P
      if (E5(j) + E3(j) > 0._R_P) closed = E5(j) / sqrt(real(n, R_P) * (E5(j) + E3(j) / 100._R_P))
      call check(abs(dop853_error(E5(j), E3(j), n) - closed) <= 64._R_P * epsilon(1._R_P) * max(closed, tiny(1._R_P)), &
                 'dop853_error: esum / sqrt(ncells (esum + esum2 / 100)) within 64 eps')
   enddo
   endsubroutine two_estimates

   subroutine closed_form(name, beta, alpha)
   !< The proposals on a scripted error sequence against the filter written out.
   character(*), intent(in)  :: name     !< The controller.
   real(R_P),    intent(in)  :: beta(3)  !< Its published beta.
   real(R_P),    intent(in)  :: alpha(2) !< Its published alpha_2, alpha_3.
   integer(I4P), parameter   :: N = 9, P_HAT = 4
   real(R_P),    parameter   :: ERRS(N) = [0.3_R_P, 0.8_R_P, 2.5_R_P, 0.6_R_P, 0.05_R_P, 0.9_R_P, 1.7_R_P, &
                                           0.99_R_P, 0.2_R_P]
   real(R_P),    parameter   :: SAFE = 0.9_R_P, FMIN = 0.2_R_P, FMAX = 5._R_P
   type(step_controller)     :: ctl
   real(R_P)                 :: dt, dt_next, ref, k, fac, e1, e2, h1, h2
   logical                   :: accept, after_reject, ok
   integer(I4P)              :: j

   call ctl%initialize(name, P_HAT, beta=beta, alpha=alpha)
   k = real(P_HAT + 1, R_P)
   e1 = 1._R_P ; e2 = 1._R_P ; h1 = 0._R_P ; h2 = 0._R_P ; after_reject = .false.
   dt = 0.01_R_P
   ok = .true.
   do j=1, N
      call ctl%propose(dt, ERRS(j), dt_next, accept)
      if (accept .neqv. ERRS(j) <= 1._R_P) ok = .false.
      if (ERRS(j) <= 1._R_P) then
         fac = SAFE * ERRS(j)**(-beta(1)/k) * e1**(-beta(2)/k) * e2**(-beta(3)/k)
         if (h1 > 0._R_P) fac = fac * (dt / h1)**(-alpha(1))
         if (h2 > 0._R_P) fac = fac * (h1 / h2)**(-alpha(2))
         if (after_reject) then
            fac = min(max(fac, FMIN), 1._R_P)
         else
            fac = min(max(fac, FMIN), FMAX)
         endif
         e2 = e1 ; e1 = ERRS(j) ; h2 = h1 ; h1 = dt ; after_reject = .false.
      else
         fac = min(max(SAFE * ERRS(j)**(-1._R_P/k), FMIN), 1._R_P)
         after_reject = .true.
      endif
      ref = dt * fac
      if (abs(dt_next - ref) > EPS4 * ref) ok = .false.
      dt = dt_next
      if (j == 5) dt = 0.5_R_P * dt_next ! the caller shortens a step (an output time): the ratio is the step taken
   enddo
   call check(ok, trim(name)//': proposals equal the closed form within 4 eps')
   call check(ctl%accepted == count(ERRS <= 1._R_P) .and. ctl%rejected == count(ERRS > 1._R_P), &
              trim(name)//': accepted and rejected counted')
   endsubroutine closed_form

   subroutine limits
   !< fac_max, fac_min, no growth after a rejection, dt_min, dt_max, stalled, reset.
   type(step_controller) :: ctl
   real(R_P)             :: dt_next
   logical               :: accept

   call ctl%initialize(CONTROL_PI, 4_I4P, fac_min=0.25_R_P, fac_max=3._R_P, dt_min=1.e-3_R_P, dt_max=0.5_R_P)
   call ctl%propose(0.1_R_P, 0._R_P, dt_next, accept)
   call check(accept .and. abs(dt_next - 0.3_R_P) <= EPS4, 'an error of 0: the step grows by fac_max')
   call ctl%propose(0.3_R_P, 0._R_P, dt_next, accept)
   call check(abs(dt_next - 0.5_R_P) <= EPS4, 'dt_max holds')
   call ctl%propose(0.5_R_P, 1.e10_R_P, dt_next, accept)
   call check(.not.accept .and. abs(dt_next - 0.125_R_P) <= EPS4, 'a huge error: the step shrinks by fac_min')
   call ctl%propose(0.125_R_P, 1.e-6_R_P, dt_next, accept)
   call check(accept .and. abs(dt_next - 0.125_R_P) <= EPS4, 'no growth after a rejection')
   call ctl%propose(0.125_R_P, 1.e-6_R_P, dt_next, accept)
   call check(dt_next > 0.125_R_P, 'growth again after an accepted step')
   call ctl%propose(2.e-3_R_P, 1.e10_R_P, dt_next, accept)
   call check(.not.accept .and. ctl%stalled .and. abs(dt_next - 1.e-3_R_P) <= EPS4, &
              'a rejection below dt_min: stalled, dt_min proposed')
   call check(ctl%accepted == 4 .and. ctl%rejected == 2, 'counters')
   call ctl%reset
   call check(.not.ctl%stalled .and. .not.ctl%after_reject .and. all(ctl%e == 1._R_P), 'reset forgets the history')
   endsubroutine limits

   subroutine starting_rules
   !< initial_probe and initial_step against their formulas.
   type(step_controller) :: ctl

   call ctl%initialize(CONTROL_PI, 4_I4P, dt_min=1.e-9_R_P, dt_max=0.5_R_P)
   call check(abs(ctl%initial_probe(2._R_P, 4._R_P) - 0.005_R_P) <= EPS4 * 0.005_R_P, 'initial_probe: 0.01 d0/d1')
   call check(ctl%initial_probe(1.e-6_R_P, 4._R_P) == 1.e-6_R_P, 'initial_probe: 1e-6 when d0 < 1e-5')
   call check(abs(ctl%initial_step(1.e-2_R_P, 0.5_R_P, 32._R_P) - (0.01_R_P / 32._R_P)**0.2_R_P) <= &
              EPS4 * (0.01_R_P / 32._R_P)**0.2_R_P, 'initial_step: (0.01/max(d1, d2))^(1/k)')
   call check(abs(ctl%initial_step(1.e-4_R_P, 1.e-3_R_P, 1.e-3_R_P) - 1.e-2_R_P) <= EPS4 * 1.e-2_R_P, &
              'initial_step: at most 100 h0')
   call check(abs(ctl%initial_step(1.e-2_R_P, 0._R_P, 0._R_P) - 1.e-5_R_P) <= EPS4 * 1.e-5_R_P, &
              'initial_step: max(1e-6, 1e-3 h0) when d1 and d2 vanish')
   call check(ctl%initial_step(1._R_P, 1.e-14_R_P, 1.e-14_R_P) == 0.5_R_P, 'initial_step: dt_max holds')
   endsubroutine starting_rules

   subroutine starting_step(problem, t0, tag)
   !< The starting step through the stepper from t0, then 11 steps of the PI controller.
   integer(I4P), intent(in) :: problem
   real(R_P),    intent(in) :: t0
   character(*), intent(in) :: tag
   type(stepper)            :: st
   type(step_controller)    :: ctl
   type(box)                :: bx
   real(R_P), pointer       :: u(:)=>null(), us(:), r(:)
   real(R_P)                :: h(0:M+1), tol, parts(4), d0, d1, d2, dmax, dsum, h0, dt0, dt, t, emax, esum, err, lo, hi
   integer(I8P)             :: ncells
   integer(I4P)             :: j, k, n, nres, nres_first, ierr
   logical                  :: accept, first_accepted

   tol = merge(1.e-6_R_P, 1.e-4_R_P, R_P == R8P)
   h = 0._R_P
   h(1:M) = [(0.25_R_P + 0.0625_R_P * j, j=1, M)]
   call dev_alloc(fptr_dev=u, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=u, src=h)
   bx = box_interior(lb=[0_I4P], ub=[M+1], ngc=1_I4P, components=.false.)
   call st%initialize(SCHEME_DOPRI_54, FORM_BUTCHER, lb=[0_I4P], ub=[M+1], components=.false.)
   call ctl%initialize(CONTROL_PI, 4_I4P) ! dopri-54's embedded order
   t = t0 ; nres = 0
   ! stage 1 of the first step, then the probe
   call st%begin_step(bx, u)
   call st%begin_stage(1_I4P, bx, 0._R_P, u)
   call st%stage_state_view(us) ; call st%rhs_register_view(r)
   call residual(problem, t, us, r) ; nres = nres + 1
   call st%end_stage(1_I4P, bx, 0._R_P, u)
   call st%initial_step_norms(bx, u, tol, tol, parts, ncells)
   d0 = sqrt(parts(2) / real(ncells, R_P)) ; d1 = sqrt(parts(4) / real(ncells, R_P))
   h0 = ctl%initial_probe(d0, d1)
   call st%initial_step_probe(bx, h0, u)
   call st%stage_state_view(us) ; call st%rhs_register_view(r)
   call residual(problem, t + h0, us, r) ; nres = nres + 1
   call st%initial_step_difference(bx, h0, u, tol, tol, dmax, dsum, ncells)
   d2 = sqrt(dsum / real(ncells, R_P))
   dt0 = ctl%initial_step(h0, d1, d2)
   ! the largest first step accepted, by trial steps begun again (stage 1 reused): doubling, then 30 bisections
   lo = 0._R_P ; hi = dt0
   do while (trial_error(st, bx, problem, t, hi, u) <= 1._R_P)
      lo = hi ; hi = 2._R_P * hi
   enddo
   do j=1, 30
      if (trial_error(st, bx, problem, t, 0.5_R_P * (lo + hi), u) <= 1._R_P) then
         lo = 0.5_R_P * (lo + hi)
      else
         hi = 0.5_R_P * (lo + hi)
      endif
   enddo
   nres = 2
   ! the first step (stage 1 reused) and 10 more
   dt = dt0 ; first_accepted = .false.
   do n=1, 11
      call st%begin_step(bx, u)
      do k=1, st%stages()
         call st%begin_stage(k, bx, dt, u)
         if (st%stage_needs_residual(k)) then
            if (st%stage_state_is_q(k)) then
               us => u
            else
               call st%stage_state_view(us)
            endif
            call st%rhs_register_view(r)
            call residual(problem, t + st%stage_time(k) * dt, us, r) ; nres = nres + 1
         endif
         call st%end_stage(k, bx, dt, u)
      enddo
      call st%step_error(bx, dt, u, tol, tol, emax, esum, ncells)
      err = sqrt(esum / real(ncells, R_P))
      if (n == 1) then
         first_accepted = err <= 1._R_P
         nres_first = nres
      endif
      call ctl%propose(dt, err, dt, accept)
      if (accept) then
         call st%finish_step(bx, dt, u) ; t = t + dt
      endif
   enddo
   print '(A,6ES11.3)', '        '//tag//': d0, d1, d2, first step, largest accepted, step after 11', d0, d1, d2, &
                        dt0, lo, dt
   call check(first_accepted, tag//': the first step is accepted')
   if (d1 > 0._R_P) then
      call check(dt0 >= lo / 20._R_P .and. dt0 <= lo, tag//': the first step within a factor 20 of the largest accepted')
   else ! F^0 = 0: the rule's branch, h0 = 1e-6 and the first step 100 h0
      call check(h0 == 1.e-6_R_P .and. abs(dt0 - 1.e-4_R_P) <= EPS4 * 1.e-4_R_P, &
                 tag//': F^0 = 0, the probe 1e-6 and the first step 100 h0')
   endif
   call check(nres_first == st%stages() + 1, tag//': one probe residual (s + 1 for the probe and the first step)')
   call st%destroy
   call dev_free(u)
   endsubroutine starting_step

   function trial_error(st, bx, problem, t, dt, u) result(err)
   !< A trial step of dt begun again from u (stage 1's residual kept): its RMS scaled error; u is left unchanged.
   type(stepper),      intent(inout) :: st
   type(box),          intent(in)    :: bx
   integer(I4P),       intent(in)    :: problem
   real(R_P),          intent(in)    :: t, dt
   real(R_P), pointer, intent(inout) :: u(:)
   real(R_P)                         :: err
   real(R_P), pointer                :: us(:), r(:)
   real(R_P)                         :: tol, emax, esum
   integer(I8P)                      :: ncells
   integer(I4P)                      :: k

   tol = merge(1.e-6_R_P, 1.e-4_R_P, R_P == R8P)
   call st%begin_step(bx, u)
   do k=1, st%stages()
      call st%begin_stage(k, bx, dt, u)
      if (st%stage_needs_residual(k)) then
         if (st%stage_state_is_q(k)) then
            us => u
         else
            call st%stage_state_view(us)
         endif
         call st%rhs_register_view(r)
         call residual(problem, t + st%stage_time(k) * dt, us, r)
      endif
      call st%end_stage(k, bx, dt, u)
   enddo
   call st%step_error(bx, dt, u, tol, tol, emax, esum, ncells)
   err = sqrt(esum / real(ncells, R_P))
   endfunction trial_error

   subroutine residual(problem, tau, us, r)
   !< The residual of a starting-step problem at the interior cells.
   integer(I4P), intent(in)    :: problem
   real(R_P),    intent(in)    :: tau
   real(R_P),    intent(in)    :: us(0:)
   real(R_P),    intent(inout) :: r(0:)
   integer(I4P)                :: j

   !$acc parallel loop independent DEVICEVAR(us, r)
   !$omp OMPLOOP DEVICEPTR(us, r)
   do j=1, M
      if (problem == P_DECAY) then
         r(j) = -us(j)
      elseif (problem == P_RICCATI) then
         r(j) = tau * us(j)**2
      else
         r(j) = us(j) * (1._R_P - us(j))
      endif
   enddo
   endsubroutine residual

   subroutine dopri_step(f, t, y, h, ynew, e)
   !< One dopri-54 step of the scalar y' = f(t, y): the new value and the error estimate h sum (b - b_hat) K.
   interface
      pure function f(t, y) result(dy)
      import :: R_P
      real(R_P), intent(in) :: t, y
      real(R_P)             :: dy
      endfunction f
   endinterface
   real(R_P), intent(in)  :: t, y, h
   real(R_P), intent(out) :: ynew, e
   type(butcher_tableau), save :: bt
   logical,               save :: first = .true.
   real(R_P)                   :: kk(7), ys
   integer(I4P)                :: i, j

   if (first) then ; bt = butcher(SCHEME_DOPRI_54) ; first = .false. ; endif
   do i=1, bt%stages
      ys = y
      do j=1, i - 1
         ys = ys + h * bt%a(i,j) * kk(j)
      enddo
      kk(i) = f(t + bt%c(i) * h, ys)
   enddo
   ynew = y + h * sum(bt%b * kk(1:bt%stages))
   e = h * sum((bt%b - bt%b_hat) * kk(1:bt%stages))
   endsubroutine dopri_step

   subroutine integrate(name, f, y0, t_end, atol, rtol, dt0, y, rejected, exact, gmax)
   !< dopri-54 from t = 0 to t_end with the controller `name`, scaled error |e| / (atol + rtol max(|y|, |y_new|));
   !< gmax is the largest global error against `exact` over the accepted steps. (No optional dummy procedure:
   !< nvfortran 26.9 then passes the hidden length of `name` wrong when it is absent, and initialize segfaults.)
   character(*), intent(in) :: name
   interface
      pure function f(t, y) result(dy)
      import :: R_P
      real(R_P), intent(in) :: t, y
      real(R_P)             :: dy
      endfunction f
   endinterface
   real(R_P),    intent(in)  :: y0, t_end, atol, rtol, dt0
   real(R_P),    intent(out) :: y
   integer(I4P), intent(out) :: rejected
   interface
      pure function exact(t) result(u)
      import :: R_P
      real(R_P), intent(in) :: t
      real(R_P)             :: u
      endfunction exact
   endinterface
   real(R_P),    intent(out) :: gmax
   type(step_controller)     :: ctl
   real(R_P)                 :: t, dt, h, ynew, e, err
   logical                   :: accept

   call ctl%initialize(name, 4_I4P)
   t = 0._R_P ; y = y0 ; dt = dt0
   gmax = 0._R_P
   do while (t < t_end)
      h = min(dt, t_end - t)
      call dopri_step(f, t, y, h, ynew, e)
      err = abs(e) / (atol + rtol * max(abs(y), abs(ynew)))
      call ctl%propose(h, err, dt, accept)
      if (accept) then
         t = t + h ; y = ynew
         gmax = max(gmax, abs(y - exact(t)))
      endif
      if (ctl%accepted + ctl%rejected > 1000000) exit
   enddo
   rejected = ctl%rejected
   endsubroutine integrate

   pure function stiff(t, y) result(dy)
   !< y' = lambda (y - cos t) - sin t, lambda = -500: y = cos t from y(0) = 1.
   real(R_P), intent(in) :: t, y
   real(R_P)             :: dy

   dy = -500._R_P * (y - cos(t)) - sin(t)
   endfunction stiff

   pure function stiff_exact(t) result(u)
   !< y = cos t.
   real(R_P), intent(in) :: t
   real(R_P)             :: u

   u = cos(t)
   endfunction stiff_exact

   pure function logistic(t, y) result(dy)
   !< u' = u (1 - u).
   real(R_P), intent(in) :: t, y
   real(R_P)             :: dy

   dy = y * (1._R_P - y)
   endfunction logistic

   pure function logistic_exact(t) result(u)
   !< u = 1 / (1 + e^-t), from u(0) = 1/2.
   real(R_P), intent(in) :: t
   real(R_P)             :: u

   u = 1._R_P / (1._R_P + exp(-t))
   endfunction logistic_exact

   subroutine stability_boundary
   !< PI against elementary at the stability boundary.
   real(R_P)    :: y, g
   integer(I4P) :: rej_i, rej_pi, rej(4), c

   call integrate(CONTROL_ELEMENTARY, stiff, 1._R_P, 2._R_P, 1.e-4_R_P, 1.e-4_R_P, 1.e-3_R_P, y, rej_i, stiff_exact, g)
   call integrate(CONTROL_PI, stiff, 1._R_P, 2._R_P, 1.e-4_R_P, 1.e-4_R_P, 1.e-3_R_P, y, rej_pi, stiff_exact, g)
   print '(A,I6,A,I6)', 'stability boundary, rejected steps: elementary', rej_i, ', PI', rej_pi
   call check(2 * rej_pi <= rej_i, 'stability boundary: PI rejects at most half the steps elementary does')
   call check(abs(y - cos(2._R_P)) < 1.e-2_R_P, 'stability boundary: the solution stays y = cos t')
   do c=1, 4
      call integrate(trim(CONTROLLERS(c)), stiff, 1._R_P, 2._R_P, 1.e-4_R_P, 1.e-4_R_P, 1.e-3_R_P, y, rej(c), stiff_exact, g)
   enddo
   print '(A,4I6)', 'stability boundary, rejected steps (elementary, pi, h211b, pi42):', rej
   endsubroutine stability_boundary

   subroutine proportionality
   !< The global error follows the tolerance: slope within 0.15 of 1.
   integer(I4P), parameter :: NT = 7
   real(R_P)    :: x(NT), z(NT), y, slope, gmax
   integer(I4P) :: c, i, rej

   do c=1, 4
      do i=1, NT
         x(i) = log10(10._R_P**(-3 - i))
         call integrate(trim(CONTROLLERS(c)), logistic, 0.5_R_P, 10._R_P, 10._R_P**(-3 - i), 0._R_P, 1.e-3_R_P, y, &
                        rej, logistic_exact, gmax)
         z(i) = log10(gmax)
      enddo
      slope = (NT * sum(x * z) - sum(x) * sum(z)) / (NT * sum(x * x) - sum(x)**2)
      print '(A,A,F7.3)', trim(CONTROLLERS(c)), ': tolerance proportionality slope', slope
      call check(abs(slope - 1._R_P) <= 0.15_R_P, trim(CONTROLLERS(c))//': tolerance proportionality within 0.15 of 1')
   enddo
   endsubroutine proportionality
endprogram selah_test_step_control
