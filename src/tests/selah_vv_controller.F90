!< SELAH verification (#14 1.7): the step-size controllers at the stability boundary, predicted and observed.
program selah_vv_controller
!< SELAH verification (#14 1.7): the step-size controllers at the stability boundary, predicted and observed.
!<
!< Where the step is limited by stability, a controller and the solution form a coupled map whose fixed point has
!< |R(z*)| = 1 (Hall 1985; Hall & Higham 1988; Hairer & Wanner II, IV.2). notes/analysis-check.py linearises it for
!< every pair of the library and each controller and predicts the spectral radius rho (selah_vv_controller_points.INC,
!< generated: z* the end of the stability interval on the negative real axis). This program runs every pair with
!< each controller on Hall's model problem y' = -L y, y(0) = 1, L = 2000, rtol = atol = 1e-4: y decays until the
!< error estimate |E(z)| |y| meets the tolerance, and the step is then limited by stability, dt* = |z*| / L. A forced
!< problem (y' = -L (y - cos t) - sin t) adds the error of its smooth solution, which with an estimate as large as
!< tsitouras-98's at z* (|E| = 247) limits the step below dt*: the model does not cover it. 4000 steps of dt*; the
!< last 1000 accepted steps, from a start at the fixed point (dt = dt*, |E(z*)| |y| = tol/2: the analysis is local);
!< a cold start (dt*/10, y = 1) is run too and its agreement printed, not asserted. The step has settled when the ratio
!< of consecutive steps stays within 5 % of 1 and no step was rejected there. Asserted: every pair-controller whose
!< predicted rho is below 0.98 settles and every one above 1.02 does not; the ones within 0.02 of 1 are listed, not
!< counted.
use selah
use selah_test_tools, only : check, failures
implicit none
include 'selah_vv_controller_points.INC'
real(R_P),    parameter :: L = 2000._R_P, TOL = 1.e-4_R_P
character(10), parameter :: CTL(4) = [character(10) :: CONTROL_ELEMENTARY, CONTROL_PI, CONTROL_H211B, CONTROL_PI42]
integer   :: p, c, agree, counted, marginal
logical   :: settled, predicted
real(R8P) :: osc, mean, osc_far
logical   :: settled_far
integer   :: far_agree = 0

agree = 0 ; counted = 0 ; marginal = 0
print '(A)', '        pair                     controller  predicted rho  observed max|ratio - 1|  mean dt/dt*  verdict'
do p=1, N_PAIRS
   do c=1, 4
      call run(trim(C_PAIR(p)), trim(CTL(c)), real(abs(C_ZSTAR(p)), R_P) / L, .false., osc_far, settled_far, mean)
      if (settled_far .eqv. (C_RHO(c, p) < 1._R8P)) far_agree = far_agree + 1
      call run(trim(C_PAIR(p)), trim(CTL(c)), real(abs(C_ZSTAR(p)), R_P) / L, .true., osc, settled, mean)
      if (abs(C_RHO(c, p) - 1._R8P) <= 0.02_R8P) then
         marginal = marginal + 1
         print '(8X,A24,1X,A10,F15.4,ES25.3,F10.4,3X,A)', C_PAIR(p), CTL(c), C_RHO(c, p), osc, mean, 'marginal (not counted)'
         cycle
      endif
      predicted = C_RHO(c, p) < 1._R8P
      counted = counted + 1
      if (predicted .eqv. settled) agree = agree + 1
      print '(8X,A24,1X,A10,F15.4,ES25.3,F10.4,3X,A)', C_PAIR(p), CTL(c), C_RHO(c, p), osc, mean, &
            merge('agree   ', 'DISAGREE', predicted .eqv. settled)
   enddo
enddo
print '(A,I0,A,I0,A,I0,A)', '        ', agree, ' of ', counted, ' predictions observed from near the fixed point (', &
      marginal, ' marginal)'
print '(A,I0,A,I0,A)', '        from a cold start (dt*/10, y = 1): ', far_agree, ' of ', 4 * N_PAIRS, &
      ' (the marginal ones included): a linearly stable map can still end in a limit cycle'
call check(agree == counted, 'every non-marginal prediction observed')
if (failures > 0) error stop 'selah_vv_controller: failed'
print '(A)', 'selah_vv_controller: ok'

contains
   subroutine run(scheme, controller, dt_star, near, osc, settled, mean)
   !< One run; osc: the largest |dt_{n+1}/dt_n - 1| over the last 1000 accepted steps; settled: osc < 0.05 and no
   !< rejection among them.
   character(*), intent(in)       :: scheme, controller
   real(R_P),    intent(in)       :: dt_star
   logical,      intent(in)       :: near    !< Start at the fixed point: dt = dt*, |E(z*)| |y| = TOL / 2.
   real(R8P),    intent(out)      :: osc
   real(R8P),    intent(out)      :: mean !< The mean of the last steps over dt*.
   logical,      intent(out)      :: settled
   integer(I4P), parameter        :: M = 1, N_LAST = 1000
   type(stepper)                  :: st
   type(box)                      :: bx
   type(step_controller)          :: ctl
   type(butcher_tableau)          :: bt
   real(R_P), allocatable, target :: u(:)
   real(R_P), pointer             :: us(:), r(:)
   real(R_P)                      :: t, t_end, dt, dt_try, ts, emax, esum, dts(0:N_LAST)
   integer(I8P)                   :: ncells
   integer(I4P)                   :: k, accepted, rejected_late, n_target, attempts
   real(R8P)                      :: ratio(N_LAST)
   logical                        :: accept

   bt = butcher(scheme)
   allocate(u(M)) ; u = 1._R_P
   bx = box_interior(lb=[1_I4P], ub=[M], ngc=0_I4P, components=.false.)
   call st%initialize(scheme, FORM_BUTCHER, lb=[1_I4P], ub=[M], components=.false.)
   call ctl%initialize(controller, bt%embedded_order)
   n_target = 4000 ; t_end = n_target * dt_star
   t = 0._R_P ; dt = dt_star / 10._R_P ; accepted = 0 ; rejected_late = 0 ; dts = 0._R_P
   if (near) then ! the error of a step of dt* on y is |E(z*)| |y|, E = R - R-hat: start where it is half the tolerance
      dt = dt_star
      u = 0.5_R_P * TOL / abs(error_polynomial(bt, -L * dt_star))
   endif
   attempts = 0
   do while (t < t_end .and. attempts < 40 * n_target) ! accepted and rejected: a step that is always rejected ends
      attempts = attempts + 1
      dt_try = dt
      call st%begin_step(bx, u)
      do k=1, st%stages()
         call st%begin_stage(k, bx, dt_try, u)
         if (st%stage_state_is_q(k)) then ; us => u ; else ; call st%stage_state_view(us) ; endif
         call st%rhs_register_view(r)
         ts = t + st%stage_time(k) * dt_try
         r = -L * us                                                ! Hall's model problem
         call st%end_stage(k, bx, dt_try, u)
      enddo
      call st%step_error(bx, dt_try, u, TOL, TOL, emax, esum, ncells)
      call ctl%propose(dt_try, emax, dt, accept)
      if (accept) then
         call st%finish_step(bx, dt_try, u)
         t = t + dt_try ; accepted = accepted + 1
         dts(0:N_LAST-1) = dts(1:N_LAST) ; dts(N_LAST) = dt_try       ! the last N_LAST + 1 accepted steps
      elseif (t > t_end - N_LAST * dt_star) then
         rejected_late = rejected_late + 1
      endif
   enddo
   call st%destroy
   osc = 0._R8P
   ratio = real(dts(1:N_LAST), R8P) / max(real(dts(0:N_LAST-1), R8P), tiny(1._R8P))  ! consecutive accepted steps
   osc = maxval(abs(ratio - 1._R8P), mask=dts(0:N_LAST-1) > 0._R_P)
   settled = osc < 0.05_R8P .and. rejected_late == 0 .and. t >= t_end
   mean = sum(real(dts(1:N_LAST), R8P)) / N_LAST / real(dt_star, R8P)
   endsubroutine run

   function error_polynomial(bt, z) result(e)
   !< E(z) = sum_j z^j (b - b_hat)^T A^(j-1) 1.
   type(butcher_tableau), intent(in) :: bt
   real(R_P),             intent(in) :: z
   real(R_P)                         :: e
   real(R8P)                         :: v(bt%stages), zj
   integer                           :: j

   v = 1._R8P ; zj = 1._R8P ; e = 0._R_P
   do j=1, bt%stages
      zj = zj * real(z, R8P)
      e = e + real(zj * sum(real(bt%b - bt%b_hat, R8P) * v), R_P)
      v = matmul(real(bt%a, R8P), v)
   enddo
   endfunction error_polynomial
endprogram selah_vv_controller
