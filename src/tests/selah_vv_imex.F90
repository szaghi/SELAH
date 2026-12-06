!< SELAH verification: the observed orders of the IMEX (additive) Runge–Kutta pairs (#13, step 3.1).

#include "fundal.H"
program selah_vv_imex
!< SELAH verification: the observed orders of the IMEX (additive) Runge–Kutta pairs (#13, step 3.1).
!<
!< Every pair of IMEX_SCHEMES, through the stepper, on y' = R^E + R^I per cell with the exact solution
!< g(t) = 2 + sin(t + 1/2 + j/8) in cell j:
!<   R^E(t, y) = -KAPPA (y^2 - g^2) + 3 g'/4 (explicit, at stage_time),
!<   R^I(t, y) = -MU (y^3 - g^3) / 9 + g'/4 (implicit, at stage_time_implicit),
!< KAPPA = MU = 1/5, so that each term carries its own time dependence (a pair whose c^E and c^I differ is then tested
!< on both). The shares of g' are not equal: with g'/2 each, forward-backward Euler (ars-111)'s two local errors,
!< h^2/2 (d/dt R^E - d/dt R^I) along the solution, cancel and it shows order 2. Over [0, 1] with 8 to 256 steps:
!<+ **Solved by newton_solver** (iterations=0: the caller solves each implicit stage for R^I, NEWTON_BLOCK with the
!<  1 x 1 Jacobian -MU y^2 / 3, to atol = rtol = 1e-15, R4P 2e-7; K^I recovered, D2; R^E evaluated at the solved
!<  stage): the observed order of the last two refinements within 0.1 of the pair's order, the finer error above 1e-12.
!<+ **By fixed-point stages** (the default iterations, the pair's order p; R^E on each row's last iteration): the same
!<  bound; the problem is not stiff, |dt a^I_ii MU y^2 / 3| <= 0.2.
!<+ **The embedded estimates** (the Kennedy–Carpenter pairs): step_error (atol 1, rtol 0) over one step from g(0) at
!<  h = 1/8 .. 1/64 decays at least at the embedded order + 1, less 0.15, on 1/32 -> 1/64 (R8P only).
!<+ **Kaps' problem** (#13, step 3.2; Kennedy & Carpenter 2003, §7.1), eps y1' = -(1 + 2 eps) y1 + y2^2,
!<  y2' = y1 - y2 - y2^2, y(0) = (1, 1), the exact solution y2 = e^-t, y1 = y2^2 for every eps; the eps^-1 terms
!<  implicit, R^I = ((y2^2 - y1)/eps, 0), R^E = (-2 y1, y1 - y2 - y2^2), solved by newton_solver (NEWTON_BLOCK, 2 x 2)
!<  to 1e-14. At eps = 1e-6 (eps << h), 8 to 256 steps over [0, 1]: the slopes of the differential variable y2 and of
!<  the algebraic one y1 from 32 to 64 steps within 0.3 of the exponents Kennedy and Carpenter's Table 15 gives for
!<  their three pairs, h^3 + eps h^2 / h^2 + eps h (kc-ark-3), h^4 + eps h^2 / h^3 + eps h (kc-ark-4 and kc-ark-5,
!<  whose fifth order does not survive the stiffness); the other pairs printed (R8P only). Finer, the errors flatten:
!<  Newton's tolerance, 1e-14 per stage, accumulates to near 1e-12 in y2 and 1e-9 in y1 over 256 steps (the recovered
!<  K^I carries the solve's error, D2), where the fourth-order pairs already are at 128 steps.
!<+ **The Van der Pol oscillator** (Kennedy & Carpenter 2003, §7.2): y1' = y2 explicit, y2' = ((1 - y1^2) y2 - y1)/eps
!<  implicit, y1(0) = 2, y2(0) = -2/3 + 10/81 eps - 292/2187 eps^2 - 1814/19683 eps^3 (on the slow manifold), t in
!<  [0, 1/2], at eps = 1, 1e-2, 1e-4, 1e-6: the error at 64 and 128 steps against kc-ark-5 at 4096 steps, printed and
!<  reported; at eps = 1 every pair's order of both variables within 0.3, on the last refinement from 8 steps whose
!<  finer error is above 1e-11 (R8P only).
!< R4P: within 0.4, the order of the last refinement whose finer error is above 2e-5 (single precision's plateau); with
!< Newton, the pairs up to order 2 and one-sided (at least the order less 0.4): its solve to 2e-7 leaves a plateau
!< near 1e-6, so that the refinement measured is the coarsest, before the asymptotic range (ars-232 shows 2.43,
!< ars-443 2.36), as selah_vv_dirk's.
!< Report mode (SELAH_VV_DIR): imex-orders.dat, imex-kaps.dat, imex-vdp.dat.
use penf, only : I4P, R8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
use selah_vv_cases, only : vv_report, vv_open
implicit none
integer(I4P), parameter :: M = 8, NREF = 6
real(R_P),    parameter :: KAPPA = 0.2_R_P !< The explicit term's coupling.
real(R_P),    parameter :: MU = 0.2_R_P    !< The implicit term's coupling.
integer(I4P), parameter :: NS(NREF) = [8_I4P, 16_I4P, 32_I4P, 64_I4P, 128_I4P, 256_I4P]
real(R_P)               :: err(NREF, 2), slope(2), emin, tolp, ntol, ee(4), est, ek(NREF, 2), sk(2), ev(2, 2, 4), &
                           sv(2, 4), yref(2, 4), y2(2)
real(R_P),    parameter :: EPS_VDP(4) = [1._R_P, 1.e-2_R_P, 1.e-4_R_P, 1.e-6_R_P] !< Van der Pol's stiffness.
integer(I4P)            :: n, i, ir, mode, p, u, uk, uv, l, kexp(2)
type(butcher_tableau)   :: bt

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
if (R_P == R8P) then
   tolp = 0.1_R_P ; emin = 1.e-12_R_P ; ntol = 1.e-15_R_P
else
   tolp = 0.4_R_P ; emin = 2.e-5_R_P ; ntol = 2.e-7_R_P
endif
if (vv_report()) then
   call vv_open('imex-orders.dat', u, 'scheme order then (steps error-newton error-fixed-point) x 6, '// &
                'y'' = [-(y^2 - g^2)/5 + 3g''/4] + [-(y^3 - g^3)/45 + g''/4] on [0, 1]')
   call vv_open('imex-kaps.dat', uk, 'scheme order then (steps error-y2 error-y1) x 6, Kaps'' problem eps = 1e-6, '// &
                't in [0, 1], y2 differential, y1 algebraic')
   call vv_open('imex-vdp.dat', uv, 'scheme order then (eps error-64 error-128 slope) x 4, Van der Pol, t in [0, 1/2], '// &
                'against kc-ark-5 at 4096 steps')
endif
if (R_P == R8P) then ! Van der Pol's references: kc-ark-5 at 4096 steps
   do l=1, 4
      call run2('kc-ark-5', 2_I4P, EPS_VDP(l), 4096_I4P, 0.5_R_P, yref(:,l))
   enddo
endif
do n=1, size(IMEX_SCHEMES)
   bt = butcher(trim(IMEX_SCHEMES(n)))
   p = bt%order
   if (R_P /= R8P .and. p > 3_I4P) then ! R4P: the coarsest step's error is already at single precision's rounding
      print '(A,A16,A)', '  skip  ', trim(IMEX_SCHEMES(n)), ': order above 3, below R4P''s resolution on this problem'
      cycle
   endif
   do mode=1, 2
      do i=1, NREF
         err(i, mode) = run(trim(IMEX_SCHEMES(n)), NS(i), mode == 1)
      enddo
      ir = NREF - 1_I4P ! the last refinement whose finer error is above emin
      do while (ir > 1_I4P .and. err(ir+1, mode) < emin)
         ir = ir - 1_I4P
      enddo
      slope(mode) = log(err(ir, mode) / err(ir+1, mode)) / log(2._R_P)
   enddo
   print '(A,A16,A,I2,A,6ES9.1,A,F6.2,A,6ES9.1,A,F6.2)', '  ', trim(IMEX_SCHEMES(n)), ' p =', p, ': newton', &
         err(:,1), ' order', slope(1), '; fixed-point', err(:,2), ' order', slope(2)
   if (R_P == R8P) then
      call check(abs(slope(1) - p) <= tolp, trim(IMEX_SCHEMES(n))//': observed order with newton_solver within '// &
                 'tolerance of its order')
   elseif (p <= 2_I4P) then ! R4P: Newton's solve to 2e-7 leaves the coarse refinement only, pre-asymptotic
      call check(slope(1) >= p - tolp, trim(IMEX_SCHEMES(n))//': observed order with newton_solver at least its '// &
                 'order, less the tolerance (R4P)')
   endif
   call check(abs(slope(2) - p) <= tolp, trim(IMEX_SCHEMES(n))//': observed order with fixed-point stages '// &
              'within tolerance of its order')
   if (vv_report()) write(u, '(A16,I3,6(I6,2ES14.6))') trim(IMEX_SCHEMES(n)), p, (NS(i), err(i,1), err(i,2), i=1, NREF)
   if (R_P /= R8P) cycle ! the embedded estimates, Kaps' problem and Van der Pol: R8P only
   ! an embedded pair: step_error over one step from g(0), h = 1/8 .. 1/64, decays at the embedded order + 1
   if (allocated(bt%b_hat)) then
      do i=1, 4
         ee(i) = one_step_error(trim(IMEX_SCHEMES(n)), 2._R_P**(-2-i))
      enddo
      est = log(ee(3) / ee(4)) / log(2._R_P)
      print '(A,A16,A,I2,A,4ES10.2,A,F6.2)', '  ', trim(IMEX_SCHEMES(n)), ': step_error, embedded order', &
            bt%embedded_order, ':', ee, ', local order', est
      call check(est >= bt%embedded_order + 1 - 0.15_R_P, trim(IMEX_SCHEMES(n))//': step_error decays at least at '// &
                 'the embedded order + 1 over one step')
   endif
   ! Kaps' problem at eps = 1e-6: the differential (y2) and the algebraic (y1) variable
   do i=1, NREF
      call run2(trim(IMEX_SCHEMES(n)), 1_I4P, 1.e-6_R_P, NS(i), 1._R_P, y2)
      ek(i,1) = abs(y2(2) - exp(-1._R_P)) ; ek(i,2) = abs(y2(1) - exp(-2._R_P))
   enddo
   sk = log(ek(3,:) / ek(4,:)) / log(2._R_P) ! 32 -> 64 steps: finer, the errors reach the floor of the solves (below)
   print '(A,A16,A,6ES9.1,A,F6.2,A,6ES9.1,A,F6.2)', '  ', trim(IMEX_SCHEMES(n)), ': Kaps eps=1e-6, y2', ek(:,1), &
         ' order', sk(1), '; y1', ek(:,2), ' order', sk(2)
   kexp = 0_I4P
   select case(trim(IMEX_SCHEMES(n))) ! Kennedy & Carpenter (2003), Table 15, the IMEX pairs at eps <= h
   case('kc-ark-3') ; kexp = [3_I4P, 2_I4P]
   case('kc-ark-4', 'kc-ark-5') ; kexp = [4_I4P, 3_I4P]
   endselect
   if (kexp(1) > 0_I4P) call check(all(abs(sk - kexp) <= 0.3_R_P), trim(IMEX_SCHEMES(n))//': Kaps'' problem at '// &
                                   'eps = 1e-6, the differential and algebraic slopes of Kennedy & Carpenter''s Table 15')
   if (vv_report()) write(uk, '(A16,I3,6(I6,2ES14.6))') trim(IMEX_SCHEMES(n)), p, (NS(i), ek(i,1), ek(i,2), i=1, NREF)
   ! Van der Pol from eps = 1 to 1e-6: the error at 64 and 128 steps
   do l=1, 4
      call run2(trim(IMEX_SCHEMES(n)), 2_I4P, EPS_VDP(l), 64_I4P, 0.5_R_P, y2)
      ev(1,:,l) = abs(y2 - yref(:,l))
      call run2(trim(IMEX_SCHEMES(n)), 2_I4P, EPS_VDP(l), 128_I4P, 0.5_R_P, y2)
      ev(2,:,l) = abs(y2 - yref(:,l))
      sv(:,l) = log(max(ev(1,:,l), tiny(1._R_P)) / max(ev(2,:,l), tiny(1._R_P))) / log(2._R_P)
   enddo
   print '(A,A16,A,4(ES9.1,F6.2))', '  ', trim(IMEX_SCHEMES(n)), ': Van der Pol y1 (error, order) at eps 1 .. 1e-6:', &
         (ev(2,1,l), sv(1,l), l=1, 4)
   ! at eps = 1 (not stiff) the order, on the last refinement from 8 steps whose finer error is above 1e-11 (the
   ! fifth-order pair is at 1e-14 with 64 steps)
   do i=1, NREF-1
      call run2(trim(IMEX_SCHEMES(n)), 2_I4P, 1._R_P, NS(i), 0.5_R_P, y2)
      ek(i,:) = abs(y2 - yref(:,1))
   enddo
   do mode=1, 2
      ir = NREF - 2_I4P
      do while (ir > 1_I4P .and. ek(ir+1, mode) < 1.e-11_R_P)
         ir = ir - 1_I4P
      enddo
      sk(mode) = log(ek(ir, mode) / ek(ir+1, mode)) / log(2._R_P)
   enddo
   print '(A,A16,A,2F6.2)', '  ', trim(IMEX_SCHEMES(n)), ': Van der Pol at eps = 1, orders of y1 and y2', sk
   call check(all(abs(sk - p) <= 0.3_R_P), trim(IMEX_SCHEMES(n))//': Van der Pol at eps = 1, the order of both '// &
              'variables')
   if (vv_report()) write(uv, '(A16,I3,4(ES10.1,3ES14.6))') trim(IMEX_SCHEMES(n)), p, &
                          (EPS_VDP(l), max(ev(1,1,l), ev(1,2,l)), max(ev(2,1,l), ev(2,2,l)), sv(1,l), l=1, 4)
enddo
if (vv_report()) then
   close(u) ; close(uk) ; close(uv)
endif
if (failures > 0) error stop 'selah_vv_imex: failed'
print '(A)', 'selah_vv_imex: ok'

contains
   function run(scheme, nsteps, newton) result(e)
   !< Largest |y - g| at t = 1 after nsteps steps.
   character(*), intent(in) :: scheme  !< Scheme.
   integer(I4P), intent(in) :: nsteps  !< Steps.
   logical,      intent(in) :: newton  !< newton_solver (iterations=0), else the fixed-point stages.
   real(R_P)                :: e       !< Error.
   type(stepper)            :: st      !< Stepper.
   type(newton_solver)      :: nw      !< Newton.
   type(box)                :: bx      !< Box.
   real(R_P), pointer       :: q(:,:,:,:,:) => null(), jac(:,:,:,:,:,:) => null() !< Solution, Jacobian (device).
   real(R_P)                :: qh(1,M,1,1,1) !< Host copy.
   integer(I4P)             :: ierr    !< Status.
   real(R_P), pointer       :: y(:,:,:,:,:), r(:,:,:,:,:), ri(:,:,:,:,:), ex(:,:,:,:,:) !< State, residuals, E.
   real(R_P)                :: dt, t, te, ti, dmax !< Step, time, stage times, Newton's correction.
   integer(I4P)             :: k, s, j  !< Counters.

   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, M, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   call dev_alloc(fptr_dev=q, ubounds=[1_I4P, M, 1_I4P, 1_I4P, 1_I4P], lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], &
                  ierr=ierr)
   call dev_alloc(fptr_dev=jac, ubounds=[1_I4P, M, 1_I4P, 1_I4P, 1_I4P, 1_I4P], &
                  lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ierr=ierr)
   do j=1, M
      qh(1,j,1,1,1) = g(0._R_P, j)
   enddo
   call dev_memcpy_to_device(dst=q, src=qh)
   if (newton) then
      call st%initialize(scheme, FORM_BUTCHER, lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=bx%hi, iterations=0_I4P)
      call nw%initialize(NEWTON_BLOCK, atol=ntol, rtol=ntol, max_iterations=50_I4P)
   else
      call st%initialize(scheme, FORM_BUTCHER, lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=bx%hi)
   endif
   dt = 1._R_P / nsteps
   t = 0._R_P
   do s=1, nsteps
      call st%begin_step(bx, q)
      do k=1, st%stages()
         call st%begin_stage(k, bx, dt, q)
         te = t + st%stage_time(k) * dt
         ti = t + st%stage_time_implicit(k) * dt
         if (st%stage_state_is_q(k)) then
            y => q
         else
            y => st%stage_state()
         endif
         r => st%rhs_register()
         ri => st%rhs_implicit_register()
         if (st%stage_needs_residual(k)) then
            call residual_im(y, ti, ri)
         else ! the caller solves U = E + gamma R^I(U) in place, from E
            ex => st%explicit_part()
            call nw%start
            do
               call residual_im(y, ti, ri)
               call jacobian(y, jac)
               dmax = nw%update(bx, dt * st%stage_gamma(k), ex, ri, y, jac=jac)
               if (nw%converged(dmax)) exit
            enddo
         endif
         if (st%stage_needs_explicit_residual(k)) call residual_ex(y, te, r)
         call st%end_stage(k, bx, dt, q)
      enddo
      call st%finish_step(bx, dt, q)
      t = t + dt
   enddo
   call dev_memcpy_from_device(dst=qh, src=q)
   e = 0._R_P
   do j=1, M
      e = max(e, abs(qh(1,j,1,1,1) - g(t, j)))
   enddo
   call dev_free(q) ; call dev_free(jac)
   call st%destroy
   endfunction run

   function one_step_error(scheme, dt) result(e)
   !< step_error's largest |dt sum (b - b_hat) K| (atol 1, rtol 0) of one step of the split problem from g(0), each
   !< implicit stage solved by newton_solver.
   character(*), intent(in) :: scheme  !< Scheme.
   real(R_P),    intent(in) :: dt      !< Step.
   real(R_P)                :: e       !< Estimate.
   type(stepper)            :: st      !< Stepper.
   type(newton_solver)      :: nw      !< Newton.
   type(box)                :: bx      !< Box.
   real(R_P), pointer       :: q(:,:,:,:,:) => null(), jac(:,:,:,:,:,:) => null() !< Solution, Jacobian (device).
   real(R_P), pointer       :: y(:,:,:,:,:), r(:,:,:,:,:), ri(:,:,:,:,:), ex(:,:,:,:,:) !< State, residuals, E.
   real(R_P)                :: qh(1,M,1,1,1), dmax, esum !< Host copy, Newton's correction, step_error's sum.
   integer(I8P)             :: nc      !< Cells.
   integer(I4P)             :: k, j, ierr !< Counters, status.

   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, M, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   call dev_alloc(fptr_dev=q, ubounds=[1_I4P, M, 1_I4P, 1_I4P, 1_I4P], lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], &
                  ierr=ierr)
   call dev_alloc(fptr_dev=jac, ubounds=[1_I4P, M, 1_I4P, 1_I4P, 1_I4P, 1_I4P], &
                  lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ierr=ierr)
   do j=1, M
      qh(1,j,1,1,1) = g(0._R_P, j)
   enddo
   call dev_memcpy_to_device(dst=q, src=qh)
   call st%initialize(scheme, FORM_BUTCHER, lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=bx%hi, iterations=0_I4P)
   call nw%initialize(NEWTON_BLOCK, atol=ntol, rtol=ntol, max_iterations=50_I4P)
   call st%begin_step(bx, q)
   do k=1, st%stages()
      call st%begin_stage(k, bx, dt, q)
      y => st%stage_state()
      r => st%rhs_register()
      ri => st%rhs_implicit_register()
      if (st%stage_needs_residual(k)) then
         call residual_im(y, st%stage_time_implicit(k) * dt, ri)
      else
         ex => st%explicit_part()
         call nw%start
         do
            call residual_im(y, st%stage_time_implicit(k) * dt, ri)
            call jacobian(y, jac)
            dmax = nw%update(bx, dt * st%stage_gamma(k), ex, ri, y, jac=jac)
            if (nw%converged(dmax)) exit
         enddo
      endif
      if (st%stage_needs_explicit_residual(k)) call residual_ex(y, st%stage_time(k) * dt, r)
      call st%end_stage(k, bx, dt, q)
   enddo
   call st%step_error(bx, dt, q, 1._R_P, 0._R_P, e, esum, nc)
   call dev_free(q) ; call dev_free(jac)
   call st%destroy
   endfunction one_step_error

   subroutine run2(scheme, prob, eps, nsteps, tend, yend)
   !< A two-component problem in one cell, nsteps steps to tend, each implicit stage solved by newton_solver
   !< (NEWTON_BLOCK, 2 x 2, to 1e-14): prob 1 Kaps' problem, 2 the Van der Pol oscillator; yend the state at tend.
   character(*), intent(in)  :: scheme  !< Scheme.
   integer(I4P), intent(in)  :: prob    !< Problem.
   real(R_P),    intent(in)  :: eps     !< Stiffness.
   integer(I4P), intent(in)  :: nsteps  !< Steps.
   real(R_P),    intent(in)  :: tend    !< Final time.
   real(R_P),    intent(out) :: yend(2) !< State at tend.
   type(stepper)             :: st      !< Stepper.
   type(newton_solver)       :: nw      !< Newton.
   type(box)                 :: bx      !< Box.
   real(R_P), pointer        :: q(:,:,:,:,:) => null(), jac(:,:,:,:,:,:) => null() !< Solution, Jacobian (device).
   real(R_P), pointer        :: y(:,:,:,:,:), r(:,:,:,:,:), ri(:,:,:,:,:), ex(:,:,:,:,:) !< State, residuals, E.
   real(R_P)                 :: qh(2,1,1,1,1), dt, dmax !< Host copy, step, Newton's correction.
   integer(I4P)              :: k, s, ierr !< Counters, status.

   bx = box_interior(LAYOUT_V_FIRST, 2_I4P, 1_I4P, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   call dev_alloc(fptr_dev=q, ubounds=[2_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], &
                  ierr=ierr)
   call dev_alloc(fptr_dev=jac, ubounds=[2_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P, 2_I4P], &
                  lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ierr=ierr)
   if (prob == 1_I4P) then
      qh(:,1,1,1,1) = [1._R_P, 1._R_P]
   else
      qh(:,1,1,1,1) = [2._R_P, -2._R_P/3._R_P + 10._R_P/81._R_P * eps - 292._R_P/2187._R_P * eps**2 - &
                       1814._R_P/19683._R_P * eps**3]
   endif
   call dev_memcpy_to_device(dst=q, src=qh)
   call st%initialize(scheme, FORM_BUTCHER, lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=bx%hi, iterations=0_I4P)
   call nw%initialize(NEWTON_BLOCK, atol=1.e-14_R_P, rtol=1.e-14_R_P, max_iterations=50_I4P)
   dt = tend / nsteps
   do s=1, nsteps
      call st%begin_step(bx, q)
      do k=1, st%stages()
         call st%begin_stage(k, bx, dt, q)
         y => st%stage_state()
         r => st%rhs_register()
         ri => st%rhs_implicit_register()
         if (st%stage_needs_residual(k)) then
            call residual2_im(prob, eps, y, ri)
         else
            ex => st%explicit_part()
            call nw%start
            do
               call residual2_im(prob, eps, y, ri)
               call jacobian2(prob, eps, y, jac)
               dmax = nw%update(bx, dt * st%stage_gamma(k), ex, ri, y, jac=jac)
               if (nw%converged(dmax)) exit
            enddo
         endif
         if (st%stage_needs_explicit_residual(k)) call residual2_ex(prob, y, r)
         call st%end_stage(k, bx, dt, q)
      enddo
      call st%finish_step(bx, dt, q)
   enddo
   call dev_memcpy_from_device(dst=qh, src=q)
   yend = qh(:,1,1,1,1)
   call dev_free(q) ; call dev_free(jac)
   call st%destroy
   endsubroutine run2

   subroutine residual2_ex(prob, y, r)
   !< The explicit terms: Kaps (-2 y1, y1 - y2 - y2^2); Van der Pol (y2, 0).
   integer(I4P), intent(in)    :: prob         !< Problem.
   real(R_P),    intent(in)    :: y(:,:,:,:,:) !< State.
   real(R_P),    intent(inout) :: r(:,:,:,:,:) !< Residual.

   !$acc serial DEVICEVAR(y, r)
   if (prob == 1_I4P) then
      r(1,1,1,1,1) = -2._R_P * y(1,1,1,1,1)
      r(2,1,1,1,1) = y(1,1,1,1,1) - y(2,1,1,1,1) - y(2,1,1,1,1)**2
   else
      r(1,1,1,1,1) = y(2,1,1,1,1)
      r(2,1,1,1,1) = 0._R_P
   endif
   !$acc end serial
   endsubroutine residual2_ex

   subroutine residual2_im(prob, eps, y, r)
   !< The eps^-1 terms: Kaps ((y2^2 - y1)/eps, 0); Van der Pol (0, ((1 - y1^2) y2 - y1)/eps).
   integer(I4P), intent(in)    :: prob         !< Problem.
   real(R_P),    intent(in)    :: eps          !< Stiffness.
   real(R_P),    intent(in)    :: y(:,:,:,:,:) !< State.
   real(R_P),    intent(inout) :: r(:,:,:,:,:) !< Residual.

   !$acc serial DEVICEVAR(y, r)
   if (prob == 1_I4P) then
      r(1,1,1,1,1) = (y(2,1,1,1,1)**2 - y(1,1,1,1,1)) / eps
      r(2,1,1,1,1) = 0._R_P
   else
      r(1,1,1,1,1) = 0._R_P
      r(2,1,1,1,1) = ((1._R_P - y(1,1,1,1,1)**2) * y(2,1,1,1,1) - y(1,1,1,1,1)) / eps
   endif
   !$acc end serial
   endsubroutine residual2_im

   subroutine jacobian2(prob, eps, y, jac)
   !< The 2 x 2 Jacobian of the eps^-1 terms, jac(v, cell, w) = dR^I_v/dy_w.
   integer(I4P), intent(in)    :: prob             !< Problem.
   real(R_P),    intent(in)    :: eps              !< Stiffness.
   real(R_P),    intent(in)    :: y(:,:,:,:,:)     !< State.
   real(R_P),    intent(inout) :: jac(:,:,:,:,:,:) !< Jacobian.

   !$acc serial DEVICEVAR(y, jac)
   if (prob == 1_I4P) then
      jac(1,1,1,1,1,1) = -1._R_P / eps ; jac(1,1,1,1,1,2) = 2._R_P * y(2,1,1,1,1) / eps
      jac(2,1,1,1,1,1) = 0._R_P        ; jac(2,1,1,1,1,2) = 0._R_P
   else
      jac(1,1,1,1,1,1) = 0._R_P ; jac(1,1,1,1,1,2) = 0._R_P
      jac(2,1,1,1,1,1) = (-2._R_P * y(1,1,1,1,1) * y(2,1,1,1,1) - 1._R_P) / eps
      jac(2,1,1,1,1,2) = (1._R_P - y(1,1,1,1,1)**2) / eps
   endif
   !$acc end serial
   endsubroutine jacobian2

   pure function g(t, j) result(v)
   !< The exact solution in cell j.
   real(R_P),    intent(in) :: t !< Time.
   integer(I4P), intent(in) :: j !< Cell.
   real(R_P)                :: v !< g(t).

   v = 2._R_P + sin(t + 0.5_R_P + j / 8._R_P)
   endfunction g

   subroutine residual_ex(y, t, r)
   !< R^E(t, y) = -KAPPA (y^2 - g^2) + 3 g'/4.
   real(R_P), intent(in)    :: y(:,:,:,:,:) !< State.
   real(R_P), intent(in)    :: t            !< Time.
   real(R_P), intent(inout) :: r(:,:,:,:,:) !< Residual.
   integer(I4P)             :: j            !< Cell.
   real(R_P)                :: gj, dg       !< g and g'.

   !$acc parallel loop independent DEVICEVAR(y, r) private(gj, dg)
   !$omp OMPLOOP DEVICEPTR(y, r) private(gj, dg)
   do j=1, M
      gj = 2._R_P + sin(t + 0.5_R_P + j / 8._R_P) ; dg = cos(t + 0.5_R_P + j / 8._R_P)
      r(1,j,1,1,1) = -KAPPA * (y(1,j,1,1,1)**2 - gj**2) + 0.75_R_P * dg
   enddo
   endsubroutine residual_ex

   subroutine residual_im(y, t, r)
   !< R^I(t, y) = -MU (y^3 - g^3) / 9 + g'/4.
   real(R_P), intent(in)    :: y(:,:,:,:,:) !< State.
   real(R_P), intent(in)    :: t            !< Time.
   real(R_P), intent(inout) :: r(:,:,:,:,:) !< Residual.
   integer(I4P)             :: j            !< Cell.
   real(R_P)                :: gj, dg       !< g and g'.

   !$acc parallel loop independent DEVICEVAR(y, r) private(gj, dg)
   !$omp OMPLOOP DEVICEPTR(y, r) private(gj, dg)
   do j=1, M
      gj = 2._R_P + sin(t + 0.5_R_P + j / 8._R_P) ; dg = cos(t + 0.5_R_P + j / 8._R_P)
      r(1,j,1,1,1) = -MU * (y(1,j,1,1,1)**3 - gj**3) / 9._R_P + 0.25_R_P * dg
   enddo
   endsubroutine residual_im

   subroutine jacobian(y, jac)
   !< dR^I/dy per cell: -MU y^2 / 3.
   real(R_P), intent(in)    :: y(:,:,:,:,:)     !< State.
   real(R_P), intent(inout) :: jac(:,:,:,:,:,:) !< Jacobian.
   integer(I4P)             :: j                !< Cell.

   !$acc parallel loop independent DEVICEVAR(y, jac)
   !$omp OMPLOOP DEVICEPTR(y, jac)
   do j=1, M
      jac(1,j,1,1,1,1) = -MU * y(1,j,1,1,1)**2 / 3._R_P
   enddo
   endsubroutine jacobian
endprogram selah_vv_imex
