!< SELAH verification: the observed orders of the diagonally implicit Runge–Kutta schemes (#13, step 2.1).

#include "fundal.H"
program selah_vv_dirk
!< SELAH verification: the observed orders of the diagonally implicit Runge–Kutta schemes (#13, step 2.1).
!<
!< Every scheme of DIRK_SCHEMES, through the stepper, on the nonlinear y' = -(y^2 - g^2) + g' per cell, g(t) =
!< 2 + sin(t + 1/2 + j/8) in cell j: the exact solution is g, whatever the step. Over [0, 1] with 8 to 256 steps:
!<+ **Solved by newton_solver** (iterations=0: the caller solves each implicit stage, NEWTON_BLOCK with the 1 x 1
!<  Jacobian -2y, to atol = rtol = 1e-13, R4P 2e-7; the derivative recovered, D2): the observed order of the last two
!<  refinements within 0.1 of the scheme's order, the finer error above 1e-12 (Newton's tolerance 1e-13 below it;
!<  R4P: the last refinement whose finer error is above 1e-5, within
!<  0.4: R4P's rounding plateau, near 1e-6 over 256 steps, leaves the third-order schemes one coarse refinement).
!<+ **By fixed-point stages** (the default iterations, the scheme's order p): the same bound; the problem is not stiff,
!<  |dt a_ii 2y| <= 0.4.
!<+ **A stiff linear decay** u' = lambda (u - g) + g', lambda = -1e4 (Prothero–Robinson), with newton_solver: every
!<  L-stable scheme (|R(-1e8)| < 1e-6) ends 8 steps (|lambda dt| = 1250, beyond every explicit scheme's real-axis
!<  bound) within 1e-2 (stable; kc-sdirk-5, not stiffly accurate, ends at 1.7e-3, the stiffly accurate ones below 1e-5);
!<  its observed order is the business of step 2.3 (order reduction).
!<+ **The embedded pairs**: step_error (atol 1, rtol 0) over one step from g(0) at h = 1/8 .. 1/64 decays at least
!<  at the embedded order + 1 (the local error of the lower-order weights), less 0.15 (R4P 0.45), on 1/32 -> 1/64: a
!<  wrong b_hat decays slower; kc-esdirk-5's decays faster (5.5), its order-5 error coefficients being small.
!< R4P: the schemes of order up to 3 only, without the embedded estimates: the fourth- and fifth-order ones start at
!< single precision's rounding plateau, near 1e-6, at the coarsest step, the one-step estimates reach it at h = 1/32.
!< Report mode (SELAH_VV_DIR): dirk-orders.dat, dirk-tableaux.dat (the stability figure's A and b).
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
integer(I4P), parameter :: NS(NREF) = [8_I4P, 16_I4P, 32_I4P, 64_I4P, 128_I4P, 256_I4P]
real(R_P)               :: err(NREF, 2), slope(2), lim, emin, tolp, est, ntol, ee(4)
integer(I4P)            :: n, i, ir, mode, p, u, ut
type(butcher_tableau)   :: bt
logical                 :: lstable

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
if (R_P == R8P) then
   tolp = 0.1_R_P ; emin = 1.e-12_R_P ; ntol = 1.e-13_R_P
else
   tolp = 0.4_R_P ; emin = 1.e-5_R_P ; ntol = 2.e-7_R_P
endif
if (vv_report()) then
   call vv_open('dirk-orders.dat', u, 'scheme order then (steps error-newton error-fixed-point) x 6, '// &
                'y'' = -(y^2 - g^2) + g'' on [0, 1]')
   call vv_open('dirk-tableaux.dat', ut, 'per scheme: name stages, then the rows of A, then b')
endif
do n=1, size(DIRK_SCHEMES)
   bt = butcher(trim(DIRK_SCHEMES(n)))
   p = bt%order
   if (R_P /= R8P .and. p > 3_I4P) then ! R4P: the coarsest step's error is already at single precision's rounding
      print '(A,A16,A)', '  skip  ', trim(DIRK_SCHEMES(n)), ': order above 3, below R4P''s resolution on this problem'
      cycle
   endif
   do mode=1, 2
      do i=1, NREF
         err(i, mode) = run(trim(DIRK_SCHEMES(n)), NS(i), mode == 1, 0._R_P)
      enddo
      ir = NREF - 1_I4P ! the last refinement whose finer error is above emin (R4P: rounding below 1e-5)
      do while (ir > 1_I4P .and. err(ir+1, mode) < emin)
         ir = ir - 1_I4P
      enddo
      slope(mode) = log(err(ir, mode) / err(ir+1, mode)) / log(2._R_P)
   enddo
   print '(A,A16,A,I2,A,6ES9.1,A,F6.2,A,6ES9.1,A,F6.2)', '  ', trim(DIRK_SCHEMES(n)), ' p =', p, ': newton', &
         err(:,1), ' order', slope(1), '; fixed-point', err(:,2), ' order', slope(2)
   call check(abs(slope(1) - p) <= tolp, trim(DIRK_SCHEMES(n))//': observed order with newton_solver within '// &
              'tolerance of its order')
   call check(abs(slope(2) - p) <= tolp, trim(DIRK_SCHEMES(n))//': observed order with fixed-point stages '// &
              'within tolerance of its order')
   if (vv_report()) write(u, '(A16,I3,6(I6,2ES14.6))') trim(DIRK_SCHEMES(n)), p, (NS(i), err(i,1), err(i,2), i=1, NREF)
   ! a stiff decay: Prothero–Robinson at lambda = -1e4, 8 steps, for every L-stable scheme (|R(-1e8)| < 1e-6)
   lstable = abs(stability(bt, -1.e8_R_P)) < 1.e-6_R_P
   if (lstable) then
      est = run(trim(DIRK_SCHEMES(n)), 8_I4P, .true., -1.e4_R_P)
      lim = 1.e-2_R_P
      print '(A,A16,A,ES10.2)', '  ', trim(DIRK_SCHEMES(n)), ': Prothero-Robinson, lambda dt = -1250, error', est
      call check(est <= lim, trim(DIRK_SCHEMES(n))//': L-stable, a stiff decay at lambda dt = -1250 within 1e-2')
   endif
   ! an embedded pair: step_error over one step from g(0), h = 1/8 .. 1/64, decays at the embedded order + 1
   if (allocated(bt%b_hat) .and. R_P == R8P) then ! R4P: the one-step estimates reach its rounding at h = 1/32
      do i=1, 4
         ee(i) = one_step_error(trim(DIRK_SCHEMES(n)), 2._R_P**(-2-i))
      enddo
      est = log(ee(3) / ee(4)) / log(2._R_P)
      print '(A,A16,A,I2,A,4ES10.2,A,F6.2)', '  ', trim(DIRK_SCHEMES(n)), ': step_error, embedded order', &
            bt%embedded_order, ':', ee, ', local order', est
      call check(est >= bt%embedded_order + 1 - tolp - 0.05_R_P, trim(DIRK_SCHEMES(n))//': step_error '// &
                 'decays at least at the embedded order + 1 over one step')
   endif
   if (vv_report()) then ! the tableau, for the stability figure
      write(ut, '(A16,I3)') trim(DIRK_SCHEMES(n)), bt%stages
      do i=1, bt%stages
         write(ut, '(*(ES26.17))') bt%a(i,:)
      enddo
      write(ut, '(*(ES26.17))') bt%b
   endif
enddo
if (vv_report()) close(u)
if (vv_report()) close(ut)
if (failures > 0) error stop 'selah_vv_dirk: failed'
print '(A)', 'selah_vv_dirk: ok'

contains
   pure function stability(bt, z) result(rz)
   !< R(z) = 1 + z b^T (I - z A)^-1 1 by forward substitution (A lower triangular).
   type(butcher_tableau), intent(in) :: bt  !< Tableau.
   real(R_P),             intent(in) :: z   !< Argument.
   real(R_P)                         :: rz  !< R(z).
   real(R_P)                         :: y(bt%stages) !< (I - z A)^-1 1.
   integer(I4P)                      :: ir  !< Row.

   do ir=1, bt%stages
      y(ir) = (1._R_P + z * sum(bt%a(ir,1:ir-1) * y(1:ir-1))) / (1._R_P - z * bt%a(ir,ir))
   enddo
   rz = 1._R_P + z * sum(bt%b * y)
   endfunction stability

   function one_step_error(scheme, dt) result(e)
   !< step_error's largest |dt sum (b - b_hat) K| (atol 1, rtol 0) of one step of the nonlinear problem from g(0),
   !< each implicit stage solved by newton_solver.
   character(*), intent(in) :: scheme  !< Scheme.
   real(R_P),    intent(in) :: dt      !< Step.
   real(R_P)                :: e       !< Estimate.
   type(stepper)            :: st      !< Stepper.
   type(newton_solver)      :: nw      !< Newton.
   type(box)                :: bx      !< Box.
   real(R_P), pointer       :: q(:,:,:,:,:) => null(), jac(:,:,:,:,:,:) => null() !< Solution, Jacobian (device).
   real(R_P), pointer       :: y(:,:,:,:,:), r(:,:,:,:,:), ex(:,:,:,:,:) !< Stage state, residual, E.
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
      if (st%stage_needs_residual(k)) then
         call residual(y, st%stage_time(k) * dt, 0._R_P, r)
      else
         ex => st%explicit_part()
         call nw%start
         do
            call residual(y, st%stage_time(k) * dt, 0._R_P, r)
            call jacobian(y, 0._R_P, jac)
            dmax = nw%update(bx, dt * st%stage_gamma(k), ex, r, y, jac=jac)
            if (nw%converged(dmax)) exit
         enddo
      endif
      call st%end_stage(k, bx, dt, q)
   enddo
   call st%step_error(bx, dt, q, 1._R_P, 0._R_P, e, esum, nc)
   call dev_free(q) ; call dev_free(jac)
   call st%destroy
   endfunction one_step_error

   function run(scheme, nsteps, newton, lambda) result(e)
   !< Largest |y - g| at t = 1 after nsteps steps: lambda = 0 the nonlinear problem, else Prothero–Robinson.
   character(*), intent(in) :: scheme  !< Scheme.
   integer(I4P), intent(in) :: nsteps  !< Steps.
   logical,      intent(in) :: newton  !< newton_solver (iterations=0), else the fixed-point stages.
   real(R_P),    intent(in) :: lambda  !< Prothero–Robinson's rate (0: the nonlinear problem).
   real(R_P)                :: e       !< Error.
   type(stepper)            :: st      !< Stepper.
   type(newton_solver)      :: nw      !< Newton.
   type(box)                :: bx      !< Box.
   real(R_P), pointer       :: q(:,:,:,:,:) => null(), jac(:,:,:,:,:,:) => null() !< Solution, Jacobian (device).
   real(R_P)                :: qh(1,M,1,1,1) !< Host copy.
   integer(I4P)             :: ierr    !< Status.
   real(R_P), pointer       :: y(:,:,:,:,:), r(:,:,:,:,:), ex(:,:,:,:,:) !< Stage state, residual, E.
   real(R_P)                :: dt, t, ts, dmax !< Step, time, stage time, Newton's correction.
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
         ts = t + st%stage_time(k) * dt
         if (st%stage_state_is_q(k)) then
            y => q
         else
            y => st%stage_state()
         endif
         r => st%rhs_register()
         if (st%stage_needs_residual(k)) then
            call residual(y, ts, lambda, r)
         else ! the caller solves U = E + gamma R(U) in place, from E
            ex => st%explicit_part()
            call nw%start
            do
               call residual(y, ts, lambda, r)
               call jacobian(y, lambda, jac)
               dmax = nw%update(bx, dt * st%stage_gamma(k), ex, r, y, jac=jac)
               if (nw%converged(dmax)) exit
            enddo
         endif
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

   pure function g(t, j) result(v)
   !< The exact solution in cell j.
   real(R_P),    intent(in) :: t !< Time.
   integer(I4P), intent(in) :: j !< Cell.
   real(R_P)                :: v !< g(t).

   v = 2._R_P + sin(t + 0.5_R_P + j / 8._R_P)
   endfunction g

   subroutine residual(y, t, lambda, r)
   !< R(y): -(y^2 - g^2) + g' (lambda = 0), or lambda (y - g) + g'.
   real(R_P), intent(in)    :: y(:,:,:,:,:) !< State.
   real(R_P), intent(in)    :: t            !< Time.
   real(R_P), intent(in)    :: lambda       !< Rate.
   real(R_P), intent(inout) :: r(:,:,:,:,:) !< Residual.
   integer(I4P)             :: j            !< Cell.
   real(R_P)                :: gj, dg       !< g and g'.

   !$acc parallel loop independent DEVICEVAR(y, r) private(gj, dg)
   !$omp OMPLOOP DEVICEPTR(y, r) private(gj, dg)
   do j=1, M
      gj = 2._R_P + sin(t + 0.5_R_P + j / 8._R_P) ; dg = cos(t + 0.5_R_P + j / 8._R_P)
      if (lambda == 0._R_P) then
         r(1,j,1,1,1) = -(y(1,j,1,1,1)**2 - gj**2) + dg
      else
         r(1,j,1,1,1) = lambda * (y(1,j,1,1,1) - gj) + dg
      endif
   enddo
   endsubroutine residual

   subroutine jacobian(y, lambda, jac)
   !< dR/dy per cell: -2y, or lambda.
   real(R_P), intent(in)    :: y(:,:,:,:,:)     !< State.
   real(R_P), intent(in)    :: lambda           !< Rate.
   real(R_P), intent(inout) :: jac(:,:,:,:,:,:) !< Jacobian.
   integer(I4P)             :: j                !< Cell.

   !$acc parallel loop independent DEVICEVAR(y, jac)
   !$omp OMPLOOP DEVICEPTR(y, jac)
   do j=1, M
      jac(1,j,1,1,1,1) = merge(-2._R_P * y(1,j,1,1,1), lambda, lambda == 0._R_P)
   enddo
   endsubroutine jacobian
endprogram selah_vv_dirk
