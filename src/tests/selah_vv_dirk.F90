!< SELAH verification: the observed orders of the diagonally implicit Runge–Kutta schemes (#13, step 2.1).

#include "fundal.H"
program selah_vv_dirk
!< SELAH verification: the observed orders of the diagonally implicit Runge–Kutta schemes (#13, step 2.1).
!<
!< Every scheme of DIRK_SCHEMES, through the stepper, on the nonlinear y' = -(y^2 - g^2) + g' per cell, g(t) =
!< 2 + sin(t + 1/2 + j/8) in cell j: the exact solution is g, whatever the step. Over [0, 1] with 8 to 256 steps:
!<+ **Solved by newton_solver** (iterations=0: the caller solves each implicit stage, NEWTON_BLOCK with the 1 x 1
!<  Jacobian -2y, to atol = rtol = 1e-13, R4P 2e-7; the derivative recovered, D2): the observed order of the last two
!<  refinements within 0.1 of the scheme's order (R4P: the last refinement whose finer error is above 1e-5, within
!<  0.4: R4P's rounding plateau, near 1e-6 over 256 steps, leaves the third-order schemes one coarse refinement).
!<+ **By fixed-point stages** (the default iterations, the scheme's order p): the same bound; the problem is not stiff,
!<  |dt a_ii 2y| <= 0.4.
!<+ **A stiff linear decay** u' = lambda (u - g) + g', lambda = -1e4 (Prothero–Robinson), with newton_solver: every
!<  L-stable scheme's error at 8 steps below 1e-3 where the explicit Runge–Kutta schemes are unstable (|lambda dt| =
!<  1250); its observed order is the business of step 2.3 (order reduction).
!< Report mode (SELAH_VV_DIR): dirk-orders.dat.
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
real(R_P)               :: err(NREF, 2), slope(2), lim, emin, tolp, est, ntol
integer(I4P)            :: n, i, ir, mode, p, u
type(butcher_tableau)   :: bt
logical                 :: lstable

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
if (R_P == R8P) then
   tolp = 0.1_R_P ; emin = 0._R_P ; ntol = 1.e-13_R_P
else
   tolp = 0.4_R_P ; emin = 1.e-5_R_P ; ntol = 2.e-7_R_P
endif
if (vv_report()) call vv_open('dirk-orders.dat', u, 'scheme order then (steps error-newton error-fixed-point) x 6, '// &
                              'y'' = -(y^2 - g^2) + g'' on [0, 1]')
do n=1, size(DIRK_SCHEMES)
   bt = butcher(trim(DIRK_SCHEMES(n)))
   p = bt%order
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
   ! a stiff decay: Prothero–Robinson at lambda = -1e4, 8 steps
   lstable = any(trim(DIRK_SCHEMES(n)) == ['backward-euler', 'alexander-2   ', 'alexander-3   '])
   if (lstable) then
      est = run(trim(DIRK_SCHEMES(n)), 8_I4P, .true., -1.e4_R_P)
      lim = 1.e-3_R_P
      print '(A,A16,A,ES10.2)', '  ', trim(DIRK_SCHEMES(n)), ': Prothero-Robinson, lambda dt = -1250, error', est
      call check(est <= lim, trim(DIRK_SCHEMES(n))//': L-stable, a stiff decay at lambda dt = -1250 within 1e-3')
   endif
enddo
if (vv_report()) close(u)
if (failures > 0) error stop 'selah_vv_dirk: failed'
print '(A)', 'selah_vv_dirk: ok'

contains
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
