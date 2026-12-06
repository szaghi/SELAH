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
!< R4P: within 0.4, the order of the last refinement whose finer error is above 2e-5 (single precision's plateau); with
!< Newton, the pairs up to order 2 and one-sided (at least the order less 0.4): its solve to 2e-7 leaves a plateau
!< near 1e-6, so that the refinement measured is the coarsest, before the asymptotic range (ars-232 shows 2.43,
!< ars-443 2.36), as selah_vv_dirk's.
!< Report mode (SELAH_VV_DIR): imex-orders.dat.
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
real(R_P)               :: err(NREF, 2), slope(2), emin, tolp, ntol
integer(I4P)            :: n, i, ir, mode, p, u
type(butcher_tableau)   :: bt

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
if (R_P == R8P) then
   tolp = 0.1_R_P ; emin = 1.e-12_R_P ; ntol = 1.e-15_R_P
else
   tolp = 0.4_R_P ; emin = 2.e-5_R_P ; ntol = 2.e-7_R_P
endif
if (vv_report()) call vv_open('imex-orders.dat', u, 'scheme order then (steps error-newton error-fixed-point) x 6, '// &
                              'y'' = [-(y^2 - g^2)/5 + 3g''/4] + [-(y^3 - g^3)/45 + g''/4] on [0, 1]')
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
enddo
if (vv_report()) close(u)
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
