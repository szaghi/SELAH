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
!<+ **The embedded estimates** (every pair with b_hat): step_error (atol 1, rtol 0) over one step from g(0) at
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
!<+ **Advection–diffusion** (#13, step 3.3): u_t + a u_x = mu u_xx, periodic on [0, 1), N = 512 cells, a = 1, mu = 2,
!<  first-order upwind transport explicit, the second-order central diffusion implicit, solved by newton_krylov with
!<  the caller's preconditioner (the exact periodic tridiagonal solve of I - gamma mu D2: GMRES in one iteration);
!<  u(0) = sin(2 pi x), t in [0, 0.05], 32 to 256 steps: advective CFL 0.8 to 0.1, diffusion numbers mu h/dx^2 = 819
!<  to 102, so that the explicit tableau alone (its real-axis bound below 3) is unstable on the diffusion (4 mu h/dx^2
!<  at least 409). Against the semi-discrete mode's exact solution, u_j = Im(e^(i k x_j) e^(lambda t)), lambda the
!<  upwind and central symbols: every pair's order on the last refinement whose finer relative error is above 1e-11,
!<  within 0.3 (R8P only).
!<+ **A stiff relaxation** (#13, step 3.3; Jin & Xin 1995): u_t + v_x = 0, v_t + u_x = -(v - b u)/eps, b = 1/2,
!<  periodic, N = 64, central differences explicit, the relaxation implicit (newton_solver, the 2 x 2 block per cell),
!<  u(0) = sin(2 pi x), v(0) = b u(0), t in [0, 1/2], 32 to 256 steps (h set by the transport alone, CFL 1 to 1/8),
!<  for the pairs whose explicit tableau is stable on the imaginary axis; against the semi-discrete exact solution of
!<  the 2 x 2 system per mode (the limit u_t + b u_x = 0's differs from it by eps (1 - b^2) k^2 t, 1.5e-5 at eps =
!<  1e-6, more than the errors measured). At eps = 1e-6 (h/eps up to 1.6e4): stable and convergent, at least first
!<  order; the error has Kennedy and Carpenter's form c1 h^p + c2 eps h^q, whose eps term dominates for some pairs
!<  (kc-ark-4 at order 2, pr-ssp3-433 near 1.5): reported. At eps = 1e-12, the relaxed limit: at least the pair's order,
!<  or 3, less 0.3 (the limit's order is the pair's on the reduced problem, measured, not predicted here: ars-232 shows
!<  3 above its order 2, kc-ark-4 4, cb-4 3 below its order 4) (R8P only). The order of every PDE case on the last refinement whose finer error is above 1e-10, the
!<  floor of the solves.
!< R4P: within 0.4, the order of the last refinement whose finer error is above 2e-5 (single precision's plateau); with
!< Newton, the pairs up to order 2 and one-sided (at least the order less 0.5): its solve to 2e-7 leaves a plateau
!< near 1e-6, so that the refinement measured is the coarsest, before the asymptotic range (ars-232 shows 2.43,
!< ars-443 2.36, cn-rkw3 1.56, which reaches 1.97 in R8P only at 256 steps), as selah_vv_dirk's.
!<+ **The low-storage form** (#13, 4.1): every pair of depth 2 or 3 in FORM_IMEX_LOW_STORAGE, with newton_solver: the
!<  observed order within 0.1 (R4P: as above).
!< Report mode (SELAH_VV_DIR): imex-orders.dat, imex-kaps.dat, imex-vdp.dat, imex-pde.dat.
use penf, only : I4P, R8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
use selah_vv_cases, only : vv_report, vv_open
use gideon, only : gideon_fd_face_ul1, gideon_fd_d1_c2, gideon_fd_d2_c2 ! the space operators of the PDE cases
implicit none
integer(I4P), parameter :: M = 8, NREF = 6
real(R_P),    parameter :: KAPPA = 0.2_R_P !< The explicit term's coupling.
real(R_P),    parameter :: MU = 0.2_R_P    !< The implicit term's coupling.
integer(I4P), parameter :: NS(NREF) = [8_I4P, 16_I4P, 32_I4P, 64_I4P, 128_I4P, 256_I4P]
real(R_P)               :: err(NREF, 2), slope(2), emin, tolp, ntol, ee(4), est, ek(NREF, 2), sk(2), ev(2, 2, 4), &
                           sv(2, 4), yref(2, 4), y2(2)
real(R_P),    parameter :: EPS_VDP(4) = [1._R_P, 1.e-2_R_P, 1.e-4_R_P, 1.e-6_R_P] !< Van der Pol's stiffness.
integer(I4P)            :: n, i, ir, mode, p, u, uk, uv, up, l, kexp(2)
integer(I4P), parameter :: NPDE(4) = [32_I4P, 64_I4P, 128_I4P, 256_I4P] !< Steps of the PDE runs.
real(R_P)               :: epde(4, 3), spde(3), bnd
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
   call vv_open('imex-pde.dat', up, 'scheme order then (steps error-advection-diffusion error-relaxation-1e-6 '// &
                'error-relaxation-1e-12) x 4, relative to the semi-discrete exact solutions; relaxation 0 where not run')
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
      call check(slope(1) >= p - 0.5_R_P, trim(IMEX_SCHEMES(n))//': observed order with newton_solver at least its '// &
                 'order, less 0.5 (R4P)')
   endif
   call check(abs(slope(2) - p) <= tolp, trim(IMEX_SCHEMES(n))//': observed order with fixed-point stages '// &
              'within tolerance of its order')
   if (vv_report()) write(u, '(A16,I3,6(I6,2ES14.6))') trim(IMEX_SCHEMES(n)), p, (NS(i), err(i,1), err(i,2), i=1, NREF)
   ! the low-storage form (#13, 4.1), a pair of depth 2 or 3: the same orders with newton_solver
   if (registers_needed(trim(IMEX_SCHEMES(n)), FORM_IMEX_LOW_STORAGE) > 0) then
      do i=1, NREF
         err(i,1) = run(trim(IMEX_SCHEMES(n)), NS(i), .true., FORM_IMEX_LOW_STORAGE)
      enddo
      ir = NREF - 1_I4P
      do while (ir > 1_I4P .and. err(ir+1,1) < emin)
         ir = ir - 1_I4P
      enddo
      slope(1) = log(err(ir,1) / err(ir+1,1)) / log(2._R_P)
      print '(A,A16,A,I2,A,6ES9.1,A,F6.2)', '  ', trim(IMEX_SCHEMES(n)), ' low-storage, registers', &
            registers_needed(trim(IMEX_SCHEMES(n)), FORM_IMEX_LOW_STORAGE), ': newton', err(:,1), ' order', slope(1)
      if (R_P == R8P .or. p <= 2_I4P) call check(merge(abs(slope(1) - p) <= tolp, slope(1) >= p - 0.5_R_P, R_P == R8P), &
                                                 trim(IMEX_SCHEMES(n))//': observed order in the low-storage form')
   endif
   if (R_P /= R8P) cycle ! the embedded estimates, Kaps' problem, Van der Pol and the PDE cases: R8P only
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
   ! advection-diffusion at diffusion numbers 819 .. 102; the stiff relaxation at eps = 1e-6
   do i=1, 4
      epde(i,1) = advection_diffusion(trim(IMEX_SCHEMES(n)), NPDE(i), bnd)
   enddo
   call check(4._R_P * 2._R_P * (0.05_R_P / NPDE(4)) * 512._R_P**2 > bnd, trim(IMEX_SCHEMES(n))//': the explicit '// &
              'tableau alone is unstable on the diffusion (4 mu h/dx^2 above its real-axis bound)')
   epde(:,2:3) = 0._R_P ; spde(2:3) = 0._R_P
   if (relaxation_stable(trim(IMEX_SCHEMES(n)))) then
      do i=1, 4
         epde(i,2) = relaxation(trim(IMEX_SCHEMES(n)), NPDE(i), 1.e-6_R_P)
         epde(i,3) = relaxation(trim(IMEX_SCHEMES(n)), NPDE(i), 1.e-12_R_P)
      enddo
   endif
   do l=1, 3 ! the last refinement whose finer error is above 1e-10 (the solves' floor: Newton-GMRES to 1e-12)
      ir = 3_I4P
      do while (ir > 1_I4P .and. epde(ir+1,l) < 1.e-10_R_P)
         ir = ir - 1_I4P
      enddo
      if (epde(ir+1,l) > 0._R_P) spde(l) = log(epde(ir,l) / epde(ir+1,l)) / log(2._R_P)
   enddo
   print '(A,A16,A,4ES9.1,A,F6.2)', '  ', trim(IMEX_SCHEMES(n)), ': advection-diffusion', epde(:,1), ' order', spde(1)
   call check(abs(spde(1) - p) <= 0.3_R_P, trim(IMEX_SCHEMES(n))//': advection-diffusion at diffusion numbers 819 '// &
              '.. 102, stable and at its order')
   if (relaxation_stable(trim(IMEX_SCHEMES(n)))) then
      print '(A,A16,A,4ES9.1,A,F6.2,A,4ES9.1,A,F6.2)', '  ', trim(IMEX_SCHEMES(n)), ': relaxation eps=1e-6', &
            epde(:,2), ' order', spde(2), '; eps=1e-12', epde(:,3), ' order', spde(3)
      call check(maxval(epde(:,2)) < 1.e-3_R_P .and. spde(2) >= 0.7_R_P, trim(IMEX_SCHEMES(n))//': the relaxation '// &
                 'at eps = 1e-6, h/eps up to 1.6e4: stable and convergent')
      call check(spde(3) >= min(p, 3_I4P) - 0.3_R_P, trim(IMEX_SCHEMES(n))//': the relaxation in its limit '// &
                 '(eps = 1e-12) converges at least at its order, or 3 (cb-4 shows 3, kc-ark-4 4)')
   endif
   if (vv_report()) write(up, '(A16,I3,4(I6,3ES14.6))') trim(IMEX_SCHEMES(n)), p, &
                          (NPDE(i), epde(i,1), epde(i,2), epde(i,3), i=1, 4)
enddo
if (vv_report()) then
   close(u) ; close(uk) ; close(uv) ; close(up)
endif
if (failures > 0) error stop 'selah_vv_imex: failed'
print '(A)', 'selah_vv_imex: ok'

contains
   function run(scheme, nsteps, newton, form) result(e)
   !< Largest |y - g| at t = 1 after nsteps steps (in the Butcher form, or the form given).
   character(*), intent(in) :: scheme  !< Scheme.
   integer(I4P), intent(in) :: nsteps  !< Steps.
   logical,      intent(in) :: newton  !< newton_solver (iterations=0), else the fixed-point stages.
   character(*), intent(in), optional :: form !< Storage form (default FORM_BUTCHER).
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
   character(FORM_NAME_LEN) :: fm       !< Storage form.

   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, M, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   call dev_alloc(fptr_dev=q, ubounds=[1_I4P, M, 1_I4P, 1_I4P, 1_I4P], lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], &
                  ierr=ierr)
   call dev_alloc(fptr_dev=jac, ubounds=[1_I4P, M, 1_I4P, 1_I4P, 1_I4P, 1_I4P], &
                  lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ierr=ierr)
   do j=1, M
      qh(1,j,1,1,1) = g(0._R_P, j)
   enddo
   call dev_memcpy_to_device(dst=q, src=qh)
   fm = FORM_BUTCHER ; if (present(form)) fm = form
   if (newton) then
      call st%initialize(scheme, trim(fm), lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=bx%hi, iterations=0_I4P)
      call nw%initialize(NEWTON_BLOCK, atol=ntol, rtol=ntol, max_iterations=50_I4P)
   else
      call st%initialize(scheme, trim(fm), lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=bx%hi)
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
#if defined DEV_OMP
   !$omp target DEVICEPTR(y, r)
#endif
   if (prob == 1_I4P) then
      r(1,1,1,1,1) = -2._R_P * y(1,1,1,1,1)
      r(2,1,1,1,1) = y(1,1,1,1,1) - y(2,1,1,1,1) - y(2,1,1,1,1)**2
   else
      r(1,1,1,1,1) = y(2,1,1,1,1)
      r(2,1,1,1,1) = 0._R_P
   endif
#if defined DEV_OMP
   !$omp end target
#endif
   !$acc end serial
   endsubroutine residual2_ex

   subroutine residual2_im(prob, eps, y, r)
   !< The eps^-1 terms: Kaps ((y2^2 - y1)/eps, 0); Van der Pol (0, ((1 - y1^2) y2 - y1)/eps).
   integer(I4P), intent(in)    :: prob         !< Problem.
   real(R_P),    intent(in)    :: eps          !< Stiffness.
   real(R_P),    intent(in)    :: y(:,:,:,:,:) !< State.
   real(R_P),    intent(inout) :: r(:,:,:,:,:) !< Residual.

   !$acc serial DEVICEVAR(y, r)
#if defined DEV_OMP
   !$omp target DEVICEPTR(y, r)
#endif
   if (prob == 1_I4P) then
      r(1,1,1,1,1) = (y(2,1,1,1,1)**2 - y(1,1,1,1,1)) / eps
      r(2,1,1,1,1) = 0._R_P
   else
      r(1,1,1,1,1) = 0._R_P
      r(2,1,1,1,1) = ((1._R_P - y(1,1,1,1,1)**2) * y(2,1,1,1,1) - y(1,1,1,1,1)) / eps
   endif
#if defined DEV_OMP
   !$omp end target
#endif
   !$acc end serial
   endsubroutine residual2_im

   subroutine jacobian2(prob, eps, y, jac)
   !< The 2 x 2 Jacobian of the eps^-1 terms, jac(v, cell, w) = dR^I_v/dy_w.
   integer(I4P), intent(in)    :: prob             !< Problem.
   real(R_P),    intent(in)    :: eps              !< Stiffness.
   real(R_P),    intent(in)    :: y(:,:,:,:,:)     !< State.
   real(R_P),    intent(inout) :: jac(:,:,:,:,:,:) !< Jacobian.

   !$acc serial DEVICEVAR(y, jac)
#if defined DEV_OMP
   !$omp target DEVICEPTR(y, jac)
#endif
   if (prob == 1_I4P) then
      jac(1,1,1,1,1,1) = -1._R_P / eps ; jac(1,1,1,1,1,2) = 2._R_P * y(2,1,1,1,1) / eps
      jac(2,1,1,1,1,1) = 0._R_P        ; jac(2,1,1,1,1,2) = 0._R_P
   else
      jac(1,1,1,1,1,1) = 0._R_P ; jac(1,1,1,1,1,2) = 0._R_P
      jac(2,1,1,1,1,1) = (-2._R_P * y(1,1,1,1,1) * y(2,1,1,1,1) - 1._R_P) / eps
      jac(2,1,1,1,1,2) = (1._R_P - y(1,1,1,1,1)**2) / eps
   endif
#if defined DEV_OMP
   !$omp end target
#endif
   !$acc end serial
   endsubroutine jacobian2

   function advection_diffusion(scheme, nsteps, bnd) result(e)
   !< u_t + a u_x = mu u_xx, periodic, N = 512, a = 1, mu = 2, upwind transport explicit, central diffusion implicit
   !< by newton_krylov preconditioned with the exact periodic tridiagonal solve; the largest error at t = 0.05 relative
   !< to the largest |u| of the semi-discrete mode's exact solution. bnd: the stepper's real-axis bound (the explicit
   !< tableau's). One ghost cell each side (in i, j, k: the box's), filled periodically before each residual.
   character(*), intent(in)  :: scheme  !< Scheme.
   integer(I4P), intent(in)  :: nsteps  !< Steps.
   real(R_P),    intent(out) :: bnd     !< Real-axis bound.
   real(R_P)                 :: e       !< Relative error.
   integer(I4P), parameter   :: NX = 512
   real(R_P),    parameter   :: A = 1._R_P, MUD = 2._R_P, TEND = 0.05_R_P
   type(stepper)             :: st      !< Stepper.
   type(newton_krylov)       :: nk      !< Newton-GMRES.
   type(box)                 :: bx      !< Box.
   real(R_P), pointer        :: q(:,:,:,:,:) => null(), y(:,:,:,:,:), r(:,:,:,:,:), ri(:,:,:,:,:) !< Fields.
   real(R_P), pointer        :: ys(:,:,:,:,:), rs(:,:,:,:,:), pin(:,:,:,:,:), pout(:,:,:,:,:) !< The solver's views.
   real(R_P)                 :: qh(1,0:NX+1,0:2,0:2,1), dx, dt, gam, pk, ex(NX) !< Host data.
   complex(R_P)              :: lam     !< The mode's semi-discrete symbol.
   integer(I4P)              :: k, s, ic, ierr !< Counters, status.

   dx = 1._R_P / NX ; dt = TEND / nsteps ; pk = 2._R_P * acos(-1._R_P)
   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, NX, 1_I4P, 1_I4P, 1_I4P, 1_I4P)
   call dev_alloc(fptr_dev=q, ubounds=[1_I4P, NX+1, 2_I4P, 2_I4P, 1_I4P], lbounds=[1_I4P, 0_I4P, 0_I4P, 0_I4P, 1_I4P], &
                  ierr=ierr)
   qh = 0._R_P
   do ic=1, NX
      qh(1,ic,1,1,1) = sin(pk * (ic - 0.5_R_P) * dx)
   enddo
   call dev_memcpy_to_device(dst=q, src=qh)
   call st%initialize(scheme, FORM_BUTCHER, lb=[1_I4P, 0_I4P, 0_I4P, 0_I4P, 1_I4P], ub=[1_I4P, NX+1, 2_I4P, 2_I4P, &
                      1_I4P], iterations=0_I4P)
   call nk%initialize(rtol=1.e-12_R_P, preconditioned=.true.)
   bnd = st%real_axis_bound()
   do s=1, nsteps
      call st%begin_step(bx, q)
      do k=1, st%stages()
         call st%begin_stage(k, bx, dt, q)
         y => st%stage_state() ; r => st%rhs_register() ; ri => st%rhs_implicit_register()
         if (st%stage_needs_residual(k)) then
            call diffusion(NX, MUD, dx, y, ri)
         else ! Newton-GMRES, preconditioned by the exact solve of the linear diffusion stage
            gam = dt * st%stage_gamma(k)
            call nk%start(gam, st%explicit_part(), y, ri)
            do while (nk%request() /= NK_DONE)
               select case(nk%request())
               case(NK_RESIDUAL)
                  ys => nk%state_view() ; rs => nk%residual_view()
                  call diffusion(NX, MUD, dx, ys, rs)
               case(NK_PRECONDITION)
                  pin => nk%precondition_in() ; pout => nk%precondition_out()
                  call periodic_solve(NX, gam * MUD / dx**2, pin, pout)
               endselect
               call nk%advance(bx)
            enddo
         endif
         if (st%stage_needs_explicit_residual(k)) call upwind(NX, A, dx, y, r)
         call st%end_stage(k, bx, dt, q)
      enddo
      call st%finish_step(bx, dt, q)
   enddo
   call dev_memcpy_from_device(dst=qh, src=q)
   lam = -A * (1._R_P - exp(cmplx(0._R_P, -pk * dx, R_P))) / dx - MUD * 4._R_P * sin(pk * dx / 2._R_P)**2 / dx**2
   do ic=1, NX
      ex(ic) = aimag(exp(cmplx(0._R_P, pk * (ic - 0.5_R_P) * dx, R_P)) * exp(lam * TEND))
   enddo
   e = maxval(abs(qh(1,1:NX,1,1,1) - ex)) / maxval(abs(ex))
   call dev_free(q)
   call st%destroy ; call nk%destroy
   endfunction advection_diffusion

   subroutine fill_ghosts(n, nv, y)
   !< The periodic boundary: the ghost cells in i copy the far interior cells (the test problem's boundary condition).
   !< The dummies of the PDE cases start at 1 (cell ic at index ic + 1, the j, k interior at 2). GIDEON's operators
   !< take their window through a private copy, w = [y(..ic-1..), ...]: nvfortran 26.9's OpenACC build, given the
   !< section y(1,ic-1:ic+1,2,2,1) of a deviceptr array as the actual argument of an acc routine, lost every write of
   !< the loop (each residual stayed zero, on the RTX 4070 and the A30).
   integer(I4P), intent(in)    :: n                   !< Cells.
   integer(I4P), intent(in)    :: nv                  !< Components.
   real(R_P),    intent(inout) :: y(:,:,:,:,:)        !< State.
   integer(I4P)                :: v                   !< Component.

   !$acc parallel loop independent DEVICEVAR(y)
   !$omp OMPLOOP DEVICEPTR(y)
   do v=1, nv
      y(v,1,2,2,1) = y(v,n+1,2,2,1)
      y(v,n+2,2,2,1) = y(v,2,2,2,1)
   enddo
   endsubroutine fill_ghosts

   subroutine upwind(n, a, dx, y, r)
   !< r = -a (f_{i+1/2} - f_{i-1/2}) / dx, the face values upwind (GIDEON's first-order left face, a > 0).
   integer(I4P), intent(in)    :: n                  !< Cells.
   real(R_P),    intent(in)    :: a, dx              !< Speed, grid step.
   real(R_P),    intent(inout) :: y(:,:,:,:,:)       !< State (its ghosts filled here).
   real(R_P),    intent(inout) :: r(:,:,:,:,:)       !< Residual.
   real(R_P)                   :: fp, fm, w(1)       !< Face values, the window.
   integer(I4P)                :: ic                 !< Cell.

   call fill_ghosts(n, 1_I4P, y)
   !$acc parallel loop independent DEVICEVAR(y, r) private(fp, fm, w)
   !$omp OMPLOOP DEVICEPTR(y, r) private(fp, fm, w)
   do ic=2, n+1
      w(1) = y(1,ic,2,2,1) ; call gideon_fd_face_ul1(w, fp)
      w(1) = y(1,ic-1,2,2,1) ; call gideon_fd_face_ul1(w, fm)
      r(1,ic,2,2,1) = -a * (fp - fm) / dx
   enddo
   endsubroutine upwind

   subroutine diffusion(n, mu, dx, y, r)
   !< r = mu u_xx, GIDEON's second-order centred second derivative.
   integer(I4P), intent(in)    :: n                  !< Cells.
   real(R_P),    intent(in)    :: mu, dx             !< Diffusivity, grid step.
   real(R_P),    intent(inout) :: y(:,:,:,:,:)       !< State (its ghosts filled here).
   real(R_P),    intent(inout) :: r(:,:,:,:,:)       !< Residual.
   real(R_P)                   :: d, w(3)            !< u_xx, the window.
   integer(I4P)                :: ic                 !< Cell.

   call fill_ghosts(n, 1_I4P, y)
   !$acc parallel loop independent DEVICEVAR(y, r) private(d, w)
   !$omp OMPLOOP DEVICEPTR(y, r) private(d, w)
   do ic=2, n+1
      w = [y(1,ic-1,2,2,1), y(1,ic,2,2,1), y(1,ic+1,2,2,1)]
      call gideon_fd_d2_c2(w, dx, d)
      r(1,ic,2,2,1) = mu * d
   enddo
   endsubroutine diffusion

   subroutine periodic_solve(n, c, v, z)
   !< z = M^-1 v, M = I - c D2 periodic ((1 + 2c) on the diagonal, -c off it and in the corners): the cyclic
   !< tridiagonal solve (Thomas with the Sherman-Morrison correction), on the host; the interior cells.
   integer(I4P),       intent(in) :: n            !< Cells.
   real(R_P),          intent(in) :: c            !< gamma mu / dx^2.
   real(R_P), pointer, intent(in) :: v(:,:,:,:,:) !< Argument (the solver's register).
   real(R_P), pointer, intent(in) :: z(:,:,:,:,:) !< Result (the solver's register).
   real(R_P)                      :: vh(1,0:n+1,0:2,0:2,1), x(n), u(n), w(n), bb(n), gm, fact, d !< Host work.

   call dev_memcpy_from_device(dst=vh, src=v)
   d = 1._R_P + 2._R_P * c
   gm = -d                     ! Numerical Recipes' cyclic: B = M with b_1 - gamma, b_n - alpha beta / gamma
   bb = d ; bb(1) = d - gm ; bb(n) = d - c * c / gm
   call thomas(bb, c, vh(1,1:n,1,1,1), x)
   u = 0._R_P ; u(1) = gm ; u(n) = -c
   call thomas(bb, c, u, w)
   fact = (x(1) - c * x(n) / gm) / (1._R_P + w(1) - c * w(n) / gm)
   vh(1,1:n,1,1,1) = x - fact * w
   call dev_memcpy_to_device(dst=z, src=vh)
   endsubroutine periodic_solve

   subroutine thomas(bb, c, rhs, sol)
   !< B sol = rhs, B tridiagonal (bb on the diagonal, -c off it): a linear solve, not a stencil.
   real(R_P), intent(in)  :: bb(:)            !< Diagonal.
   real(R_P), intent(in)  :: c                !< Minus the off-diagonal.
   real(R_P), intent(in)  :: rhs(:)           !< Right-hand side.
   real(R_P), intent(out) :: sol(:)           !< Solution.
   real(R_P)              :: bet, cp(size(bb)) !< Elimination.
   integer(I4P)           :: m                !< Row.

   bet = bb(1) ; sol(1) = rhs(1) / bet
   do m=2, size(bb)
      cp(m) = -c / bet
      bet = bb(m) + c * cp(m)
      sol(m) = (rhs(m) + c * sol(m-1)) / bet
   enddo
   do m=size(bb)-1, 1, -1
      sol(m) = sol(m) - cp(m+1) * sol(m+1)
   enddo
   endsubroutine thomas

   function relaxation_stable(scheme) result(yes)
   !< The pair's explicit tableau is stable on the imaginary axis up to 1.05: the central transport at CFL 1.
   character(*), intent(in) :: scheme !< Scheme.
   logical                  :: yes    !< Stable.
   type(stepper)            :: st     !< Stepper.

   call st%initialize(scheme, FORM_BUTCHER, lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=[2_I4P, 4_I4P, 1_I4P, 1_I4P, &
                      1_I4P], iterations=0_I4P)
   yes = st%imag_axis_bound() > 1.05_R_P
   call st%destroy
   endfunction relaxation_stable

   function relaxation(scheme, nsteps, epsr) result(e)
   !< u_t + v_x = 0, v_t + u_x = -(v - b u)/eps, eps = 1e-6, b = 1/2, periodic, N = 64, central differences explicit,
   !< the relaxation implicit (newton_solver, NEWTON_BLOCK 2 x 2); the largest error in u at t = 1/2 relative to the
   !< largest |u| of the semi-discrete mode's exact solution (the 2 x 2 system's exponential, not the limit's: the two
   !< differ by eps (1 - b^2) k^2 t, 1.5e-5).
   character(*), intent(in) :: scheme  !< Scheme.
   integer(I4P), intent(in) :: nsteps  !< Steps.
   real(R_P),    intent(in) :: epsr    !< Relaxation time.
   real(R_P)                :: e       !< Relative error.
   integer(I4P), parameter  :: NX = 64
   real(R_P),    parameter  :: B = 0.5_R_P, TEND = 0.5_R_P
   type(stepper)            :: st      !< Stepper.
   type(newton_solver)      :: nw      !< Newton.
   type(box)                :: bx      !< Box.
   real(R_P), pointer       :: q(:,:,:,:,:) => null(), jac(:,:,:,:,:,:) => null() !< Solution, Jacobian (device).
   real(R_P), pointer       :: y(:,:,:,:,:), r(:,:,:,:,:), ri(:,:,:,:,:), ex(:,:,:,:,:) !< State, residuals, E.
   real(R_P)                :: qh(2,0:NX+1,0:2,0:2,1), dx, dt, pk, sg, dmax, ue(NX) !< Host data.
   complex(R_P)             :: tau, sq, l1, l2, det, uu !< The mode's exponential.
   integer(I4P)             :: k, s, ic, ierr !< Counters, status.

   dx = 1._R_P / NX ; dt = TEND / nsteps ; pk = 2._R_P * acos(-1._R_P) ; sg = sin(pk * dx) / dx
   bx = box_interior(LAYOUT_V_FIRST, 2_I4P, NX, 1_I4P, 1_I4P, 1_I4P, 1_I4P)
   call dev_alloc(fptr_dev=q, ubounds=[2_I4P, NX+1, 2_I4P, 2_I4P, 1_I4P], lbounds=[1_I4P, 0_I4P, 0_I4P, 0_I4P, 1_I4P], &
                  ierr=ierr)
   call dev_alloc(fptr_dev=jac, ubounds=[2_I4P, NX+1, 2_I4P, 2_I4P, 1_I4P, 2_I4P], &
                  lbounds=[1_I4P, 0_I4P, 0_I4P, 0_I4P, 1_I4P, 1_I4P], ierr=ierr)
   qh = 0._R_P
   do ic=1, NX
      qh(1,ic,1,1,1) = sin(pk * (ic - 0.5_R_P) * dx) ; qh(2,ic,1,1,1) = B * qh(1,ic,1,1,1)
   enddo
   call dev_memcpy_to_device(dst=q, src=qh)
   call st%initialize(scheme, FORM_BUTCHER, lb=[1_I4P, 0_I4P, 0_I4P, 0_I4P, 1_I4P], ub=[2_I4P, NX+1, 2_I4P, 2_I4P, &
                      1_I4P], iterations=0_I4P)
   call nw%initialize(NEWTON_BLOCK, atol=1.e-14_R_P, rtol=1.e-14_R_P, max_iterations=50_I4P)
   call relax_jacobian(NX, epsr, B, jac)
   do s=1, nsteps
      call st%begin_step(bx, q)
      do k=1, st%stages()
         call st%begin_stage(k, bx, dt, q)
         y => st%stage_state() ; r => st%rhs_register() ; ri => st%rhs_implicit_register()
         if (st%stage_needs_residual(k)) then
            call relax_im(NX, epsr, B, y, ri)
         else
            ex => st%explicit_part()
            call nw%start
            do
               call relax_im(NX, epsr, B, y, ri)
               dmax = nw%update(bx, dt * st%stage_gamma(k), ex, ri, y, jac=jac)
               if (nw%converged(dmax)) exit
            enddo
         endif
         if (st%stage_needs_explicit_residual(k)) call relax_ex(NX, dx, y, r)
         call st%end_stage(k, bx, dt, q)
      enddo
      call st%finish_step(bx, dt, q)
   enddo
   call dev_memcpy_from_device(dst=qh, src=q)
   ! the mode e^(i k x) (U, V): (U, V)' = M (U, V), M = [[0, -i sg], [-i sg + b/eps, -1/eps]], (U, V)(0) = (1, b);
   ! eigenvalues l2 = tau - sq (the stiff one, no cancellation) and l1 = det / l2; M (1, b) = (-i sg b, -i sg)
   tau = cmplx(-0.5_R_P / epsr, 0._R_P, R_P)
   det = cmplx(sg**2, sg * B / epsr, R_P)
   sq = sqrt(tau**2 - det) ; if (real(sq) < 0._R_P) sq = -sq
   l2 = tau - sq ; l1 = det / l2
   uu = (exp(l1 * TEND) * (cmplx(0._R_P, -sg * B, R_P) - l2) - exp(l2 * TEND) * (cmplx(0._R_P, -sg * B, R_P) - l1)) / &
        (l1 - l2)
   do ic=1, NX
      ue(ic) = aimag(exp(cmplx(0._R_P, pk * (ic - 0.5_R_P) * dx, R_P)) * uu)
   enddo
   e = maxval(abs(qh(1,1:NX,1,1,1) - ue)) / maxval(abs(ue))
   call dev_free(q) ; call dev_free(jac)
   call st%destroy
   endfunction relaxation

   subroutine relax_ex(n, dx, y, r)
   !< The transport: r_u = -v_x, r_v = -u_x, GIDEON's second-order centred first derivative (cell ic at index ic + 1).
   integer(I4P), intent(in)    :: n                  !< Cells.
   real(R_P),    intent(in)    :: dx                 !< Grid step.
   real(R_P),    intent(inout) :: y(:,:,:,:,:)       !< State (its ghosts filled here).
   real(R_P),    intent(inout) :: r(:,:,:,:,:)       !< Residual.
   real(R_P)                   :: du, dv, w(3)       !< Derivatives, the window.
   integer(I4P)                :: ic                 !< Cell.

   call fill_ghosts(n, 2_I4P, y)
   !$acc parallel loop independent DEVICEVAR(y, r) private(du, dv, w)
   !$omp OMPLOOP DEVICEPTR(y, r) private(du, dv, w)
   do ic=2, n+1
      w = [y(1,ic-1,2,2,1), y(1,ic,2,2,1), y(1,ic+1,2,2,1)] ; call gideon_fd_d1_c2(w, dx, du)
      w = [y(2,ic-1,2,2,1), y(2,ic,2,2,1), y(2,ic+1,2,2,1)] ; call gideon_fd_d1_c2(w, dx, dv)
      r(1,ic,2,2,1) = -dv
      r(2,ic,2,2,1) = -du
   enddo
   endsubroutine relax_ex

   subroutine relax_im(n, eps, b, y, r)
   !< The relaxation: r_u = 0, r_v = -(v - b u)/eps.
   integer(I4P), intent(in)    :: n                  !< Cells.
   real(R_P),    intent(in)    :: eps, b             !< Relaxation time, equilibrium slope.
   real(R_P),    intent(in)    :: y(:,:,:,:,:)       !< State.
   real(R_P),    intent(inout) :: r(:,:,:,:,:)       !< Residual.
   integer(I4P)                :: ic                 !< Cell.

   !$acc parallel loop independent DEVICEVAR(y, r)
   !$omp OMPLOOP DEVICEPTR(y, r)
   do ic=2, n+1
      r(1,ic,2,2,1) = 0._R_P
      r(2,ic,2,2,1) = -(y(2,ic,2,2,1) - b * y(1,ic,2,2,1)) / eps
   enddo
   endsubroutine relax_im

   subroutine relax_jacobian(n, eps, b, jac)
   !< The relaxation's 2 x 2 Jacobian per cell, jac(v, cell, w) = dR^I_v/dy_w: constant.
   integer(I4P), intent(in)    :: n                  !< Cells.
   real(R_P),    intent(in)    :: eps, b             !< Relaxation time, equilibrium slope.
   real(R_P),    intent(inout) :: jac(:,:,:,:,:,:)   !< Jacobian.
   integer(I4P)                :: ic                 !< Cell.

   !$acc parallel loop independent DEVICEVAR(jac)
   !$omp OMPLOOP DEVICEPTR(jac)
   do ic=2, n+1
      jac(1,ic,2,2,1,1) = 0._R_P ; jac(1,ic,2,2,1,2) = 0._R_P
      jac(2,ic,2,2,1,1) = b / eps ; jac(2,ic,2,2,1,2) = -1._R_P / eps
   enddo
   endsubroutine relax_jacobian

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
