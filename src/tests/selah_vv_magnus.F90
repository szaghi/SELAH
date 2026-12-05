!< SELAH V&V: the commutator-free Magnus schemes (selah_magnus), their orders and their norm, on the host or the device.

#include "fundal.H"
program selah_vv_magnus
!< SELAH V&V: the commutator-free Magnus schemes (selah_magnus), their orders and their norm, on the host or the device.
!<
!< Two linear non-autonomous systems y' = A(t) y with skew-symmetric A, three cells each (a parameter per cell), run by
!< `magnus_stepper` with the dense action (one block per cell):
!<+ **a rotation with a time-dependent rate**: y in R^3, A = [w(t) x], w(t) = s (cos 2t, sin 2t, 1 + cos t / 2), whose
!<  axis turns, so A(t) and A(t') do not commute (a fixed axis would leave the quadrature as the only error);
!<+ **a driven two-level system** in real form: i psi' = H psi, H = (1/2) sigma_z + s cos(2t) sigma_x, psi = u + i v,
!<  y = (u, v) in R^4, A = [[0, H], [-H, 0]].
!<
!< The reference is feagin-108 (order 10) at 32 sub-steps per step. Checks (R8P):
!<+ **Orders.** The largest error over t in [0, 4] (at the step points, every cell) at N and 2N steps (N = 32 for
!<  order 4, 16 for orders 6 and 8: R8P's round-off stops them below 1e-13 at 64): the observed order within 0.15 of
!<  the scheme's for every scheme of the catalogue on both systems (the finer error above 1e-13).
!<+ **ADAM's CFM-4** (adam_cfm_object.F90, ba801226): each exponential a forward-Euler step, an explicit 4-stage
!<  Runge-Kutta with A = its s_coeffs and b = its e_coeffs: order 2.0 within 0.15 on the two-level system.
!<+ **The norm.** 1000 steps of h = 0.05: | ||y^n|| - ||y^0|| | <= 64 eps n at every step, both systems, every scheme;
!<  ADAM's CFM-4 and rk4 (the stepper's coefficients) drift by orders of magnitude more over the same run.
!< R4P: cf4-2's order on both systems within 0.3 (N = 8, 16), the norm within 64 eps per step.
use penf, only : I4P, R8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
use selah_vv_cases, only : vv_report, vv_open
implicit none
integer(I4P), parameter :: NCELL = 3_I4P, ROT = 1_I4P, TWO = 2_I4P
real(R_P),    parameter :: TEND = 4._R_P
real(R_P),    parameter :: SCALE(NCELL) = [1._R_P, 1.5_R_P, 0.7_R_P]

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
#if !defined _R_P_IS_R4P
call orders
call adam_cfm4
call norms
if (vv_report()) call report
#else
call orders_r4
call norms
#endif
if (failures > 0) error stop 'selah_vv_magnus: failed'
print '(A)', 'selah_vv_magnus: ok'

contains
   subroutine orders
   !< The observed orders of every scheme on both systems.
   integer(I4P)            :: s, prob, n
   real(R_P)               :: e1, e2, p
   type(magnus_scheme)     :: ms
   character(9)            :: label(2) = ['rotation ', 'two-level']

   print '(A)', '        scheme   system      N    err(N)   err(2N)  order'
   do s=1, size(MAGNUS_SCHEMES)
      ms = magnus(trim(MAGNUS_SCHEMES(s)))
      do prob=ROT, TWO
         n = merge(32_I4P, 16_I4P, ms%order == 4_I4P) ! the asymptotic range above R8P's round-off
         e1 = magnus_error(trim(MAGNUS_SCHEMES(s)), prob, n, TEND)
         e2 = magnus_error(trim(MAGNUS_SCHEMES(s)), prob, 2 * n, TEND)
         p = log(e1 / e2) / log(2._R_P)
         print '(A,A9,A,A9,I5,2ES10.2,F7.2)', '        ', trim(MAGNUS_SCHEMES(s)), ' ', label(prob), n, e1, e2, p
         call check(abs(p - ms%order) <= 0.15_R_P .and. e2 > 1.e-13_R_P, &
                    'Magnus: '//trim(MAGNUS_SCHEMES(s))//' on the '//trim(label(prob))//' at its order within 0.15')
      enddo
   enddo
   endsubroutine orders

   subroutine orders_r4
   !< R4P: cf4-2's order on both systems.
   integer(I4P) :: prob
   real(R_P)    :: e1, e2, p

   do prob=ROT, TWO
      e1 = magnus_error('cf4-2', prob, 8_I4P, TEND) ; e2 = magnus_error('cf4-2', prob, 16_I4P, TEND)
      p = log(e1 / e2) / log(2._R_P)
      print '(A,I2,2ES10.2,F7.2)', '        cf4-2 (R4P), system', prob, e1, e2, p
      call check(abs(p - 4._R_P) <= 0.3_R_P, 'Magnus: cf4-2 at order 4 within 0.3 (R4P)')
   enddo
   endsubroutine orders_r4

   subroutine adam_cfm4
   !< ADAM's CFM-4 on the two-level system: order 2.
   real(R_P) :: e1, e2, p

   e1 = adam_error(64_I4P, TEND) ; e2 = adam_error(128_I4P, TEND)
   p = log(e1 / e2) / log(2._R_P)
   print '(A,2ES10.2,F7.2)', '        ADAM CFM-4 two-level  64/128:', e1, e2, p
   call check(abs(p - 2._R_P) <= 0.15_R_P, "Magnus: ADAM's CFM-4 at order 2 within 0.15 (not a Magnus method)")
   endsubroutine adam_cfm4

   subroutine norms
   !< 1000 steps: the norm kept within 64 eps per step.
   integer(I4P), parameter :: NSTEP = 1000_I4P
   real(R_P),    parameter :: H = 0.05_R_P
   integer(I4P)            :: s, prob
   real(R_P)               :: drift, worst

   print '(A)', '        the norm over 1000 steps of 0.05: max | ||y^n|| - ||y^0|| | / (n eps)'
   do prob=ROT, TWO
      do s=1, size(MAGNUS_SCHEMES)
         drift = magnus_drift(trim(MAGNUS_SCHEMES(s)), prob, NSTEP, H, worst)
         print '(A,A9,A,I2,A,F8.2,A,ES10.2,A)', '        ', trim(MAGNUS_SCHEMES(s)), ' system', prob, ':', drift, &
               '  (largest |drift|', worst, ')'
         call check(drift <= 64._R_P, 'Magnus: '//trim(MAGNUS_SCHEMES(s))//' keeps the norm within 64 eps per step')
      enddo
#if !defined _R_P_IS_R4P
      drift = rk_drift(prob, NSTEP, H, .true., worst)
      print '(A,I2,A,ES10.2)', '        ADAM CFM-4  system', prob, ': largest |drift|', worst
      drift = rk_drift(prob, NSTEP, H, .false., worst)
      print '(A,I2,A,ES10.2)', '        rk4         system', prob, ': largest |drift|', worst
#endif
   enddo
   endsubroutine norms

   subroutine report
   !< The report mode: magnus-orders.dat (every scheme and ADAM's CFM-4, both systems, 8 to 256 steps over [0, 4]).
   integer(I4P), parameter :: NS(6) = [8_I4P, 16_I4P, 32_I4P, 64_I4P, 128_I4P, 256_I4P]
   integer                 :: u
   integer(I4P)            :: s, prob, i
   real(R_P)               :: e(6)

   call vv_open('magnus-orders.dat', u, 'scheme system(1 rotation, 2 two-level) then 6 x (steps largest-error), '// &
                'reference feagin-108 at 32 sub-steps, t in [0, 4]')
   do s=1, size(MAGNUS_SCHEMES)
      do prob=ROT, TWO
         do i=1, 6
            e(i) = magnus_error(trim(MAGNUS_SCHEMES(s)), prob, NS(i), TEND)
         enddo
         write(u, '(A10,I3,6(I6,ES14.6))') trim(MAGNUS_SCHEMES(s)), prob, (NS(i), e(i), i=1, 6)
      enddo
   enddo
   do i=1, 6
      e(i) = adam_error(NS(i), TEND)
   enddo
   write(u, '(A10,I3,6(I6,ES14.6))') 'adam-cfm4', TWO, (NS(i), e(i), i=1, 6)
   close(u)
   endsubroutine report

   ! ---- the systems

   pure function dim_of(prob) result(n)
   integer(I4P), intent(in) :: prob !< System.
   integer(I4P)             :: n    !< Dimension.

   n = merge(3_I4P, 4_I4P, prob == ROT)
   endfunction dim_of

   pure subroutine amat(prob, t, s, a)
   !< A(t) of system prob for the cell parameter s.
   integer(I4P), intent(in)  :: prob   !< System.
   real(R_P),    intent(in)  :: t, s   !< Time, cell parameter.
   real(R_P),    intent(out) :: a(:,:) !< A.
   real(R_P)                 :: w(3), hm(2,2)

   a = 0._R_P
   if (prob == ROT) then
      w = s * [cos(2._R_P * t), sin(2._R_P * t), 1._R_P + 0.5_R_P * cos(t)]
      a(1,2) = -w(3) ; a(1,3) = w(2) ; a(2,1) = w(3) ; a(2,3) = -w(1) ; a(3,1) = -w(2) ; a(3,2) = w(1)
   else
      hm(1,:) = [0.5_R_P, s * cos(2._R_P * t)] ; hm(2,:) = [s * cos(2._R_P * t), -0.5_R_P]
      a(1:2,3:4) = hm ; a(3:4,1:2) = -hm
   endif
   endsubroutine amat

   pure function y0_of(prob) result(y)
   integer(I4P), intent(in) :: prob !< System.
   real(R_P)                :: y(merge(3_I4P, 4_I4P, prob == ROT))

   if (prob == ROT) then
      y = [1._R_P, 0._R_P, 0._R_P]
   else
      y = [1._R_P, 0._R_P, 0._R_P, 0._R_P]
   endif
   endfunction y0_of

   ! ---- the reference: feagin-108 at 32 sub-steps per step

   subroutine reference_step(prob, s, t, h, y)
   !< y advanced from t by h, 32 sub-steps of feagin-108.
   integer(I4P), intent(in)    :: prob  !< System.
   real(R_P),    intent(in)    :: s, t, h !< Cell parameter, time, step.
   real(R_P),    intent(inout) :: y(:)  !< State.
   type(butcher_tableau), save :: bt
   logical, save               :: first = .true.

   if (first) then
      bt = butcher(SCHEME_FEAGIN_108) ; first = .false.
   endif
   call rk_steps(bt, prob, s, t, h, 32_I4P, y)
   endsubroutine reference_step

   subroutine rk_steps(bt, prob, s, t, h, m, y)
   !< m steps of h/m of the explicit tableau bt on y' = A(t) y.
   type(butcher_tableau), intent(in)    :: bt      !< Tableau.
   integer(I4P),          intent(in)    :: prob, m !< System, steps.
   real(R_P),             intent(in)    :: s, t, h !< Cell parameter, time, step.
   real(R_P),             intent(inout) :: y(:)    !< State.
   real(R_P)                            :: f(size(y), bt%stages), u(size(y)), a(size(y),size(y)), dt
   integer(I4P)                         :: n, i, j

   dt = h / m
   do n=0, m - 1
      do i=1, bt%stages
         u = y
         do j=1, i - 1
            if (bt%a(i,j) /= 0._R_P) u = u + dt * bt%a(i,j) * f(:,j)
         enddo
         call amat(prob, t + (n + bt%c(i)) * dt, s, a)
         f(:,i) = matmul(a, u)
      enddo
      do i=1, bt%stages
         y = y + dt * bt%b(i) * f(:,i)
      enddo
   enddo
   endsubroutine rk_steps

   ! ---- the runs

   function magnus_error(scheme, prob, nsteps, tend) result(emax)
   !< The largest error over the run, every cell, at the step points.
   character(*), intent(in) :: scheme       !< Scheme.
   integer(I4P), intent(in) :: prob, nsteps !< System, steps.
   real(R_P),    intent(in) :: tend         !< Final time.
   real(R_P)                :: emax         !< Largest error.
   real(R_P), allocatable   :: yr(:,:), hq(:,:,:,:,:)
   real(R_P)                :: h, t
   integer(I4P)             :: n, c
   type(magnus_stepper)     :: mg
   real(R_P), pointer       :: q(:,:,:,:,:)
   type(box)                :: bx

   call setup(scheme, prob, mg, bx, q, hq)
   allocate(yr(dim_of(prob), NCELL))
   do c=1, NCELL
      yr(:,c) = y0_of(prob)
   enddo
   h = tend / nsteps ; t = 0._R_P ; emax = 0._R_P
   do n=1, nsteps
      call magnus_step(mg, bx, prob, t, h, q)
      do c=1, NCELL
         call reference_step(prob, SCALE(c), t, h, yr(:,c))
      enddo
      t = n * h
      call dev_memcpy_from_device(dst=hq, src=q)
      do c=1, NCELL
         emax = max(emax, norm2(hq(:,c,1,1,1) - yr(:,c)))
      enddo
   enddo
   call mg%destroy ; call dev_free(q)
   endfunction magnus_error

   function magnus_drift(scheme, prob, nsteps, h, worst) result(drift)
   !< max_n | ||y^n|| - ||y^0|| | / (n eps), every cell; worst: the largest | ||y^n|| - ||y^0|| |.
   character(*), intent(in)  :: scheme       !< Scheme.
   integer(I4P), intent(in)  :: prob, nsteps !< System, steps.
   real(R_P),    intent(in)  :: h            !< Step.
   real(R_P),    intent(out) :: worst        !< Largest drift.
   real(R_P)                 :: drift        !< Largest drift per step, in eps.
   real(R_P), allocatable    :: hq(:,:,:,:,:)
   real(R_P)                 :: t, d
   integer(I4P)              :: n, c
   type(magnus_stepper)      :: mg
   real(R_P), pointer        :: q(:,:,:,:,:)
   type(box)                 :: bx

   call setup(scheme, prob, mg, bx, q, hq)
   t = 0._R_P ; drift = 0._R_P ; worst = 0._R_P
   do n=1, nsteps
      call magnus_step(mg, bx, prob, t, h, q)
      t = n * h
      call dev_memcpy_from_device(dst=hq, src=q)
      do c=1, NCELL
         d = abs(norm2(hq(:,c,1,1,1)) - 1._R_P)
         worst = max(worst, d) ; drift = max(drift, d / (n * epsilon(1._R_P)))
      enddo
   enddo
   call mg%destroy ; call dev_free(q)
   endfunction magnus_drift

   subroutine setup(scheme, prob, mg, bx, q, hq)
   !< The stepper (dense action), the box (V first: v, the cells along i) and the state y^0 in every cell.
   character(*),           intent(in)    :: scheme        !< Scheme.
   integer(I4P),           intent(in)    :: prob          !< System.
   type(magnus_stepper),   intent(inout) :: mg            !< Stepper.
   type(box),              intent(out)   :: bx            !< Box.
   real(R_P), pointer,     intent(inout) :: q(:,:,:,:,:)  !< State (device).
   real(R_P), allocatable, intent(out)   :: hq(:,:,:,:,:) !< Host copy.
   integer(I4P)                          :: nv, c, ierr

   nv = dim_of(prob)
   bx%layout = LAYOUT_V_FIRST ; bx%lb = 1_I4P ; bx%lo = 1_I4P ; bx%hi = [nv, NCELL, 1_I4P, 1_I4P, 1_I4P]
   call dev_alloc(fptr_dev=q, ubounds=bx%hi, lbounds=bx%lb, ierr=ierr)
   allocate(hq(nv,NCELL,1,1,1))
   do c=1, NCELL
      hq(:,c,1,1,1) = y0_of(prob)
   enddo
   call dev_memcpy_to_device(dst=q, src=hq)
   call mg%initialize(scheme, bx%lb, bx%hi, MAGNUS_DENSE, ncomp=nv)
   endsubroutine setup

   subroutine magnus_step(mg, bx, prob, t, h, q)
   !< One step: the blocks at each node, then the dense action.
   type(magnus_stepper), intent(inout) :: mg           !< Stepper.
   type(box),            intent(in)    :: bx           !< Box.
   integer(I4P),         intent(in)    :: prob         !< System.
   real(R_P),            intent(in)    :: t, h         !< Time, step.
   real(R_P), pointer,   intent(in)    :: q(:,:,:,:,:) !< State.
   real(R_P), pointer                  :: blk(:,:,:,:,:,:)
   real(R_P), allocatable              :: hb(:,:,:,:,:,:), a(:,:)
   integer(I4P)                        :: nv
   integer(I4P)                        :: c

   nv = dim_of(prob) ; allocate(hb(nv,NCELL,1,1,1,nv), a(nv,nv))
   call mg%begin_step(bx, h, q)
   do while (mg%request() /= MAGNUS_DONE)
      if (mg%request() == MAGNUS_NODE) then
         do c=1, NCELL
            call amat(prob, t + mg%node_time(mg%node()) * h, SCALE(c), a)
            hb(:,c,1,1,1,:) = a
         enddo
         blk => mg%block_register()
         call dev_memcpy_to_device(dst=blk, src=hb)
      endif
      call mg%advance(bx)
   enddo
   endsubroutine magnus_step

   ! ---- ADAM's CFM-4 and rk4, on the host

   function adam_tableau() result(bt)
   !< ADAM's CFM-4 as the Runge-Kutta it was: A = s_coeffs, b = e_coeffs (adam_cfm_object.F90, ba801226).
   type(butcher_tableau) :: bt
   real(R_P)             :: r3

   r3 = sqrt(3._R_P)
   bt%stages = 4_I4P ; bt%order = 2_I4P
   allocate(bt%a(4,4), bt%b(4), bt%c(4)) ; bt%a = 0._R_P
   bt%a(2,1) = 0.5_R_P - r3 / 6._R_P
   bt%a(3,1) = r3 / 3._R_P ; bt%a(3,2) = 0.5_R_P - r3 / 6._R_P
   bt%a(4,1) = 0.5_R_P - r3 / 6._R_P ; bt%a(4,2) = r3 / 3._R_P ; bt%a(4,3) = 0.5_R_P - r3 / 6._R_P
   bt%b = [(3._R_P - 2._R_P * r3) / 12._R_P, (3._R_P + 2._R_P * r3) / 12._R_P, &
           (3._R_P + 2._R_P * r3) / 12._R_P, (3._R_P - 2._R_P * r3) / 12._R_P]
   bt%c = sum(bt%a, dim=2)
   endfunction adam_tableau

   function adam_error(nsteps, tend) result(emax)
   !< ADAM's CFM-4 on the two-level system: the largest error over the run.
   integer(I4P), intent(in) :: nsteps !< Steps.
   real(R_P),    intent(in) :: tend   !< Final time.
   real(R_P)                :: emax   !< Largest error.
   type(butcher_tableau)    :: bt
   real(R_P)                :: y(4), yr(4), h, t
   integer(I4P)             :: n, c

   bt = adam_tableau() ; h = tend / nsteps ; emax = 0._R_P
   do c=1, NCELL
      y = y0_of(TWO) ; yr = y ; t = 0._R_P
      do n=1, nsteps
         call rk_steps(bt, TWO, SCALE(c), t, h, 1_I4P, y)
         call reference_step(TWO, SCALE(c), t, h, yr)
         t = n * h
         emax = max(emax, norm2(y - yr))
      enddo
   enddo
   endfunction adam_error

   function rk_drift(prob, nsteps, h, adam, worst) result(drift)
   !< ADAM's CFM-4 or rk4 on the host: max_n | ||y^n|| - 1 | / (n eps); worst: the largest drift.
   integer(I4P), intent(in)  :: prob, nsteps !< System, steps.
   real(R_P),    intent(in)  :: h            !< Step.
   logical,      intent(in)  :: adam         !< ADAM's CFM-4, else rk4.
   real(R_P),    intent(out) :: worst        !< Largest drift.
   real(R_P)                 :: drift        !< Per step, in eps.
   type(butcher_tableau)     :: bt
   real(R_P)                 :: y(merge(3_I4P, 4_I4P, prob == ROT)), t, d
   integer(I4P)              :: n, c

   if (adam) then
      bt = adam_tableau()
   else
      bt = butcher(SCHEME_RK4)
   endif
   drift = 0._R_P ; worst = 0._R_P
   do c=1, NCELL
      y = y0_of(prob) ; t = 0._R_P
      do n=1, nsteps
         call rk_steps(bt, prob, SCALE(c), t, h, 1_I4P, y)
         t = n * h
         d = abs(norm2(y) - 1._R_P) ; worst = max(worst, d) ; drift = max(drift, d / (n * epsilon(1._R_P)))
      enddo
   enddo
   endfunction rk_drift
endprogram selah_vv_magnus
