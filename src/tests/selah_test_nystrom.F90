!< SELAH test: the Nystrom form (selah_nystrom), Runge-Kutta-Nystrom schemes, on the host or the device.

#include "fundal.H"
program selah_test_nystrom
!< SELAH test: the Nystrom form (selah_nystrom), Runge-Kutta-Nystrom schemes, on the host or the device.
!<
!< Kepler's problem q'' = -q / |q|^3 (e = 0.5, period 2 pi, back to its start after one period) and the harmonic
!< oscillator q'' = -q, one period at N and 2N steps:
!<+ **Orders.** The observed order of the position and velocity error at t = 2 pi within 0.2 of the scheme's for rkn-4
!<  (Kepler 400/800 steps, the oscillator 50/100) and rkn-64 (200/400, 25/50); rkn-1210 reaches R8P's round-off at
!<  once (Kepler within 1e-12 in 50 steps, its order on the oscillator from 4 to 6 steps at least 11): its order 12
!<  is the 1667 conditions notes/nystrom-check.py verifies in 60 digits. R4P: rkn-4 on the oscillator.
!<+ **Fewer evaluations.** On Kepler, the force evaluations needed for an error of 1e-6 (log-log interpolated over
!<  N = 25 .. 800 steps): rkn-4 against rk4 and rkn-64 against butcher-6 applied to the first-order system
!<  (q, p)' = (p, f(q)) through the stepper: fewer for each Nystrom scheme.
!<+ **The embedded pair.** rkn-64's estimate, h^2 sum (bbar - bbar_hat) F and h sum (b - b_hat) F, falls as h^5 over
!<  one step (order 4 + 1, within 0.3).
use penf, only : I4P, I8P, R8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
implicit none
real(R_P), parameter :: PI = acos(-1._R_P), ECC = 0.5_R_P

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
#if !defined _R_P_IS_R4P
call orders
call evaluations
call embedded
#else
call orders_r4
#endif
if (failures > 0) error stop 'selah_test_nystrom: failed'
print '(A)', 'selah_test_nystrom: ok'

contains
   subroutine orders
   !< The observed orders at t = 2 pi, Kepler and the oscillator, at N and 2N steps.
   integer(I4P), parameter :: NK(3) = [400_I4P, 200_I4P, 0_I4P], NO(3) = [50_I4P, 25_I4P, 4_I4P]
   real(R_P)               :: e1, e2, p
   integer(I4P)            :: s
   logical                 :: ok
   type(nystrom_tableau)   :: ord
   character(10)           :: name

   ok = .true.
   do s=1, size(NYSTROM_SCHEMES)
      name = NYSTROM_SCHEMES(s) ; ord = nystrom(trim(name))
      if (NK(s) > 0_I4P) then
         e1 = rkn_error(trim(name), NK(s), .true.) ; e2 = rkn_error(trim(name), 2 * NK(s), .true.)
         p = log(e1 / e2) / log(2._R_P)
         print '(A,A9,A,I4,A,2ES10.2,A,F6.2)', '        ', trim(name), ' Kepler, N =', NK(s), ' and 2N:', e1, e2, &
               '; order', p
         ok = ok .and. abs(p - ord%order) <= 0.2_R_P
      endif
      if (s < 3_I4P) then
         e1 = rkn_error(trim(name), NO(s), .false.) ; e2 = rkn_error(trim(name), 2 * NO(s), .false.)
         p = log(e1 / e2) / log(2._R_P)
         ok = ok .and. abs(p - ord%order) <= 0.2_R_P
      else                                             ! 12: 4 and 6 steps, the last above round-off
         e1 = rkn_error(trim(name), 4_I4P, .false.) ; e2 = rkn_error(trim(name), 6_I4P, .false.)
         p = log(e1 / e2) / log(1.5_R_P)
         ok = ok .and. p >= 11._R_P
         print '(A,ES10.2,A)', '          rkn-1210 Kepler, N = 50:', rkn_error(trim(name), 50_I4P, .true.), &
               ' (R8P round-off from there: no asymptotic range; the order is the 1667 conditions of notes/)'
      endif
      print '(A,A9,A,I4,A,2ES10.2,A,F6.2)', '        ', trim(name), ' oscillator, N =', merge(NO(s), 4_I4P, s < 3), &
            ' and the next:', e1, e2, '; order', p
   enddo
   call check(ok, 'Nystrom: rkn-4 and rkn-64 at their orders within 0.2 (Kepler, oscillator); rkn-1210 >= 11')
   call check(rkn_error('rkn-1210', 50_I4P, .true.) <= 1.e-12_R_P, 'rkn-1210: Kepler within 1e-12 in 50 steps')
   endsubroutine orders

   subroutine orders_r4
   !< R4P: rkn-4 on the oscillator only (the others' errors reach R4P's round-off at once).
   real(R_P) :: e1, e2, p

   e1 = rkn_error('rkn-4', 10_I4P, .false.) ; e2 = rkn_error('rkn-4', 20_I4P, .false.)
   p = log(e1 / e2) / log(2._R_P)
   print '(A,F6.2)', '        rkn-4 oscillator, N = 10 and 20: order', p
   call check(abs(p - 4._R_P) <= 0.2_R_P, 'Nystrom: rkn-4 at order 4 within 0.2 (R4P)')
   endsubroutine orders_r4

   subroutine evaluations
   !< Kepler: the force evaluations for an error of 1e-6, the Nystrom scheme against the first-order one.
   integer(I4P), parameter :: NN(6) = [25_I4P, 50_I4P, 100_I4P, 200_I4P, 400_I4P, 800_I4P]
   real(R_P)               :: er(6), ef(6), ev(2,2)
   integer(I4P)            :: k, pair
   character(10)           :: rkn(2), rk(2)
   type(nystrom_tableau)   :: nt
   type(butcher_tableau)   :: bt

   rkn = [character(10) :: 'rkn-4', 'rkn-64'] ; rk = [character(10) :: SCHEME_RK4, 'butcher-6']
   do pair=1, 2
      do k=1, size(NN)
         er(k) = rkn_error(trim(rkn(pair)), NN(k), .true.)
         ef(k) = rk_error(trim(rk(pair)), NN(k))
      enddo
      nt = nystrom(trim(rkn(pair))) ; bt = butcher(trim(rk(pair)))
      ev(1,pair) = nt%s * steps_for(NN, er, 1.e-6_R_P)
      ev(2,pair) = bt%stages * steps_for(NN, ef, 1.e-6_R_P)
      print '(A,A9,A,F8.0,A,A10,A,F8.0)', '        Kepler, error 1e-6: ', trim(rkn(pair)), ' evaluations', &
            ev(1,pair), ', ', trim(rk(pair)), ' evaluations', ev(2,pair)
   enddo
   call check(all(ev(1,:) < ev(2,:)), 'Nystrom: fewer evaluations than the first-order scheme of its order at 1e-6')
   endsubroutine evaluations

   pure function steps_for(nn, e, target) result(n)
   !< The step count for an error target, log-log interpolated between the bracketing runs.
   integer(I4P), intent(in) :: nn(:)
   real(R_P),    intent(in) :: e(:), target
   real(R_P)                :: n
   integer(I4P)             :: j

   n = huge(1._R_P)
   do j=1, size(e) - 1
      if (e(j) >= target .and. e(j+1) <= target) then
         n = nn(j) * exp(log(real(nn(j+1), R_P) / nn(j)) * log(e(j) / target) / log(e(j) / e(j+1)))
         return
      endif
   enddo
   endfunction steps_for

   subroutine embedded
   !< rkn-64's error estimate over one step from Kepler's pericentre: as h^5.
   real(R_P) :: e(2), p
   integer   :: k

   do k=1, 2
      e(k) = one_step_estimate(0.02_R_P / k)
   enddo
   p = log(e(1) / e(2)) / log(2._R_P)
   print '(A,2ES10.2,A,F6.2)', '        rkn-64 estimate, h = 0.02 and 0.01:', e, '; order', p
   call check(abs(p - 5._R_P) <= 0.3_R_P, 'rkn-64: the embedded estimate falls as h^5 (within 0.3)')
   endsubroutine embedded

   function one_step_estimate(h) result(est)
   !< emax of rkn-64's step_error (atol 1, rtol 0) over one step of Kepler from its pericentre.
   real(R_P), intent(in)  :: h
   real(R_P)              :: est
   type(nystrom_stepper)  :: ns
   type(box)              :: bx
   real(R_P), pointer     :: q(:,:,:,:,:) => null(), p(:,:,:,:,:) => null(), y(:,:,:,:,:), f(:,:,:,:,:)
   real(R_P)              :: hq(2,1,1,1,1), esum
   integer(I8P)           :: ncells
   integer(I4P)           :: k, ierr

   bx = box_interior(LAYOUT_V_FIRST, 2_I4P, 1_I4P, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   call dev_alloc(fptr_dev=q, ubounds=bx%hi, lbounds=bx%lb, ierr=ierr)
   call dev_alloc(fptr_dev=p, ubounds=bx%hi, lbounds=bx%lb, ierr=ierr)
   hq(:,1,1,1,1) = [1._R_P - ECC, 0._R_P] ; call dev_memcpy_to_device(dst=q, src=hq)
   hq(:,1,1,1,1) = [0._R_P, sqrt((1._R_P + ECC) / (1._R_P - ECC))] ; call dev_memcpy_to_device(dst=p, src=hq)
   call ns%initialize('rkn-64', lb=bx%lb, ub=bx%hi)
   call ns%begin_step
   do k=1, ns%stages()
      call ns%begin_stage(k, bx, h, q, p)
      y => ns%stage_state() ; f => ns%rhs_register()
      call force(.true., y, f)
      call ns%end_stage(k)
   enddo
   call ns%step_error(bx, h, q, p, 1._R_P, 0._R_P, est, esum, ncells)
   call ns%destroy
   call dev_free(q) ; call dev_free(p)
   endfunction one_step_estimate

   function rkn_error(name, n, kepler) result(err)
   !< One period of Kepler (or the oscillator) by the Nystrom scheme in n steps: the largest error of q and p.
   character(*), intent(in) :: name
   integer(I4P), intent(in) :: n
   logical,      intent(in) :: kepler
   real(R_P)                :: err
   type(nystrom_stepper)    :: ns
   type(box)                :: bx
   real(R_P), pointer       :: q(:,:,:,:,:) => null(), p(:,:,:,:,:) => null(), y(:,:,:,:,:), f(:,:,:,:,:)
   real(R_P)                :: hq(2,1,1,1,1), hp(2,1,1,1,1), q0(2), p0(2), h
   integer(I4P)             :: istep, k, ierr

   bx = box_interior(LAYOUT_V_FIRST, 2_I4P, 1_I4P, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   call dev_alloc(fptr_dev=q, ubounds=bx%hi, lbounds=bx%lb, ierr=ierr)
   call dev_alloc(fptr_dev=p, ubounds=bx%hi, lbounds=bx%lb, ierr=ierr)
   if (kepler) then
      q0 = [1._R_P - ECC, 0._R_P] ; p0 = [0._R_P, sqrt((1._R_P + ECC) / (1._R_P - ECC))]
   else
      q0 = [1._R_P, 0._R_P] ; p0 = [0._R_P, 1._R_P]
   endif
   hq(:,1,1,1,1) = q0 ; hp(:,1,1,1,1) = p0
   call dev_memcpy_to_device(dst=q, src=hq) ; call dev_memcpy_to_device(dst=p, src=hp)
   call ns%initialize(name, lb=bx%lb, ub=bx%hi)
   h = 2._R_P * PI / n
   do istep=1, n
      call ns%begin_step
      do k=1, ns%stages()
         call ns%begin_stage(k, bx, h, q, p)
         y => ns%stage_state() ; f => ns%rhs_register()
         call force(kepler, y, f)
         call ns%end_stage(k)
      enddo
      call ns%finish_step(bx, h, q, p)
   enddo
   call dev_memcpy_from_device(dst=hq, src=q) ; call dev_memcpy_from_device(dst=hp, src=p)
   err = max(maxval(abs(hq(:,1,1,1,1) - q0)), maxval(abs(hp(:,1,1,1,1) - p0)))
   call ns%destroy
   call dev_free(q) ; call dev_free(p)
   endfunction rkn_error

   function rk_error(name, n) result(err)
   !< One period of Kepler by a first-order scheme on (q, p)' = (p, f(q)) through the stepper, n steps.
   character(*), intent(in) :: name
   integer(I4P), intent(in) :: n
   real(R_P)                :: err
   type(stepper)            :: st
   type(box)                :: bx
   real(R_P), pointer       :: u(:,:,:,:,:) => null(), y(:,:,:,:,:), r(:,:,:,:,:)
   real(R_P)                :: hu(4,1,1,1,1), u0(4), h
   integer(I4P)             :: istep, k, ierr

   bx = box_interior(LAYOUT_V_FIRST, 4_I4P, 1_I4P, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   call dev_alloc(fptr_dev=u, ubounds=bx%hi, lbounds=bx%lb, ierr=ierr)
   u0 = [1._R_P - ECC, 0._R_P, 0._R_P, sqrt((1._R_P + ECC) / (1._R_P - ECC))]
   hu(:,1,1,1,1) = u0 ; call dev_memcpy_to_device(dst=u, src=hu)
   call st%initialize(name, FORM_BUTCHER, lb=bx%lb, ub=bx%hi)
   h = 2._R_P * PI / n
   do istep=1, n
      call st%begin_step(bx, u)
      do k=1, st%stages()
         call st%begin_stage(k, bx, h, u)
         y => st%stage_state() ; r => st%rhs_register()
         call first_order(y, r)
         call st%end_stage(k, bx, h, u)
      enddo
      call st%finish_step(bx, h, u)
   enddo
   call dev_memcpy_from_device(dst=hu, src=u)
   err = maxval(abs(hu(:,1,1,1,1) - u0))
   call st%destroy
   call dev_free(u)
   endfunction rk_error

   subroutine force(kepler, y, f)
   !< f = -y / |y|^3 (Kepler) or -y (the oscillator), one cell.
   logical,   intent(in)    :: kepler
   real(R_P), intent(in)    :: y(1:,1:,1:,1:,1:)
   real(R_P), intent(inout) :: f(1:,1:,1:,1:,1:)
   real(R_P)                :: r3

   !$acc serial DEVICEVAR(y, f)
   if (kepler) then
      r3 = sqrt(y(1,1,1,1,1)**2 + y(2,1,1,1,1)**2)**3
      f(1,1,1,1,1) = -y(1,1,1,1,1) / r3 ; f(2,1,1,1,1) = -y(2,1,1,1,1) / r3
   else
      f(1,1,1,1,1) = -y(1,1,1,1,1) ; f(2,1,1,1,1) = -y(2,1,1,1,1)
   endif
   !$acc end serial
   endsubroutine force

   subroutine first_order(y, r)
   !< (q, p)' = (p, -q / |q|^3), one cell.
   real(R_P), intent(in)    :: y(1:,1:,1:,1:,1:)
   real(R_P), intent(inout) :: r(1:,1:,1:,1:,1:)
   real(R_P)                :: r3

   !$acc serial DEVICEVAR(y, r)
   r3 = sqrt(y(1,1,1,1,1)**2 + y(2,1,1,1,1)**2)**3
   r(1,1,1,1,1) = y(3,1,1,1,1) ; r(2,1,1,1,1) = y(4,1,1,1,1)
   r(3,1,1,1,1) = -y(1,1,1,1,1) / r3 ; r(4,1,1,1,1) = -y(2,1,1,1,1) / r3
   !$acc end serial
   endsubroutine first_order
endprogram selah_test_nystrom
