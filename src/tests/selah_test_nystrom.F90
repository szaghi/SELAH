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
!<+ **Stormer and Cowell** (6.2): every stormer-k and cowell-k, k = 1 .. 16, reproduces y'' = p''(t) for p of
!<  degree order + 1 within 64 eps of its size over 20 steps from the exact history (cowell's implicit stage exact:
!<  its force does not depend on y), and not p of the next degree (the order is exact); on the oscillator from the
!<  exact history, one period at N and 2N steps, the largest error over it (at 2 pi alone a phase error shows
!<  squared), the observed order within 0.2 of the scheme's for the orders up to
!<  8 (cowell's stage solved in closed form, y = E / (1 + gamma)); above, R8P's round-off leaves no asymptotic range.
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
call stormer_polynomials
call stormer_orders
call stormer_orders_growth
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

   subroutine stormer_polynomials
   !< y'' = p''(t), p(t) = sum_i t^i / (i + 1) of degree order + 1 (exact) and order + 2 (not), h = 1/16, 20 steps.
   integer(I4P)          :: k, kind, order, deg
   real(R_P)             :: err, pmax
   real(R_P), allocatable:: w(:)
   logical               :: ok, ok1
   character(16)         :: name

   ok = .true. ; ok1 = .true.
   do kind=1, 2
      do k=1, STORMER_MAX_STEPS
         name = merge('stormer-', 'cowell- ', kind == 1) ; name = trim(name)//trim(str(k))
         call stormer_weights(trim(name), w, order)
         do deg=order + 1, order + 2
            call stormer_poly(trim(name), deg, err, pmax)
            if (deg == order + 1 .and. err > 64._R_P * epsilon(1._R_P) * pmax) then
               ok = .false.
               print '(A,A,I3,ES10.2,A,ES10.2)', '        ', trim(name), deg, err, ' |p| up to', pmax
            endif
            if (deg == order + 2 .and. err <= 1.e3_R_P * epsilon(1._R_P) * pmax) ok1 = .false.
         enddo
      enddo
   enddo
   call check(ok, 'Stormer, Cowell k = 1 .. 16: polynomials of degree order + 1 exact (64 eps)')
   call check(ok1, 'Stormer, Cowell k = 1 .. 16: polynomials of the next degree not (the order is exact)')
   endsubroutine stormer_polynomials

   subroutine stormer_poly(name, deg, err, pmax)
   !< One run of y'' = p''(t) from the exact history.
   character(*), intent(in)  :: name
   integer(I4P), intent(in)  :: deg
   real(R_P),    intent(out) :: err, pmax
   real(R_P), parameter      :: H = 0.0625_R_P
   type(stormer_stepper)     :: ss
   type(box)                 :: bx
   real(R_P), pointer        :: q(:,:,:,:,:) => null(), lev(:,:,:,:,:), r(:,:,:,:,:), us(:,:,:,:,:)
   real(R_P)                 :: hq(1,1,1,1,1), t
   integer(I4P)              :: j, istep, kk, ierr

   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, 1_I4P, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   call dev_alloc(fptr_dev=q, ubounds=bx%hi, lbounds=bx%lb, ierr=ierr)
   call ss%initialize(name, lb=bx%lb, ub=bx%hi)
   lev => ss%history(0_I4P) ; hq = pval(deg, 0, -H) ; call dev_memcpy_to_device(dst=lev, src=hq)
   do j=1, ss%k - 1
      lev => ss%history(j) ; hq = pval(deg, 2, -j * H) ; call dev_memcpy_to_device(dst=lev, src=hq)
   enddo
   call ss%resume
   hq = pval(deg, 0, 0._R_P) ; call dev_memcpy_to_device(dst=q, src=hq)
   t = 0._R_P ; err = 0._R_P ; pmax = 0._R_P
   do istep=1, 20
      call ss%begin_step
      do kk=1, ss%stages()
         call ss%begin_stage(kk, bx, H, q)
         r => ss%rhs_register()
         hq = pval(deg, 2, t + merge(0._R_P, H, ss%stage_state_is_q(kk))) ; call dev_memcpy_to_device(dst=r, src=hq)
         call ss%end_stage(kk)
      enddo
      call ss%finish_step(bx, H, q)
      t = t + H
      call dev_memcpy_from_device(dst=hq, src=q)
      err = max(err, abs(hq(1,1,1,1,1) - pval(deg, 0, t))) ; pmax = max(pmax, abs(pval(deg, 0, t)))
   enddo
   call ss%destroy
   call dev_free(q)
   if (.false.) us => null()
   endsubroutine stormer_poly

   pure function pval(deg, d, t) result(v)
   !< The d-th derivative of p(t) = sum_{i=0..deg} t^i / (i + 1).
   integer(I4P), intent(in) :: deg
   integer,      intent(in) :: d
   real(R_P),    intent(in) :: t
   real(R_P)                :: v, f
   integer(I4P)             :: i, j

   v = 0._R_P
   do i=d, deg
      f = 1._R_P
      do j=i - d + 1, i
         f = f * j
      enddo
      v = v + f * t**(i - d) / (i + 1)
   enddo
   endfunction pval

   subroutine stormer_orders
   !< The oscillator y'' = -y from the exact history (cos t), one period at N and 2N steps: the observed order.
   integer(I4P)          :: k, kind, order, n
   real(R_P)             :: e1, e2, p
   real(R_P), allocatable:: w(:)
   logical               :: ok
   character(16)         :: name

   ok = .true.
   do kind=1, 2
      do k=1, STORMER_MAX_STEPS
         name = merge('stormer-', 'cowell- ', kind == 1) ; name = trim(name)//trim(str(k))
         call stormer_weights(trim(name), w, order)
         if (order > 8_I4P) cycle
         n = merge(400_I4P, merge(100_I4P, 50_I4P, order <= 6_I4P), order <= 3_I4P)
         e1 = stormer_oscillator(trim(name), n) ; e2 = stormer_oscillator(trim(name), 2 * n)
         p = log(e1 / e2) / log(2._R_P)
         print '(A,A10,A,I3,A,I4,A,2ES10.2,A,F6.2)', '        ', trim(name), ' order', order, ', N =', n, &
               ' and 2N:', e1, e2, '; observed', p
         ok = ok .and. abs(p - order) <= 0.2_R_P
      enddo
   enddo
   call check(ok, 'Stormer, Cowell: the observed order within 0.2 of the scheme''s (orders up to 8)')
   endsubroutine stormer_orders

   subroutine stormer_orders_growth
   !< y'' = y from the exact history (e^t), N = 2 .. 28 steps over [0, 1]: from the most refined three N whose errors
   !< all exceed 1e-11 (R8P's round-off, amplified by the larger weights, sits near 1e-13), the local orders of the two
   !< pairs extrapolated linearly in h to h = 0 (the observed order rises to p as p + a h: at order 9 the raw pairs
   !< read 8.6 to 8.8 until round-off). Every scheme of order <= 10, within 0.2; above, the steps at which the errors
   !< still exceed round-off are too coarse for the expansion, and the order is the polynomial exactness's.
   integer(I4P), parameter :: NN(16) = [2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14, 16, 20, 24, 28]
   integer(I4P)            :: kind, k, order, i, last
   real(R_P)               :: e(16), p1, p2, h1, h2, pe, worst
   real(R_P), allocatable  :: w(:)
   character(16)           :: name

   worst = 0._R_P
   do kind=1, 2
      do k=1, STORMER_MAX_STEPS
         name = merge('stormer-', 'cowell- ', kind == 1) ; name = trim(name)//trim(str(k))
         call stormer_weights(trim(name), w, order)
         if (order > 10_I4P) cycle
         do i=1, size(NN)
            e(i) = stormer_growth(trim(name), NN(i))
         enddo
         last = 0
         do i=1, size(NN) - 2
            if (all(e(i:i+2) > 1.e-11_R_P)) last = i
         enddo
         if (last == 0) then
            pe = 0._R_P
         else
            p1 = log(e(last) / e(last+1)) / log(real(NN(last+1), R_P) / NN(last))
            p2 = log(e(last+1) / e(last+2)) / log(real(NN(last+2), R_P) / NN(last+1))
            h1 = 2._R_P / (NN(last) + NN(last+1)) ; h2 = 2._R_P / (NN(last+1) + NN(last+2))
            pe = (h2 * p1 - h1 * p2) / (h2 - h1)
         endif
         print '(A,A10,A,I3,A,3I3,A,2F7.2,A,F7.3)', '        ', trim(name), ' order', order, ', y'''' = y, N =', &
               NN(last:last+2), ': local', p1, p2, '; extrapolated', pe
         worst = max(worst, abs(pe - order))
      enddo
   enddo
   call check(worst <= 0.2_R_P, 'Stormer, Cowell on y'''' = y: the extrapolated observed order within 0.2 (orders up to 10)')
   endsubroutine stormer_orders_growth

   function stormer_oscillator(name, n) result(err)
   !< One period of y'' = -y, y = cos t, in n steps from the exact history, the largest error over it; Cowell's
   !< stage in closed form.
   character(*), intent(in) :: name
   integer(I4P), intent(in) :: n
   real(R_P)                :: err
   type(stormer_stepper)    :: ss
   type(box)                :: bx
   real(R_P), pointer       :: q(:,:,:,:,:) => null(), lev(:,:,:,:,:), r(:,:,:,:,:), us(:,:,:,:,:), e(:,:,:,:,:)
   real(R_P)                :: hq(1,1,1,1,1), h, g
   integer(I4P)             :: j, istep, kk, ierr

   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, 1_I4P, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   call dev_alloc(fptr_dev=q, ubounds=bx%hi, lbounds=bx%lb, ierr=ierr)
   call ss%initialize(name, lb=bx%lb, ub=bx%hi)
   err = 0._R_P
   h = 2._R_P * PI / n
   lev => ss%history(0_I4P) ; hq = cos(-h) ; call dev_memcpy_to_device(dst=lev, src=hq)
   do j=1, ss%k - 1
      lev => ss%history(j) ; hq = -cos(-j * h) ; call dev_memcpy_to_device(dst=lev, src=hq)
   enddo
   call ss%resume
   hq = 1._R_P ; call dev_memcpy_to_device(dst=q, src=hq)
   do istep=1, n
      call ss%begin_step
      do kk=1, ss%stages()
         call ss%begin_stage(kk, bx, h, q)
         r => ss%rhs_register()
         if (ss%stage_state_is_q(kk)) then
            call minus(q, r)
         else                                          ! y = E + g (-y): y = E / (1 + g)
            us => ss%stage_state() ; e => ss%explicit_part() ; g = h * h * ss%stage_gamma(kk)
            call scale_to(e, 1._R_P / (1._R_P + g), us)
            call minus(us, r)
         endif
         call ss%end_stage(kk)
      enddo
      call ss%finish_step(bx, h, q)
      call dev_memcpy_from_device(dst=hq, src=q)          ! the largest error over the run: at t = 2 pi alone,
      err = max(err, abs(hq(1,1,1,1,1) - cos(istep * h))) ! where y' = 0, a phase error shows squared
   enddo
   call ss%destroy
   call dev_free(q)
   endfunction stormer_oscillator

   function stormer_growth(name, n) result(err)
   !< y'' = y, y = e^t, on [0, 1] in n steps from the exact history: the largest relative error. Cowell's stage in
   !< closed form.
   character(*), intent(in) :: name
   integer(I4P), intent(in) :: n
   real(R_P)                :: err
   type(stormer_stepper)    :: ss
   type(box)                :: bx
   real(R_P), pointer       :: q(:,:,:,:,:) => null(), lev(:,:,:,:,:), r(:,:,:,:,:), us(:,:,:,:,:), e(:,:,:,:,:)
   real(R_P)                :: hq(1,1,1,1,1), h, g
   integer(I4P)             :: j, istep, kk, ierr

   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, 1_I4P, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   call dev_alloc(fptr_dev=q, ubounds=bx%hi, lbounds=bx%lb, ierr=ierr)
   call ss%initialize(name, lb=bx%lb, ub=bx%hi)
   err = 0._R_P
   h = 1._R_P / n
   lev => ss%history(0_I4P) ; hq = exp(-h) ; call dev_memcpy_to_device(dst=lev, src=hq)
   do j=1, ss%k - 1
      lev => ss%history(j) ; hq = exp(-j * h) ; call dev_memcpy_to_device(dst=lev, src=hq)
   enddo
   call ss%resume
   hq = 1._R_P ; call dev_memcpy_to_device(dst=q, src=hq)
   do istep=1, n
      call ss%begin_step
      do kk=1, ss%stages()
         call ss%begin_stage(kk, bx, h, q)
         r => ss%rhs_register()
         if (ss%stage_state_is_q(kk)) then
            call scale_to(q, 1._R_P, r)
         else                                          ! y = E + g y: y = E / (1 - g)
            us => ss%stage_state() ; e => ss%explicit_part() ; g = h * h * ss%stage_gamma(kk)
            call scale_to(e, 1._R_P / (1._R_P - g), us)
            call scale_to(us, 1._R_P, r)
         endif
         call ss%end_stage(kk)
      enddo
      call ss%finish_step(bx, h, q)
      call dev_memcpy_from_device(dst=hq, src=q)
      err = max(err, abs(hq(1,1,1,1,1) / exp(istep * h) - 1._R_P))
   enddo
   call ss%destroy
   call dev_free(q)
   endfunction stormer_growth

   subroutine minus(y, f)
   !< f = -y, one cell.
   real(R_P), intent(in)    :: y(1:,1:,1:,1:,1:)
   real(R_P), intent(inout) :: f(1:,1:,1:,1:,1:)

   !$acc serial DEVICEVAR(y, f)
#if defined DEV_OMP
   !$omp target DEVICEPTR(y, f)
#endif
   f(1,1,1,1,1) = -y(1,1,1,1,1)
#if defined DEV_OMP
   !$omp end target
#endif
   !$acc end serial
   endsubroutine minus

   subroutine scale_to(x, a, y)
   !< y = a x, one cell.
   real(R_P), intent(in)    :: x(1:,1:,1:,1:,1:), a
   real(R_P), intent(inout) :: y(1:,1:,1:,1:,1:)

   !$acc serial DEVICEVAR(x, y)
#if defined DEV_OMP
   !$omp target DEVICEPTR(x, y)
#endif
   y(1,1,1,1,1) = a * x(1,1,1,1,1)
#if defined DEV_OMP
   !$omp end target
#endif
   !$acc end serial
   endsubroutine scale_to

   pure function str(i) result(c)
   !< An integer's digits.
   integer(I4P), intent(in) :: i
   character(8)             :: c

   write(c, '(I0)') i
   endfunction str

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
#if defined DEV_OMP
   !$omp target DEVICEPTR(y, f)
#endif
   if (kepler) then
      r3 = sqrt(y(1,1,1,1,1)**2 + y(2,1,1,1,1)**2)**3
      f(1,1,1,1,1) = -y(1,1,1,1,1) / r3 ; f(2,1,1,1,1) = -y(2,1,1,1,1) / r3
   else
      f(1,1,1,1,1) = -y(1,1,1,1,1) ; f(2,1,1,1,1) = -y(2,1,1,1,1)
   endif
#if defined DEV_OMP
   !$omp end target
#endif
   !$acc end serial
   endsubroutine force

   subroutine first_order(y, r)
   !< (q, p)' = (p, -q / |q|^3), one cell.
   real(R_P), intent(in)    :: y(1:,1:,1:,1:,1:)
   real(R_P), intent(inout) :: r(1:,1:,1:,1:,1:)
   real(R_P)                :: r3

   !$acc serial DEVICEVAR(y, r)
#if defined DEV_OMP
   !$omp target DEVICEPTR(y, r)
#endif
   r3 = sqrt(y(1,1,1,1,1)**2 + y(2,1,1,1,1)**2)**3
   r(1,1,1,1,1) = y(3,1,1,1,1) ; r(2,1,1,1,1) = y(4,1,1,1,1)
   r(3,1,1,1,1) = -y(1,1,1,1,1) / r3 ; r(4,1,1,1,1) = -y(2,1,1,1,1) / r3
#if defined DEV_OMP
   !$omp end target
#endif
   !$acc end serial
   endsubroutine first_order
endprogram selah_test_nystrom
