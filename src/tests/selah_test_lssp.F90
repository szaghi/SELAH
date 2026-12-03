!< SELAH test: the linear-SSP Runge–Kutta family (lssp-<s>, lssp-<s>-1), every stage count, on the host or the device.

#include "fundal.H"
program selah_test_lssp
!< SELAH test: the linear-SSP Runge–Kutta family (lssp-<s>, lssp-<s>-1), every stage count, on the host or the device.
!<
!< FOODIE's linear-SSP schemes (#10, step 1.4), s = 2 .. LSSP_MAX_STAGES, both variants:
!<+ **The stability polynomial.** R(z) of butcher(lssp_name(s, ...)) agrees with the Taylor polynomial of e^z through
!<  degree p (p = s, or s - 1) within 64 eps relative, and misses degree p + 1 by more than 1e-6 relative: FOODIE's
!<  default-integer factorial made order_s inconsistent from 13 stages (its defect F2).
!<+ **The SSP coefficient.** 1 (Euler steps of dt) or 2 (of dt/2), every weight alpha being non-negative.
!<+ **The two forms agree.** Ten steps of y' = lambda y (lambda = -1, -1/2, -1/4, -1/8: a linear autonomous system, the
!<  family's domain) in FORM_LINEAR_SSP_2R and in FORM_BUTCHER agree within 1e-14 relative (R4P: 1e-5), their sums in
!<  different orders; every stage time is c_k = theta (k - 1).
!<+ **The observed order** on the same problem, s <= 6, is within 0.15 of p (R8P).
!<+ **Names and registers.** lssp_name and the parser round-trip; out-of-range names are no scheme; the
!<  two-register form needs 2 registers, the Butcher form s + 1.
use penf, only : I4P, R8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_schemes, only : lssp_stages, lssp_order_s, lssp_alpha
use selah_test_tools, only : check, failures, observed_orders
implicit none
integer(I4P), parameter :: M = 4
real(R_P),    parameter :: LAMBDA(M) = [-1._R_P, -0.5_R_P, -0.25_R_P, -0.125_R_P]
integer(I4P) :: s, v
logical      :: order_s
logical      :: poly_ok(2), next_ok(2), ssp_ok(2)

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
poly_ok = .true. ; next_ok = .true. ; ssp_ok = .true.
do v=1, 2
   order_s = v == 1
   do s=2, LSSP_MAX_STAGES
      call polynomial(s, order_s, poly_ok(v), next_ok(v), ssp_ok(v))
      call forms(s, order_s)
   enddo
   call check(poly_ok(v), merge('lssp-<s>  ', 'lssp-<s>-1', order_s)//': R(z) is the Taylor polynomial of exp to the order, '//&
              'every s')
   call check(next_ok(v), merge('lssp-<s>  ', 'lssp-<s>-1', order_s)//': and misses the next degree, every s')
   call check(ssp_ok(v), merge('lssp-<s>  ', 'lssp-<s>-1', order_s)//': SSP coefficient 1 (dt) or 2 (dt/2), every s')
enddo
call names
#if !defined _R_P_IS_R4P
do s=2, 6
   call order(s, .true.) ; call order(s, .false.)
enddo
#endif

if (failures > 0) error stop 'selah_test_lssp: failed'
print '(A)', 'selah_test_lssp: ok'

contains
   subroutine polynomial(s, order_s, poly_ok, next_ok, ssp_ok)
   !< R's coefficients against 1/j! to the order and at the next degree; the SSP coefficient.
   integer(I4P), intent(in)    :: s
   logical,      intent(in)    :: order_s
   logical,      intent(inout) :: poly_ok, next_ok, ssp_ok
   type(butcher_tableau)       :: bt
   real(R_P), allocatable      :: g(:)
   real(R_P)                   :: fact, worst
   integer(I4P)                :: j, p

   bt = butcher(lssp_name(s, order_s))
   p = merge(s, s - 1_I4P, order_s)
   allocate(g(0:bt%stages)) ! allocated first: an assignment to an unallocated g would rebase it to 1
   g = stability_polynomial(bt)
   fact = 1._R_P
   worst = 0._R_P
   do j=0, p
      if (j > 0) fact = fact * j
      worst = max(worst, abs(g(j) * fact - 1._R_P))
   enddo
   print '(A,ES10.2)', '        '//lssp_name(s, order_s)//' largest relative deviation of R from exp, to the order:', worst
   poly_ok = poly_ok .and. worst <= 64._R_P * epsilon(1._R_P)
   if (p + 1 <= s) next_ok = next_ok .and. abs(g(p+1) * fact * (p + 1) - 1._R_P) > 1.e-6_R_P
   ssp_ok = ssp_ok .and. bt%order == p .and. abs(bt%ssp_coefficient - merge(1._R_P, 2._R_P, order_s)) <= &
            4._R_P * epsilon(1._R_P) .and. all(lssp_alpha(s, order_s) >= 0._R_P)
   endsubroutine polynomial

   function run(name, form, n) result(h)
   !< n steps of y' = lambda y, y(0) = 1, to t = 1, in the given form; the cells at t = 1.
   character(*), intent(in) :: name, form
   integer(I4P), intent(in) :: n
   real(R_P)                :: h(M)
   type(stepper)            :: st
   type(box)                :: bx
   real(R_P), pointer       :: u(:)=>null(), us(:), r(:)
   real(R_P)                :: dt
   integer(I4P)             :: step, k, ierr

   h = 1._R_P
   call dev_alloc(fptr_dev=u, ubounds=[M], lbounds=[1_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=u, src=h)
   bx = box_interior(lb=[1_I4P], ub=[M], ngc=0_I4P, components=.false.)
   call st%initialize(name, form, lb=[1_I4P], ub=[M], components=.false.)
   dt = 1._R_P / n
   do step=1, n
      call st%begin_step(bx, u)
      do k=1, st%stages()
         call st%begin_stage(k, bx, dt, u)
         if (st%stage_state_is_q(k)) then
            us => u
         else
            call st%stage_state_view(us)
         endif
         call st%rhs_register_view(r)
         call linear_residual(us, r)
         call st%end_stage(k, bx, dt, u)
      enddo
      call st%finish_step(bx, dt, u)
   enddo
   call dev_memcpy_from_device(dst=h, src=u)
   call st%destroy
   call dev_free(u)
   endfunction run

   subroutine forms(s, order_s)
   !< The two-register form against the Butcher form, ten steps; the stage times.
   integer(I4P), intent(in) :: s
   logical,      intent(in) :: order_s
   real(R_P)                :: h2(M), hb(M), tol
   type(stepper)            :: st
   integer(I4P)             :: k
   logical                  :: times_ok
   character(:), allocatable :: name

   name = lssp_name(s, order_s)
   tol = merge(1.e-5_R_P, 1.e-14_R_P, epsilon(1._R_P) > 1.e-10_R_P)
   h2 = run(name, FORM_LINEAR_SSP_2R, 10_I4P)
   hb = run(name, FORM_BUTCHER, 10_I4P)
   if (.not. all(abs(h2 - hb) <= tol * abs(hb))) &
      call check(.false., name//': the two-register form equals the Butcher form within the tolerance')
   call st%initialize(name, FORM_LINEAR_SSP_2R, lb=[1_I4P], ub=[M], components=.false.)
   times_ok = st%stages() == s
   do k=1, s
      times_ok = times_ok .and. abs(st%stage_time(k) - merge(1._R_P, 0.5_R_P, order_s) * (k - 1)) <= epsilon(1._R_P) * k
   enddo
   if (.not. times_ok) call check(.false., name//': stages() = s and stage_time(k) = theta (k - 1)')
   call st%destroy
   if (s == LSSP_MAX_STAGES) call check(.true., merge('lssp-<s>  ', 'lssp-<s>-1', order_s)// &
                                        ': two-register = Butcher, and the stage times, every s')
   endsubroutine forms

   subroutine order(s, order_s)
   !< The observed order on y' = lambda y in the two-register form, 4 halvings from 4 steps.
   integer(I4P), intent(in) :: s
   logical,      intent(in) :: order_s
   real(R8P)                :: errors(4), orders(3)
   real(R_P)                :: h(M)
   integer(I4P)             :: i, p
   character(:), allocatable :: name

   name = lssp_name(s, order_s)
   p = merge(s, s - 1_I4P, order_s)
   do i=1, 4
      h = run(name, FORM_LINEAR_SSP_2R, 4_I4P * 2_I4P**(i-1))
      errors(i) = real(maxval(abs(h - exp(LAMBDA))), R8P)
   enddo
   orders = observed_orders(errors)
   print '(A,3F7.3)', '        '//name//' observed orders:', orders
   call check(abs(orders(3) - p) <= 0.15_R8P, name//': observed order within 0.15 of the order')
   endsubroutine order

   subroutine names
   !< Names: round trip, out of range, registers.
   type(butcher_tableau) :: bt
   call check(lssp_stages('lssp-13') == 13 .and. lssp_order_s('lssp-13'), 'lssp-13 parses: 13 stages, order 13')
   call check(lssp_stages('lssp-7-1') == 7 .and. .not. lssp_order_s('lssp-7-1'), 'lssp-7-1 parses: 7 stages, order 6')
   call check(all([lssp_stages('lssp-1'), lssp_stages('lssp-21'), lssp_stages('lssp-3-2'), lssp_stages('lssp-x'), &
                   lssp_stages('lssp-03'), lssp_stages('ssp-33')] == 0), &
              'lssp-1, lssp-21, lssp-3-2, lssp-x, lssp-03, ssp-33: no linear-SSP scheme')
   bt = butcher('lssp-21')
   call check(bt%stages == 0, 'lssp-21: no tableau')
   call check(registers_needed('lssp-20', FORM_LINEAR_SSP_2R) == 2 .and. registers_needed('lssp-20', FORM_BUTCHER) == 21 &
              .and. registers_needed('ssp-33', FORM_LINEAR_SSP_2R) == -1, 'registers: 2, s + 1; -1 for another scheme')
   call check(selah_scheme_name('runge_kutta_lssp_stages_s_order_s', 9_I4P) == 'lssp-9' .and. &
              selah_scheme_name('runge_kutta_lssp_stages_s_order_s_1', 9_I4P) == 'lssp-9-1' .and. &
              selah_scheme_name('runge_kutta_lssp_stages_s_order_s') == '', 'the FOODIE names, with and without stages')
   endsubroutine names

   subroutine linear_residual(us, r)
   !< r = lambda us.
   real(R_P), intent(in)    :: us(1:)
   real(R_P), intent(inout) :: r(1:)
   real(R_P)                :: l1, l2, l3, l4
   integer(I4P)             :: j

   l1 = LAMBDA(1) ; l2 = LAMBDA(2) ; l3 = LAMBDA(3) ; l4 = LAMBDA(4)
   !$acc parallel loop independent DEVICEVAR(us, r)
   !$omp OMPLOOP DEVICEPTR(us, r)
   do j=1, M
      r(j) = merge(l1, merge(l2, merge(l3, l4, j == 3), j == 2), j == 1) * us(j)
   enddo
   endsubroutine linear_residual
endprogram selah_test_lssp
