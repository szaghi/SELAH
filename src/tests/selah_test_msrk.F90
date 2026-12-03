!< SELAH test: the multistep-multistage SSP Runge–Kutta schemes (msrk-ssp-223, -323, -458) in FORM_MULTISTEP.

#include "fundal.H"
program selah_test_msrk
!< SELAH test: the multistep-multistage SSP Runge–Kutta schemes (msrk-ssp-223, -323, -458) in FORM_MULTISTEP.
!<
!<+ **The order conditions** (#10 step 3.3), in QP from the R_P coefficients: with exact past values U^{n-j} = U(t^n
!<  - j dt), each a B-series with coefficients (-j)^|t|/gamma(t), the stages and the update are B-series too, and the
!<  scheme has order p when the update's equals 1/gamma(t) for every rooted tree of at most p nodes (and the weights
!<  of each stage and of the update sum to 1). Each condition's residual is divided by the sum of its terms in
!<  absolute value (the past levels enter with powers up to 3^8, so an absolute residual of 2e-14 is rounding at the
!<  16th digit): at most 1e-14 up to the order (R4P: 64 eps), more than 1e-8 at the next order. The order 8 of
!<  msrk-ssp-458 is proven by its 205 conditions, not by a convergence run.
!<+ **The observed order** of msrk-ssp-223 and -323 on y' = -y^2 with the built-in start-up (ssp-22), 32 .. 256
!<  steps: within 0.15 of 3 at the finest pair (R8P).
!<+ **Each residual once.** msrk-ssp-458 for 10 steps after its start-up: the caller's residual is called once per
!<  stage, 5 per step (FOODIE called it 14 times, its defect F4), and the start-up's steps call it once per stage of
!<  feagin-108.
!<+ **The SSP coefficients** from the stepper, within 1e-12 of notes/foodie-port-check.py's (Spijker's criterion in
!<  60 digits): sqrt(3) - 1 (to the refinement's 4e-16), 1.112860703127, 0.239075320330.
use penf, only : I4P, R8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures, QP
implicit none
character(SCHEME_NAME_LEN), parameter :: NAMES(3) = [character(SCHEME_NAME_LEN) :: SCHEME_MSRK_SSP_223, &
                                                     SCHEME_MSRK_SSP_323, SCHEME_MSRK_SSP_458]
real(R8P), parameter :: CSSP(3) = [0.732050807568876923505884660122197903_R8P, 1.11286070312746987970_R8P, &
                                   0.239075320330305188490_R8P]
type(msrk_coefficients) :: m
type(stepper)           :: st
real(R8P)               :: res(12), tol
integer(I4P)            :: i, calls, ncalls(40), s

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
tol = 1.e-14_R8P
#if defined _R_P_IS_R4P
tol = 64._R8P * real(epsilon(1._R_P), R8P)
#endif
do i=1, 3
   m = msrk(trim(NAMES(i)))
   res = 0._R8P
   call conditions(m, m%order + 1_I4P, res)
   print '(A,*(ES9.1))', '        '//trim(NAMES(i))//': scaled residuals, empty tree then by order:', res(1:m%order+2)
   call check(maxval(res(1:m%order+1)) <= tol .and. res(m%order+2) > 1.e-8_R8P, &
              trim(NAMES(i))//': the order conditions hold to its order, not beyond')
   call st%initialize(trim(NAMES(i)), FORM_MULTISTEP, lb=[1_I4P], ub=[1_I4P], components=.false.)
   call check(abs(real(st%ssp_coefficient(), R8P) - CSSP(i)) <= max(1.e-12_R8P, 4._R8P * real(epsilon(1._R_P), R8P)), &
              trim(NAMES(i))//': the SSP coefficient')
   call st%destroy
enddo
#ifndef _R_P_IS_R4P
call order(SCHEME_MSRK_SSP_223)
call order(SCHEME_MSRK_SSP_323)
#endif
! each residual once: count the caller's evaluations per step
call st%initialize(SCHEME_MSRK_SSP_458, FORM_MULTISTEP, lb=[1_I4P], ub=[1_I4P], components=.false.)
ncalls = 0
block
   real(R_P), pointer :: y(:) => null()
   real(R_P)          :: t, hy(1)
   integer(I4P)       :: ierr
   call dev_alloc(fptr_dev=y, ubounds=[1_I4P], lbounds=[1_I4P], ierr=ierr)
   hy = 1._R_P ; t = 0._R_P
   call dev_memcpy_to_device(dst=y, src=hy)
   do s=1, 13
      calls = 0
      call advance(st, y, t, 0.01_R_P, calls)
      ncalls(s) = calls
   enddo
   call dev_free(y)
end block
print '(A,13I4)', '        msrk-ssp-458: residual evaluations per step (3 start-up steps, then the scheme):', ncalls(1:13)
call check(all(ncalls(1:3) == 17) .and. all(ncalls(4:13) == 5), &
           'msrk-ssp-458: one residual evaluation per stage (5 per step; the start-up: feagin-108''s 17)')
call st%destroy
if (failures > 0) error stop 'selah_test_msrk: failed'
print '(A)', 'selah_test_msrk: ok'

contains
   subroutine conditions(m, pmax, res)
   !< res(1): the empty tree (sum q - 1, sum_j d(k,j) - 1); res(n + 1): the largest scaled residual over the rooted
   !< trees of n nodes, n = 1..pmax (level sequences, Beyer & Hedetniemi's successor rule, as selah_test_tools).
   type(msrk_coefficients), intent(in)    :: m        !< Coefficients.
   integer(I4P),            intent(in)    :: pmax     !< Largest order.
   real(R8P),               intent(inout) :: res(:)   !< Residuals.
   real(QP)                               :: v(m%stages), va(m%stages), prod(m%stages,12), proda(m%stages,12)
   real(QP)                               :: gp(12), g, psi, psia, th
   integer(I4P)                           :: lev(12), par(12), sz(12), n, i, j, k, l, p, q, ns

   res(1) = abs(real(sum(real(m%q, QP)) - 1._QP, R8P))
   do k=2, m%stages
      res(1) = max(res(1), abs(real(sum(real(m%d(k,:), QP)) - 1._QP, R8P)))
   enddo
   do n=1, pmax
      lev(1:n) = [(i - 1, i=1, n)]
      do
         do i=2, n
            do j=i-1, 1, -1
               if (lev(j) == lev(i) - 1) then
                  par(i) = j ; exit
               endif
            enddo
         enddo
         prod(:,1:n) = 1._QP ; proda(:,1:n) = 1._QP ; gp(1:n) = 1._QP ; sz(1:n) = 1
         do i=n, 2, -1 ! the leaves up: the value of each stage on the subtree of node i
            ns = sz(i) ; g = real(ns, QP) * gp(i)
            do k=1, m%stages
               v(k) = 0._QP ; va(k) = 0._QP
               do j=0, m%steps - 1
                  th = -real(j, QP)
                  v(k) = v(k) + real(m%d(k,j), QP) * pw(th, ns) / g
                  va(k) = va(k) + abs(real(m%d(k,j), QP)) * pw(abs(th), ns) / g
                  if (j >= 1) then
                     v(k) = v(k) + real(m%ah(k,j), QP) * pw(th, ns - 1) * ns / g
                     va(k) = va(k) + abs(real(m%ah(k,j), QP)) * pw(abs(th), ns - 1) * ns / g
                  endif
               enddo
               do l=1, k - 1
                  v(k) = v(k) + real(m%a(k,l), QP) * prod(l,i)
                  va(k) = va(k) + abs(real(m%a(k,l), QP)) * proda(l,i)
               enddo
            enddo
            prod(:,par(i)) = prod(:,par(i)) * v ; proda(:,par(i)) = proda(:,par(i)) * va
            gp(par(i)) = gp(par(i)) * g ; sz(par(i)) = sz(par(i)) + ns
         enddo
         ns = sz(1) ; g = real(ns, QP) * gp(1)
         psi = 0._QP ; psia = 1._QP / g
         do j=0, m%steps - 1
            th = -real(j, QP)
            psi = psi + real(m%q(j), QP) * pw(th, ns) / g
            psia = psia + abs(real(m%q(j), QP)) * pw(abs(th), ns) / g
            if (j >= 1) then
               psi = psi + real(m%bh(j), QP) * pw(th, ns - 1) * ns / g
               psia = psia + abs(real(m%bh(j), QP)) * pw(abs(th), ns - 1) * ns / g
            endif
         enddo
         do l=1, m%stages
            psi = psi + real(m%b(l), QP) * prod(l,1)
            psia = psia + abs(real(m%b(l), QP)) * proda(l,1)
         enddo
         res(n+1) = max(res(n+1), real(abs(psi - 1._QP / g) / psia, R8P))
         p = 0
         do i=n, 1, -1
            if (lev(i) > 1) then
               p = i ; exit
            endif
         enddo
         if (p == 0) exit
         do i=p-1, 1, -1
            if (lev(i) == lev(p) - 1) then
               q = i ; exit
            endif
         enddo
         do i=p, n
            lev(i) = lev(i - (p - q))
         enddo
      enddo
   enddo
   endsubroutine conditions

   pure function pw(x, e) result(y)
   !< x**e with 0**0 = 1.
   real(QP),     intent(in) :: x !< Base.
   integer(I4P), intent(in) :: e !< Exponent.
   real(QP)                 :: y !< Power.

   if (e == 0) then
      y = 1._QP
   else
      y = x**e
   endif
   endfunction pw

   subroutine advance(sm, y, t, dt, calls)
   !< One step of y' = -y^2, the residual evaluations counted.
   type(stepper), intent(inout)         :: sm    !< Stepper.
   real(R_P),     pointer, intent(inout) :: y(:) !< State (device memory in a device build).
   real(R_P),     intent(inout)         :: t     !< Time.
   real(R_P),     intent(in)            :: dt    !< Step.
   integer(I4P),  intent(inout)         :: calls !< Residual evaluations.
   type(box)                            :: bx    !< Box.
   real(R_P), pointer                   :: r(:), u(:) !< Residual register, stage state.
   integer(I4P)                         :: k     !< Stage.

   bx = box_interior(lb=[1_I4P], ub=[1_I4P], ngc=0_I4P, components=.false.)
   call sm%begin_step(bx, y)
   do k=1, sm%stages()
      call sm%begin_stage(k, bx, dt, y)
      if (sm%stage_state_is_q(k)) then
         u => y
      else
         call sm%stage_state_view(u)
      endif
      call sm%rhs_register_view(r)
      call residual(u, r)
      calls = calls + 1
      call sm%end_stage(k, bx, dt, y)
   enddo
   call sm%finish_step(bx, dt, y)
   t = t + dt
   endsubroutine advance

   subroutine order(name)
   !< The observed order on y' = -y^2 from y(0) = 1 to t = 1, 32 .. 256 steps.
   character(*), intent(in) :: name     !< Scheme.
   real(R8P)                :: e(4), o(3) !< Errors, orders.
   real(R_P), pointer       :: y(:) => null() !< State (device memory in a device build).
   real(R_P)                :: t, hy(1) !< Time, the state's host copy.
   type(stepper)            :: sm       !< Stepper.
   integer(I4P)             :: j, s, n, calls, ierr !< Resolution, step, steps, residual evaluations, status.

   call dev_alloc(fptr_dev=y, ubounds=[1_I4P], lbounds=[1_I4P], ierr=ierr)
   do j=1, 4
      n = 32 * 2**(j - 1)
      call sm%initialize(name, FORM_MULTISTEP, lb=[1_I4P], ub=[1_I4P], components=.false.)
      hy = 1._R_P ; t = 0._R_P ; calls = 0
      call dev_memcpy_to_device(dst=y, src=hy)
      do s=1, n
         call advance(sm, y, t, 1._R_P / n, calls)
      enddo
      call dev_memcpy_from_device(dst=hy, src=y)
      e(j) = abs(real(hy(1), R8P) - 1._R8P / (1._R8P + real(t, R8P)))
      call sm%destroy
   enddo
   call dev_free(y)
   o = log(e(1:3) / e(2:4)) / log(2._R8P)
   print '(A,4ES11.3,A,3F7.3)', '        '//name//': errors', e, '  orders', o
   call check(abs(o(3) - 3._R8P) <= 0.15_R8P, name//': the observed order 3 within 0.15')
   endsubroutine order

   subroutine residual(u, r)
   !< r = -u^2 on the one cell, on the host or the device.
   real(R_P), intent(in)    :: u(1:) !< State.
   real(R_P), intent(inout) :: r(1:) !< Residual.
   integer(I4P)             :: j     !< Cell.

   !$acc parallel loop independent DEVICEVAR(u, r)
   !$omp OMPLOOP DEVICEPTR(u, r)
   do j=1, 1
      r(j) = -u(j)**2
   enddo
   endsubroutine residual
endprogram selah_test_msrk
