!< SELAH verification: the embedded pairs drive an adaptive step, the caller's loop, on the Riccati equation.

#include "fundal.H"
program selah_vv_embedded
!< SELAH verification: the embedded pairs drive an adaptive step, the caller's loop, on the Riccati equation.
!<
!< u' = t u² on 8 cells, u(0) = 0.25 ... 0.75, to t = 1 (exact u = 1/(1/u(0) - t²/2)). The caller's loop: the stages of
!< a step, stepper%step_error with atol = tol and rtol = 0, the norm emax (the largest scaled error); the step accepted
!< (finish_step) when emax <= 1, else done again with embedded_step_size(dt, emax, 1, p_hat), the last step clipped to
!< end at t = 1. With error-per-step control and the higher-order weights advancing, the global error scales as
!< tol^(p/(p_hat+1)) for each pair: the slope of log(error) against log(tol), fitted over tol = 1e-4 ... 1e-10,
!< must be within 0.2 of p/(p_hat+1), for heun-euler-21, cash-karp-54, dopri-54 and calvo-65 (slope 1; feagin-108
!< reaches the R8P floor first, and is skipped) and the extrapolation pairs of #18: euler-ex-3 .. -6 (p_hat = p - 1,
!< slope 1) and midpoint-ex-4, -6, -8 (p_hat = p - 2: the midpoint chains' error expands in even powers, slope 4/3,
!< 6/5, 8/7). The estimate's local order (#18 1.3): one step from t = 1/2 of h = 0.4 / 2^k, k = 0 .. 4, the largest
!< |b - b_hat| partial (step_error with atol = 1, rtol = 0). The order of a halving approaches p_hat + 1 as O(h) (the
!< chains' weights are large: euler-ex-6's halvings give 7.27, 6.72, 6.40, 6.21) and the higher orders reach the
!< rounding first, so the order is extrapolated from the last two halvings whose estimates stay above 1e-13,
!< 2 o(h/2) - o(h): within 0.15 of p_hat + 1 for the seven extrapolation pairs. R8P builds; the R4P build checks that the loop
!< runs and ends at t = 1.
!< Report mode (SELAH_VV_DIR): embedded-tolerance.dat (pair, tol, global error, accepted and rejected steps).
use penf, only : I4P, I8P, R8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
use selah_vv_cases, only : vv_report, vv_open
implicit none
integer(I4P), parameter :: M = 8, NT = 7
character(SCHEME_NAME_LEN), parameter :: PAIRS(11) = [character(SCHEME_NAME_LEN) :: SCHEME_HEUN_EULER_21, &
                                                      SCHEME_CASH_KARP_54, SCHEME_DOPRI_54, SCHEME_CALVO_65, &
                                                      SCHEME_EULER_EX_3, SCHEME_EULER_EX_4, SCHEME_EULER_EX_5, &
                                                      SCHEME_EULER_EX_6, SCHEME_MIDPOINT_EX_4, SCHEME_MIDPOINT_EX_6, &
                                                      SCHEME_MIDPOINT_EX_8]
integer(I4P), parameter :: NH = 5 !< The steps of the estimate's local order.
type(butcher_tableau) :: btp
real(R8P)    :: tol(NT), err(NT), slope, expect, est(NH), hs(NH), o1, o2
integer(I4P) :: s, i, nacc(NT), nrej(NT), ur

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
if (vv_report()) call vv_open('embedded-tolerance.dat', ur, 'pair tol global_error accepted rejected')
tol = [(10._R8P**(-4 - i + 1), i=1, NT)]
do s=1, size(PAIRS)
   do i=1, NT
      err(i) = adaptive(trim(PAIRS(s)), real(tol(i), R_P), nacc(i), nrej(i))
      if (vv_report()) write(ur, '(A,2ES14.6,2I8)') trim(PAIRS(s)), tol(i), err(i), nacc(i), nrej(i)
   enddo
   print '(A)', '        '//trim(PAIRS(s))//': tol, global error, accepted and rejected steps'
   do i=1, NT
      print '(10X,2ES11.3,2I7)', tol(i), err(i), nacc(i), nrej(i)
   enddo
#if defined _R_P_IS_R4P
   call check(all(nacc > 0), trim(PAIRS(s))//': the adaptive loop ends at t = 1')
#else
   btp = butcher(trim(PAIRS(s)))
   expect = real(btp%order, R8P) / real(btp%embedded_order + 1, R8P)
   slope = fit_slope(log(tol), log(err))
   print '(A,F7.3,A,F7.3)', '        '//trim(PAIRS(s))//': slope of log(error) against log(tol)', slope, &
         ', p/(p_hat+1) =', expect
   call check(abs(slope - expect) <= 0.2_R8P, trim(PAIRS(s))//': the global error scales as tol^(p/(p_hat+1)) (+- 0.2)')
#endif
enddo
#if !defined _R_P_IS_R4P
do s=5, size(PAIRS) ! the estimate's local order, the extrapolation pairs (#18)
   btp = butcher(trim(PAIRS(s)))
   do i=1, NH
      hs(i) = 0.4_R8P / 2._R8P**(i - 1)
      est(i) = estimate(trim(PAIRS(s)), real(hs(i), R_P))
   enddo
   i = NH
   do while (i > 3 .and. est(i) < 1.e-13_R8P)
      i = i - 1
   enddo
   o2 = log(est(i - 1_I4P) / est(i)) / log(2._R8P)         ! the last halving's order
   o1 = log(est(i - 2_I4P) / est(i - 1_I4P)) / log(2._R8P) ! the one before
   slope = 2._R8P * o2 - o1
   print '(A,5ES10.2,A,2F7.3,A,F7.3)', '        '//trim(PAIRS(s))//': estimate at h = 0.4/2^k:', est, &
         ', the last halvings', o1, o2, ', extrapolated', slope
   call check(abs(slope - real(btp%embedded_order + 1, R8P)) <= 0.15_R8P, &
              trim(PAIRS(s))//': the estimate b - b_hat is of local order p_hat + 1 (+- 0.15)')
enddo
#endif
if (vv_report()) close(ur)

if (failures > 0) error stop 'selah_vv_embedded: failed'
print '(A)', 'selah_vv_embedded: ok'

contains
   function adaptive(name, tol, nacc, nrej) result(err)
   !< The caller's adaptive loop to t = 1; the largest error at t = 1 over the cells.
   character(*), intent(in)  :: name
   real(R_P),    intent(in)  :: tol
   integer(I4P), intent(out) :: nacc, nrej
   real(R8P)                 :: err
   type(stepper)             :: st
   type(box)                 :: bx
   type(butcher_tableau)     :: bt
   real(R_P), pointer        :: u(:)=>null(), us(:), r(:)
   real(R_P)                 :: h(M), u0(M), t, dt, dt_try, emax, esum
   integer(I8P)              :: ncells
   integer(I4P)              :: k, j, ierr

   bt = butcher(name)
   u0 = [(0.25_R_P + 0.0625_R_P * (j - 1), j=1, M)]
   call dev_alloc(fptr_dev=u, ubounds=[M], lbounds=[1_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=u, src=u0)
   bx = box_interior(lb=[1_I4P], ub=[M], ngc=0_I4P, components=.false.)
   call st%initialize(name, FORM_BUTCHER, lb=[1_I4P], ub=[M], components=.false.)
   t = 0._R_P ; dt = 1._R_P ; nacc = 0 ; nrej = 0 ! the whole interval: the rule sets the step from the first try
   do while (t < 1._R_P)
      dt_try = min(dt, 1._R_P - t)
      call st%begin_step(bx, u)
      do k=1, st%stages()
         call st%begin_stage(k, bx, dt_try, u)
         if (st%stage_state_is_q(k)) then
            us => u
         else
            call st%stage_state_view(us)
         endif
         call st%rhs_register_view(r)
         call riccati_residual(t + st%stage_time(k) * dt_try, us, r)
         call st%end_stage(k, bx, dt_try, u)
      enddo
      call st%step_error(bx, dt_try, u, tol, 0._R_P, emax, esum, ncells)
      ! a caller with ranks reduces emax with a max over its boxes and ranks here
      if (emax <= 1._R_P) then
         call st%finish_step(bx, dt_try, u)
         t = t + dt_try ; nacc = nacc + 1
         dt = max(dt_try, dt) ! the rule shrinks only (FOODIE's): keep the step that worked
      else
         nrej = nrej + 1
         dt = embedded_step_size(dt_try, emax, 1._R_P, bt%embedded_order)
      endif
      if (nacc + nrej > 1000000) error stop 'selah_vv_embedded: the adaptive loop does not end'
   enddo
   call dev_memcpy_from_device(dst=h, src=u)
   err = real(maxval(abs(h - 1._R_P / (1._R_P / u0 - 0.5_R_P))), R8P)
   call st%destroy
   call dev_free(u)
   endfunction adaptive

   function estimate(name, dt) result(e)
   !< One step from t = 1/2 of the Riccati equation: the largest |b - b_hat| partial over the cells (atol = 1).
   character(*), intent(in)  :: name
   real(R_P),    intent(in)  :: dt
   real(R8P)                 :: e
   type(stepper)             :: st
   type(box)                 :: bx
   real(R_P), pointer        :: u(:)=>null(), us(:), r(:)
   real(R_P)                 :: u0(M), emax, esum
   integer(I8P)              :: ncells
   integer(I4P)              :: k, j, ierr

   u0 = [(0.25_R_P + 0.0625_R_P * (j - 1), j=1, M)]
   call dev_alloc(fptr_dev=u, ubounds=[M], lbounds=[1_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=u, src=u0)
   bx = box_interior(lb=[1_I4P], ub=[M], ngc=0_I4P, components=.false.)
   call st%initialize(name, FORM_BUTCHER, lb=[1_I4P], ub=[M], components=.false.)
   call st%begin_step(bx, u)
   do k=1, st%stages()
      call st%begin_stage(k, bx, dt, u)
      if (st%stage_state_is_q(k)) then
         us => u
      else
         call st%stage_state_view(us)
      endif
      call st%rhs_register_view(r)
      call riccati_residual(0.5_R_P + st%stage_time(k) * dt, us, r)
      call st%end_stage(k, bx, dt, u)
   enddo
   call st%step_error(bx, dt, u, 1._R_P, 0._R_P, emax, esum, ncells)
   e = real(emax, R8P)
   call st%destroy
   call dev_free(u)
   endfunction estimate

   subroutine riccati_residual(tau, us, r)
   !< r = tau us².
   real(R_P), intent(in)    :: tau
   real(R_P), intent(in)    :: us(1:)
   real(R_P), intent(inout) :: r(1:)
   integer(I4P)             :: j

   !$acc parallel loop independent DEVICEVAR(us, r)
   !$omp OMPLOOP DEVICEPTR(us, r)
   do j=1, M
      r(j) = tau * us(j)**2
   enddo
   endsubroutine riccati_residual

   pure function fit_slope(x, y) result(m)
   !< The least-squares slope of y against x.
   real(R8P), intent(in) :: x(:), y(:)
   real(R8P)             :: m, xm, ym

   xm = sum(x) / size(x) ; ym = sum(y) / size(y)
   m = sum((x - xm) * (y - ym)) / sum((x - xm)**2)
   endfunction fit_slope
endprogram selah_vv_embedded
