!< SELAH test: time-dependent residuals through the stepper, every scheme and form, on the host or the device.

#include "fundal.H"
program selah_test_nonautonomous
!< SELAH test: time-dependent residuals through the stepper, every scheme and form, on the host or the device.
!<
!< The residual of stage k is evaluated at t + stage_time(k) dt, as a caller with time-dependent boundary conditions or
!< sources evaluates it (FOODIE's convergence and polynomial-exactness problems, ported through the stepper):
!<
!<+ **Quadrature (T2).** u_q' = q t^(q-1), u_q(0) = 0, one cell per q = 1, ..., p + 1, three steps to t = 1: a scheme of
!<  order p integrates t^(q-1) exactly for q <= p, so u_q(1) = 1 to round-off; a wrong stage time or weight breaks it
!<  for q >= 2. Every Runge–Kutta scheme in the Butcher form and in its other forms (two-register, 2N, Ketcheson), and
!<  every splitting twice: with the time-dependent residual in partition 2 (time carried by partition 1) and in
!<  partition 1 (time carried by partition 2). The error at q = p + 1 is printed, not asserted (a symmetric
!<  composition gains a degree).
!<+ **Observed order (T1), R8P builds.** The Riccati equation u' = t u² (nonlinear and non-autonomous), four cells
!<  u(0) = 1/4, 1/2, 3/4, 1, exact u = 1/(1/u(0) - t²/2): every Runge–Kutta scheme and form reaches its declared order
!<  (the error the largest over the steps and cells, at four halvings of dt). The splittings, on the forced oscillator
!<  x' = y, y' = -x - 3 sin 2t (exact x = sin 2t) and on its mirror x' = y + 3 sin 2t, y' = -x (exact y = sin 2t):
!<  every sub-flow exact, the declared order with either partition time-dependent.
!<+ **Adams–Bashforth (#10, step 3.2).** Quadrature: ab-<k>, k = 1..16, in FORM_MULTISTEP from an exact history at
!<  t = 1 (the residual levels q t^(q-1) at t = 1 - j/16, written by the caller), three steps of dt = 1/16: u_q = t^q
!<  exact for q <= k, to 1000 eps times the sum of |b_j| (AB16's weights reach 3.3e3), and not for q = k + 1 (more
!<  than 10 times that; R4P: q <= k only, its tolerance is above the q = k + 1 error). Observed order: ab-1 .. ab-6 on the Riccati equation, with the built-in start-up, within 0.15
!<  of k at the finest pair (R8P).
!<+ **Adams–Moulton (#10, step 4.2).** Quadrature: am-<k>, k = 0..15, by fixed-point stages with the default iterations
!<  (k + 1), from an exact history at t = 1, three steps of 1/16: u_q = t^q exact for q <= k + 1 (the iterations
!<  converge at once: the residual does not depend on u), not for q = k + 2 (R4P: q <= k + 1 only); the residual
!<  evaluated stages() = iterations times per step, counted. Observed order: am-0 .. am-5 with the built-in start-up and
!<  the default iterations, within 0.15 of k + 1 at 64 -> 128 steps (R8P), on u' = cos(t) u (exact u(0) exp(sin t)):
!<  AM's error constants are some 30 times AB's smaller, and on the Riccati equation am-5 met round-off before its
!<  asymptotic range (5.88 at 512 steps, error 2.4e-13); here 5.96 at 128 steps, error 2.5e-13.
!<+ **Adams–Bashforth–Moulton (#10, step 4.3).** Quadrature: abm-<k>, k = 1..16, one correction (the default) from
!<  an exact history: u_q = t^q exact for q <= k, not for q = k + 1; 1 + 1 residuals per step, counted. Observed
!<  order: abm-1 .. abm-6 on u' = cos(t) u with the built-in start-up and two corrections, within 0.15 of k at
!<  64 -> 128 steps (R8P). With one correction (PEC, the default) abm-6 reads 5.84 there, the error 2.4e-13: its
!<  distance to 6 halves at each halving of dt (0.86, 0.34, 0.16, pre-asymptotic), and the next halving is round-off;
!<  the second correction damps the predictor's error by one more power of dt (5.94).
!<  Converged: abm-<k> and am-<k-1> with 60 iterations from the same exact history (16 steps of u' = cos(t) u) end
!<  within 1e-13 (R4P: 1e-5), k = 1..16: the corrector's implicit step.
!<+ **BDF (#10, step 4.4).** Quadrature: bdf-<k>, k = 1..6, the default iterations (k) from an exact history of
!<  solution levels (t^q): exact for q <= k, not for q = k + 1; k residuals per step, counted. Observed order: bdf-1
!<  .. bdf-6 on u' = cos(t) u with the built-in start-up and the default iterations, within 0.15 of k at 64 -> 128
!<  steps (R8P; bdf-6 5.89, error 2.6e-12; at 256 steps its error stops at 2.8e-13, rounding amplified by its weights,
!<  sum |a_j| = 10.3).
!<+ **Nystrom and Milne–Simpson (#14, step 2.7).** Quadrature: nystrom-<k>, k = 3..16 (explicit), and
!<  milne-simpson-<k>, k = 2 and 4..15 (fixed-point stages, the default iterations: the order), from an exact history
!<  at t = 1, three steps of 1/16: u_q = t^q exact for q <= the order, and not for the next by more than 5 times the
!<  tolerance (1000 eps sum |b_j|; the implicit families' margin, 10 before #14: at the top of each range the weights
!<  sum to some 1e4, and the next degree's error is 8.7 (nystrom-16) and 7.3 (milne-simpson-15) times it). Observed
!<  order: nystrom-3 .. nystrom-6, milne-simpson-2, -4, -5 on u' = cos(t) u with the built-in start-up, within 0.15 at
!<  64 -> 128 steps (R8P).
use penf, only : I4P, R8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures, observed_orders, check_high_order
implicit none
character(SCHEME_NAME_LEN), parameter :: OTHER_SCHEMES(6) = [character(SCHEME_NAME_LEN) :: SCHEME_EULER, &
                                                             SCHEME_SSP_22, SCHEME_SSP_33, SCHEME_LSRK_33, &
                                                             SCHEME_LSRK_54, SCHEME_SSP_104]
character(FORM_NAME_LEN), parameter :: OTHER_FORMS(6) = [character(FORM_NAME_LEN) :: FORM_SHU_OSHER_2R, &
                                                         FORM_SHU_OSHER_2R, FORM_SHU_OSHER_2R, FORM_WILLIAMSON_2N, &
                                                         FORM_WILLIAMSON_2N, FORM_KETCHESON_2R]
real(R_P),     parameter :: TOL_EXACT = 1000._R_P * epsilon(1._R_P) !< Quadrature exactness, relative to u_q(1) = 1.
integer(I4P) :: s

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
print '(A)', 'quadrature, Runge–Kutta (u_q'' = q t^(q-1), exact for q <= p):'
do s=1, size(RK_SCHEMES)
   call quadrature_rk(trim(RK_SCHEMES(s)), FORM_BUTCHER)
enddo
do s=1, size(OTHER_SCHEMES)
   call quadrature_rk(trim(OTHER_SCHEMES(s)), trim(OTHER_FORMS(s)))
enddo
print '(A)', 'quadrature, Adams–Bashforth (exact history; u_q = t^q exact for q <= k, not for k + 1):'
do s=1, AB_MAX_STEPS
   call quadrature_ab(s)
enddo
print '(A)', 'quadrature, Adams–Moulton (exact history; u_q = t^q exact for q <= k + 1, not for k + 2):'
do s=0, AM_MAX_STEPS
   call quadrature_fp(am_name(s), s + 1_I4P)
enddo
print '(A)', 'quadrature, Adams–Bashforth–Moulton (exact history; u_q = t^q exact for q <= k, not for k + 1):'
do s=1, ABM_MAX_STEPS
   call quadrature_fp(abm_name(s), s)
enddo
print '(A)', 'quadrature, BDF (exact history; u_q = t^q exact for q <= k, not for k + 1):'
do s=1, BDF_MAX_STEPS
   call quadrature_fp(bdf_name(s), s)
enddo
print '(A)', 'quadrature, Nystrom (#14; exact history; u_q = t^q exact for q <= k, not for k + 1):'
do s=3, NYSTROM_MAX_STEPS
   call quadrature_fp(nystrom_name(s), s)
enddo
print '(A)', 'quadrature, Milne–Simpson (#14; exact history; u_q = t^q exact for q <= its order, not for the next):'
do s=2, MILNE_SIMPSON_MAX_STEPS
   if (s /= 3_I4P) call quadrature_fp(milne_simpson_name(s), multistep_order(milne_simpson_name(s)))
enddo
print '(A)', 'Adams–Bashforth–Moulton converged (60 iterations) = Adams–Moulton (k - 1) converged, exact history:'
do s=1, ABM_MAX_STEPS
   call abm_converged(s)
enddo
print '(A)', 'quadrature, splittings (the time-dependent residual in partition 2, then in partition 1):'
do s=1, size(SPLITTING_SCHEMES)
   call quadrature_splitting(trim(SPLITTING_SCHEMES(s)), 2_I4P)
   call quadrature_splitting(trim(SPLITTING_SCHEMES(s)), 1_I4P)
enddo
#if defined _R_P_IS_R4P
print '(A)', '  skip  observed orders (R4P coefficients cannot show the order of the exact ones)'
#else
print '(A)', 'observed order, Runge–Kutta (Riccati u'' = t u^2):'
do s=1, size(RK_SCHEMES)
   call order_rk(trim(RK_SCHEMES(s)), FORM_BUTCHER)
enddo
do s=1, size(OTHER_SCHEMES)
   call order_rk(trim(OTHER_SCHEMES(s)), trim(OTHER_FORMS(s)))
enddo
print '(A)', 'observed order, Adams–Bashforth (Riccati, the built-in start-up):'
do s=1, 6
   call order_ab(s)
enddo
print '(A)', 'observed order, Adams–Moulton (u'' = cos(t) u, the built-in start-up, the default iterations):'
do s=0, 5
   call order_am(s, multistep_iterations(am_name(s)))
enddo
print '(A)', 'observed order, Adams–Bashforth–Moulton (u'' = cos(t) u, the built-in start-up, two corrections):'
do s=1, 6
   call order_abm(s)
enddo
print '(A)', 'observed order, BDF (u'' = cos(t) u, the built-in start-up, the default iterations):'
do s=1, BDF_MAX_STEPS
   call order_bdf(s)
enddo
print '(A)', 'observed order, Nystrom and Milne–Simpson (#14; u'' = cos(t) u, the built-in start-up):'
do s=3, 6
   call order_lmm(nystrom_name(s), s)
enddo
call order_lmm(milne_simpson_name(2_I4P), 4_I4P)
do s=4, 5
   call order_lmm(milne_simpson_name(s), s + 1_I4P)
enddo
print '(A)', 'observed order, splittings (the forced oscillator, either partition time-dependent):'
do s=1, size(SPLITTING_SCHEMES)
   call order_splitting(trim(SPLITTING_SCHEMES(s)), 2_I4P)
   call order_splitting(trim(SPLITTING_SCHEMES(s)), 1_I4P)
enddo
#endif

if (failures > 0) error stop 'selah_test_nonautonomous: failed'
print '(A)', 'selah_test_nonautonomous: ok'

contains
   subroutine quadrature_rk(name, form)
   !< u_q' = q t^(q-1), q = 1, ..., p + 1 (one cell each), three steps to t = 1 through the stepper.
   character(*), intent(in) :: name !< Scheme.
   character(*), intent(in) :: form !< Storage form.
   type(butcher_tableau)    :: bt
   type(stepper)            :: st
   type(box)                :: bx
   real(R_P), pointer       :: u(:)=>null(), r(:)
   real(R_P), allocatable   :: h(:)
   real(R_P)                :: dt, t, tau
   integer(I4P)             :: p, m, step, k, ierr

   bt = butcher(name)
   p = bt%order
   m = p + 1_I4P
   allocate(h(m)) ; h = 0._R_P
   call dev_alloc(fptr_dev=u, ubounds=[m], lbounds=[1_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=u, src=h)
   bx = box_interior(lb=[1_I4P], ub=[m], ngc=0_I4P, components=.false.)
   call st%initialize(name, form, lb=[1_I4P], ub=[m], components=.false.)
   dt = 1._R_P / 3._R_P ; t = 0._R_P
   do step=1, 3
      call st%begin_step(bx, u)
      do k=1, st%stages()
         call st%begin_stage(k, bx, dt, u)
         call st%rhs_register_view(r)
         tau = t + st%stage_time(k) * dt
         call power_residual(m, tau, r)
         call st%end_stage(k, bx, dt, u)
      enddo
      call st%finish_step(bx, dt, u)
      t = step * dt
   enddo
   call dev_memcpy_from_device(dst=h, src=u)
   call st%destroy
   call dev_free(u)
   print '(A,ES10.2,A,ES10.2)', '        '//name//' '//form//': max |u_q(1) - 1|, q <= p:', maxval(abs(h(1:p) - 1._R_P)), &
                                '; q = p + 1:', abs(h(m) - 1._R_P)
   call check(maxval(abs(h(1:p) - 1._R_P)) <= TOL_EXACT, name//' '//form//': t^(q-1) integrated exactly for q <= p')
   endsubroutine quadrature_rk

   subroutine quadrature_ab(kk)
   !< u_q' = q t^(q-1), q = 1, ..., k + 1, ab-<k> from the exact history at t = 1, three steps of 1/16.
   integer(I4P), intent(in)  :: kk !< Steps.
   character(:), allocatable :: name
   type(stepper)             :: st
   type(box)                 :: bx
   type(lmm_coefficients)    :: c
   real(R_P), pointer        :: u(:)=>null(), r(:), lev(:)
   real(R_P), allocatable    :: h(:)
   real(R_P)                 :: dt, t, tol, e_in, e_out
   integer(I4P)              :: m, q, j, step, ierr

   name = ab_name(kk)
   c = lmm(name)
   m = kk + 1_I4P
   allocate(h(m))
   dt = 1._R_P / 16._R_P ; t = 1._R_P
   call dev_alloc(fptr_dev=u, ubounds=[m], lbounds=[1_I4P], ierr=ierr)
   h = 1._R_P                                        ! u_q(1) = 1
   call dev_memcpy_to_device(dst=u, src=h)
   bx = box_interior(lb=[1_I4P], ub=[m], ngc=0_I4P, components=.false.)
   call st%initialize(name, FORM_MULTISTEP, lb=[1_I4P], ub=[m], components=.false.)
   do j=1, st%history_levels()                       ! ab-<k>: the residual levels R^{n-j}, j = 1..k-1
      call st%history_view(lev, j)
      h = [(real(q, R_P) * (t - j * dt)**(q - 1), q=1, m)]
      call dev_memcpy_to_device(dst=lev, src=h)
   enddo
   call st%resume_history(dt)
   do step=1, 3
      call st%begin_step(bx, u)
      call st%begin_stage(1_I4P, bx, dt, u)
      call st%rhs_register_view(r)
      call power_residual(m, t, r)
      call st%end_stage(1_I4P, bx, dt, u)
      call st%finish_step(bx, dt, u)
      t = 1._R_P + step * dt
   enddo
   call dev_memcpy_from_device(dst=h, src=u)
   call st%destroy
   call dev_free(u)
   h = h / [(t**q, q=1, m)] - 1._R_P                 ! relative errors
   tol = 1000._R_P * epsilon(1._R_P) * sum(abs(c%b))
   e_in = maxval(abs(h(1:kk))) ; e_out = abs(h(m))
   print '(A,ES10.2,A,ES10.2,A,ES10.2)', '        '//name//': max relative error, q <= k:', e_in, '; q = k + 1:', &
         e_out, '; tolerance', tol
#if defined _R_P_IS_R4P
   call check(e_in <= tol, name//': t^q exact for q <= k from an exact history (R4P: k + 1 not resolved)')
#else
   call check(e_in <= tol .and. e_out > 10._R_P * tol, &
              name//': t^q exact for q <= k from an exact history, not for k + 1')
#endif
   endsubroutine quadrature_ab

   subroutine quadrature_fp(name, p)
   !< u_q' = q t^(q-1), q = 1, ..., p + 1, an implicit multistep scheme exact to degree p (am-<k>: k + 1, abm-<k>: k)
   !< from the exact history at t = 1, three steps of 1/16, the default iterations, every stage's residual counted.
   character(*), intent(in)  :: name !< Scheme.
   integer(I4P), intent(in)  :: p    !< The degree it is exact to.
   type(stepper)             :: st
   type(box)                 :: bx
   type(lmm_coefficients)    :: c, cp
   real(R_P), pointer        :: u(:)=>null(), r(:), lev(:)
   real(R_P), allocatable    :: h(:)
   real(R_P)                 :: dt, t, tol, e_in, e_out
   integer(I4P)              :: m, q, j, k, step, ierr, evals, ms, mr

   c = lmm(name)
   cp = multistep_predictor(name)
   m = p + 1_I4P
   allocate(h(m))
   dt = 1._R_P / 16._R_P ; t = 1._R_P
   call dev_alloc(fptr_dev=u, ubounds=[m], lbounds=[1_I4P], ierr=ierr)
   h = 1._R_P                                        ! u_q(1) = 1
   call dev_memcpy_to_device(dst=u, src=h)
   bx = box_interior(lb=[1_I4P], ub=[m], ngc=0_I4P, components=.false.)
   call st%initialize(name, FORM_MULTISTEP, lb=[1_I4P], ub=[m], components=.false.)
   call lmm_history(c, ms, mr)
   do j=1, st%history_levels()                       ! level j <= ms: U^{n-j} = t^q; then R^{n-j}
      call st%history_view(lev, j)
      if (j <= ms) then
         h = [((t - j * dt)**q, q=1, m)]
      else
         h = [(real(q, R_P) * (t - (j - ms) * dt)**(q - 1), q=1, m)]
      endif
      call dev_memcpy_to_device(dst=lev, src=h)
   enddo
   call st%resume_history(dt)
   evals = 0
   do step=1, 3
      call st%begin_step(bx, u)
      do k=1, st%stages()
         call st%begin_stage(k, bx, dt, u)
         call st%rhs_register_view(r)
         call power_residual(m, t + st%stage_time(k) * dt, r)
         evals = evals + 1
         call st%end_stage(k, bx, dt, u)
      enddo
      call st%finish_step(bx, dt, u)
      t = 1._R_P + step * dt
   enddo
   call dev_memcpy_from_device(dst=h, src=u)
   call st%destroy
   call dev_free(u)
   h = h / [(t**q, q=1, m)] - 1._R_P                 ! relative errors
   tol = 1000._R_P * epsilon(1._R_P) * (sum(abs(c%b)) + sum(abs(c%a)))
   e_in = maxval(abs(h(1:p))) ; e_out = abs(h(m))
   print '(A,ES10.2,A,ES10.2,A,ES10.2,A,I3)', '        '//name//': max relative error, q <= p:', e_in, &
         '; q = p + 1:', e_out, '; tolerance', tol, '; residuals per step', evals / 3
#if defined _R_P_IS_R4P
   call check(e_in <= tol, name//': t^q exact for q <= its order from an exact history (R4P: the next not resolved)')
#else
   call check(e_in <= tol .and. e_out > 5._R_P * tol, &  ! 5 (the 1e4 weights of #14)
              name//': t^q exact for q <= its order from an exact history, not for the next')
#endif
   call check(evals == 3 * (max(multistep_iterations(name), 1_I4P) + merge(1_I4P, 0_I4P, cp%k > 0_I4P)), &
              name//': one residual per fixed-point iteration (and the predictor''s), none of the history again')
   endsubroutine quadrature_fp

   subroutine order_am(kk, its)
   !< am-<k> on u' = cos(t) u, the built-in start-up, its iterations, four halvings of dt.
   integer(I4P), intent(in) :: kk  !< Steps.
   integer(I4P), intent(in) :: its !< Iterations.
   real(R8P)                :: errors(4), orders(3)
   integer(I4P)             :: n0, i

   n0 = 16_I4P                                       ! 16 .. 128 steps: past that am-5 reaches round-off
   do i=1, 4
      errors(i) = riccati_error(am_name(kk), FORM_MULTISTEP, n0 * 2_I4P**(i-1), its, linear=.true.)
   enddo
   orders = observed_orders(errors)
   print '(A,3F7.3,A,ES9.2)', '        '//am_name(kk)//' observed orders:', orders, '  finest error', errors(4)
   call check(abs(orders(3) - real(kk + 1, R8P)) <= 0.15_R8P, &
              am_name(kk)//': the order k + 1 on u'' = cos(t) u, within 0.15')
   endsubroutine order_am

   subroutine order_abm(kk)
   !< abm-<k> on u' = cos(t) u, the built-in start-up, two corrections, four halvings of dt.
   integer(I4P), intent(in) :: kk !< Steps.
   real(R8P)                :: errors(4), orders(3)
   integer(I4P)             :: i

   do i=1, 4
      errors(i) = riccati_error(abm_name(kk), FORM_MULTISTEP, 16_I4P * 2_I4P**(i-1), 2_I4P, linear=.true.)
   enddo
   orders = observed_orders(errors)
   print '(A,3F7.3,A,ES9.2)', '        '//abm_name(kk)//' observed orders:', orders, '  finest error', errors(4)
   call check(abs(orders(3) - real(kk, R8P)) <= 0.15_R8P, abm_name(kk)//': the order k on u'' = cos(t) u, within 0.15')
   endsubroutine order_abm

   subroutine abm_converged(kk)
   !< abm-<k> and am-<k-1> with 60 iterations from the same exact history, 16 steps of u' = cos(t) u: the same
   !< implicit step (the corrector's), within 1e-13 (R4P: 1e-5).
   integer(I4P), intent(in) :: kk !< Steps.
   real(R_P)                :: fa(4), fb(4)    !< Final states.
   real(R8P)                :: ea, eb          !< Errors.
   real(R_P)                :: tol             !< Tolerance.

   ea = riccati_error(abm_name(kk), FORM_MULTISTEP, 16_I4P, 60_I4P, exact_start=.true., linear=.true., final=fa)
   eb = riccati_error(am_name(kk - 1_I4P), FORM_MULTISTEP, 16_I4P, 60_I4P, exact_start=.true., linear=.true., final=fb)
   tol = merge(1.e-13_R_P, 1.e-5_R_P, R_P == R8P)
   print '(A,ES10.2,A,2ES10.2)', '        '//abm_name(kk)//' converged against '//am_name(kk - 1_I4P)//':', &
         maxval(abs(fa - fb)), '; their errors', ea, eb
   call check(maxval(abs(fa - fb)) <= tol, abm_name(kk)//': converged, the step of '//am_name(kk - 1_I4P))
   endsubroutine abm_converged

   subroutine order_bdf(kk)
   !< bdf-<k> on u' = cos(t) u, the built-in start-up, the default iterations, four halvings of dt.
   integer(I4P), intent(in) :: kk !< Steps.
   real(R8P)                :: errors(4), orders(3)
   integer(I4P)             :: i

   do i=1, 4
      errors(i) = riccati_error(bdf_name(kk), FORM_MULTISTEP, 16_I4P * 2_I4P**(i-1), linear=.true.) ! bdf-6 meets
                                                                                                   ! round-off past 128
   enddo
   orders = observed_orders(errors)
   print '(A,3F7.3,A,ES9.2)', '        '//bdf_name(kk)//' observed orders:', orders, '  finest error', errors(4)
   call check(abs(orders(3) - real(kk, R8P)) <= 0.15_R8P, bdf_name(kk)//': the order k on u'' = cos(t) u, within 0.15')
   endsubroutine order_bdf

   subroutine order_lmm(name, p)
   !< A Nystrom or Milne–Simpson scheme (#14) on u' = cos(t) u, the built-in start-up, the default iterations, four
   !< halvings of dt from 16 steps.
   character(*), intent(in) :: name !< Scheme.
   integer(I4P), intent(in) :: p    !< Its order.
   real(R8P)                :: errors(4), orders(3)
   integer(I4P)             :: i

   do i=1, 4
      errors(i) = riccati_error(name, FORM_MULTISTEP, 16_I4P * 2_I4P**(i-1), linear=.true.)
   enddo
   orders = observed_orders(errors)
   print '(A,3F7.3,A,ES9.2)', '        '//name//' observed orders:', orders, '  finest error', errors(4)
   call check(abs(orders(3) - real(p, R8P)) <= 0.15_R8P, name//': its order on u'' = cos(t) u, within 0.15')
   endsubroutine order_lmm

   subroutine order_ab(kk)
   !< ab-<k> on the Riccati equation, the built-in start-up, four halvings of dt.
   integer(I4P), intent(in) :: kk !< Steps.
   real(R8P)                :: errors(4), orders(3)
   integer(I4P)             :: n0, i

   n0 = merge(16_I4P, 64_I4P, kk <= 3)               ! past ab-3 the coarse grids are pre-asymptotic
   do i=1, 4
      errors(i) = riccati_error(ab_name(kk), FORM_MULTISTEP, n0 * 2_I4P**(i-1))
   enddo
   orders = observed_orders(errors)
   print '(A,3F7.3,A,ES9.2)', '        '//ab_name(kk)//' observed orders:', orders, '  finest error', errors(4)
   call check(abs(orders(3) - real(kk, R8P)) <= 0.15_R8P, ab_name(kk)//': the order k on the Riccati equation, within 0.15')
   endsubroutine order_ab

   subroutine quadrature_splitting(name, tp)
   !< u_q' = q t^(q-1) in partition tp (component tp), 0 in the other, q = 1, ..., p + 1 (one cell each).
   character(*), intent(in) :: name !< Scheme.
   integer(I4P), intent(in) :: tp   !< Partition whose residual depends on time.
   type(splitting_composition) :: sc
   type(stepper)            :: st
   type(box)                :: bx
   real(R_P), pointer       :: u(:,:)=>null(), r(:,:)
   real(R_P), allocatable   :: h(:,:)
   real(R_P)                :: dt, t, tau
   integer(I4P)             :: p, m, step, k, ierr
   character(1)             :: tag

   sc = splitting(name)
   p = sc%order
   m = p + 1_I4P
   write(tag, '(I1)') tp
   allocate(h(2,m)) ; h = 0._R_P
   call dev_alloc(fptr_dev=u, ubounds=[2_I4P, m], lbounds=[1_I4P, 1_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=u, src=h)
   bx = box_interior(lb=[1_I4P, 1_I4P], ub=[2_I4P, m], ngc=0_I4P, components=.true.)
   call st%initialize(name, FORM_SPLITTING, lb=[1_I4P, 1_I4P], ub=[2_I4P, m], components=.true., &
                      partitions=reshape([1_I4P, 1_I4P, 2_I4P, 2_I4P], [2, 2]))
   dt = 1._R_P / 3._R_P ; t = 0._R_P
   do step=1, 3
      call st%begin_step(bx, u)
      do k=1, st%stages()
         call st%begin_stage(k, bx, dt, u)
         call st%rhs_register_view(r)
         tau = t + st%stage_time(k) * dt
         call split_power_residual(m, tau, merge(1._R_P, 0._R_P, st%stage_partition(k) == tp), st%stage_partition(k), r)
         call st%end_stage(k, bx, dt, u)
      enddo
      call st%finish_step(bx, dt, u)
      t = step * dt
   enddo
   call dev_memcpy_from_device(dst=h, src=u)
   call st%destroy
   call dev_free(u)
   print '(A,ES10.2,A,ES10.2)', '        '//name//', partition '//tag//' time-dependent: max |u_q(1) - 1|, q <= p:', &
                                maxval(abs(h(tp,1:p) - 1._R_P)), '; q = p + 1:', abs(h(tp,m) - 1._R_P)
   call check(maxval(abs(h(tp,1:p) - 1._R_P)) <= TOL_EXACT .and. all(h(3-tp,:) == 0._R_P), &
              name//', partition '//tag//' time-dependent: t^(q-1) integrated exactly for q <= p')
   endsubroutine quadrature_splitting

   subroutine power_residual(m, tau, r)
   !< r_q = q tau^(q-1), q = 1, ..., m.
   integer(I4P), intent(in)    :: m   !< Cells.
   real(R_P),    intent(in)    :: tau !< Time of the stage.
   real(R_P),    intent(inout) :: r(1:)
   integer(I4P)                :: q

   !$acc parallel loop independent DEVICEVAR(r)
   !$omp OMPLOOP DEVICEPTR(r)
   do q=1, m
      r(q) = q * tau**(q - 1)
   enddo
   endsubroutine power_residual

   subroutine split_power_residual(m, tau, on, part, r)
   !< The residual of partition part (component part): on q tau^(q-1), q = 1, ..., m (on = 1 for the time-dependent
   !< partition, 0 for the other).
   integer(I4P), intent(in)    :: m    !< Cells.
   real(R_P),    intent(in)    :: tau  !< Time of the flow.
   real(R_P),    intent(in)    :: on   !< 1 or 0.
   integer(I4P), intent(in)    :: part !< Partition of the flow.
   real(R_P),    intent(inout) :: r(1:,1:)
   integer(I4P)                :: q

   !$acc parallel loop independent DEVICEVAR(r)
   !$omp OMPLOOP DEVICEPTR(r)
   do q=1, m
      r(part,q) = on * q * tau**(q - 1)
   enddo
   endsubroutine split_power_residual

   subroutine order_rk(name, form)
   !< The observed order on the Riccati equation, four halvings of dt (16 to 128 steps up to order 4).
   character(*), intent(in) :: name !< Scheme.
   character(*), intent(in) :: form !< Storage form.
   type(butcher_tableau)    :: bt
   real(R8P)                :: errors(4), orders(3)
   integer(I4P)             :: p, n0, i

   bt = butcher(name)
   p = bt%order
   ! 16 to 128 steps up to order 4: the many-stage order-4 schemes are pre-asymptotic on coarser grids (lsrk-74, in 60
   ! digits: orders 5.37, 2.67, 3.29 from 4 to 32 steps, then 3.72 and 3.87); orders above 4 reach the R8P floor sooner
   n0 = merge(4_I4P, 16_I4P, p >= 5)
   ! fehlberg-34 (#14): its largest error moves in time on the coarse grids; in 40 digits 2.62, 2.84, 2.92, 2.96 from 64
   ! to 1024 steps (3.46, 1.77, 2.62 from 16): 64 to 512 steps
   if (trim(name) == SCHEME_FEHLBERG_34) n0 = 64_I4P
   do i=1, 4
      errors(i) = riccati_error(name, form, n0 * 2_I4P**(i-1))
   enddo
   orders = observed_orders(errors)
   print '(A,3F7.3,A,ES9.2)', '        '//name//' '//form//' observed orders:', orders, '  finest error', errors(4)
   if (p >= 5) then
      call check_high_order(real(errors, R_P), p, name//' '//form//' (Riccati)')
   else
      call check(orders(3) >= real(p, R8P) - 0.2_R8P, name//' '//form//': the declared order on the Riccati equation')
   endif
   endsubroutine order_rk

   function riccati_error(name, form, n, iterations, exact_start, linear, final) result(err)
   !< max over the steps and cells of |u - exact| for n steps of u' = t u² to t = 1 (with linear: u' = cos(t) u, exact
   !< u = u(0) exp(sin t)); a multistep scheme from the exact history at t <= 0 with exact_start (its levels written by
   !< the caller, the solution extended to t < 0).
   character(*), intent(in) :: name, form
   integer(I4P), intent(in) :: n   !< Steps.
   integer(I4P), intent(in), optional :: iterations !< An implicit scheme's fixed-point iterations.
   logical,      intent(in), optional :: exact_start !< The exact history, not the built-in start-up.
   logical,      intent(in), optional :: linear      !< u' = cos(t) u instead of the Riccati equation.
   real(R_P),    intent(out), optional :: final(:)   !< The state at t = 1.
   logical                  :: lin                   !< u' = cos(t) u.
   real(R8P)                :: err !< Error.
   real(R_P), pointer       :: lev(:)                !< A history level.
   real(R_P)                :: tj                    !< Its time.
   integer(I4P)             :: l, ms, mr             !< Level, the history's solution and residual levels.
   integer(I4P), parameter  :: M = 4
   type(stepper)            :: st
   type(box)                :: bx
   real(R_P), pointer       :: u(:)=>null(), us(:), r(:)
   real(R_P)                :: h(M), u0(M), dt, t, tau
   integer(I4P)             :: step, k, j, ierr

   u0 = [(0.25_R_P * j, j=1, M)]
   h = u0
   call dev_alloc(fptr_dev=u, ubounds=[M], lbounds=[1_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=u, src=h)
   bx = box_interior(lb=[1_I4P], ub=[M], ngc=0_I4P, components=.false.)
   if (present(iterations)) then
      call st%initialize(name, form, lb=[1_I4P], ub=[M], components=.false., iterations=iterations)
   else
      call st%initialize(name, form, lb=[1_I4P], ub=[M], components=.false.)
   endif
   dt = 1._R_P / real(n, R_P) ; t = 0._R_P ; err = 0._R8P
   lin = .false.
   if (present(linear)) lin = linear
   if (present(exact_start)) then
      if (exact_start) then ! level l <= ms: U(-l dt); level ms + j: R(-j dt)
         call lmm_history(lmm(name), ms, mr)
         do l=1, st%history_levels()
            tj = -real(merge(l, l - ms, l <= ms), R_P) * dt
            h = exact_solution(u0, tj, lin)
            if (l > ms) then
               if (lin) then
                  h = cos(tj) * h
               else
                  h = tj * h**2
               endif
            endif
            call st%history_view(lev, l)
            call dev_memcpy_to_device(dst=lev, src=h)
         enddo
         call st%resume_history(dt)
      endif
   endif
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
         tau = t + st%stage_time(k) * dt
         if (lin) then
            call cos_residual(M, tau, us, r)
         else
            call riccati_residual(M, tau, us, r)
         endif
         call st%end_stage(k, bx, dt, u)
      enddo
      call st%finish_step(bx, dt, u)
      t = step * dt
      call dev_memcpy_from_device(dst=h, src=u)
      err = max(err, real(maxval(abs(h - exact_solution(u0, t, lin))), R8P))
   enddo
   if (present(final)) final = h
   call st%destroy
   call dev_free(u)
   endfunction riccati_error

   pure function exact_solution(u0, tt, lin) result(ue)
   !< The exact solution of riccati_error's problem at tt: 1/(1/u0 - tt²/2), or u0 exp(sin tt) (lin).
   real(R_P), intent(in) :: u0(:)        !< Initial values.
   real(R_P), intent(in) :: tt           !< Time.
   logical,   intent(in) :: lin          !< u' = cos(t) u.
   real(R_P)             :: ue(size(u0)) !< Solution.

   if (lin) then
      ue = u0 * exp(sin(tt))
   else
      ue = 1._R_P / (1._R_P / u0 - tt**2 / 2._R_P)
   endif
   endfunction exact_solution

   subroutine cos_residual(m, tau, us, r)
   !< r = cos(tau) us.
   integer(I4P), intent(in)    :: m   !< Cells.
   real(R_P),    intent(in)    :: tau !< Time of the stage.
   real(R_P),    intent(in)    :: us(1:)
   real(R_P),    intent(inout) :: r(1:)
   integer(I4P)                :: j
   real(R_P)                   :: c   !< cos(tau).

   c = cos(tau)
   !$acc parallel loop independent DEVICEVAR(us, r)
   !$omp OMPLOOP DEVICEPTR(us, r)
   do j=1, m
      r(j) = c * us(j)
   enddo
   endsubroutine cos_residual

   subroutine riccati_residual(m, tau, us, r)
   !< r = tau us².
   integer(I4P), intent(in)    :: m   !< Cells.
   real(R_P),    intent(in)    :: tau !< Time of the stage.
   real(R_P),    intent(in)    :: us(1:)
   real(R_P),    intent(inout) :: r(1:)
   integer(I4P)                :: j

   !$acc parallel loop independent DEVICEVAR(us, r)
   !$omp OMPLOOP DEVICEPTR(us, r)
   do j=1, m
      r(j) = tau * us(j)**2
   enddo
   endsubroutine riccati_residual

   subroutine order_splitting(name, tp)
   !< The observed order on the forced oscillator with partition tp time-dependent, four halvings of dt.
   character(*), intent(in) :: name !< Scheme.
   integer(I4P), intent(in) :: tp   !< Partition whose residual depends on time.
   type(splitting_composition) :: sc
   real(R8P)                :: errors(4), orders(3)
   integer(I4P)             :: p, n0, i
   character(1)             :: tag

   sc = splitting(name)
   p = sc%order
   write(tag, '(I1)') tp
   n0 = merge(4_I4P, 16_I4P, p >= 4)
   if (p >= 6) n0 = 2_I4P   ! order 6 reaches the R8P floor sooner: its finest step keeps the error near 1e-11
   do i=1, 4
      errors(i) = forced_error(name, tp, n0 * 2_I4P**(i-1))
   enddo
   orders = observed_orders(errors)
   print '(A,3F7.3,A,ES9.2)', '        '//name//', partition '//tag//' time-dependent, observed orders:', orders, &
                              '  finest error', errors(4)
   call check(orders(3) >= real(p, R8P) - 0.2_R8P, name//', partition '//tag//' time-dependent: the declared order')
   endsubroutine order_splitting

   function forced_error(name, tp, n) result(err)
   !< max over the steps of |(x, y) - exact| for n steps to t = 1 of the forced oscillator, partition tp forced:
   !< tp = 2: x' = y, y' = -x - 3 sin 2t, (x, y)(0) = (0, 2), exact (sin 2t, 2 cos 2t);
   !< tp = 1: x' = y + 3 sin 2t, y' = -x, (x, y)(0) = (-2, 0), exact (-2 cos 2t, sin 2t).
   character(*), intent(in) :: name
   integer(I4P), intent(in) :: tp  !< Forced partition.
   integer(I4P), intent(in) :: n   !< Steps.
   real(R8P)                :: err !< Error.
   type(stepper)            :: st
   type(box)                :: bx
   real(R_P), pointer       :: u(:,:)=>null(), r(:,:)
   real(R_P)                :: h(2,1), ex(2), dt, t, tau
   integer(I4P)             :: step, k, ierr

   h(:,1) = merge([0._R_P, 2._R_P], [-2._R_P, 0._R_P], tp == 2)
   call dev_alloc(fptr_dev=u, ubounds=[2_I4P, 1_I4P], lbounds=[1_I4P, 1_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=u, src=h)
   bx = box_interior(lb=[1_I4P, 1_I4P], ub=[2_I4P, 1_I4P], ngc=0_I4P, components=.true.)
   call st%initialize(name, FORM_SPLITTING, lb=[1_I4P, 1_I4P], ub=[2_I4P, 1_I4P], components=.true., &
                      partitions=reshape([1_I4P, 1_I4P, 2_I4P, 2_I4P], [2, 2]))
   dt = 1._R_P / real(n, R_P) ; t = 0._R_P ; err = 0._R8P
   do step=1, n
      call st%begin_step(bx, u)
      do k=1, st%stages()
         call st%begin_stage(k, bx, dt, u)
         call st%rhs_register_view(r)
         tau = t + st%stage_time(k) * dt
         call forced_residual(tp, st%stage_partition(k), tau, u, r)
         call st%end_stage(k, bx, dt, u)
      enddo
      call st%finish_step(bx, dt, u)
      t = step * dt
      call dev_memcpy_from_device(dst=h, src=u)
      ex = merge([sin(2*t), 2*cos(2*t)], [-2*cos(2*t), sin(2*t)], tp == 2)
      err = max(err, real(maxval(abs(h(:,1) - ex)), R8P))
   enddo
   call st%destroy
   call dev_free(u)
   endfunction forced_error

   subroutine forced_residual(tp, part, tau, u, r)
   !< The residual of partition part: x' = y (+ 3 sin 2tau if tp = 1), y' = -x (- 3 sin 2tau if tp = 2).
   integer(I4P), intent(in)    :: tp, part
   real(R_P),    intent(in)    :: tau
   real(R_P),    intent(in)    :: u(1:,1:)
   real(R_P),    intent(inout) :: r(1:,1:)
   real(R_P)                   :: f
   integer(I4P)                :: j

   f = 3._R_P * sin(2._R_P * tau)
   !$acc parallel loop independent DEVICEVAR(u, r)
   !$omp OMPLOOP DEVICEPTR(u, r)
   do j=1, 1
      if (part == 1) then
         r(1,j) = u(2,j) + merge(f, 0._R_P, tp == 1)
      else
         r(2,j) = -u(1,j) - merge(f, 0._R_P, tp == 2)
      endif
   enddo
   endsubroutine forced_residual
endprogram selah_test_nonautonomous
