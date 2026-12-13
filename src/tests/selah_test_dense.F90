!< SELAH test: output between the step ends, on the host or the device: continuous extensions and Hermite.

#include "fundal.H"
program selah_test_dense
!< SELAH test: output between the step ends, on the host or the device: continuous extensions and Hermite.
!<
!< The equation u' = -u^2 (u = u0 / (1 + u0 t)) on a rank-1 field of M cells, u0 = 0.5 .. 1.375, one ghost cell each
!< side; one step of dt from t = 0, then the output at theta = 0, 0.1, ..., 1:
!<+ **The ends.** dense_output at theta = 1 is q^{n+1} within 4 eps, at theta = 0 q^n within 64 eps (the latter
!<  sums the step back from q^{n+1}).
!<+ **The order.** The largest error over theta of the output against the exact solution, from one step of q^n exact,
!<  is the extension's local error, of order dense_order + 1: observed on dt = 0.2, 0.1, 0.05, 0.025 within 0.2.
!<+ **Hermite.** hermite_output of every Runge-Kutta scheme of order 3 or more (the residual at t^{n+1} the last
!<  stage's for a first-same-as-last scheme, the caller's otherwise): the ends as above, its local error of order 4
!<  (a cubic) within 0.2.
!<+ **Output costs no step.** An adaptive dopri-54 run (the PI controller, tolerance 1e-8) over [0, 1] takes the same
!<  steps, bitwise, with 100 dense outputs between its steps as without (#11 G3).
!<+ **ab-k.** dense_output in the multistep form: ab-1 .. ab-8 with their built-in start-up, the output at theta = 1/2
!<  of every step of the scheme. On u' = k t^(k-1) the interpolant reproduces u = t^k to 1000 eps, shifted by the
!<  start-up's error as the step ends are (a starter of lower order than k leaves a constant shift on u' = f(t)); on
!<  u' = -u^2 over [0, 1] the largest error has order k within 0.4 on 64 and 128 steps (pre-asymptotic, the start-up's
!<  error: 7.63 for ab-8, from 5.1 on 16 and 32 steps). The output is one kernel since #15 2.4 (the copy and k axpy
!<  term by term): after restart_history() halfway, once the start-up has run again, the interpolant still reproduces
!<  u = t^k to 1000 eps, for every k (the ring wraps every k steps in every run).
use penf, only : I4P, I8P, R8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
implicit none
integer(I4P), parameter :: M = 8 !< Interior cells.
integer                 :: s     !< Counter.
type(butcher_tableau)   :: bt0   !< A scheme's tableau.

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
call extension(SCHEME_DOPRI_54)
do s=1, size(RK_SCHEMES)
   bt0 = butcher(trim(RK_SCHEMES(s)))
   if (bt0%order >= 3_I4P) call hermite(trim(RK_SCHEMES(s)))
enddo
do s=1, 8
   call ab_interpolant(int(s, I4P))
enddo
call steps_unchanged

if (failures > 0) error stop 'selah_test_dense: failed'
print '(A)', 'selah_test_dense: ok'

contains
   subroutine extension(name)
   !< The continuous extension of a scheme with b_dense: its ends and its order.
   character(*), intent(in) :: name
   type(butcher_tableau)    :: bt
   real(R_P)                :: err(4), o, dt
   real(R_P)                :: h0(0:M+1), h1(0:M+1), hu(0:M+1)
   integer(I4P)             :: k

   bt = butcher(name)
   call one_step(name, 0.1_R_P, h0, h1, hu, 1._R_P, .false.)
   call check(maxval(abs(hu(1:M) - h1(1:M))) <= 4._R_P * epsilon(1._R_P) * maxval(abs(h1(1:M))), &
              name//': theta = 1 gives q^{n+1} within 4 eps')
   call one_step(name, 0.1_R_P, h0, h1, hu, 0._R_P, .false.)
   call check(maxval(abs(hu(1:M) - h0(1:M))) <= 64._R_P * epsilon(1._R_P) * maxval(abs(h0(1:M))), &
              name//': theta = 0 gives q^n within 64 eps')
#if !defined _R_P_IS_R4P
   do k=1, 4
      dt = 0.2_R_P / 2._R_P**(k-1)
      err(k) = uniform_error(name, dt, .false.)
   enddo
   o = log(err(3) / err(4)) / log(2._R_P)
   print '(A,4ES11.3,A,F7.3)', '        '//name//': largest error over theta at dt = 0.2 .. 0.025', err, &
                               '; observed order', o
   call check(abs(o - real(bt%dense_order + 1, R_P)) <= 0.2_R_P, &
              name//': the extension''s local error has order dense_order + 1, within 0.2')
#endif
   endsubroutine extension

   subroutine hermite(name)
   !< hermite_output: its ends and its order.
   character(*), intent(in) :: name
   real(R_P)                :: err(3), o, h0(0:M+1), h1(0:M+1), hu(0:M+1)
   integer(I4P)             :: k

   call one_step(name, 0.1_R_P, h0, h1, hu, 1._R_P, .true.)
   call check(maxval(abs(hu(1:M) - h1(1:M))) <= 4._R_P * epsilon(1._R_P) * maxval(abs(h1(1:M))), &
              name//': Hermite at theta = 1 gives q^{n+1} within 4 eps')
   call one_step(name, 0.1_R_P, h0, h1, hu, 0._R_P, .true.)
   call check(maxval(abs(hu(1:M) - h0(1:M))) <= 64._R_P * epsilon(1._R_P) * maxval(abs(h0(1:M))), &
              name//': Hermite at theta = 0 gives q^n within 64 eps')
#if !defined _R_P_IS_R4P
   do k=1, 3
      err(k) = uniform_error(name, 0.05_R_P / 2._R_P**(k-1), .true.)
   enddo
   o = log(err(2) / err(3)) / log(2._R_P)
   print '(A,3ES11.3,A,F7.3)', '        '//name//': Hermite, largest error over theta at dt = 0.05 .. 0.0125', err, &
                               '; observed order', o
   call check(abs(o - 4._R_P) <= 0.2_R_P, name//': Hermite''s local error has order 4, within 0.2')
#endif
   endsubroutine hermite

   subroutine steps_unchanged
   !< The step sequence of an adaptive run, with and without 100 output times.
   real(R_P) :: dts0(200), dts1(200)
   integer   :: n0, n1

   call adaptive_run(.false., dts0, n0) ; call adaptive_run(.true., dts1, n1)
   print '(A,I4,A,I4)', '        adaptive dopri-54: steps without output', n0, ', with 100 outputs', n1
   call check(n0 == n1 .and. all(dts0(1:n0) == dts1(1:n1)), 'dense output: the same steps, bitwise, with 100 outputs')
   endsubroutine steps_unchanged

   subroutine adaptive_run(output, dts, n)
   !< dopri-54 with the PI controller on u' = -u^2 over [0, 1]; with output, the solution at t = 0.01, 0.02, .., 1.
   logical,   intent(in)  :: output
   real(R_P), intent(out) :: dts(:)
   integer,   intent(out) :: n
   type(stepper)          :: st
   type(step_controller)  :: ctl
   type(box)              :: bx
   real(R_P), pointer     :: u(:)=>null(), v(:)=>null(), us(:), r(:)
   real(R_P)              :: h0(0:M+1), t, dt, dt_try, emax, esum
   integer(I8P)           :: ncells
   integer(I4P)           :: j, k, ierr, iout
   logical                :: accept

   h0 = 0._R_P
   h0(1:M) = [(0.375_R_P + 0.125_R_P * j, j=1, M)]
   call dev_alloc(fptr_dev=u, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=v, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=u, src=h0) ; call dev_memcpy_to_device(dst=v, src=h0)
   bx = box_interior(lb=[0_I4P], ub=[M+1], ngc=1_I4P, components=.false.)
   call st%initialize(SCHEME_DOPRI_54, FORM_BUTCHER, lb=[0_I4P], ub=[M+1], components=.false.)
   call ctl%initialize(CONTROL_PI, 4_I4P)
   t = 0._R_P ; dt = 1.e-2_R_P ; n = 0 ; iout = 1
   do while (t < 1._R_P .and. n < size(dts))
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
         call minus_square(us, r)
         call st%end_stage(k, bx, dt_try, u)
      enddo
      call st%step_error(bx, dt_try, u, 1.e-8_R_P, 1.e-8_R_P, emax, esum, ncells)
      call ctl%propose(dt_try, emax, dt, accept)
      if (accept) then
         call st%finish_step(bx, dt_try, u)
         n = n + 1 ; dts(n) = dt_try
         do while (output .and. iout <= 100)
            if (0.01_R_P * iout > t + dt_try) exit
            call st%dense_output((0.01_R_P * iout - t) / dt_try, bx, dt_try, u, v)
            iout = iout + 1
         enddo
         t = t + dt_try
      endif
   enddo
   call st%destroy
   call dev_free(u) ; call dev_free(v)
   endsubroutine adaptive_run

   subroutine ab_interpolant(k)
   !< ab-k's interpolant through dense_output, over [0, 1] at a fixed step.
   integer(I4P), intent(in) :: k
   real(R_P)                :: err(2), o, e

   e = ab_run(k, 16_I4P, .true.)
   print '(A,I1,A,ES11.3)', '        ab-', k, ': u'' = k t^(k-1), the largest output error', e
   call check(e <= 1.e3_R_P * epsilon(1._R_P), &
              ab_name(k)//': the interpolant reproduces u = t^k, shifted as the step ends (to 1000 eps)')
   e = ab_run(k, 32_I4P, .true., restart_at=16_I4P)
   call check(e <= 1.e3_R_P * epsilon(1._R_P), &
              ab_name(k)//': after restart_history() halfway, the same (to 1000 eps)')
   err(1) = ab_run(k, 64_I4P, .false.) ; err(2) = ab_run(k, 128_I4P, .false.)
   o = log(err(1) / err(2)) / log(2._R_P)
   print '(A,I1,A,2ES11.3,A,F7.3)', '        ab-', k, ': largest output error, 64 and 128 steps', err, &
                                    '; observed order', o
#if !defined _R_P_IS_R4P
   call check(abs(o - real(k, R_P)) <= 0.4_R_P, ab_name(k)//': the interpolant has order k, within 0.4 (pre-asymptotic: '// &
              'the start-up''s error)')
#else
   call check(err(2) < 1.e-2_R_P, ab_name(k)//': the interpolant within 1e-2 (R4P: no order)')
#endif
   endsubroutine ab_interpolant

   real(R_P) function ab_run(k, n, poly, restart_at) result(e)
   !< ab-k on u' = -u^2 over [0, 1] (or u' = k t^(k-1), u = t^k, if poly), n steps; the largest error of the output at
   !< theta = 1/2 of every step whose history is ready; with restart_at, restart_history() before that step.
   integer(I4P), intent(in)           :: k, n
   logical,      intent(in)           :: poly
   integer(I4P), intent(in), optional :: restart_at
   type(stepper)            :: st
   type(box)                :: bx
   real(R_P), pointer       :: u(:)=>null(), v(:)=>null(), us(:), r(:)
   real(R_P)                :: h0(0:M+1), h1(0:M+1), hu(0:M+1), dt, t
   integer(I4P)             :: j, step, kk, ierr
   logical                  :: fresh

   h0 = 0._R_P
   h0(1:M) = [(0.375_R_P + 0.125_R_P * j, j=1, M)]
   if (poly) h0 = 0._R_P
   call dev_alloc(fptr_dev=u, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=v, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=u, src=h0) ; call dev_memcpy_to_device(dst=v, src=h0)
   bx = box_interior(lb=[0_I4P], ub=[M+1], ngc=1_I4P, components=.false.)
   call st%initialize(ab_name(k), FORM_MULTISTEP, lb=[0_I4P], ub=[M+1], components=.false.)
   dt = 1._R_P / n ; t = 0._R_P ; e = 0._R_P
   do step=1, n
      if (present(restart_at)) then
         if (step == restart_at) call st%restart_history()
      endif
      call st%begin_step(bx, u)
      do kk=1, st%stages()
         call st%begin_stage(kk, bx, dt, u)
         if (st%stage_state_is_q(kk)) then
            us => u
         else
            call st%stage_state_view(us)
         endif
         call st%rhs_register_view(r)
         if (poly) then
            call fill_r(real(k, R_P) * (t + st%stage_time(kk) * dt)**(k-1), r)
         else
            call minus_square(us, r)
         endif
         call st%end_stage(kk, bx, dt, u)
      enddo
      call st%finish_step(bx, dt, u)
      fresh = .false. ! within the k steps after the restart: the start-up's history again
      if (present(restart_at)) fresh = step >= restart_at .and. step < restart_at + k
      if (st%history_is_ready() .and. step > k .and. .not. fresh) then
         call st%dense_output(0.5_R_P, bx, dt, u, v)
         call dev_memcpy_from_device(dst=hu, src=v)
         if (poly) then ! u' = f(t): the start-up's error is a constant shift of every U^n, so the interpolant's too
            call dev_memcpy_from_device(dst=h1, src=u)
            e = max(e, maxval(abs(hu(1:M) - (t + 0.5_R_P * dt)**k - (h1(1:M) - (t + dt)**k))))
         else
            e = max(e, maxval(abs(hu(1:M) - h0(1:M) / (1._R_P + h0(1:M) * (t + 0.5_R_P * dt)))))
         endif
      endif
      t = t + dt
   enddo
   call st%destroy
   call dev_free(u) ; call dev_free(v)
   endfunction ab_run

   real(R_P) function uniform_error(name, dt, herm) result(e)
   !< The largest error of the output over theta = 0, 0.1, ..., 1 and the cells, one step of dt from the exact q^n.
   character(*), intent(in) :: name
   real(R_P),    intent(in) :: dt
   logical,      intent(in) :: herm
   real(R_P)                :: h0(0:M+1), h1(0:M+1), hu(0:M+1), theta
   integer(I4P)             :: i

   e = 0._R_P
   do i=0, 10
      theta = 0.1_R_P * i
      call one_step(name, dt, h0, h1, hu, theta, herm)
      e = max(e, maxval(abs(hu(1:M) - h0(1:M) / (1._R_P + h0(1:M) * theta * dt))))
   enddo
   endfunction uniform_error

   subroutine one_step(name, dt, h0, h1, hu, theta, herm)
   !< One step of u' = -u^2 from t = 0 (q^n = h0), q^{n+1} in h1, the output at theta in hu (Hermite's if herm).
   character(*), intent(in)  :: name
   real(R_P),    intent(in)  :: dt, theta
   logical,      intent(in)  :: herm
   real(R_P),    intent(out) :: h0(0:M+1), h1(0:M+1), hu(0:M+1)
   type(stepper)             :: st
   type(box)                 :: bx
   real(R_P), pointer        :: u(:)=>null(), v(:)=>null(), w(:)=>null(), us(:), r(:)
   integer(I4P)              :: j, k, ierr

   h0 = 0._R_P
   h0(1:M) = [(0.375_R_P + 0.125_R_P * j, j=1, M)]
   call dev_alloc(fptr_dev=u, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=v, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=u, src=h0) ; call dev_memcpy_to_device(dst=v, src=h0)
   bx = box_interior(lb=[0_I4P], ub=[M+1], ngc=1_I4P, components=.false.)
   call st%initialize(name, FORM_BUTCHER, lb=[0_I4P], ub=[M+1], components=.false.)
   call st%begin_step(bx, u)
   do k=1, st%stages()
      call st%begin_stage(k, bx, dt, u)
      if (st%stage_state_is_q(k)) then
         us => u
      else
         call st%stage_state_view(us)
      endif
      call st%rhs_register_view(r)
      call minus_square(us, r)
      call st%end_stage(k, bx, dt, u)
   enddo
   call st%finish_step(bx, dt, u)
   if (.not. herm) then
      call st%dense_output(theta, bx, dt, u, v)
   elseif (st%first_same_as_last()) then
      call st%hermite_output(theta, bx, dt, u, v)
   else
      call dev_alloc(fptr_dev=w, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
      call minus_square(u, w)                                    ! the caller's residual at t^{n+1}
      call st%hermite_output(theta, bx, dt, u, v, r_end=w)
      call dev_free(w)
   endif
   call dev_memcpy_from_device(dst=h1, src=u) ; call dev_memcpy_from_device(dst=hu, src=v)
   call st%destroy
   call dev_free(u) ; call dev_free(v)
   endsubroutine one_step

   subroutine fill_r(val, r)
   !< r = val in the interior.
   real(R_P), intent(in)    :: val
   real(R_P), intent(inout) :: r(0:)
   integer(I4P)             :: j

   !$acc parallel loop independent DEVICEVAR(r)
   !$omp OMPLOOP DEVICEPTR(r)
   do j=1, M
      r(j) = val
   enddo
   endsubroutine fill_r

   subroutine minus_square(us, r)
   !< r = -us^2 in the interior.
   real(R_P), intent(in)    :: us(0:)
   real(R_P), intent(inout) :: r(0:)
   integer(I4P)             :: j

   !$acc parallel loop independent DEVICEVAR(us, r)
   !$omp OMPLOOP DEVICEPTR(us, r)
   do j=1, M
      r(j) = -us(j)**2
   enddo
   endsubroutine minus_square
endprogram selah_test_dense
