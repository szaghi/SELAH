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
use penf, only : I4P, R8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
implicit none
integer(I4P), parameter :: M = 8 !< Interior cells.

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
call extension(SCHEME_DOPRI_54)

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
   call one_step(name, 0.1_R_P, h0, h1, hu, 1._R_P)
   call check(maxval(abs(hu(1:M) - h1(1:M))) <= 4._R_P * epsilon(1._R_P) * maxval(abs(h1(1:M))), &
              name//': theta = 1 gives q^{n+1} within 4 eps')
   call one_step(name, 0.1_R_P, h0, h1, hu, 0._R_P)
   call check(maxval(abs(hu(1:M) - h0(1:M))) <= 64._R_P * epsilon(1._R_P) * maxval(abs(h0(1:M))), &
              name//': theta = 0 gives q^n within 64 eps')
#if !defined _R_P_IS_R4P
   do k=1, 4
      dt = 0.2_R_P / 2._R_P**(k-1)
      err(k) = uniform_error(name, dt)
   enddo
   o = log(err(3) / err(4)) / log(2._R_P)
   print '(A,4ES11.3,A,F7.3)', '        '//name//': largest error over theta at dt = 0.2 .. 0.025', err, &
                               '; observed order', o
   call check(abs(o - real(bt%dense_order + 1, R_P)) <= 0.2_R_P, &
              name//': the extension''s local error has order dense_order + 1, within 0.2')
#endif
   endsubroutine extension

   real(R_P) function uniform_error(name, dt) result(e)
   !< The largest error of the output over theta = 0, 0.1, ..., 1 and the cells, one step of dt from the exact q^n.
   character(*), intent(in) :: name
   real(R_P),    intent(in) :: dt
   real(R_P)                :: h0(0:M+1), h1(0:M+1), hu(0:M+1), theta
   integer(I4P)             :: i

   e = 0._R_P
   do i=0, 10
      theta = 0.1_R_P * i
      call one_step(name, dt, h0, h1, hu, theta)
      e = max(e, maxval(abs(hu(1:M) - h0(1:M) / (1._R_P + h0(1:M) * theta * dt))))
   enddo
   endfunction uniform_error

   subroutine one_step(name, dt, h0, h1, hu, theta)
   !< One step of u' = -u^2 from t = 0 (q^n = h0), q^{n+1} in h1, the output at theta in hu.
   character(*), intent(in)  :: name
   real(R_P),    intent(in)  :: dt, theta
   real(R_P),    intent(out) :: h0(0:M+1), h1(0:M+1), hu(0:M+1)
   type(stepper)             :: st
   type(box)                 :: bx
   real(R_P), pointer        :: u(:)=>null(), v(:)=>null(), us(:), r(:)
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
   call st%dense_output(theta, bx, dt, u, v)
   call dev_memcpy_from_device(dst=h1, src=u) ; call dev_memcpy_from_device(dst=hu, src=v)
   call st%destroy
   call dev_free(u) ; call dev_free(v)
   endsubroutine one_step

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
