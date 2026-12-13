!< SELAH: a stepper on the host and a stepper on the device in one device program (#15 5.1, D6).

#include "fundal.H"

program selah_test_host_instance
!< SELAH: a stepper on the host and a stepper on the device in one device program (#15 5.1, D6).
!<
!< ADAM's FLUME integrates a few sink particles (at most 64) next to its device fields: their stepper belongs on the
!< host, where moving them to the device and back each step costs more than the step. `initialize(on_device=.false.)`
!< keeps that stepper's registers and coefficients in host memory and runs its kernels on the host (the box's
!< on_device, `if()` on every kernel): no copy, no device allocation.
!<
!<+ **Host against device.** Every Runge-Kutta scheme in the Butcher form, and the two-register forms (Shu-Osher,
!<  Ketcheson, Williamson 2N, KCL 2R+), 3 steps of 1/16 of the flux-form advection of sin(2 pi x) (GIDEON's centred
!<  face values): the host instance's solution against the device instance's, the count of the bitwise-equal values
!<  printed, every value within 1000 eps of it (the host and the device round the same sums; nvfortran's device code
!<  may contract them into FMAs).
!<+ **The device instance unchanged.** The device stepper, run while the host one is alive, gives the solution of the
!<  same device stepper run alone, bit for bit.
!<
!< A host build runs both instances on the host: every value bitwise equal.
!<
!< Usage: selah_test_host_instance            the comparisons above
!<        selah_test_host_instance host N     N steps of the host instance alone (ssp-54), for a profiler: with 3 and
!<                                            300 steps, the device copies and allocations counted are the same
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
use gideon, only : gideon_fv_face_c2

implicit none
integer(I4P), parameter :: NI=16, NB=4, NGC=1                 !< Cells per block, blocks, ghosts.
real(R_P),    parameter :: PI = acos(-1._R_P)
real(R_P),    parameter :: DX = 1._R_P / real(NI*NB, R_P)     !< Cell size.
real(R_P),    parameter :: DT = 1._R_P / 1024._R_P            !< Step (CFL 1/16).
integer(I4P), parameter :: LB(5) = [1, 0, 0, 0, 1], UB(5) = [1, NI+1, 2, 2, NB] !< Field bounds.
integer(I4P)            :: s, nbit, ntot
character(16)           :: arg

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
print '(A)', 'device build'
#endif
if (command_argument_count() >= 2) then
   call get_command_argument(1, arg)
   if (trim(arg) == 'host') then
      call get_command_argument(2, arg) ; read(arg, *) s
      call host_alone(s)
      stop
   endif
endif
nbit = 0 ; ntot = 0
do s=1, size(RK_SCHEMES)
   call compare(trim(RK_SCHEMES(s)), FORM_BUTCHER)
enddo
call compare(SCHEME_SSP_33, FORM_SHU_OSHER_2R)
call compare(SCHEME_SSP_43, FORM_SHU_OSHER_2R)
call compare(SCHEME_SSP_104, FORM_KETCHESON_2R)
call compare(SCHEME_LSRK_54, FORM_WILLIAMSON_2N)
call compare(SCHEME_KCL_54_2R, FORM_KCL_2R)
print '(A,I0,A,I0,A)', 'host instance: ', nbit, ' of ', ntot, ' values bitwise equal to the device instance''s'
if (failures > 0) error stop 'selah_test_host_instance: failures'
print '(A)', 'selah_test_host_instance: all passed'

contains
   subroutine compare(scheme, form)
   !< 3 steps by a device stepper alone, then by a device and a host stepper side by side.
   character(*), intent(in) :: scheme, form
   type(stepper)            :: sd, sh
   type(box)                :: bx
   real(R_P), pointer       :: qr_d(:,:,:,:,:)=>null(), qd_d(:,:,:,:,:)=>null()
   real(R_P), pointer       :: qh(:,:,:,:,:)=>null()
   real(R_P), allocatable   :: qr(:,:,:,:,:), qd(:,:,:,:,:)
   real(R_P)                :: scale, worst
   integer(I4P)             :: step, n

   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, NI, 1_I4P, 1_I4P, NGC, NB)
   allocate(qr(1:1,0:NI+1,0:2,0:2,1:NB), qd(1:1,0:NI+1,0:2,0:2,1:NB))
   call field(qr_d) ; call field(qd_d)
   allocate(qh(1:1,0:NI+1,0:2,0:2,1:NB)) ; call initial(qh)
   ! the device stepper alone: the reference
   call sd%initialize(scheme, form, lb=LB, ub=UB)
   do step=1, 3
      call device_step(sd, bx, qr_d)
   enddo
   call sd%destroy
   ! a device and a host stepper side by side
   call sd%initialize(scheme, form, lb=LB, ub=UB)
   call sh%initialize(scheme, form, lb=LB, ub=UB, on_device=.false.)
   do step=1, 3
      call device_step(sd, bx, qd_d)
      call host_step(sh, bx, qh)
   enddo
   call dev_memcpy_from_device(dst=qr, src=qr_d) ; call dev_memcpy_from_device(dst=qd, src=qd_d)
   call check(all(qd == qr), scheme//' '//form//': the device instance beside a host one == alone, bit for bit')
   scale = maxval(abs(qd(1,1:NI,1,1,:)))
   worst = maxval(abs(qh(1,1:NI,1,1,:) - qd(1,1:NI,1,1,:))) / scale
   n = count(qh(1,1:NI,1,1,:) == qd(1,1:NI,1,1,:))
   nbit = nbit + n ; ntot = ntot + NI * NB
   call check(worst <= 1000._R_P * epsilon(1._R_P), scheme//' '//form//': the host instance within 1000 eps of the device''s')
   call sd%destroy ; call sh%destroy
   call dev_free(qr_d) ; call dev_free(qd_d) ; deallocate(qh)
   endsubroutine compare

   subroutine host_alone(nsteps)
   !< nsteps of ssp-54 by the host instance alone: no device copy, no device allocation per step (#15 5.1).
   integer(I4P), intent(in) :: nsteps
   type(stepper)            :: sh
   type(box)                :: bx
   real(R_P), pointer       :: qh(:,:,:,:,:)=>null()
   integer(I4P)             :: step

   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, NI, 1_I4P, 1_I4P, NGC, NB)
   allocate(qh(1:1,0:NI+1,0:2,0:2,1:NB)) ; call initial(qh)
   call sh%initialize(SCHEME_SSP_54, FORM_BUTCHER, lb=LB, ub=UB, on_device=.false.)
   do step=1, nsteps
      call host_step(sh, bx, qh)
   enddo
   print '(A,I0,A,ES12.5)', 'host instance alone, ', nsteps, ' steps: max |q| ', maxval(abs(qh(1,1:NI,1,1,:)))
   call sh%destroy ; deallocate(qh)
   endsubroutine host_alone

   subroutine device_step(st, bx, q_d)
   !< One step on the device: the caller's loops are device loops.
   type(stepper),      intent(inout) :: st
   type(box),          intent(in)    :: bx
   real(R_P), pointer, intent(inout) :: q_d(:,:,:,:,:)
   real(R_P), pointer                :: u_d(:,:,:,:,:), r_d(:,:,:,:,:)
   integer(I4P)                      :: k

   call st%begin_step(bx, q_d)
   do k=1, st%stages()
      call st%begin_stage(k, bx, DT, q_d)
      if (st%stage_state_is_q(k)) then
         u_d => q_d
      else
         u_d => st%stage_state()
      endif
      r_d => st%rhs_register()
      call ghosts_device(u_d)
      call residual_device(u_d, r_d)
      call st%end_stage(k, bx, DT, q_d)
   enddo
   call st%finish_step(bx, DT, q_d)
   endsubroutine device_step

   subroutine host_step(st, bx, q)
   !< One step on the host: the stepper's memory and kernels and the caller's loops.
   type(stepper),      intent(inout) :: st
   type(box),          intent(in)    :: bx
   real(R_P), pointer, intent(inout) :: q(:,:,:,:,:)
   real(R_P), pointer                :: u(:,:,:,:,:), r(:,:,:,:,:)
   integer(I4P)                      :: k

   call st%begin_step(bx, q)
   do k=1, st%stages()
      call st%begin_stage(k, bx, DT, q)
      if (st%stage_state_is_q(k)) then
         u => q
      else
         u => st%stage_state()
      endif
      r => st%rhs_register()
      call ghosts_host(u)
      call residual_host(u, r)
      call st%end_stage(k, bx, DT, q)
   enddo
   call st%finish_step(bx, DT, q)
   endsubroutine host_step

   subroutine initial(q)
   !< sin(2 pi x) in the cells, 0 in the ghost cells.
   real(R_P), intent(out) :: q(1:,0:,0:,0:,1:)
   real(R_P)              :: x
   integer(I4P)           :: b, i

   q = 0._R_P
   do b=1, NB
      do i=1, NI
         x = (real((b-1)*NI + i, R_P) - 0.5_R_P) * DX
         q(1,i,1,1,b) = sin(2._R_P*PI*x)
      enddo
   enddo
   endsubroutine initial

   subroutine field(q_d)
   !< The initial field on the device.
   real(R_P), pointer, intent(inout) :: q_d(:,:,:,:,:)
   real(R_P)                         :: q(1:1,0:NI+1,0:2,0:2,1:NB)
   integer(I4P)                      :: ierr

   call initial(q)
   call dev_alloc(fptr_dev=q_d, ubounds=UB, lbounds=LB, ierr=ierr)
   call dev_memcpy_to_device(dst=q_d, src=q)
   endsubroutine field

   subroutine ghosts_device(u)
   !< Periodic ghost fill along i, on the device.
   real(R_P), intent(inout) :: u(1:,0:,0:,0:,1:)
   integer(I4P)             :: b, bl, br

   !$acc parallel loop independent DEVICEVAR(u) private(bl, br)
   !$omp OMPLOOP DEVICEPTR(u) private(bl, br)
   do b=1, NB
      bl = b - 1 ; if (bl < 1) bl = NB
      br = b + 1 ; if (br > NB) br = 1
      u(1,0,1,1,b) = u(1,NI,1,1,bl)
      u(1,NI+1,1,1,b) = u(1,1,1,1,br)
   enddo
   endsubroutine ghosts_device

   subroutine residual_device(u, r)
   !< The flux-form residual, the face values gideon_fv_face_c2, on the device.
   real(R_P), intent(in)    :: u(1:,0:,0:,0:,1:)
   real(R_P), intent(inout) :: r(1:,0:,0:,0:,1:)
   integer(I4P)             :: b, i
   real(R_P)                :: w(0:1), fl, fr

   !$acc parallel loop independent collapse(2) DEVICEVAR(u, r) private(w, fl, fr)
   !$omp OMPLOOP collapse(2) DEVICEPTR(u, r) private(w, fl, fr)
   do b=1, NB
      do i=1, NI
         w(0) = u(1,i-1,1,1,b) ; w(1) = u(1,i,1,1,b)   ; call gideon_fv_face_c2(w, fl)
         w(0) = u(1,i,1,1,b)   ; w(1) = u(1,i+1,1,1,b) ; call gideon_fv_face_c2(w, fr)
         r(1,i,1,1,b) = -(fr - fl) / DX
      enddo
   enddo
   endsubroutine residual_device

   subroutine ghosts_host(u)
   !< Periodic ghost fill along i, on the host.
   real(R_P), intent(inout) :: u(1:,0:,0:,0:,1:)
   integer(I4P)             :: b, bl, br

   do b=1, NB
      bl = b - 1 ; if (bl < 1) bl = NB
      br = b + 1 ; if (br > NB) br = 1
      u(1,0,1,1,b) = u(1,NI,1,1,bl)
      u(1,NI+1,1,1,b) = u(1,1,1,1,br)
   enddo
   endsubroutine ghosts_host

   subroutine residual_host(u, r)
   !< The flux-form residual, the face values gideon_fv_face_c2, on the host.
   real(R_P), intent(in)    :: u(1:,0:,0:,0:,1:)
   real(R_P), intent(inout) :: r(1:,0:,0:,0:,1:)
   integer(I4P)             :: b, i
   real(R_P)                :: w(0:1), fl, fr

   do b=1, NB
      do i=1, NI
         w(0) = u(1,i-1,1,1,b) ; w(1) = u(1,i,1,1,b)   ; call gideon_fv_face_c2(w, fl)
         w(0) = u(1,i,1,1,b)   ; w(1) = u(1,i+1,1,1,b) ; call gideon_fv_face_c2(w, fr)
         r(1,i,1,1,b) = -(fr - fl) / DX
      enddo
   enddo
   endsubroutine residual_host
endprogram selah_test_host_instance
