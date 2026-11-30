!< SELAH expected failure: decay= with the leapfrog form stops the program.

#include "fundal.H"
program selah_test_xfail_leapfrog_decay
!< SELAH expected failure: decay= with the leapfrog form stops the program.
!<
!< The exactly integrated decay is the Butcher form's (SELAH #3, 3.3): begin_stage(decay=) of a leapfrog stepper must
!< stop. The runner (scripts/run_tests.sh) passes this program when it exits with a non-zero status. Device memory in a
!< device build (the stepper's registers are).
use penf, only : I4P
use fundal, only : dev_alloc, dev_memcpy_to_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
implicit none
type(stepper)      :: st
type(box)          :: bx
real(R_P), pointer :: q(:)=>null(), r(:)
real(R_P)          :: dt
integer(I4P)       :: step, k, ierr

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
call dev_alloc(fptr_dev=q, ubounds=[4_I4P], lbounds=[1_I4P], ierr=ierr)
call dev_memcpy_to_device(dst=q, src=[1._R_P, 1._R_P, 1._R_P, 1._R_P])
bx = box_interior(lb=[1_I4P], ub=[4_I4P], ngc=0_I4P, components=.false.)
call st%initialize(SCHEME_LEAPFROG, FORM_LEAPFROG, lb=[1_I4P], ub=[4_I4P], components=.false.)
do step=1, 2
   dt = merge(0.1_R_P, 0.05_R_P, step == 1)
   call st%begin_step(bx, q)
   do k=1, st%stages()
      call st%begin_stage(k, bx, dt, q, decay=q) ! must stop
      call st%rhs_register_view(r)
      call decay(q, r)
      call st%end_stage(k, bx, dt, q)
   enddo
   call st%finish_step(bx, dt, q)
enddo
print '(A)', 'selah_test_xfail_leapfrog_decay: the leapfrog stepper accepted decay='

contains
   subroutine decay(q, r)
   !< r = -q.
   real(R_P), intent(in)    :: q(1:)
   real(R_P), intent(inout) :: r(1:)
   integer(I4P)             :: i

   !$acc parallel loop independent DEVICEVAR(q, r)
   !$omp OMPLOOP DEVICEPTR(q, r)
   do i=1, size(q)
      r(i) = -q(i)
   enddo
   endsubroutine decay
endprogram selah_test_xfail_leapfrog_decay
