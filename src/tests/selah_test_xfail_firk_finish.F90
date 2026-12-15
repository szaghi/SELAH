!< SELAH expected failure: finish_step inside an open iteration window stops the program.

#include "fundal.H"
program selah_test_xfail_firk_finish
!< SELAH expected failure: finish_step inside an open iteration window stops the program.
!<
!< A fully implicit step (radau-iia-3, FORM_FULLY_IMPLICIT, #17) is finished after its last window is closed: with
!< window 1 still open (no end_iteration) finish_step stops. The runner (scripts/run_tests.sh) passes this program when
!< it exits with a non-zero status.
use penf, only : I4P
use fundal, only : dev_alloc
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
implicit none
type(stepper)      :: st
type(box)          :: bx
real(R_P), pointer :: q(:,:,:,:,:) => null()
integer(I4P)       :: ierr

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
call dev_alloc(fptr_dev=q, ubounds=[1_I4P, 5_I4P, 1_I4P, 1_I4P, 1_I4P], lbounds=[1_I4P, 0_I4P, 1_I4P, 1_I4P, 1_I4P], &
               init_value=1._R_P, ierr=ierr)
bx = box_range([1_I4P, 0_I4P, 1_I4P, 1_I4P, 1_I4P], [1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], [1_I4P, 4_I4P, 1_I4P, 1_I4P, 1_I4P], &
               .true.)
call st%initialize('radau-iia-3', FORM_FULLY_IMPLICIT, lb=[1_I4P, 0_I4P, 1_I4P, 1_I4P, 1_I4P], &
                   ub=[1_I4P, 5_I4P, 1_I4P, 1_I4P, 1_I4P], iterations=0_I4P)
call st%begin_step(bx, q)
call st%begin_iteration(1_I4P, bx, q)
call st%finish_step(bx, 0.1_R_P, q) ! must stop here: window 1 is open
print '(A)', 'selah_test_xfail_firk_finish: the stepper finished a step inside an open window'
endprogram selah_test_xfail_firk_finish
