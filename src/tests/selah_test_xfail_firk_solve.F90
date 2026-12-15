!< SELAH expected failure: SELAH's solve of a fully implicit step stops past its iterations= windows.

#include "fundal.H"
program selah_test_xfail_firk_solve
!< SELAH expected failure: SELAH's solve of a fully implicit step stops past its iterations= windows.
!<
!< With SELAH's solve (radau-iia-3, FORM_FULLY_IMPLICIT, iterations=1, #17 2.2) a step has at most one window: a
!< caller whose convergence test fails after it and opens window 2 is stopped (the solve did not converge within
!< iterations=). The runner (scripts/run_tests.sh) passes this program when it exits with a non-zero status.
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
                   ub=[1_I4P, 5_I4P, 1_I4P, 1_I4P, 1_I4P], iterations=1_I4P)
call st%begin_step(bx, q)
call st%begin_iteration(1_I4P, bx, q)
call st%end_iteration(1_I4P)
call st%begin_iteration(2_I4P, bx, q) ! must stop here: iterations=1 allows one window per step
print '(A)', 'selah_test_xfail_firk_solve: the stepper opened a window past iterations='
endprogram selah_test_xfail_firk_solve
