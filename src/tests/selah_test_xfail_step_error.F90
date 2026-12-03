!< SELAH expected failure: the error estimate asked of a scheme that is not an embedded pair stops the program.

#include "fundal.H"

program selah_test_xfail_step_error
!< SELAH expected failure: the error estimate asked of a scheme that is not an embedded pair stops the program.
!<
!< `step_error` needs the embedded weights b_hat (the five pairs, Butcher form). The runner (scripts/run_tests.sh)
!< passes this program when it exits with a non-zero status.
use fundal, only : dev_alloc
use selah
implicit none
type(stepper)      :: st
type(box)          :: bx
real(R_P), pointer :: q_d(:,:,:,:,:)=>null()
real(R_P)          :: emax, esum
integer(I8P)       :: ncells
integer(I4P)       :: ierr, k

bx = box_interior(LAYOUT_V_FIRST, 1_I4P, 4_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P)
call dev_alloc(fptr_dev=q_d, ubounds=[1, 5, 2, 2, 1], lbounds=[1, 0, 0, 0, 1], init_value=0._R_P, ierr=ierr)
call st%initialize(SCHEME_SSP_33, FORM_BUTCHER, lb=lbound(q_d), ub=ubound(q_d))
call st%begin_step(bx, q_d)
do k=1, st%stages()
   call st%begin_stage(k, bx, 0.1_R_P, q_d)
   call st%end_stage(k, bx, 0.1_R_P, q_d)
enddo
call st%step_error(bx, 0.1_R_P, q_d, 1.e-6_R_P, 1.e-3_R_P, emax, esum, ncells) ! must stop here
print '(A)', 'selah_test_xfail_step_error: the stepper gave an error estimate for ssp-33'
endprogram selah_test_xfail_step_error
