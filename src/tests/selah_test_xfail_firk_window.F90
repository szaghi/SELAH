!< SELAH expected failure: an iteration window on a scheme that is not fully implicit stops the program.

program selah_test_xfail_firk_window
!< SELAH expected failure: an iteration window on a scheme that is not fully implicit stops the program.
!<
!< begin_iteration is the fully implicit schemes' (FORM_FULLY_IMPLICIT, #17): on ssp-54 in the Butcher form it stops.
!< The runner (scripts/run_tests.sh) passes this program when it exits with a non-zero status.
use penf, only : I4P
use selah
implicit none
type(stepper)          :: st
type(box)              :: bx
real(R_P), allocatable :: q(:,:,:,:,:)

allocate(q(1:1, 0:5, 1:1, 1:1, 1:1)) ; q = 1._R_P
bx = box_range([1_I4P, 0_I4P, 1_I4P, 1_I4P, 1_I4P], [1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], [1_I4P, 4_I4P, 1_I4P, 1_I4P, 1_I4P], &
               .true.)
call st%initialize(SCHEME_SSP_54, FORM_BUTCHER, lb=[1_I4P, 0_I4P, 1_I4P, 1_I4P, 1_I4P], ub=[1_I4P, 5_I4P, 1_I4P, 1_I4P, 1_I4P])
call st%begin_step(bx, q)
call st%begin_iteration(1_I4P, bx, q) ! must stop here
print '(A)', 'selah_test_xfail_firk_window: the stepper opened an iteration window on ssp-54'
endprogram selah_test_xfail_firk_window
