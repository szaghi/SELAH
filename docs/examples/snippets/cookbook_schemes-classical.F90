character(SCHEME_NAME_LEN), parameter :: FIXED(8) = [character(SCHEME_NAME_LEN) :: SCHEME_RUNGE_2, SCHEME_HEUN_2, &
                                                     SCHEME_KUTTA_3, SCHEME_RALSTON_4, SCHEME_SHANKS_4, &
                                                     SCHEME_BUTCHER_6, SCHEME_SSP_53, SCHEME_JIANG_SHU_4]
type(butcher_tableau) :: bt
integer(I4P)          :: s

print '(A)', 'scheme      stages  order  imaginary limit  real limit  (per stage: imaginary, real)'
do s=1, size(FIXED)
   bt = butcher(trim(FIXED(s)))
   print '(A11,I7,I7,F17.3,F12.3,F15.3,F7.3)', FIXED(s), bt%stages, bt%order, imag_axis_bound(bt), &
         real_axis_bound(bt), imag_axis_bound(bt) / bt%stages, real_axis_bound(bt) / bt%stages
enddo
