character(SCHEME_NAME_LEN), parameter :: FIXED(21) = [character(SCHEME_NAME_LEN) :: SCHEME_RUNGE_2, SCHEME_HEUN_2, &
                                                      SCHEME_KUTTA_3, SCHEME_RALSTON_4, SCHEME_SHANKS_4, &
                                                      SCHEME_BUTCHER_6, SCHEME_SSP_53, SCHEME_JIANG_SHU_4, &
                                                      SCHEME_SHANKS_7, SCHEME_SHANKS_7B, SCHEME_SHANKS_8, &
                                                      SCHEME_COOPER_VERNER_8, SCHEME_TMY_7S, SCHEME_STEPANOV_10, &
                                                      SCHEME_ZHANG_10, SCHEME_HEUN_3, SCHEME_RALSTON_2, &
                                                      SCHEME_WANG_SPITERI_21, SCHEME_WANG_SPITERI_32, &
                                                      SCHEME_WANG_SPITERI_33, SCHEME_WANG_SPITERI_53]
type(butcher_tableau) :: bt
integer(I4P)          :: s

print '(A)', 'scheme     stages  order  imaginary limit  real limit  (per stage: imaginary, real)'
do s=1, size(FIXED)
   bt = butcher(trim(FIXED(s)))
   print '(A15,I3,I7,F17.3,F12.3,F15.3,F7.3)', FIXED(s), bt%stages, bt%order, imag_axis_bound(bt), &
         real_axis_bound(bt), imag_axis_bound(bt) / bt%stages, real_axis_bound(bt) / bt%stages
enddo
