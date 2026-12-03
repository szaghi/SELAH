character(SCHEME_NAME_LEN), parameter :: LS(6) = [character(SCHEME_NAME_LEN) :: SCHEME_LSRK_54, SCHEME_LSRK_64, &
                                                  SCHEME_LSRK_74, SCHEME_LSRK_124, SCHEME_LSRK_134, SCHEME_LSRK_144]
type(butcher_tableau) :: bt
integer(I4P)          :: s

print '(A)', 'scheme    stages  registers  imaginary limit / stages  real limit / stages'
do s=1, size(LS)
   bt = butcher(trim(LS(s)))
   print '(A9,I7,I11,F26.3,F21.3)', LS(s), bt%stages, registers_needed(trim(LS(s)), FORM_WILLIAMSON_2N), &
         imag_axis_bound(bt) / bt%stages, real_axis_bound(bt) / bt%stages
enddo
