character(SCHEME_NAME_LEN), parameter :: PAIRS_(5) = [character(SCHEME_NAME_LEN) :: SCHEME_HEUN_EULER_21, &
                                                      SCHEME_CASH_KARP_54, SCHEME_DOPRI_54, SCHEME_CALVO_65, &
                                                      SCHEME_FEAGIN_108]
type(butcher_tableau) :: bt
integer(I4P)          :: s

print '(A)', 'pair            order  embedded  stages  registers (Butcher)'
do s=1, size(PAIRS_)
   bt = butcher(trim(PAIRS_(s)))
   print '(A15,I6,I10,I8,I11)', PAIRS_(s), bt%order, bt%embedded_order, bt%stages, &
         registers_needed(trim(PAIRS_(s)), FORM_BUTCHER)
enddo
