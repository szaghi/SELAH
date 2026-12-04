character(SCHEME_NAME_LEN), parameter :: PAIRS_(6) = [character(SCHEME_NAME_LEN) :: SCHEME_HEUN_EULER_21, &
                                                      SCHEME_CASH_KARP_54, SCHEME_DOPRI_54, SCHEME_CALVO_65, &
                                                      SCHEME_FEAGIN_108, SCHEME_SSP_43]
type(butcher_tableau) :: bt
type(stepper)         :: st
integer(I4P)          :: s

print '(A)', 'pair            order  embedded  stages  registers (Butcher)  first same as last'
do s=1, size(PAIRS_)
   bt = butcher(trim(PAIRS_(s)))
   call st%initialize(trim(PAIRS_(s)), FORM_BUTCHER, lb=[1_I4P], ub=[1_I4P], components=.false.)
   print '(A16,I5,I10,I8,I11,L20)', PAIRS_(s), bt%order, bt%embedded_order, bt%stages, &
         registers_needed(trim(PAIRS_(s)), FORM_BUTCHER), st%first_same_as_last()
   call st%destroy
enddo
