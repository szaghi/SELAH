character(SCHEME_NAME_LEN), parameter :: PAIRS_(16) = [character(SCHEME_NAME_LEN) :: SCHEME_HEUN_EULER_21, &
                                                       SCHEME_CASH_KARP_54, SCHEME_DOPRI_54, SCHEME_CALVO_65, &
                                                       SCHEME_FEAGIN_108, SCHEME_SSP_43, SCHEME_BS_32, &
                                                       SCHEME_FEHLBERG_45, SCHEME_TSITOURAS_54, SCHEME_STEPANOV_54, &
                                                       SCHEME_PP_54A, SCHEME_PP_54B, SCHEME_DOPRI_65, &
                                                       SCHEME_TSIT_PAP_64, SCHEME_VERNER_65A, SCHEME_VERNER_65R]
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
