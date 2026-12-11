character(SCHEME_NAME_LEN), parameter :: PAIRS_(38) = [character(SCHEME_NAME_LEN) :: SCHEME_HEUN_EULER_21, &
                                                       SCHEME_CASH_KARP_54, SCHEME_DOPRI_54, SCHEME_CALVO_65, &
                                                       SCHEME_FEAGIN_108, SCHEME_SSP_43, SCHEME_BS_32, &
                                                       SCHEME_FEHLBERG_45, SCHEME_TSITOURAS_54, SCHEME_STEPANOV_54, &
                                                       SCHEME_PP_54A, SCHEME_PP_54B, SCHEME_DOPRI_65, &
                                                       SCHEME_TSIT_PAP_64, SCHEME_VERNER_65A, SCHEME_VERNER_65R, &
                                                       SCHEME_TSIT_PAP_75, SCHEME_VERNER_76E, SCHEME_VERNER_76R, &
                                                       SCHEME_SHARP_SMART_76, SCHEME_FEHLBERG_78, SCHEME_VERNER_78A, &
                                                       SCHEME_TSIT_PAP_86, SCHEME_DOPRI_87, SCHEME_VERNER_87E, &
                                                       SCHEME_VERNER_87R, SCHEME_ENRIGHT_VER_87, SCHEME_FEHLBERG_89, &
                                                       SCHEME_VERNER_89, SCHEME_TSITOURAS_98, SCHEME_VERNER_98E, &
                                                       SCHEME_VERNER_98R, SCHEME_SHARP_98, SCHEME_MERSON_43, &
                                                       SCHEME_ZONNEVELD_43, SCHEME_FEHLBERG_34, &
                                                       SCHEME_HIGHAM_HALL_54, SCHEME_HIGHAM_HALL_54S]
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
