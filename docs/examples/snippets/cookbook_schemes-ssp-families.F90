character(SCHEME_NAME_LEN), parameter :: S2(14) = [character(SCHEME_NAME_LEN) :: SCHEME_SSPRK_32, SCHEME_SSPRK_42, &
                               SCHEME_SSPRK_52, SCHEME_SSPRK_62, SCHEME_SSPRK_72, SCHEME_SSPRK_82, SCHEME_SSPRK_92, &
                               SCHEME_SSPRK_102, SCHEME_SSPRK_112, SCHEME_SSPRK_122, SCHEME_SSPRK_132, &
                               SCHEME_SSPRK_142, SCHEME_SSPRK_152, SCHEME_SSPRK_162]
character(SCHEME_NAME_LEN), parameter :: S3(3) = [character(SCHEME_NAME_LEN) :: SCHEME_SSPRK_93, SCHEME_SSPRK_163, &
                                                    SCHEME_SSP_63]
type(butcher_tableau) :: bt
integer(I4P)          :: s

print '(A)', 'scheme      stages order   C       C/stages  Butcher  two-register  Ketcheson'
do s=1, size(S2)                                   ! SSPRK(s,2): C = s - 1, u^n kept in the second register
   bt = butcher(trim(S2(s)))
   print '(A10,I7,I6,F9.4,F10.4,I9,I14,I11)', S2(s), bt%stages, bt%order, bt%ssp_coefficient, &
         bt%ssp_coefficient / bt%stages, registers_needed(trim(S2(s)), FORM_BUTCHER), &
         registers_needed(trim(S2(s)), FORM_SHU_OSHER_2R), registers_needed(trim(S2(s)), FORM_KETCHESON_2R)
enddo
do s=1, size(S3)                                   ! SSPRK(n^2,3): C = n^2 - n, a saved stage recombined; SSP(6,3)
   bt = butcher(trim(S3(s)))
   print '(A10,I7,I6,F9.4,F10.4,I9,I14,I11)', S3(s), bt%stages, bt%order, bt%ssp_coefficient, &
         bt%ssp_coefficient / bt%stages, registers_needed(trim(S3(s)), FORM_BUTCHER), &
         registers_needed(trim(S3(s)), FORM_SHU_OSHER_2R), registers_needed(trim(S3(s)), FORM_KETCHESON_2R)
enddo
