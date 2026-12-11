print '(A)', 'scheme           stages order  SSP coeff  butcher two-reg 2N  ketcheson kcl-2r  kcl-3r     3s*'
do s=1, size(RK_SCHEMES)
   bt = butcher(trim(RK_SCHEMES(s)))                             ! the names are blank-padded: trim them
   print '(A16,I6,I6,F11.4,7I8)', RK_SCHEMES(s), bt%stages, bt%order, bt%ssp_coefficient, &
         registers_needed(trim(RK_SCHEMES(s)), FORM_BUTCHER), registers_needed(trim(RK_SCHEMES(s)), FORM_SHU_OSHER_2R), &
         registers_needed(trim(RK_SCHEMES(s)), FORM_WILLIAMSON_2N), registers_needed(trim(RK_SCHEMES(s)), FORM_KETCHESON_2R), &
         registers_needed(trim(RK_SCHEMES(s)), FORM_KCL_2R), registers_needed(trim(RK_SCHEMES(s)), FORM_KCL_3R), &
         registers_needed(trim(RK_SCHEMES(s)), FORM_KETCHESON_3S)
enddo
block                                                    ! the 3S* form of a scheme, its own coefficients
   type(ketcheson_3s_form) :: f3
   f3 = ketcheson_3s(SCHEME_PKD_53_3S)
   if (f3%stages /= 5 .or. size(KETCHESON3S_SCHEMES) /= 7) error stop 'catalogue: the 3S* form'
   if (any(KETCHESON3S_SCHEMES(2:4) /= [character(SCHEME_NAME_LEN) :: SCHEME_PKD_53_3S, SCHEME_PKD_94_3S, &
                                         SCHEME_PKD_105_3S])) error stop 'catalogue: the 3S* list'
endblock
