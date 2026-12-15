!run catalogue catalogue
program catalogue
!< Tutorial, chapter 2: the catalogue of schemes, their storage forms and their coefficients.
use selah
implicit none
type(butcher_tableau)       :: bt, bt2
type(splitting_composition) :: sc
integer(I4P)                :: s, i

!region rk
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
!endregion rk
!region rkc
block                                                    ! the Runge-Kutta-Chebyshev family: parsed names, 5 registers
   type(rkc_form)                :: fc
   character(SCHEME_NAME_LEN)    :: nm
   print '(/,A)', 'rkc scheme       stages order  beta       beta/s^2  butcher  rkc'
   do s=2, RKC_MAX_STAGES, 7
      do i=1, 2
         nm = rkc_name(i, s)                                   ! rkc1-<s> or rkc2-<s>, parsed back below
         fc = rkc(nm)
         print '(A16,I6,I6,F11.4,F10.4,2I8)', nm, rkc_stages_of(nm), rkc_kind_of(nm), fc%beta, fc%beta / real(s * s, R_P), &
               registers_needed(trim(nm), FORM_BUTCHER), registers_needed(trim(nm), FORM_RKC)
      enddo
   enddo
endblock
!endregion rkc
!region tableau
bt = butcher(SCHEME_SSP_33)
print '(/,A)', 'ssp-33, Butcher tableau (c | A, then b):'
do i=1, bt%stages
   print '(F6.3,A,3F7.3)', bt%c(i), ' |', bt%a(i,:)
enddo
print '(A,3F7.3)', '       ', bt%b
!endregion tableau
!region convert
bt2 = butcher_from_shu_osher_2r(shu_osher_2r(SCHEME_SSP_33))      ! two-register coefficients -> Butcher
print '(A,ES9.2)', 'two-register form of ssp-33, back to Butcher: max |difference| = ', &
      max(maxval(abs(bt2%a - bt%a)), maxval(abs(bt2%b - bt%b)))
print '(A,L1)', 'explicit: ', is_explicit(bt)
!endregion convert
!region split
print '(/,A)', 'splitting        flows order  sum of the coefficients of partitions 1, 2'
do s=1, size(SPLITTING_SCHEMES)
   sc = splitting(trim(SPLITTING_SCHEMES(s)))
   print '(A15,I7,I6,2F9.4)', SPLITTING_SCHEMES(s), sc%flows, sc%order, &
         sum(sc%coefficient, mask=sc%partition == 1), sum(sc%coefficient, mask=sc%partition == 2)
enddo
!endregion split
!region dirk
print '(/,A)', 'implicit         stages order  butcher  a(1,1)        explicit'
do s=1, size(DIRK_SCHEMES)                                      ! the diagonally implicit schemes (#13)
   bt = butcher(trim(DIRK_SCHEMES(s)))
   print '(A16,I6,I6,I9,F14.10,L9)', DIRK_SCHEMES(s), bt%stages, bt%order, &
         registers_needed(trim(DIRK_SCHEMES(s)), FORM_BUTCHER), bt%a(1,1), is_explicit(bt)
enddo
!endregion dirk
!region imex
print '(/,A)', 'imex pair        stages order  butcher  depth  low-storage  a_im(2,2)     additive'
do s=1, size(IMEX_SCHEMES)                                      ! the IMEX (additive) pairs (#13)
   bt = butcher(trim(IMEX_SCHEMES(s)))
   print '(A16,I6,I6,I9,I7,I13,F14.10,L9)', IMEX_SCHEMES(s), bt%stages, bt%order, &
         registers_needed(trim(IMEX_SCHEMES(s)), FORM_BUTCHER), imex_low_storage_depth(bt), &
         registers_needed(trim(IMEX_SCHEMES(s)), FORM_IMEX_LOW_STORAGE), bt%a_im(2,2), is_additive(bt)
enddo
!endregion imex
!region firk
print '(/,A)', 'fully implicit   stages order  fully-implicit  a(1,2)        coupled'
do s=1, size(FIRK_SCHEMES)                                      ! the fully implicit schemes (#17)
   bt = butcher(trim(FIRK_SCHEMES(s)))
   print '(A16,I6,I6,I16,F14.10,L9)', FIRK_SCHEMES(s), bt%stages, bt%order, &
         registers_needed(trim(FIRK_SCHEMES(s)), FORM_FULLY_IMPLICIT), bt%a(1,2), is_fully_implicit(bt)
enddo
!endregion firk
endprogram catalogue
