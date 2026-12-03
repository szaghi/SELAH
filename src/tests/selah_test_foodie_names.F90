!< SELAH test: FOODIE's scheme names translated to SELAH's, through `use selah` only.
program selah_test_foodie_names
!< SELAH test: FOODIE's scheme names translated to SELAH's, through `use selah` only.
!<
!< Every ported FOODIE name gives its SELAH scheme, and that scheme is one the stepper knows (a storage form has it);
!< a name that is not FOODIE's gives '' (every FOODIE name is ported, #10). The whole map is checked against FOODIE's
!< sources and docs/cookbook/foodie.md by scripts/check_foodie_parity.py; this program checks the function itself.
use selah
use selah_test_tools, only : check, failures
implicit none
character(40), parameter :: FOODIE(29) = [character(40) :: 'euler_explicit', 'runge_kutta_ssp_stages_1_order_1', &
                                          'runge_kutta_ls_stages_1_order_1', 'runge_kutta_ssp_stages_2_order_2', &
                                          'runge_kutta_ssp_stages_3_order_3', 'runge_kutta_ssp_stages_5_order_4', &
                                          'runge_kutta_ls_stages_5_order_4', 'leapfrog', 'leapfrog_raw', &
                                          'runge_kutta_ls_stages_6_order_4', 'runge_kutta_ls_stages_7_order_4', &
                                          'runge_kutta_ls_stages_12_order_4', 'runge_kutta_ls_stages_13_order_4', &
                                          'runge_kutta_ls_stages_14_order_4', 'runge_kutta_emd_stages_2_order_2', &
                                          'runge_kutta_emd_stages_6_order_5', 'runge_kutta_emd_stages_7_order_4', &
                                          'runge_kutta_emd_stages_9_order_6', 'runge_kutta_emd_stages_17_order_10', &
                                          'adams_bashforth_2', 'adams_bashforth_16', 'lmm_ssp_steps_4_order_3', &
                                          'lmm_ssp_vss_steps_3_order_3', 'adams_moulton_0', 'adams_moulton_15', &
                                          'adams_bashforth_moulton_1', 'adams_bashforth_moulton_16', 'back_df_1', &
                                          'back_df_6']
character(SCHEME_NAME_LEN), parameter :: NAMES(29) = [character(SCHEME_NAME_LEN) :: SCHEME_EULER, SCHEME_EULER, &
                                                      SCHEME_EULER, SCHEME_SSP_22, SCHEME_SSP_33, SCHEME_SSP_54, &
                                                      SCHEME_LSRK_54, SCHEME_LEAPFROG, SCHEME_LEAPFROG_RAW, &
                                                      SCHEME_LSRK_64, SCHEME_LSRK_74, SCHEME_LSRK_124, SCHEME_LSRK_134, &
                                                      SCHEME_LSRK_144, SCHEME_HEUN_EULER_21, SCHEME_CASH_KARP_54, &
                                                      SCHEME_DOPRI_54, SCHEME_CALVO_65, SCHEME_FEAGIN_108, 'ab-2', &
                                                      'ab-16', SCHEME_LMM_SSP_43, SCHEME_LMM_SSP_VSS_33, 'am-0', &
                                                      'am-15', 'abm-1', 'abm-16', 'bdf-1', 'bdf-6']
character(FORM_NAME_LEN), parameter :: FORMS(4) = [character(FORM_NAME_LEN) :: FORM_BUTCHER, FORM_WILLIAMSON_2N, &
                                                   FORM_LEAPFROG, FORM_MULTISTEP]
integer(I4P) :: s, f, n

do s=1, size(FOODIE)
   call check(selah_scheme_name(trim(FOODIE(s))) == trim(NAMES(s)), trim(FOODIE(s))//' -> '//trim(NAMES(s)))
   n = -1
   do f=1, size(FORMS)
      n = max(n, registers_needed(selah_scheme_name(trim(FOODIE(s))), trim(FORMS(f))))
   enddo
   call check(n > 0, trim(FOODIE(s))//': the SELAH scheme has a storage form')
enddo
call check(selah_scheme_name('  runge_kutta_ssp_stages_3_order_3  ') == SCHEME_SSP_33, 'blanks around the name are ignored')
call check(selah_scheme_name('back_df_7') == '', 'a name in FOODIE''s pattern that FOODIE does not have: empty')
call check(selah_scheme_name('ssp-33') == '', 'a SELAH name is not a FOODIE name: empty')
call check(selah_scheme_name('') == '', 'the empty name: empty')

if (failures > 0) error stop 'selah_test_foodie_names: failed'
print '(A)', 'selah_test_foodie_names: ok'
endprogram selah_test_foodie_names
