!< SELAH, L0: FOODIE's scheme names translated to SELAH's.
module selah_foodie_names
!< SELAH, L0: FOODIE's scheme names translated to SELAH's.
!<
!< SELAH ports the integrators of FOODIE (issue #10). A program written against FOODIE names its scheme with FOODIE's
!< string (`'runge_kutta_ssp_stages_3_order_3'`); `selah_scheme_name` gives the SELAH name of the same scheme
!< (`'ssp-33'`), or an empty string when the scheme is not ported yet or the name is not FOODIE's. The map lives here and
!< in the table of docs/cookbook/foodie.md; `scripts/check_foodie_parity.py` reads FOODIE's own sources and checks that
!< the two agree, name by name. The translation is outside every `select case` of the dispatch: a scheme has one name
!< in SELAH.
!<
!< FOODIE's `adams_bashforth_<k>` is `ab-<k>` (k = 1..16; `adams_bashforth_moulton_<k>` is another family);
!< `adams_moulton_<k>` is `am-<k>` (k = 0..15), `adams_bashforth_moulton_<k>` is `abm-<k>` (k = 1..16), `back_df_<k>`
!< is `bdf-<k>` (k = 1..6).
!<
!< FOODIE's three names of forward Euler (`euler_explicit` and the one-stage members of its SSP and low-storage
!< families) are all `euler`.
use penf, only : I4P
use selah_schemes
use selah_leapfrog
use selah_lmm, only : SCHEME_MSRK_SSP_223, SCHEME_MSRK_SSP_323, SCHEME_MSRK_SSP_458, &
                     SCHEME_LMM_SSP_32, SCHEME_LMM_SSP_43, SCHEME_LMM_SSP_53, SCHEME_LMM_SSP_VSS_22, &
                     SCHEME_LMM_SSP_VSS_32, SCHEME_LMM_SSP_VSS_33, SCHEME_LMM_SSP_VSS_43, SCHEME_LMM_SSP_VSS_53
implicit none
private
public :: selah_scheme_name

contains
   pure function selah_scheme_name(foodie_name, stages) result(name)
   !< The SELAH name of a FOODIE scheme, '' if it is not ported or not a FOODIE name. FOODIE's linear-SSP family takes
   !< its stage count apart (`stages`), SELAH's has it in the name: without stages, or with stages out of
   !< 2..LSSP_MAX_STAGES, its name gives ''.
   character(*), intent(in)           :: foodie_name !< FOODIE's name of the scheme.
   integer(I4P), intent(in), optional :: stages      !< Stages, for FOODIE's linear-SSP family.
   character(:), allocatable          :: name        !< SELAH's name, '' if none.

   select case(trim(adjustl(foodie_name)))
   case('euler_explicit', 'runge_kutta_ssp_stages_1_order_1', 'runge_kutta_ls_stages_1_order_1')
      name = SCHEME_EULER
   case('runge_kutta_ssp_stages_2_order_2')
      name = SCHEME_SSP_22
   case('runge_kutta_ssp_stages_3_order_3')
      name = SCHEME_SSP_33
   case('runge_kutta_ssp_stages_5_order_4')
      name = SCHEME_SSP_54
   case('runge_kutta_ls_stages_5_order_4')
      name = SCHEME_LSRK_54
   case('runge_kutta_ls_stages_6_order_4')
      name = SCHEME_LSRK_64
   case('runge_kutta_ls_stages_7_order_4')
      name = SCHEME_LSRK_74
   case('runge_kutta_ls_stages_12_order_4')
      name = SCHEME_LSRK_124
   case('runge_kutta_ls_stages_13_order_4')
      name = SCHEME_LSRK_134
   case('runge_kutta_ls_stages_14_order_4')
      name = SCHEME_LSRK_144
   case('runge_kutta_emd_stages_2_order_2')
      name = SCHEME_HEUN_EULER_21
   case('runge_kutta_emd_stages_6_order_5')
      name = SCHEME_CASH_KARP_54
   case('runge_kutta_emd_stages_7_order_4')
      name = SCHEME_DOPRI_54
   case('runge_kutta_emd_stages_9_order_6')
      name = SCHEME_CALVO_65
   case('runge_kutta_emd_stages_17_order_10')
      name = SCHEME_FEAGIN_108
   case('runge_kutta_lssp_stages_s_order_s')
      name = '' ; if (present(stages)) name = lssp_name(stages, order_s=.true.)
   case('runge_kutta_lssp_stages_s_order_s_1')
      name = '' ; if (present(stages)) name = lssp_name(stages, order_s=.false.)
   case('leapfrog')
      name = SCHEME_LEAPFROG
   case('leapfrog_raw')
      name = SCHEME_LEAPFROG_RAW
   case('adams_bashforth_1')
      name = 'ab-1'
   case('adams_bashforth_2')
      name = 'ab-2'
   case('adams_bashforth_3')
      name = 'ab-3'
   case('adams_bashforth_4')
      name = 'ab-4'
   case('adams_bashforth_5')
      name = 'ab-5'
   case('adams_bashforth_6')
      name = 'ab-6'
   case('adams_bashforth_7')
      name = 'ab-7'
   case('adams_bashforth_8')
      name = 'ab-8'
   case('adams_bashforth_9')
      name = 'ab-9'
   case('adams_bashforth_10')
      name = 'ab-10'
   case('adams_bashforth_11')
      name = 'ab-11'
   case('adams_bashforth_12')
      name = 'ab-12'
   case('adams_bashforth_13')
      name = 'ab-13'
   case('adams_bashforth_14')
      name = 'ab-14'
   case('adams_bashforth_15')
      name = 'ab-15'
   case('adams_bashforth_16')
      name = 'ab-16'
   case('adams_moulton_0')
      name = 'am-0'
   case('adams_moulton_1')
      name = 'am-1'
   case('adams_moulton_2')
      name = 'am-2'
   case('adams_moulton_3')
      name = 'am-3'
   case('adams_moulton_4')
      name = 'am-4'
   case('adams_moulton_5')
      name = 'am-5'
   case('adams_moulton_6')
      name = 'am-6'
   case('adams_moulton_7')
      name = 'am-7'
   case('adams_moulton_8')
      name = 'am-8'
   case('adams_moulton_9')
      name = 'am-9'
   case('adams_moulton_10')
      name = 'am-10'
   case('adams_moulton_11')
      name = 'am-11'
   case('adams_moulton_12')
      name = 'am-12'
   case('adams_moulton_13')
      name = 'am-13'
   case('adams_moulton_14')
      name = 'am-14'
   case('adams_moulton_15')
      name = 'am-15'
   case('adams_bashforth_moulton_1')
      name = 'abm-1'
   case('adams_bashforth_moulton_2')
      name = 'abm-2'
   case('adams_bashforth_moulton_3')
      name = 'abm-3'
   case('adams_bashforth_moulton_4')
      name = 'abm-4'
   case('adams_bashforth_moulton_5')
      name = 'abm-5'
   case('adams_bashforth_moulton_6')
      name = 'abm-6'
   case('adams_bashforth_moulton_7')
      name = 'abm-7'
   case('adams_bashforth_moulton_8')
      name = 'abm-8'
   case('adams_bashforth_moulton_9')
      name = 'abm-9'
   case('adams_bashforth_moulton_10')
      name = 'abm-10'
   case('adams_bashforth_moulton_11')
      name = 'abm-11'
   case('adams_bashforth_moulton_12')
      name = 'abm-12'
   case('adams_bashforth_moulton_13')
      name = 'abm-13'
   case('adams_bashforth_moulton_14')
      name = 'abm-14'
   case('adams_bashforth_moulton_15')
      name = 'abm-15'
   case('adams_bashforth_moulton_16')
      name = 'abm-16'
   case('back_df_1')
      name = 'bdf-1'
   case('back_df_2')
      name = 'bdf-2'
   case('back_df_3')
      name = 'bdf-3'
   case('back_df_4')
      name = 'bdf-4'
   case('back_df_5')
      name = 'bdf-5'
   case('back_df_6')
      name = 'bdf-6'
   case('ms_runge_kutta_ssp_steps_2_stages_2_order_3')
      name = SCHEME_MSRK_SSP_223
   case('ms_runge_kutta_ssp_steps_3_stages_2_order_3')
      name = SCHEME_MSRK_SSP_323
   case('ms_runge_kutta_ssp_steps_4_stages_5_order_8')
      name = SCHEME_MSRK_SSP_458
   case('lmm_ssp_steps_3_order_2')
      name = SCHEME_LMM_SSP_32
   case('lmm_ssp_steps_4_order_3')
      name = SCHEME_LMM_SSP_43
   case('lmm_ssp_steps_5_order_3')
      name = SCHEME_LMM_SSP_53
   case('lmm_ssp_vss_steps_2_order_2')
      name = SCHEME_LMM_SSP_VSS_22
   case('lmm_ssp_vss_steps_3_order_2')
      name = SCHEME_LMM_SSP_VSS_32
   case('lmm_ssp_vss_steps_3_order_3')
      name = SCHEME_LMM_SSP_VSS_33
   case('lmm_ssp_vss_steps_4_order_3')
      name = SCHEME_LMM_SSP_VSS_43
   case('lmm_ssp_vss_steps_5_order_3')
      name = SCHEME_LMM_SSP_VSS_53
   case default
      name = ''
   endselect
   endfunction selah_scheme_name
endmodule selah_foodie_names
