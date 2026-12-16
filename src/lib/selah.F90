!< SELAH, Stage-wise Evolution Library for Accelerators and HPC: the library's entry point.
module selah
!< SELAH, Stage-wise Evolution Library for Accelerators and HPC: the library's entry point.
!<
!< `use selah` gives the working kinds (R_P, the operators' kind, chosen at build time: selah_kind_parameters) and L0,
!< the coefficients: the coefficient forms and their conversions (selah_tableaux), the Runge–Kutta catalogue
!< (selah_schemes), the splitting schemes (selah_splittings), the leapfrog and its filter (selah_leapfrog), the linear
!< multistep schemes (selah_lmm), the buffers each storage form needs (selah_storage) and FOODIE's scheme names in
!< SELAH's (selah_foodie_names), the step-size controllers of an embedded pair (selah_step_control); and L1,
!< the kernels: the box (selah_box) and the stage operations over a box or a flat array (selah_kernels); and L2, the
!< stepper a caller drives stage by stage (selah_stepper).
use penf, only : I4P, I8P, R4P, R8P
use selah_kind_parameters
use selah_tableaux
use selah_schemes
use selah_schemes_firk_transform
use selah_splittings
use selah_leapfrog
use selah_lmm
use selah_storage
use selah_foodie_names
use selah_step_control
use selah_events
use selah_newton
use selah_anderson
use selah_newton_krylov
use selah_nordsieck
use selah_nystrom
use selah_magnus
use selah_kernels_constraint, only : CONSTRAINT_NONE, CONSTRAINT_NONNEGATIVE, CONSTRAINT_POSITIVE, CONSTRAINT_NONPOSITIVE, &
                                    CONSTRAINT_NEGATIVE
use selah_box
use selah_kernels
use selah_stepper
use selah_additive_splitting
use selah_pushers
implicit none
private
! kinds
public :: I4P, I8P, R4P, R8P, R_P, SCHEME_NAME_LEN, FORM_NAME_LEN
! coefficient forms and conversions
public :: butcher_tableau, shu_osher_form, shu_osher_2r_form, williamson_2n_form
public :: butcher_from_shu_osher, butcher_from_shu_osher_2r, butcher_from_williamson_2n, shu_osher_from_2r
public :: is_explicit, is_additive, is_fully_implicit, imex_low_storage_depth, ssp_coefficient, euler_step_fractions
public :: stability_polynomial
public :: one_sign_columns, downwind_ssp_coefficient
public :: imag_axis_bound
public :: real_axis_bound
public :: embedded_step_size, dense_weights
! event location, implicit-stage solvers
public :: event_locator
public :: newton_solver, NEWTON_DIAGONAL, NEWTON_BLOCK, NEWTON_MAX_BLOCK
public :: anderson_mixing, ANDERSON_MAX_DEPTH
public :: newton_krylov, NK_MAX_RESTART, NK_DONE, NK_RESIDUAL, NK_REDUCE, NK_PRECONDITION
! the Nordsieck form: variable-step, variable-order Adams and BDF
public :: nordsieck_stepper, NORDSIECK_ADAMS, NORDSIECK_BDF, NORDSIECK_ADAMS_MAX_ORDER, NORDSIECK_BDF_MAX_ORDER
! second-order systems: the Nystrom form
public :: nystrom_tableau, nystrom, nystrom_stepper, NYSTROM_SCHEMES
public :: stormer_stepper, stormer_weights, STORMER_MAX_STEPS
public :: magnus_scheme, magnus, magnus_stepper, MAGNUS_SCHEMES, MAGNUS_DENSE, MAGNUS_KRYLOV, MAGNUS_CALLER
public :: MAGNUS_MAX_BLOCK, MAGNUS_MAX_KRYLOV, MAGNUS_DONE, MAGNUS_NODE, MAGNUS_APPLY, MAGNUS_REDUCE, MAGNUS_ACTION
! inequality constraints on a step's result
public :: CONSTRAINT_NONE, CONSTRAINT_NONNEGATIVE, CONSTRAINT_POSITIVE, CONSTRAINT_NONPOSITIVE, CONSTRAINT_NEGATIVE
! step-size control
public :: step_controller, CONTROL_NAME_LEN, CONTROL_ELEMENTARY, CONTROL_PI, CONTROL_H211B, CONTROL_PI42, CONTROL_CUSTOM
public :: CONTROLLERS, dop853_error
! Runge–Kutta catalogue
public :: SCHEME_EULER, SCHEME_SSP_22, SCHEME_SSP_33, SCHEME_SSP_54, SCHEME_SSP_104
public :: SCHEME_RK4, SCHEME_LSRK_33, SCHEME_LSRK_54, RK_SCHEMES
public :: DIRK_SCHEMES, IMEX_SCHEMES, FIRK_SCHEMES
public :: FIRK_MAX_STAGES, firk_transformation, newton_firk_update
public :: SCHEME_LSRK_64, SCHEME_LSRK_74, SCHEME_LSRK_124, SCHEME_LSRK_134, SCHEME_LSRK_144
public :: SCHEME_HEUN_EULER_21, SCHEME_CASH_KARP_54, SCHEME_DOPRI_54, SCHEME_CALVO_65, SCHEME_FEAGIN_108
! the tableaux of #11 (phase 2)
public :: SCHEME_RUNGE_2, SCHEME_HEUN_2, SCHEME_KUTTA_3, SCHEME_RALSTON_4, SCHEME_SHANKS_4, SCHEME_BUTCHER_6
public :: SCHEME_SSP_53, SCHEME_JIANG_SHU_4, SCHEME_SSP_43, SCHEME_SHANKS_7, SCHEME_SHANKS_7B, SCHEME_SHANKS_8
public :: SCHEME_COOPER_VERNER_8, SCHEME_TMY_7S, SCHEME_STEPANOV_10, SCHEME_ZHANG_10, SCHEME_BS_32, SCHEME_FEHLBERG_45
public :: SCHEME_TSITOURAS_54, SCHEME_STEPANOV_54, SCHEME_PP_54A, SCHEME_PP_54B, SCHEME_DOPRI_65, SCHEME_TSIT_PAP_64
public :: SCHEME_VERNER_65A, SCHEME_VERNER_65R, SCHEME_TSIT_PAP_75, SCHEME_VERNER_76E, SCHEME_VERNER_76R
public :: SCHEME_SHARP_SMART_76, SCHEME_FEHLBERG_78, SCHEME_VERNER_78A, SCHEME_TSIT_PAP_86, SCHEME_DOPRI_87
public :: SCHEME_VERNER_87E, SCHEME_VERNER_87R, SCHEME_ENRIGHT_VER_87, SCHEME_FEHLBERG_89, SCHEME_VERNER_89
public :: SCHEME_TSITOURAS_98, SCHEME_VERNER_98E, SCHEME_VERNER_98R, SCHEME_SHARP_98, SCHEME_DOPRI_853, SCHEME_BS_54
! the schemes of #14 (phase 2)
public :: SCHEME_HEUN_3, SCHEME_RALSTON_2, SCHEME_WANG_SPITERI_21, SCHEME_WANG_SPITERI_32, SCHEME_WANG_SPITERI_33
public :: SCHEME_WANG_SPITERI_53, SCHEME_MERSON_43, SCHEME_ZONNEVELD_43, SCHEME_FEHLBERG_34, SCHEME_HIGHAM_HALL_54
public :: SCHEME_HIGHAM_HALL_54S, SCHEME_SSPRK_32, SCHEME_SSPRK_42, SCHEME_SSPRK_52, SCHEME_SSPRK_62, SCHEME_SSPRK_72
public :: SCHEME_SSPRK_82, SCHEME_SSPRK_92, SCHEME_SSPRK_102, SCHEME_SSPRK_112, SCHEME_SSPRK_122, SCHEME_SSPRK_132
public :: SCHEME_SSPRK_142, SCHEME_SSPRK_152, SCHEME_SSPRK_162, SCHEME_SSPRK_93, SCHEME_SSPRK_163, SCHEME_SSP_63
public :: SCHEME_KCL_32_2R, SCHEME_KCL_43_2R, SCHEME_KCL_54_2R, SCHEME_KCL_43_3R, SCHEME_KCL_54_3R
public :: SCHEME_KETCHESON_43_3S, SCHEME_PKD_53_3S, SCHEME_PKD_94_3S, SCHEME_PKD_105_3S, SCHEME_RDPK_32_3S
public :: SCHEME_RDPK_43_3S, SCHEME_RDPK_54_3S
public :: SCHEME_SSP_DOWNWIND_75, SCHEME_SSP_DOWNWIND_85, SCHEME_SSP_DOWNWIND_95
public :: SCHEME_EULER_EX_3, SCHEME_EULER_EX_4, SCHEME_EULER_EX_5, SCHEME_EULER_EX_6, SCHEME_MIDPOINT_EX_4
public :: SCHEME_MIDPOINT_EX_6, SCHEME_MIDPOINT_EX_8, SCHEME_IDC_3, SCHEME_IDC_4
public :: butcher, shu_osher, shu_osher_2r, williamson_2n
! splittings
public :: splitting_composition, palindrome, splitting
public :: SCHEME_STRANG, SCHEME_YOSHIDA_4, SCHEME_BLANES_MOAN_S6, SCHEME_BLANES_MOAN_S10, SPLITTING_SCHEMES
! leapfrog and its filter
public :: SCHEME_LEAPFROG, SCHEME_LEAPFROG_RAW, LEAPFROG_SCHEMES, leapfrog_filter, leapfrog, leapfrog_roots
public :: leapfrog_imag_axis_bound, leapfrog_real_axis_bound
! linear multistep schemes
public :: lmm_coefficients, AB_MAX_STEPS, ab_name, ab_steps, lmm, lmm_order, lmm_roots
public :: lmm_imag_axis_bound, lmm_real_axis_bound, lmm_history, multistep_registers
public :: multistep_order, multistep_starter, starter_for_order
public :: SCHEME_LMM_SSP_32, SCHEME_LMM_SSP_43, SCHEME_LMM_SSP_53
public :: SCHEME_LMM_SSP_VSS_22, SCHEME_LMM_SSP_VSS_32, SCHEME_LMM_SSP_VSS_33, SCHEME_LMM_SSP_VSS_43
public :: SCHEME_LMM_SSP_VSS_53, LMM_SSP_SCHEMES, lmm_ssp_family, lmm_ssp_vss, lmm_ssp_coefficient
public :: msrk_coefficients, SCHEME_MSRK_SSP_223, SCHEME_MSRK_SSP_323, SCHEME_MSRK_SSP_458, MSRK_SSP_SCHEMES, msrk
public :: msrk_history
public :: AM_MAX_STEPS, am_name, am_steps, ABM_MAX_STEPS, abm_name, abm_steps, multistep_predictor, multistep_iterations
public :: NYSTROM_MAX_STEPS, nystrom_name, nystrom_steps, MILNE_SIMPSON_MAX_STEPS, milne_simpson_name, milne_simpson_steps
public :: BDF_MAX_STEPS, bdf_name, bdf_steps
public :: fixed_point_real_axis_bound, fixed_point_imag_axis_bound
! storage
public :: FORM_BUTCHER, FORM_SHU_OSHER_2R, FORM_WILLIAMSON_2N, FORM_KETCHESON_2R, FORM_SPLITTING, FORM_LEAPFROG
public :: FORM_KCL_2R, FORM_KCL_3R, KCL2R_SCHEMES, KCL3R_SCHEMES, FORM_FULLY_IMPLICIT
public :: FORM_KETCHESON_3S, KETCHESON3S_SCHEMES, KETCHESON3S_PAIRS, ketcheson_3s, ketcheson_3s_form
public :: imex_lmm_coefficients, imex_lmm, IMEX_LMM_SCHEMES, SCHEME_SBDF_1, SCHEME_SBDF_2, SCHEME_SBDF_3
public :: SCHEME_SBDF_4, SCHEME_CNAB, SCHEME_MCNAB, SCHEME_CNLF, imex_lmm_history, imex_lmm_starter
public :: FORM_RKC, RKC_MAX_STAGES, rkc_name, rkc_kind_of, rkc_stages_of, rkc, rkc_form, rkc_stages
public :: FORM_LINEAR_SSP_2R, FORM_MULTISTEP, FORM_IMEX_LOW_STORAGE, LSSP_MAX_STAGES, lssp_name
public :: registers_needed
public :: selah_scheme_name
! L1: box and kernels
public :: box, LAYOUT_V_FIRST, LAYOUT_V_LAST, box_interior, box_range, box_components, box_dim, component_dim
public :: box_on, box_wait
public :: selah_copy, selah_axpy, selah_lincomb, selah_stage_state, selah_step_update, selah_step_error
public :: selah_shu_osher_2r_stage, selah_williamson_2n_stage, selah_stage_current, selah_leapfrog_step
public :: selah_kcl_stage, selah_ketcheson_3s_stage, selah_rkc_stage
public :: selah_step_error_acc, selah_shu_osher_2r_stage_err
public :: selah_history, selah_history_stage
public :: selah_lincomb_to, selah_axpy_to, selah_scale_to
! L2: stepper
public :: stepper
! L2: additive splitting of the field step and the caller's flow
public :: additive_splitting, OPERATOR_FIELD, OPERATOR_FLOW, SCHEME_LIE, ADDITIVE_SCHEMES
! L1: the two-level particle pushers
public :: PUSHER_BORIS, PUSHER_BORIS_RELATIVISTIC, PUSHER_VAY, PUSHER_HIGUERA_CARY, selah_push
endmodule selah
