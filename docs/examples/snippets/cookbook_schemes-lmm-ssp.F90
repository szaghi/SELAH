character(SCHEME_NAME_LEN), parameter :: NAMES(8) = [character(SCHEME_NAME_LEN) :: SCHEME_LMM_SSP_32, &
                       SCHEME_LMM_SSP_43, SCHEME_LMM_SSP_53, SCHEME_LMM_SSP_VSS_22, SCHEME_LMM_SSP_VSS_32, &
                       SCHEME_LMM_SSP_VSS_33, SCHEME_LMM_SSP_VSS_43, SCHEME_LMM_SSP_VSS_53]
type(lmm_coefficients) :: c
integer(I4P)           :: s, k, p
logical                :: vss

if (any(NAMES /= LMM_SSP_SCHEMES)) error stop 'lmm-ssp: the list differs'
print '(A)', 'scheme           steps  order  variable step  C (constant dt)  real-axis  imaginary-axis  registers  start-up'
do s=1, size(NAMES)
   call lmm_ssp_family(NAMES(s), k, p, vss)
   c = lmm(trim(NAMES(s)))                              ! the coefficients at a constant step
   print '(A16,I6,I7,L10,F17.4,F11.4,F16.4,I11,2X,A)', NAMES(s), k, p, vss, lmm_ssp_coefficient(c), &
         lmm_real_axis_bound(c), lmm_imag_axis_bound(c), registers_needed(trim(NAMES(s)), FORM_MULTISTEP), &
         multistep_starter(trim(NAMES(s)))
enddo
c = lmm_ssp_vss(4_I4P, 3_I4P, omega=3.5_R_P)            ! lmm-ssp-vss-43 after a step shrank: Omega = 3.5 > 3
print '(A,4F9.5,A,F7.4)', 'lmm-ssp-vss-43 at Omega = 3.5: a_1, a_4, b_1, b_4 =', c%a(1), c%a(4), c%b(1), c%b(4), &
      ', C =', lmm_ssp_coefficient(c)
