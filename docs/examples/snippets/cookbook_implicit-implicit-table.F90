type(lmm_coefficients)     :: c, cp
integer(I4P)               :: k, m
character(SCHEME_NAME_LEN) :: name

print '(A)', 'scheme  order  iterations  registers   converged: real   imaginary    iterated: real   imaginary'
do k=0, AM_MAX_STEPS
   if (k > 3 .and. mod(k, 5) /= 0) cycle                ! a sample: 0, 1, 2, 3, 5, 10, 15
   name = am_name(k)
   if (am_steps(name) /= k) error stop 'implicit: am_steps does not parse am_name'
   c = lmm(trim(name))                                  ! b(0) /= 0: implicit
   cp = multistep_predictor(trim(name))                 ! k = 0: none, the iterations start from U^n
   m = multistep_iterations(trim(name))                 ! the default: the fewest that keep the order
   print '(A6,I7,I12,I11,F18.4,F12.4,F17.4,F12.4)', name, lmm_order(c), m, &
         registers_needed(trim(name), FORM_MULTISTEP), lmm_real_axis_bound(c), lmm_imag_axis_bound(c), &
         fixed_point_real_axis_bound(c, cp, m), fixed_point_imag_axis_bound(c, cp, m)
enddo
do k=1, ABM_MAX_STEPS
   if (k > 2 .and. iand(k, k - 1) /= 0) cycle           ! a sample: 1, 2, 4, 8, 16
   name = abm_name(k)
   if (abm_steps(name) /= k) error stop 'implicit: abm_steps does not parse abm_name'
   c = lmm(trim(name))                                  ! the corrector, am-<k-1>, over k levels
   cp = multistep_predictor(trim(name))                 ! ab-<k>: the first iterate
   m = multistep_iterations(trim(name))                 ! 1: the predictor has the order
   print '(A6,I7,I12,I11,F18.4,F12.4,F17.4,F12.4)', name, lmm_order(c), m, &
         registers_needed(trim(name), FORM_MULTISTEP), lmm_real_axis_bound(c), lmm_imag_axis_bound(c), &
         fixed_point_real_axis_bound(c, cp, m), fixed_point_imag_axis_bound(c, cp, m)
enddo
do k=1, BDF_MAX_STEPS
   name = bdf_name(k)
   if (bdf_steps(name) /= k) error stop 'implicit: bdf_steps does not parse bdf_name'
   c = lmm(trim(name))                                  ! a(1:k), b(0) = beta, b(1:k) = 0
   cp = multistep_predictor(trim(name))                 ! none: from U^n
   m = multistep_iterations(trim(name))                 ! k
   print '(A6,I7,I12,I11,F18.4,F12.4,F17.4,F12.4)', name, lmm_order(c), m, &
         registers_needed(trim(name), FORM_MULTISTEP), lmm_real_axis_bound(c), lmm_imag_axis_bound(c), &
         fixed_point_real_axis_bound(c, cp, m), fixed_point_imag_axis_bound(c, cp, m)
enddo
