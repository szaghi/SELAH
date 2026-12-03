character(SCHEME_NAME_LEN), parameter :: NAMES(3) = [character(SCHEME_NAME_LEN) :: SCHEME_MSRK_SSP_223, &
                                                     SCHEME_MSRK_SSP_323, SCHEME_MSRK_SSP_458]
type(msrk_coefficients) :: m
integer(I4P)            :: s, ms, mr

if (any(NAMES /= MSRK_SSP_SCHEMES)) error stop 'msrk: the list differs'
print '(A)', 'scheme           steps  order  variable step  C (constant dt)  real-axis  imaginary-axis  registers  start-up'
do s=1, size(NAMES)
   m = msrk(trim(NAMES(s)))                             ! steps, stages, d, ah, a, q, bh, b, c; ssp and bounds
   print '(A16,I6,I7,L10,F17.4,F11.4,F16.4,I11,2X,A)', NAMES(s), m%steps, m%order, .false., m%ssp, m%real_bound, &
         m%imag_bound, registers_needed(trim(NAMES(s)), FORM_MULTISTEP), multistep_starter(trim(NAMES(s)))
enddo
do s=1, size(NAMES)
   m = msrk(trim(NAMES(s)))
   call msrk_history(m, ms, mr)                         ! the levels besides U^n, R^n: U^{n-1..n-ms}, R^{n-1..n-mr}
   print '(A,A,I2,A,I2,A,I2,A,*(F8.4))', trim(NAMES(s)), ': stages', m%stages, ', levels U', ms, ' and R', mr, &
         ', stage times', m%c
enddo
