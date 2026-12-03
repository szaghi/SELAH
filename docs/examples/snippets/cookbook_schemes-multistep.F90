type(lmm_coefficients) :: c
integer(I4P)           :: k, ms, mr
complex(R8P)           :: roots(2)
character(SCHEME_NAME_LEN) :: starter

print '(A)', 'scheme  steps  order  real-axis bound  imaginary-axis bound  levels (U, R)  registers  start-up'
do k=1, AB_MAX_STEPS
   c = lmm(ab_name(k))                                  ! a(1:k), b(0:k): u^{n+1} = sum a u + dt sum b R
   if (k > 4 .and. mod(k, 4) /= 0) cycle                ! a sample: 1, 2, 3, 4, 8, 12, 16
   call lmm_history(c, ms, mr)                          ! the levels a step reads besides U^n and R^n
   starter = multistep_starter(ab_name(k))              ! RK of order >= k - 1; '' past ab-11: the caller's
   if (len_trim(starter) == 0) starter = '(the caller''s)'
   print '(A6,I7,I7,F17.6,F22.6,I8,I6,I11,2X,A)', ab_name(k), ab_steps(ab_name(k)), lmm_order(c), &
         lmm_real_axis_bound(c), lmm_imag_axis_bound(c), ms, mr, multistep_registers(ab_name(k)), trim(starter)
   if (lmm_order(c) /= multistep_order(ab_name(k))) error stop 'multistep: the order of the form differs'
enddo
print '(2A)', 'the SSP start-up of order 4: ', starter_for_order(4_I4P, ssp=.true.)   ! for an SSP multistep scheme
c = lmm(SCHEME_LEAPFROG)                                ! the leapfrog, unfiltered: a = (0, 1), b = (0, 2, 0)
call lmm_roots(c, (0._R8P, 1._R8P), roots)              ! z = i: its two roots meet on the unit circle
print '(A,2F10.6)', 'leapfrog: |roots| at z = i', abs(roots)
