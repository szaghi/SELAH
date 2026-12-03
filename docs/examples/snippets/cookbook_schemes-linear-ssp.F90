integer(I4P), parameter :: S(4) = [2_I4P, 5_I4P, 13_I4P, LSSP_MAX_STAGES]
type(butcher_tableau)   :: bt
integer(I4P)            :: i, v
character(SCHEME_NAME_LEN) :: name

print '(A)', 'scheme          stages  linear order  SSP coeff  registers: Butcher  linear-ssp-2r'
do v=1, 2
   do i=1, size(S)
      name = lssp_name(S(i), order_s=(v == 1))           ! 'lssp-13' (order 13) or 'lssp-13-1' (order 12)
      bt = butcher(trim(name))
      print '(A14,I8,I14,F11.4,I19,I15)', name, bt%stages, bt%order, bt%ssp_coefficient, &
            registers_needed(name, FORM_BUTCHER), registers_needed(name, FORM_LINEAR_SSP_2R)
   enddo
enddo
