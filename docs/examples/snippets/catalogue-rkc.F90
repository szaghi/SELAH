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
