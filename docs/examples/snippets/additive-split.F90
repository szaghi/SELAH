call sp%initialize(scheme)                                   ! lie: field, flow; strang: flow/2, field, flow/2
do n=1, nsteps
   do m=1, sp%substeps()
      h = sp%substep_fraction(m) * dt                        ! the substep's length
      if (sp%substep_operator(m) == OPERATOR_FIELD) then
         call field_step(h)                                  ! one step of the stepper, of length h
      else
         call cool(q, h)                                     ! the caller's flow over h
      endif
   enddo
enddo
