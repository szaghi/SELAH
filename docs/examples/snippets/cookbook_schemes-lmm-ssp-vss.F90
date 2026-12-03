type(stepper)     :: st
type(box)         :: bx
real(R_P), target :: y(1)
real(R_P), pointer :: r(:), u(:)
real(R_P)         :: t, dt
integer(I4P)      :: n, k

call st%initialize(SCHEME_LMM_SSP_VSS_43, FORM_MULTISTEP, lb=[1], ub=[1], components=.false.)
bx = box_interior(lb=[1], ub=[1], ngc=0, components=.false.)
y = 1._R_P ; t = 0._R_P ; dt = 0.1_R_P
do n=1, 6                                               ! 3 start-up steps (ssp-22), then 3 of the scheme
   call st%begin_step(bx, y)
   do k=1, st%stages()
      call st%begin_stage(k, bx, dt, y)
      if (st%stage_state_is_q(k)) then ; u => y ; else ; call st%stage_state_view(u) ; endif
      call st%rhs_register_view(r)
      r(1) = -u(1)**2
      call st%end_stage(k, bx, dt, y)
   enddo
   call st%finish_step(bx, dt, y)
   t = t + dt
   if (st%history_is_ready()) print '(A,I2,A,F8.5,A,3F8.5,A,F7.4)', 'step', n, ': y =', y(1), &
      '   steps that made the levels:', st%history_step(1), st%history_step(2), st%history_step(3), &
      '   C =', st%ssp_coefficient()
   dt = 0.9_R_P * dt                                    ! the step shrinks: Omega > 3, C above 1/3
enddo
call st%destroy
