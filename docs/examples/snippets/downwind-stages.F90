do k=1, st%stages()
   call st%begin_stage(k, bx, dt, q)
   if (st%stage_state_is_q(k)) then ; u => q ; else ; u => st%stage_state() ; endif
   r => st%rhs_register()
   u(1,0,1,1,1) = u(1,NI,1,1,1) ; u(1,NI+1,1,1,1) = u(1,1,1,1,1)           ! periodic ghosts
   o = 0                                                                   ! F: the upwind cell's value
   if (down .and. st%stage_residual_is_downwind(k)) o = 1                  ! F~: the downwind cell's
   do i=1, NI                                                              ! flux form, GIDEON's face values
      call gideon_fv_face_ul1(u(1,i-1+o:i-1+o,1,1,1), fl) ; call gideon_fv_face_ul1(u(1,i+o:i+o,1,1,1), fr)
      r(1,i,1,1,1) = -(fr - fl) / dx
   enddo
   call st%end_stage(k, bx, dt, q)
enddo
