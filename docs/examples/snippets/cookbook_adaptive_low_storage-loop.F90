do while (t < 1._R_P)
   dt_try = min(dt, 1._R_P - t)
   call st%begin_step(bx, u)
   do k=1, st%stages()
      call st%begin_stage(k, bx, dt_try, u)
      if (st%stage_state_is_q(k)) then                     ! the two-register form: every stage on u itself;
         us => u                                           ! the KCL forms: stage 1 on u, then in a register
      else
         call st%stage_state_view(us)
      endif
      call st%rhs_register_view(r)
      r = (t + st%stage_time(k) * dt_try) * us**2
      call st%end_stage(k, bx, dt_try, u)
   enddo
   call st%step_error(bx, dt_try, u, TOL, 0._R_P, emax, esum, ncells)  ! u is already u^{n+1} here
   call ctl%propose(dt_try, emax, dt, accept)
   if (accept) then
      call st%finish_step(bx, dt_try, u)
      t = t + dt_try
   else
      call st%reject_step(bx, u)                              ! u^n back, then the step again with dt
   endif
enddo
