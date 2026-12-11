do while (t < T_END)
   dt_try = min(dt, T_END - t)
   s = rkc_stages(2_I4P, RHO * dt_try, safety=1.05_R_P)      ! the fewest stages stable at this step
   if (s == 0) then                                          ! beyond rkc2-16: a shorter step
      dt = 0.5_R_P * dt ; cycle
   endif
   call st%rkc_set_stages(s)                                 ! the coefficients change, the registers do not
   call st%begin_step(bx, u)
   do k=1, st%stages()                                       ! s stages and F(Y_s), the next step's F(Y_0)
      call st%begin_stage(k, bx, dt_try, u)
      if (st%stage_needs_residual(k)) then                   ! stage 1 after an accepted step: F(q^n) is in place
         if (st%stage_state_is_q(k)) then
            us => u
         else
            call st%stage_state_view(us)
         endif
         call st%rhs_register_view(r)
         call heat(us, r) ; nres = nres + 1
      endif
      call st%end_stage(k, bx, dt_try, u)
   enddo
   call st%step_error(bx, dt_try, u, TOL, TOL, emax, esum, ncells)
   call ctl%propose(dt_try, sqrt(esum / real(ncells, R_P)), dt, accept)
   if (accept) then
      call st%finish_step(bx, dt_try, u)
      t = t + dt_try ; nsteps = nsteps + 1 ; smin = min(smin, s) ; smax = max(smax, s)
   else
      call st%reject_step(bx, u) ; nrej = nrej + 1           ! q^n back; F(q^n) kept for the step again
   endif
enddo
