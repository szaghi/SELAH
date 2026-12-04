do while (t < 1._R_P)
   dt_try = min(dt, 1._R_P - t)
   call st%begin_step(bx, u)
   do k=1, st%stages()
      call st%begin_stage(k, bx, dt_try, u)
      if (st%stage_needs_residual(k)) then                   ! not stage 1 of a step redone, or after an accepted one
         if (st%stage_state_is_q(k)) then ; us => u ; else ; call st%stage_state_view(us) ; endif
         call st%rhs_register_view(r)
         r = (t + st%stage_time(k) * dt_try) * us**2         ! the caller's residual
         nres = nres + 1
      endif
      call st%end_stage(k, bx, dt_try, u)
   enddo
   call st%step_error(bx, dt_try, u, TOL, 0._R_P, emax, esum, ncells)  ! atol = TOL, rtol = 0
   ! with several boxes or ranks: emax = the max over all of them (MPI_Allreduce, MPI_MAX) here
   call ctl%propose(dt_try, emax, dt, accept)               ! accept or reject, and the next step
   if (accept) then
      call st%finish_step(bx, dt_try, u)
      t = t + dt_try ; dt_min = min(dt_min, dt_try) ; dt_max = max(dt_max, dt_try)
      if (any(u < 0._R_P)) then                              ! a limiter changing u: the carried residual is stale
         u = max(u, 0._R_P) ; call st%invalidate_residuals
      endif
   endif                                                     ! rejected: u is still u^n, redone with dt
enddo
