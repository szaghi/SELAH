do while (t < 1._R_P)
   dt_try = min(dt, 1._R_P - t)
   call st%begin_step(bx, u)
   do k=1, st%stages()
      call st%begin_stage(k, bx, dt_try, u)
      if (st%stage_state_is_q(k)) then ; us => u ; else ; call st%stage_state_view(us) ; endif
      call st%rhs_register_view(r)
      r = (t + st%stage_time(k) * dt_try) * us**2
      call st%end_stage(k, bx, dt_try, u)
   enddo
   call st%step_error(bx, dt_try, u, TOL, TOL, emax, esum, ncells)                  ! the first estimate
   call st%step_error(bx, dt_try, u, TOL, TOL, emax2, esum2, ncells, second=.true.) ! the second
   ! with several boxes or ranks: reduce emax, emax2 (max), esum, esum2, ncells (sums) here
   if (PAIRS(p) == SCHEME_DOPRI_853) then
      err = dop853_error(esum, esum2, ncells)              ! DOP853's combination of the two
   else
      err = sqrt(max(esum, esum2) / ncells)                 ! bs-54: both estimates must pass
   endif
   call ctl%propose(dt_try, err, dt, accept)
   if (accept) then
      call st%finish_step(bx, dt_try, u)
      t = t + dt_try
   endif
enddo
