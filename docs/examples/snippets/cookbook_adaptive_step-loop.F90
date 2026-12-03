do while (t < 1._R_P)
   dt_try = min(dt, 1._R_P - t)
   call st%begin_step(bx, u)
   do k=1, st%stages()
      call st%begin_stage(k, bx, dt_try, u)
      if (st%stage_state_is_q(k)) then ; us => u ; else ; call st%stage_state_view(us) ; endif
      call st%rhs_register_view(r)
      r = (t + st%stage_time(k) * dt_try) * us**2            ! the caller's residual
      call st%end_stage(k, bx, dt_try, u)
   enddo
   call st%step_error(bx, dt_try, u, TOL, 0._R_P, emax, esum, ncells)  ! atol = TOL, rtol = 0
   ! with several boxes or ranks: emax = the max over all of them (MPI_Allreduce, MPI_MAX) here
   if (emax <= 1._R_P) then                                  ! accepted
      call st%finish_step(bx, dt_try, u)
      t = t + dt_try ; accepted = accepted + 1
   else                                                      ! rejected: u is still u^n
      rejected = rejected + 1
      dt = embedded_step_size(dt_try, emax, 1._R_P, bt%embedded_order)
   endif
enddo
