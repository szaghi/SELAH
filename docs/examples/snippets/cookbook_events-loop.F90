do while (impacts < 3)
   call st%begin_step(bx, u)
   do k=1, st%stages()
      call st%begin_stage(k, bx, DT, u)
      if (st%stage_state_is_q(k)) then ; us => u ; else ; call st%stage_state_view(us) ; endif
      call st%rhs_register_view(r)
      r = [us(2), -G]                                        ! the caller's residual
      call st%end_stage(k, bx, DT, u)
   enddo
   call st%finish_step(bx, DT, u)
   call ev%step(t, DT, g_of(u))                              ! the events' values at the step's end
   do while (ev%locating())                                  ! a zero in this step: the locator asks for trial points
      call st%dense_output(ev%next_theta(), bx, DT, u, out)
      call ev%update(g_of(out))
      if (ev%event() == 0) cycle
      call st%dense_output(ev%event_theta(), bx, DT, u, out)
      print '(I3,F12.6,2F11.5)', ev%event(), ev%event_time(), out
      if (ev%is_terminal()) exit
      call ev%resume                                         ! not terminal: the rest of the step
   enddo
   if (ev%event() > 0 .and. ev%is_terminal()) then           ! the impact: restart from it, bounced
      impacts = impacts + 1
      u = [0._R_P, -E * out(2)] ; t = ev%event_time()
      call ev%start(g_of(u))
   else
      t = t + DT
   endif
enddo
