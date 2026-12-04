do while (t < 1._R_P)
   call st%begin_step(bx, u)
   do k=1, st%stages()
      call st%begin_stage(k, bx, DT, u)
      if (st%stage_state_is_q(k)) then ; us => u ; else ; call st%stage_state_view(us) ; endif
      call st%rhs_register_view(r)
      r = -us**2                                             ! the caller's residual
      call st%end_stage(k, bx, DT, u)
   enddo
   call st%finish_step(bx, DT, u)                            ! u is u^{n+1}; the residuals are kept until begin_step
   do while (i <= size(T_OUT))                               ! every output time inside this step
      if (T_OUT(i) > t + DT) exit
      theta = (T_OUT(i) - t) / DT
      call st%dense_output(theta, bx, DT, u, out)            ! out = the solution at t + theta DT
      print '(F6.2,ES16.2)', T_OUT(i), maxval(abs(out - u0 / (1._R_P + u0 * T_OUT(i))))
      i = i + 1
   enddo
   t = t + DT
enddo
