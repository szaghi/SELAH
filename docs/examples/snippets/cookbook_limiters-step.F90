call st%begin_step(bx, q)
do k=1, st%stages()
   call st%begin_stage(k, bx, dt, q)                         ! the stage state is q itself
   call st%rhs_register_view(r)
   lowest = min(lowest, minval(q(1:NC)))
   q(0) = q(NC) ; q(NC+1) = q(1)
   r(1:NC) = -(q(2:NC+1) - q(0:NC-1)) / (2 * DX)             ! central: not positivity-preserving
   tau = merge(dt, st%stage_euler_fraction(k) * dt, run == 2) ! the forward-Euler step to make admissible
   if (run > 1) then
      do i=1, NC
         if (q(i) + tau * r(i) < RHO_MIN) then              ! cut the residual: q + tau r = RHO_MIN
            r(i) = (RHO_MIN - q(i)) / tau
            limited = limited + 1
         endif
      enddo
   endif
   call st%end_stage(k, bx, dt, q)
enddo
call st%finish_step(bx, dt, q)
