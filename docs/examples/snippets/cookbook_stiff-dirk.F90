integer(I4P), parameter :: NV = 3, NCELL = 4
type(stepper)           :: st
type(newton_solver)     :: nw
type(box)               :: bx
real(R_P), allocatable, target :: q(:,:,:,:,:), jac(:,:,:,:,:,:)
real(R_P), pointer      :: y(:,:,:,:,:), r(:,:,:,:,:), e(:,:,:,:,:)
real(R_P)               :: t, dt, dmax
integer(I4P)            :: k, n, itmax

bx = box_interior(LAYOUT_V_FIRST, NV, NCELL, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
allocate(q(NV,NCELL,1,1,1), jac(NV,NCELL,1,1,1,NV))
q = 0._R_P ; q(1,:,:,:,:) = 1._R_P
call st%initialize('alexander-3', FORM_BUTCHER, lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=bx%hi, iterations=0_I4P)
call nw%initialize(NEWTON_BLOCK, atol=1.e-14_R_P, rtol=1.e-10_R_P)
t = 0._R_P ; dt = 1.e-5_R_P ; itmax = 0
print '(A)', '     t          y1           y2           y3      |y1+y2+y3-1|  Newton iterations'
do n=1, 40
   call st%begin_step(bx, q)
   do k=1, st%stages()
      call st%begin_stage(k, bx, dt, q)
      call st%rhs_register_view(r)
      call st%stage_state_view(y)                    ! E_i: Newton's first guess
      if (st%stage_needs_residual(k)) then           ! an explicit row (none in alexander-3)
         call robertson(y, r)
      else                                           ! U = E_i + dt a_ii R(U), in place
         call st%explicit_part_view(e)
         call nw%start
         do
            call robertson(y, r)                     ! r is scratch here: the stepper recovers K_i at end_stage
            call robertson_jacobian(y, jac)
            dmax = nw%update(bx, dt * st%stage_gamma(k), e, r, y, jac=jac)
            if (nw%converged(dmax)) exit
         enddo
         itmax = max(itmax, nw%iterations)
      endif
      call st%end_stage(k, bx, dt, q)
   enddo
   call st%finish_step(bx, dt, q)
   t = t + dt
   if (mod(n, 6) == 0 .or. t >= 40._R_P) print '(ES9.2,3ES13.5,A12,I8)', t, q(:,1,1,1,1), &
      merge('below 1e-14', 'ABOVE 1e-14', abs(sum(q(:,1,1,1,1)) - 1._R_P) < 1.e-14_R_P), itmax
   dt = min(1.5_R_P * dt, 40._R_P - t)
   if (dt <= 0._R_P) exit
enddo
call st%destroy
