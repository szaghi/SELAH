integer(I4P), parameter :: NV = 3, NCELL = 4
type(stepper)           :: st
type(newton_solver)     :: nw
type(box)               :: bx
real(R_P), allocatable, target :: q(:,:,:,:,:), jac(:,:,:,:,:,:)
real(R_P), pointer      :: y(:,:,:,:,:), r(:,:,:,:,:), e(:,:,:,:,:)
real(R_P)               :: t, dt, dmax
integer(I4P)            :: k, n, itmax

if (NV > NEWTON_MAX_BLOCK) error stop 'newton: a block of at most NEWTON_MAX_BLOCK components'
bx = box_interior(LAYOUT_V_FIRST, NV, NCELL, 1_I4P, 1_I4P, 0_I4P, 1_I4P) ! (v, i, j, k, b), no ghost cells
allocate(q(NV,NCELL,1,1,1), jac(NV,NCELL,1,1,1,NV))                        ! jac(v, cell, w) = dR_v/dy_w
q = 0._R_P ; q(1,:,:,:,:) = 1._R_P
call st%initialize('bdf-1', FORM_MULTISTEP, lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=bx%hi, iterations=2_I4P)
call nw%initialize(NEWTON_BLOCK, atol=1.e-14_R_P, rtol=1.e-10_R_P)
t = 0._R_P ; dt = 1.e-5_R_P ; itmax = 0
print '(A)', '     t          y1           y2           y3      |y1+y2+y3-1|  Newton iterations'
do n=1, 40
   call st%begin_step(bx, q)
   do k=1, st%stages()
      call st%begin_stage(k, bx, dt, q)
      call st%rhs_register_view(r)
      if (st%stage_state_is_q(k)) then
         y => q
      else                                              ! U = E + gamma R(U), Newton from U^n
         call st%stage_state_view(y)
         call st%explicit_part_view(e)
         y = q
         call nw%start
         do
            call robertson(y, r)
            call robertson_jacobian(y, jac)
            dmax = nw%update(bx, dt * st%stage_gamma(k), e, r, y, jac=jac)
            if (nw%converged(dmax)) exit                 ! with MPI: dmax reduced (max) over the ranks first
         enddo
         itmax = max(itmax, nw%iterations)
      endif
      call robertson(y, r)                              ! the stage's residual, at the solution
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
