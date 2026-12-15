integer(I4P), parameter :: NV = 3, NCELL = 4
type(stepper)           :: st
type(box)               :: bx
real(R_P), allocatable, target :: q(:,:,:,:,:), jac(:,:,:,:,:,:)
real(R_P)               :: t, dt, dmax
integer(I4P)            :: it, n, ii, itmax

bx = box_interior(LAYOUT_V_FIRST, NV, NCELL, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
allocate(q(NV,NCELL,1,1,1), jac(NV,NCELL,1,1,1,NV))
q = 0._R_P ; q(1,:,:,:,:) = 1._R_P
call st%initialize('radau-iia-3', FORM_FULLY_IMPLICIT, lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=bx%hi, &
                   iterations=20_I4P)
t = 0._R_P ; dt = 1.e-5_R_P ; itmax = 0
print '(A)', '     t          y1           y2           y3      |y1+y2+y3-1|  Newton iterations'
do n=1, 40
   call st%begin_step(bx, q)                         ! Z_i = 0
   call robertson_jacobian(q, jac)                   ! J frozen at q^n, per cell
   do it=1, 20
      call st%begin_iteration(it, bx, q)             ! Y_i = q + Z_i
      do ii=1, st%stages()
         call robertson(st%stage_state(ii), st%rhs_register(ii))
      enddo
      call st%solve_iteration(bx, dt, jac, dmax, atol=1.e-14_R_P, rtol=1.e-10_R_P) ! SELAH: every Z_i, per cell
      call st%end_iteration(it)
      if (dmax <= 1._R_P) exit                       ! with MPI: dmax reduced (max) over the ranks first
   enddo
   itmax = max(itmax, it)
   call st%finish_step(bx, dt, q)
   t = t + dt
   if (mod(n, 6) == 0 .or. t >= 40._R_P) print '(ES9.2,3ES13.5,A12,I8)', t, q(:,1,1,1,1), &
      merge('below 1e-14', 'ABOVE 1e-14', abs(sum(q(:,1,1,1,1)) - 1._R_P) < 1.e-14_R_P), itmax
   dt = min(1.5_R_P * dt, 40._R_P - t)
   if (dt <= 0._R_P) exit
enddo
call st%destroy
