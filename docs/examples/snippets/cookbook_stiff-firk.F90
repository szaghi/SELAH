integer(I4P), parameter :: NV = 3, NCELL = 4, S = 3
type(stepper)           :: st
type(box)               :: bx
type(butcher_tableau)   :: bt
real(R_P), allocatable, target :: q(:,:,:,:,:), jac(:,:,:,:,:,:)
real(R_P), pointer      :: y(:,:,:,:,:), r(:,:,:,:,:), z(:,:,:,:,:)
real(R_P)               :: m(S*NV,S*NV,NCELL), mc(S*NV,S*NV), g(S*NV), t, dt, dmax
integer(I4P)            :: it, n, c, ii, jj, v, w, itmax

bx = box_interior(LAYOUT_V_FIRST, NV, NCELL, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
allocate(q(NV,NCELL,1,1,1), jac(NV,NCELL,1,1,1,NV))
q = 0._R_P ; q(1,:,:,:,:) = 1._R_P
call st%initialize('radau-iia-3', FORM_FULLY_IMPLICIT, lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=bx%hi, &
                   iterations=0_I4P)
bt = butcher('radau-iia-3')
t = 0._R_P ; dt = 1.e-5_R_P ; itmax = 0
print '(A)', '     t          y1           y2           y3      |y1+y2+y3-1|  Newton iterations'
do n=1, 40
   call st%begin_step(bx, q)                         ! Z_i = 0
   call robertson_jacobian(q, jac)                   ! J frozen at q^n: the block I - dt A x J per cell
   do c=1, NCELL
      do jj=1, S ; do ii=1, S ; do w=1, NV ; do v=1, NV
         m((ii-1)*NV+v,(jj-1)*NV+w,c) = merge(1._R_P, 0._R_P, ii == jj .and. v == w) - dt * bt%a(ii,jj) * jac(v,c,1,1,1,w)
      enddo ; enddo ; enddo ; enddo
   enddo
   do it=1, 20
      call st%begin_iteration(it, bx, q)             ! Y_i = q + Z_i
      do ii=1, S
         y => st%stage_state(ii) ; r => st%rhs_register(ii)
         call robertson(y, r)
      enddo
      dmax = 0._R_P
      do c=1, NCELL                                  ! (I - dt A x J) dZ = -Z + dt (A x I) R, then Z = Z + dZ
         do ii=1, S
            z => st%stage_increment(ii)
            g((ii-1)*NV+1:ii*NV) = -z(:,c,1,1,1)
            do jj=1, S
               r => st%rhs_register(jj)
               g((ii-1)*NV+1:ii*NV) = g((ii-1)*NV+1:ii*NV) + dt * bt%a(ii,jj) * r(:,c,1,1,1)
            enddo
         enddo
         mc = m(:,:,c)
         call dense_solve(mc, g)
         do ii=1, S
            z => st%stage_increment(ii)
            z(:,c,1,1,1) = z(:,c,1,1,1) + g((ii-1)*NV+1:ii*NV)
            dmax = max(dmax, maxval(abs(g((ii-1)*NV+1:ii*NV)) / (1.e-14_R_P + 1.e-10_R_P * abs(q(:,c,1,1,1)))))
         enddo
      enddo
      call st%end_iteration(it)
      if (dmax <= 1._R_P) exit                       ! with MPI: dmax reduced (max) over the ranks first
   enddo
   itmax = max(itmax, it)
   call st%finish_step(bx, dt, q)                    ! q + Z_3: radau-iia-3 is stiffly accurate
   t = t + dt
   if (mod(n, 6) == 0 .or. t >= 40._R_P) print '(ES9.2,3ES13.5,A12,I8)', t, q(:,1,1,1,1), &
      merge('below 1e-14', 'ABOVE 1e-14', abs(sum(q(:,1,1,1,1)) - 1._R_P) < 1.e-14_R_P), itmax
   dt = min(1.5_R_P * dt, 40._R_P - t)
   if (dt <= 0._R_P) exit
enddo
call st%destroy
