!run stiff-newton cookbook_stiff newton
!run stiff-newton-diagonal cookbook_stiff diagonal
program cookbook_stiff
!< Cookbook: stiff pointwise terms solved in the implicit stage, by Newton's method cell by cell.
use selah
implicit none
character(16) :: recipe

call get_command_argument(1, recipe)
select case(trim(recipe))
case('newton')   ; call newton
case('diagonal') ; call diagonal
case default     ; error stop 'usage: cookbook_stiff newton|diagonal'
endselect

contains
   subroutine newton
   !< Robertson's kinetics (1966) in every cell: y1' = -0.04 y1 + 1e4 y2 y3, y2' = 0.04 y1 - 1e4 y2 y3 - 3e7 y2^2,
   !< y3' = 3e7 y2^2, from (1, 0, 0). bdf-1 (backward Euler, one step: no history to write) with iterations=2: stage 2
   !< is the implicit stage, solved by the block-diagonal Newton with the caller's 3 x 3 Jacobian per cell; the step
   !< grows by 1.5 from 1e-5 to t = 40, far beyond the explicit bound (2/|lambda| about 1e-4 at t = 40).
   !region newton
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
   !endregion newton
   endsubroutine newton

   subroutine diagonal
   !< Radiative cooling in every cell, u' = -s (u^4 - 1), u from 2 to 16 over the cells, s = 100: each cell's term
   !< depends on its own u only, the diagonal form (dR/du by one more residual, no Jacobian to write). bdf-1, dt = 0.1:
   !< s dt 4 u^3 = 1.6e5 where u = 16, far beyond any explicit step.
   !region diagonal
   integer(I4P), parameter :: NCELL = 4
   real(R_P),    parameter :: S = 100._R_P, DT = 0.1_R_P
   type(stepper)           :: st
   type(newton_solver)     :: nw
   type(box)               :: bx
   real(R_P), allocatable, target :: q(:,:,:,:,:), yp(:,:,:,:,:), rp(:,:,:,:,:)
   real(R_P), pointer      :: y(:,:,:,:,:), r(:,:,:,:,:), e(:,:,:,:,:)
   integer(I4P)            :: k, n, it(NCELL), i

   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, NCELL, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   allocate(q(1,NCELL,1,1,1), yp(1,NCELL,1,1,1), rp(1,NCELL,1,1,1))
   q(1,:,1,1,1) = [(2._R_P**i, i=1, NCELL)]                ! 2, 4, 8, 16
   call st%initialize('bdf-1', FORM_MULTISTEP, lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=bx%hi, iterations=2_I4P)
   call nw%initialize(NEWTON_DIAGONAL, atol=1.e-14_R_P, rtol=1.e-12_R_P, max_iterations=30_I4P)
   print '(A)', ' step       u (four cells)                              Newton iterations'
   do n=1, 5
      call st%begin_step(bx, q)
      do k=1, st%stages()
         call st%begin_stage(k, bx, DT, q)
         call st%rhs_register_view(r)
         if (st%stage_state_is_q(k)) then
            y => q
         else
            call st%stage_state_view(y)
            call st%explicit_part_view(e)
            y = q
            call nw%start
            do
               r = -S * (y**4 - 1._R_P)                    ! R(y)
               call nw%perturb(bx, y, yp)
               rp = -S * (yp**4 - 1._R_P)                  ! R(y + h): the difference quotient's
               if (nw%converged(nw%update(bx, dt * st%stage_gamma(k), e, r, y, rp=rp, yp=yp))) exit
            enddo
            it(1) = nw%iterations
         endif
         r = -S * (y**4 - 1._R_P)
         call st%end_stage(k, bx, DT, q)
      enddo
      call st%finish_step(bx, DT, q)
      print '(I5,4F12.7,I10)', n, q(1,:,1,1,1), it(1)
   enddo
   call st%destroy
   !endregion diagonal
   endsubroutine diagonal

   subroutine robertson(y, r)
   !< Robertson's residual, every cell.
   real(R_P), intent(in)    :: y(:,:,:,:,:) !< State.
   real(R_P), intent(inout) :: r(:,:,:,:,:) !< Residual.

   r(1,:,:,:,:) = -0.04_R_P * y(1,:,:,:,:) + 1.e4_R_P * y(2,:,:,:,:) * y(3,:,:,:,:)
   r(3,:,:,:,:) = 3.e7_R_P * y(2,:,:,:,:)**2
   r(2,:,:,:,:) = -r(1,:,:,:,:) - r(3,:,:,:,:)
   endsubroutine robertson

   subroutine robertson_jacobian(y, jac)
   !< Its Jacobian, jac(v, cell, w) = dR_v/dy_w.
   real(R_P), intent(in)    :: y(:,:,:,:,:)     !< State.
   real(R_P), intent(inout) :: jac(:,:,:,:,:,:) !< Blocks.

   jac(1,:,:,:,:,1) = -0.04_R_P
   jac(1,:,:,:,:,2) = 1.e4_R_P * y(3,:,:,:,:)
   jac(1,:,:,:,:,3) = 1.e4_R_P * y(2,:,:,:,:)
   jac(3,:,:,:,:,1) = 0._R_P
   jac(3,:,:,:,:,2) = 6.e7_R_P * y(2,:,:,:,:)
   jac(3,:,:,:,:,3) = 0._R_P
   jac(2,:,:,:,:,:) = -jac(1,:,:,:,:,:) - jac(3,:,:,:,:,:)
   endsubroutine robertson_jacobian
endprogram cookbook_stiff
