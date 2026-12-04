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
