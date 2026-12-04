integer(I4P), parameter :: NX = 32
real(R_P),    parameter :: H = 1._R_P / (NX + 1), DT = 10._R_P * 0.5_R_P * H**2
type(stepper)           :: st
type(anderson_mixing)   :: aa
type(box)               :: bx
real(R_P), allocatable, target :: q(:)
real(R_P), pointer      :: y(:), r(:)
real(R_P), allocatable  :: sums(:)
integer(I4P)            :: k, istep, m, i, its

bx = box_interior(lb=[0_I4P], ub=[NX+1], ngc=1_I4P, components=.false.)
print '(A)', ' depth  residuals per step (5 steps)   u(1/2) at t = 5 dt'
do m=8, ANDERSON_MAX_DEPTH, 4                            ! depth 8, 12, 16 (4 diverges here)
   allocate(q(0:NX+1))
   q = [(sin(acos(-1._R_P) * i * H) + 0.5_R_P * sin(7._R_P * acos(-1._R_P) * i * H), i=0, NX+1)]
   q(0) = 0._R_P ; q(NX+1) = 0._R_P
   call st%initialize('bdf-1', FORM_MULTISTEP, lb=[0_I4P], ub=[NX+1], components=.false., iterations=2_I4P)
   call aa%initialize(m, rtol=1.e-12_R_P, max_iterations=200_I4P)
   allocate(sums(aa%sums_size()))
   write(*, '(I6,A)', advance='no') m, '  '
   do istep=1, 5
      call st%begin_step(bx, q)
      do k=1, st%stages()
         call st%begin_stage(k, bx, DT, q)
         call st%rhs_register_view(r)
         if (st%stage_state_is_q(k)) then
            call heat(q, r, H)
         else                                           ! Anderson from E + gamma R(U^n), the stepper's iterate
            call st%stage_state_view(y)
            call aa%start
            do
               call heat(y, r, H)
               call aa%residual(bx, DT * st%stage_gamma(k), st%explicit_part(), st%rhs_register(), &
                                st%stage_state(), sums)
               if (aa%converged(sums)) exit             ! with MPI: sums reduced (summed) over the ranks first
               call aa%mix(bx, st%stage_state(), sums)
            enddo
            its = aa%iterations
         endif
         call st%end_stage(k, bx, DT, q)
      enddo
      call st%finish_step(bx, DT, q)
      write(*, '(I5)', advance='no') its
   enddo
   print '(F17.10)', q(NX/2 + 1) / 2._R_P + q(NX/2) / 2._R_P
   call st%destroy ; call aa%destroy
   deallocate(q, sums)
enddo
