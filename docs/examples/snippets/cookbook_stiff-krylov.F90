integer(I4P), parameter :: NX = 32
real(R_P),    parameter :: H = 1._R_P / (NX + 1), DT = 100._R_P * 0.5_R_P * H**2
type(stepper)           :: st
type(newton_krylov)     :: nk
type(box)               :: bx
real(R_P), allocatable, target :: q(:)
real(R_P), pointer      :: y(:,:,:,:,:), r(:,:,:,:,:)
integer(I4P)            :: k, istep, i

bx = box_interior(lb=[0_I4P], ub=[NX+1], ngc=1_I4P, components=.false.)
allocate(q(0:NX+1))
q = [(sin(acos(-1._R_P) * i * H) + 0.5_R_P * sin(7._R_P * acos(-1._R_P) * i * H), i=0, NX+1)]
call st%initialize('bdf-1', FORM_MULTISTEP, lb=[0_I4P], ub=[NX+1], components=.false., iterations=2_I4P)
call nk%initialize(m=NK_MAX_RESTART, rtol=1.e-12_R_P)    ! GMRES(16), no preconditioner
print '(A)', ' step  Newton steps  Krylov iterations  reductions  residuals      u(1/2)'
do istep=1, 5
   call st%begin_step(bx, q)
   do k=1, st%stages()
      call st%begin_stage(k, bx, DT, q)
      if (st%stage_state_is_q(k)) then
         r => st%rhs_register()
         call heat(q, r(1,:,1,1,1), H)
      else                                              ! Newton-GMRES from E + gamma R(U^n)
         call nk%start(DT * st%stage_gamma(k), st%explicit_part(), st%stage_state(), st%rhs_register())
         do while (nk%request() /= NK_DONE)
            select case(nk%request())
            case(NK_RESIDUAL)                           ! R at the state it names, into the register it names
               y => nk%state_view() ; r => nk%residual_view()
               call heat(y(1,:,1,1,1), r(1,:,1,1,1), H)
            case(NK_REDUCE)                             ! with MPI: nk%sums(1:nk%nsums) summed over the ranks
            case(NK_PRECONDITION)                       ! not asked: initialize(preconditioned=.false.)
            endselect
            call nk%advance(bx)
         enddo
      endif
      call st%end_stage(k, bx, DT, q)
   enddo
   call st%finish_step(bx, DT, q)
   print '(I5,I10,I17,I15,I11,F17.10)', istep, nk%newton, nk%krylov, nk%reductions, nk%residuals, &
         q(NX/2 + 1) / 2._R_P + q(NX/2) / 2._R_P
enddo
call st%destroy ; call nk%destroy
