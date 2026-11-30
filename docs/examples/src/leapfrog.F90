!run -s leapfrog leapfrog
program leapfrog_tour
!< Tutorial, chapter 15: the leapfrog and its filter on the periodic advection: the start-up, the computational mode,
!< a checkpoint and a change of step, the stability bound.
use selah
use gideon, only : gideon_fd_d1_c2   ! the space operator: GIDEON's centred first derivative
implicit none
integer(I4P), parameter        :: NI=16, NB=4, NMODE=32
real(R_P),    parameter        :: PI=acos(-1._R_P), DX=1._R_P/(NI*NB), COURANT=0.4_R_P
character(*), parameter        :: SCHEMES(2)=[character(12) :: SCHEME_LEAPFROG, SCHEME_LEAPFROG_RAW]
real(R_P), allocatable, target :: q(:,:,:,:,:), qa(:,:,:,:,:), qb(:,:,:,:,:)
real(R_P), allocatable         :: hc(:,:,:,:,:), rec(:,:,:), cold(:,:,:), mode(:,:)
real(R_P), pointer             :: h(:,:,:,:,:)
type(stepper)                  :: st, sa, sb
type(box)                      :: bx
real(R_P)                      :: dt, grow(2,2), amp(2,2), w(2)
complex(R_P)                   :: a_phys, a_comp
integer(I4P)                   :: s, n, j
logical                        :: same

allocate(q(1:1, 0:NI+1, 0:2, 0:2, 1:NB))
allocate(qa, qb, hc, mold=q)
bx = box_interior(LAYOUT_V_FIRST, 1_I4P, NI, 1_I4P, 1_I4P, 1_I4P, NB)
dt = COURANT * DX                                                       ! a Courant number of 0.4
!region startup
do s=1, 2
   call st%initialize(trim(SCHEMES(s)), FORM_LEAPFROG, lb=lbound(q), ub=ubound(q))
   print '(A,A12,A,F7.4,A,F7.4)', 'scheme ', SCHEMES(s), ' imaginary-axis bound', st%imag_axis_bound(), &
         ', real-axis bound', st%real_axis_bound()
   call initial(q, smooth=.true.)
   print '(A,I0,A,L1)', '   before step 1: stages() = ', st%stages(), ', history_is_ready() = ', st%history_is_ready()
   call advance(st, q, dt, 1_I4P)                                  ! the start-up: one ssp-22 step
   print '(A,I0,A,L1)', '   after step 1:  stages() = ', st%stages(), ', history_is_ready() = ', st%history_is_ready()
   call st%destroy
enddo
!endregion startup

! the computational mode: a run whose history is set to q (U^{-1} = U^0, no start-up) against the started run
allocate(rec(NI*NB, 0:NMODE, 2), cold(NI*NB, 0:NMODE, 2), mode(NMODE-1, 2))
do s=1, 2
   call st%initialize(trim(SCHEMES(s)), FORM_LEAPFROG, lb=lbound(q), ub=ubound(q))
   call initial(q, smooth=.true.)
   call advance(st, q, dt, NMODE, rec(:,:,s))
   call st%destroy
   !region cold
   call st%initialize(trim(SCHEMES(s)), FORM_LEAPFROG, lb=lbound(q), ub=ubound(q))
   call initial(q, smooth=.true.)
   h => st%history()
   h = q                                                           ! U^{-1} = U^0: a step of 2 dt from U^0 next
   call st%resume_history(dt)                                      ! no start-up
   call advance(st, q, dt, NMODE, cold(:,:,s))
   call st%destroy
   !endregion cold
   do n=1, NMODE-1                                                 ! the 2-step oscillation of the difference
      mode(n,s) = maxval(abs(cold(:,n+1,s) - rec(:,n+1,s) - 2*(cold(:,n,s) - rec(:,n,s)) &
                             + cold(:,n-1,s) - rec(:,n-1,s))) / 4
   enddo
enddo
print '(A)', 'step   computational mode, history = q at the start: leapfrog   leapfrog-raw'
do n=1, NMODE-1
   print '(I4,ES51.3,ES15.3)', n, mode(n,:)
enddo

!region checkpoint
call sa%initialize(SCHEME_LEAPFROG_RAW, FORM_LEAPFROG, lb=lbound(q), ub=ubound(q))
call initial(qa, smooth=.true.)
call advance(sa, qa, dt, 12_I4P)
h => sa%history()
qb = qa ; hc = h                                                   ! the checkpoint: q and the history
call advance(sa, qa, dt, 12_I4P)                                   ! the uninterrupted run, 24 steps
call sb%initialize(SCHEME_LEAPFROG_RAW, FORM_LEAPFROG, lb=lbound(q), ub=ubound(q))
h => sb%history()
h = hc                                                             ! the restart: the history written back
call sb%resume_history(dt)
call advance(sb, qb, dt, 12_I4P)                                   ! 12 + 12 steps
same = all(qa == qb)
print '(A,L1)', 'checkpoint at step 12, resumed to step 24: bitwise the uninterrupted run: ', same
!endregion checkpoint
!region restart
call sa%restart_history                                            ! a new step: the next step is a start-up
print '(A,I0)', 'restart_history, then dt / 2: stages() = ', sa%stages()
call advance(sa, qa, dt / 2, 4_I4P)
print '(A,I0,A,L1)', '   after 4 steps of dt / 2: stages() = ', sa%stages(), ', history_is_ready() = ', &
      sa%history_is_ready()
!endregion restart
call sa%destroy ; call sb%destroy

!region bound
do s=1, 2                                                          ! a square wave, 400 steps
   do j=1, 2                                                       ! Courant numbers below and above the bound
      call st%initialize(trim(SCHEMES(s)), FORM_LEAPFROG, lb=lbound(q), ub=ubound(q))
      w(j) = merge(0.95_R_P, 2._R_P, j == 1) * st%imag_axis_bound()  ! omega dt of the fastest mode, 4 cells long
      call leapfrog_roots(leapfrog(trim(SCHEMES(s))), cmplx(0._R_P, w(j), R_P), a_phys, a_comp)
      amp(j,s) = max(abs(a_phys), abs(a_comp))                     ! the larger root of Williams's eq. (11)
      call initial(q, smooth=.false.)
      call advance(st, q, w(j) * DX, 400_I4P)
      grow(j,s) = maxval(abs(q(1,1:NI,1,1,:)))
      call st%destroy
   enddo
enddo
print '(A)', 'Courant number / bound:            0.95                     2'
print '(A)', '              largest |root|   max |q| at step 400   largest |root|   max |q| at step 400'
do s=1, 2
   print '(A12,2(F17.4,ES20.3E3))', SCHEMES(s), (amp(j,s), grow(j,s), j=1, 2)
enddo
!endregion bound
if (.not. same) error stop 'leapfrog: the resumed run differs from the uninterrupted one'

contains
   subroutine advance(st, q, dt, nsteps, rec)
   !< nsteps steps; stages() asked at every step (2 for a start-up, 1 after); q after each step into rec.
   type(stepper), intent(inout)           :: st
   real(R_P),     intent(inout), target   :: q(1:,0:,0:,0:,1:)
   real(R_P),     intent(in)              :: dt
   integer(I4P),  intent(in)              :: nsteps
   real(R_P),     intent(inout), optional :: rec(:,0:)
   real(R_P), pointer                     :: r(:,:,:,:,:)
   integer(I4P)                           :: step, k

   if (present(rec)) rec(:,0) = reshape(q(1,1:NI,1,1,:), [NI*NB])
   do step=1, nsteps
      !region step
      call st%begin_step(bx, q)
      do k=1, st%stages()                                         ! the stage state is q itself in this form
         call st%begin_stage(k, bx, dt, q)
         r => st%rhs_register()
         call fill_ghosts(q)
         call residual(q, r)
         call st%end_stage(k, bx, dt, q)
      enddo
      call st%finish_step(bx, dt, q)                               ! the filter, and the history for the next step
      !endregion step
      if (present(rec)) rec(:,step) = reshape(q(1,1:NI,1,1,:), [NI*NB])
   enddo
   endsubroutine advance

   subroutine initial(q, smooth)
   !< sin(2 pi x), or a square wave (1 on block 2).
   real(R_P), intent(out) :: q(1:,0:,0:,0:,1:)
   logical,   intent(in)  :: smooth
   integer(I4P)           :: b, i

   q = 0._R_P
   do b=1, NB
      do i=1, NI
         q(1,i,1,1,b) = merge(sin(2._R_P*PI*((b-1)*NI + i - 0.5_R_P)*DX), merge(1._R_P, 0._R_P, b == 2), smooth)
      enddo
   enddo
   endsubroutine initial

   subroutine fill_ghosts(u)
   real(R_P), intent(inout) :: u(1:,0:,0:,0:,1:)
   integer(I4P)             :: b
   do b=1, NB
      u(1,0,1,1,b)    = u(1,NI,1,1,1 + modulo(b-2, NB))
      u(1,NI+1,1,1,b) = u(1,1,1,1,1 + modulo(b, NB))
   enddo
   endsubroutine fill_ghosts

   subroutine residual(u, r)
   real(R_P), intent(in)    :: u(1:,0:,0:,0:,1:)
   real(R_P), intent(inout) :: r(1:,0:,0:,0:,1:)
   integer(I4P)             :: b, i
   real(R_P)                :: d
   do b=1, NB
      do i=1, NI
         call gideon_fd_d1_c2([u(1,i-1,1,1,b), u(1,i,1,1,b), u(1,i+1,1,1,b)], DX, d) ; r(1,i,1,1,b) = -d
      enddo
   enddo
   endsubroutine residual
endprogram leapfrog_tour
