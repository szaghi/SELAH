!run -s checkpoint cookbook_checkpoint
program cookbook_checkpoint
!< Cookbook, a leapfrog checkpoint: a forced 1-D advection, leapfrog-raw; 40 steps uninterrupted, against 20 steps, a
!< checkpoint file (q, the history, t, dt), a new stepper restarted from it and 20 more steps; and against a restart
!< that drops the history.
use selah
use gideon, only : gideon_fd_d1_c2   ! the space operator: GIDEON's centred first derivative
implicit none
integer(I4P), parameter        :: NC=32, NSTEPS=40
real(R_P),    parameter        :: PI=acos(-1._R_P), DX=1._R_P/NC, DT=0.4_R_P*DX
real(R_P), allocatable, target :: q(:), qa(:), qn(:)
real(R_P), pointer             :: h(:)
type(stepper)                  :: st
type(box)                      :: bx
real(R_P)                      :: t, ta, dts
integer(I4P)                   :: unit, lo, hi

allocate(q(0:NC+1))                                              ! a scalar field, one ghost cell each side
bx = box_interior(lb=[0], ub=[NC+1], ngc=1, components=.false.)
lo = bx%lo(box_dim(bx, 1_I4P)) ; hi = bx%hi(box_dim(bx, 1_I4P))
! the reference: NSTEPS steps uninterrupted
call st%initialize(SCHEME_LEAPFROG_RAW, FORM_LEAPFROG, lb=[0], ub=[NC+1], components=.false.)
call initial(q, t)
call advance(q, t, NSTEPS)
qa = q ; ta = t
call st%destroy
!region checkpoint
call st%initialize(SCHEME_LEAPFROG_RAW, FORM_LEAPFROG, lb=[0], ub=[NC+1], components=.false.)
call initial(q, t)
call advance(q, t, NSTEPS/2)
call st%history_view(h)                                          ! the filtered U^{n-1}, with the field's bounds
open(newunit=unit, file='leapfrog.chk', access='stream', form='unformatted', status='replace')
write(unit) t, DT, q, h                                          ! the state of a leapfrog run is q AND its history
close(unit)
call st%destroy
!endregion checkpoint
!region restart
call st%initialize(SCHEME_LEAPFROG_RAW, FORM_LEAPFROG, lb=[0], ub=[NC+1], components=.false.)  ! a new run
call st%history_view(h)
open(newunit=unit, file='leapfrog.chk', access='stream', form='unformatted', status='old')
read(unit) t, dts, q, h                                          ! the history written back into the stepper
close(unit)
call st%resume_history(dts)                                      ! valid for steps of dts: no start-up
call advance(q, t, NSTEPS/2)
!endregion restart
print '(A,I0,A,I0,A,L1)', 'restarted at step ', NSTEPS/2, ', run to step ', NSTEPS, ': bitwise the uninterrupted run: ', &
      all(q == qa) .and. t == ta
call st%destroy
! a restart without the history: the next step is the start-up, a different run
call st%initialize(SCHEME_LEAPFROG_RAW, FORM_LEAPFROG, lb=[0], ub=[NC+1], components=.false.)
open(newunit=unit, file='leapfrog.chk', access='stream', form='unformatted', status='old')
read(unit) t, dts
allocate(qn(0:NC+1)) ; read(unit) qn
close(unit)
call advance(qn, t, NSTEPS/2)
print '(A,ES9.2)', 'restarted without the history: max |q - q_uninterrupted| = ', maxval(abs(qn(lo:hi) - qa(lo:hi)))
call st%destroy
if (.not. all(q == qa)) error stop 'checkpoint: the restarted run differs'

contains
   subroutine advance(q, t, nsteps)
   !< nsteps leapfrog steps of q' = -q_x + f(t) (central differences, periodic), the forcing at the stage time.
   real(R_P),    intent(inout), target :: q(0:)
   real(R_P),    intent(inout)         :: t
   integer(I4P), intent(in)            :: nsteps
   real(R_P), pointer                  :: r(:)
   integer(I4P)                        :: step, k, i
   real(R_P)                           :: d

   do step=1, nsteps
      !region step
      call st%begin_step(bx, q)
      do k=1, st%stages()                                        ! 2 at the start-up (ssp-22), 1 after
         call st%begin_stage(k, bx, DT, q)                       ! the stage state is q in this form
         call st%rhs_register_view(r)
         q(lo-1) = q(hi) ; q(hi+1) = q(lo)
         do i=lo, hi
            call gideon_fd_d1_c2([q(i-1), q(i), q(i+1)], DX, d)
            r(i) = -d + 0.1_R_P * cos(2 * PI * (t + st%stage_time(k) * DT))
         enddo
         call st%end_stage(k, bx, DT, q)
      enddo
      call st%finish_step(bx, DT, q)
      t = t + DT
      !endregion step
   enddo
   endsubroutine advance

   subroutine initial(q, t)
   real(R_P), intent(out) :: q(0:), t
   integer(I4P)           :: i

   q = [(sin(2 * PI * (i - 0.5_R_P) * DX), i=0, NC+1)] ; t = 0._R_P
   endsubroutine initial
endprogram cookbook_checkpoint
