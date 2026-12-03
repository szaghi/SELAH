!< SELAH test: the history of the multistep form (FORM_MULTISTEP): checkpoints, regrids, ghost cells.

#include "fundal.H"
program selah_test_history
!< SELAH test: the history of the multistep form (FORM_MULTISTEP): checkpoints, regrids, ghost cells.
!<
!< On u' = t u^2 per cell (8 cells, 2 ghost cells each side, u(0) = 0.25 ... 0.69; exact u = 1/(1/u(0) - t^2/2)),
!< with ab-<k>, k = 1..6, its history written exact by the caller (history_view of each level, resume_history):
!<+ **Levels and registers.** history_levels() = k - 1 (the residual levels R^{n-1} .. R^{n-k+1}), registers_needed
!<  = k; a level past history_levels() is null.
!<+ **Checkpoint.** 5 steps, a checkpoint (q and every level copied out), 7 more steps; a new stepper given the
!<  checkpoint (q and every level written back, resume_history(dt)) runs the 7 steps again: q and every level equal to
!<  the uninterrupted run's, bitwise. The phase of the rings differs between the two runs (5 steps against 0): the sums
!<  follow the order of the levels, not of the slots.
!<+ **Regrid by injection.** At the checkpoint, q and every level injected on a grid twice as fine (each cell copied
!<  into two), 7 steps on it: each fine cell equal to its coarse cell of the uninterrupted run, bitwise.
!<+ **Ghost cells.** The ghost cells of q and of every history level, filled with sentinels before the run, are
!<  untouched by it (the stepper never writes a ghost cell): each is its sentinel, or 0 for the ring's head slot, which
!<  the caller never wrote (its registers start zeroed) and which turns into a level as the ring rotates.
!<+ **Accuracy.** After the 12 steps of dt = 0.01 from t = 0.3 the error is below 1e-5 (ab-1: 1e-3; a coarse check,
!<  the orders are checked elsewhere).
use penf, only : I4P, R8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
implicit none
integer(I4P), parameter :: M = 8, NG = 2, N1 = 5, N2 = 7
real(R_P),    parameter :: DT = 0.01_R_P, T0 = 0.3_R_P, SQ = -777._R_P, SH = -999._R_P
integer(I4P) :: k

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
do k=1, 6
   call one_scheme(k)
enddo
if (failures > 0) error stop 'selah_test_history: failed'
print '(A)', 'selah_test_history: ok'

contains
   subroutine one_scheme(k)
   !< The checks above for ab-<k>.
   integer(I4P), intent(in)  :: k                  !< Steps.
   character(:), allocatable :: name               !< Scheme.
   type(stepper)             :: st                 !< Stepper.
   real(R_P)                 :: u0(M), qa(1-NG:M+NG), qb(1-NG:M+NG), qf(1-NG:2*M+NG), qc(1-NG:M+NG)
   real(R_P), allocatable    :: lev(:,:), leva(:,:), levf(:,:) !< History levels (host copies).
   real(R_P)                 :: t, ta              !< Time, at the checkpoint.
   integer(I4P)              :: j, i, nl           !< Counters, levels.
   real(R_P), pointer        :: h(:) => null()     !< A level.
   logical                   :: same, ghosts       !< Checks.

   name = ab_name(k)
   u0 = [(0.25_R_P + 0.0625_R_P * (i - 1), i=1, M)]
   call st%initialize(name, FORM_MULTISTEP, lb=[1_I4P-NG], ub=[M+NG], components=.false.)
   nl = st%history_levels()
   call check(nl == k - 1 .and. registers_needed(name, FORM_MULTISTEP) == k, &
              name//': history_levels() = k - 1, registers_needed = k')
   call st%history_view(h, nl + 1_I4P)
   call check(.not. associated(h), name//': a level past history_levels() is null')
   ! the exact history at T0: R^{n-j} = R(T0 - j dt, U(T0 - j dt)), j = 1..k-1; ghost cells: sentinels
   allocate(lev(1-NG:M+NG, nl), leva(1-NG:M+NG, nl), levf(1-NG:2*M+NG, nl))
   do j=1, nl
      lev(:,j) = SH
      lev(1:M,j) = (T0 - j * DT) * exact(u0, T0 - j * DT)**2
   enddo
   qc = SQ ; qc(1:M) = exact(u0, T0)
   ! the uninterrupted run: N1 steps, the checkpoint, N2 steps
   call set_state(st, lev)
   t = T0
   call run(st, M, qc, t, N1)
   call get_levels(st, leva, M)
   qa = qc ; lev = leva ; ta = t          ! the checkpoint
   call run(st, M, qc, t, N2)
   call get_levels(st, leva, M)
   ghosts = all(qc(1-NG:0) == SQ) .and. all(qc(M+1:) == SQ) .and. all(leva(1-NG:0,:) == SH .or. &
            leva(1-NG:0,:) == 0._R_P) .and. all(leva(M+1:,:) == SH .or. leva(M+1:,:) == 0._R_P)
   call check(ghosts, name//': the ghost cells of q and of every level are untouched')
   call check(maxval(abs(qc(1:M) - exact(u0, t))) < merge(1.e-3_R_P, 1.e-5_R_P, k == 1), &
              name//': the error after 12 steps is below 1e-5 (ab-1: 1e-3)')
   call st%destroy
   ! the restart from the checkpoint
   call st%initialize(name, FORM_MULTISTEP, lb=[1_I4P-NG], ub=[M+NG], components=.false.)
   qb = qa
   call set_state(st, lev)
   t = ta
   call run(st, M, qb, t, N2)
   same = all(qb == qc)
   call get_levels(st, levf(1-NG:M+NG,:), M)
   same = same .and. all(levf(1:M,:) == leva(1:M,:)) ! the ghost cells: see "Ghost cells" above
   call check(same, name//': the restart from the checkpoint gives the uninterrupted run, bitwise (q and levels)')
   call st%destroy
   ! the regrid by injection
   call st%initialize(name, FORM_MULTISTEP, lb=[1_I4P-NG], ub=[2*M+NG], components=.false.)
   qf = SQ
   do i=1, M
      qf(2*i-1:2*i) = qa(i)
   enddo
   levf = SH
   do j=1, nl
      do i=1, M
         levf(2*i-1:2*i,j) = lev(i,j)
      enddo
   enddo
   call set_state(st, levf)
   t = ta
   call run(st, 2*M, qf, t, N2)
   same = .true.
   do i=1, M
      same = same .and. qf(2*i-1) == qc(i) .and. qf(2*i) == qc(i)
   enddo
   call check(same, name//': after a regrid by injection each fine cell is its coarse cell, bitwise')
   call st%destroy
   endsubroutine one_scheme

   subroutine set_state(st, lev)
   !< Write the history levels (with their ghost cells), declare them valid for steps of DT (q is the caller's).
   type(stepper), intent(inout) :: st                   !< Stepper.
   real(R_P),     intent(in)    :: lev(1-NG:,:)         !< Levels.
   real(R_P), pointer           :: h(:) => null()       !< A level.
   integer(I4P)                 :: j                    !< Level.

   do j=1, st%history_levels()
      call st%history_view(h, j)
      call dev_memcpy_to_device(dst=h, src=lev(:,j))
   enddo
   call st%resume_history(DT)
   endsubroutine set_state

   subroutine get_levels(st, lev, n)
   !< Copy the history levels out.
   type(stepper), intent(in)    :: st                   !< Stepper.
   integer(I4P),  intent(in)    :: n                    !< Cells.
   real(R_P),     intent(inout) :: lev(1-NG:,:)         !< Levels.
   real(R_P), pointer           :: h(:) => null()       !< A level.
   integer(I4P)                 :: j                    !< Level.

   do j=1, st%history_levels()
      call st%history_view(h, j)
      call dev_memcpy_from_device(dst=lev(1-NG:n+NG,j), src=h)
   enddo
   endsubroutine get_levels

   subroutine run(st, n, qh, t, steps)
   !< steps steps of the stepper from t, q on the device (copied in and out).
   type(stepper), intent(inout) :: st                   !< Stepper.
   integer(I4P),  intent(in)    :: n                    !< Cells.
   real(R_P),     intent(inout) :: qh(1-NG:n+NG)        !< Solution.
   real(R_P),     intent(inout) :: t                    !< Time.
   integer(I4P),  intent(in)    :: steps                !< Steps.
   type(box)                    :: bx                   !< Box.
   real(R_P), pointer           :: q(:) => null(), r(:) !< Solution (device), residual register.
   integer(I4P)                 :: s, kk, ierr          !< Counters, status.

   call dev_alloc(fptr_dev=q, ubounds=[n+NG], lbounds=[1_I4P-NG], ierr=ierr)
   call dev_memcpy_to_device(dst=q, src=qh)
   bx = box_interior(lb=[1_I4P-NG], ub=[n+NG], ngc=NG, components=.false.)
   do s=1, steps
      call st%begin_step(bx, q)
      do kk=1, st%stages()
         call st%begin_stage(kk, bx, DT, q)
         call st%rhs_register_view(r)
         call residual(n, t + st%stage_time(kk) * DT, q, r)
         call st%end_stage(kk, bx, DT, q)
      enddo
      call st%finish_step(bx, DT, q)
      t = t + DT
   enddo
   call dev_memcpy_from_device(dst=qh, src=q)
   call dev_free(q)
   endsubroutine run

   subroutine residual(n, tau, q, r)
   !< r = tau q^2 in the cells 1..n.
   integer(I4P), intent(in)    :: n           !< Cells.
   real(R_P),    intent(in)    :: tau         !< Time.
   real(R_P),    intent(in)    :: q(1-NG:)    !< State.
   real(R_P),    intent(inout) :: r(1-NG:)    !< Residual.
   integer(I4P)                :: j           !< Cell.

   !$acc parallel loop independent DEVICEVAR(q, r)
   !$omp OMPLOOP DEVICEPTR(q, r)
   do j=1, n
      r(j) = tau * q(j)**2
   enddo
   endsubroutine residual

   pure function exact(u0, t) result(u)
   !< The exact solution.
   real(R_P), intent(in) :: u0(:) !< Initial values.
   real(R_P), intent(in) :: t     !< Time.
   real(R_P)             :: u(size(u0)) !< Solution.

   u = 1._R_P / (1._R_P / u0 - 0.5_R_P * t**2)
   endfunction exact
endprogram selah_test_history
