!< SELAH test: the history of the multistep form (FORM_MULTISTEP): checkpoints, regrids, ghost cells.

#include "fundal.H"
program selah_test_history
!< SELAH test: the history of the multistep form (FORM_MULTISTEP): checkpoints, regrids, ghost cells.
!<
!< On u' = t u^2 per cell (8 cells, 2 ghost cells each side, u(0) = 0.25 ... 0.69; exact u = 1/(1/u(0) - t^2/2)),
!< with ab-<k>, k = 1..6, its history written exact by the caller (history_view of each level, resume_history):
!<+ **Levels and registers.** history_levels() = k - 1 (the residual levels R^{n-1} .. R^{n-k+1}), registers_needed
!<  = k plus the stages of the built-in start-up when it has more than one; a level past history_levels() is null.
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
!<+ **The built-in start-up** (D8 of #10). The starter chosen for each order needed, r = 1..10, has order >= r (SSP
!<  when asked, r <= 4); none for r = 11; multistep_starter(ab-<k>) has order >= k - 1 for k <= 11 and is none past.
!<  For ab-2 .. ab-6: 100 steps from U(0.3) with the built-in start-up (stages() = the starter's stages, its stage
!<  states k >= 2 in their register) end within the scheme's own error of the run started from the exact history at
!<  t = 0.3 + (k - 1) dt: |q_start-up - q_exact-history| < |q_exact-history - u|. ab-12: no start-up, its registers
!<  those of its rings alone.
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
call starters
do k=2, 6
   call start_up(k)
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
   type(butcher_tableau)     :: bt                 !< The start-up scheme.

   name = ab_name(k)
   u0 = [(0.25_R_P + 0.0625_R_P * (i - 1), i=1, M)]
   call st%initialize(name, FORM_MULTISTEP, lb=[1_I4P-NG], ub=[M+NG], components=.false.)
   nl = st%history_levels()
   bt = butcher(multistep_starter(name))
   call check(nl == k - 1 .and. registers_needed(name, FORM_MULTISTEP) == k + merge(bt%stages, 0, bt%stages > 1), &
              name//': history_levels() = k - 1, registers_needed = k (+ the start-up''s stages past one)')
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

   subroutine starters
   !< The start-up table: order, SSP, none past order 10; multistep_starter of every ab-<k>.
   type(butcher_tableau) :: bt                      !< A starter.
   character(:), allocatable :: nm                  !< Its name.
   integer(I4P)          :: r                       !< Order needed.
   logical               :: ok                      !< Check.
   character(3)          :: tg                      !< Tag.

   ok = .true.
   do r=1, 10
      nm = starter_for_order(r, .false.)
      bt = butcher(nm)
      ok = ok .and. bt%order >= r
      print '(A,I3,2A,I3,A,I3)', '        order needed', r, ': ', nm, bt%order, ' order, stages', bt%stages
      if (r <= 4) then
         bt = butcher(starter_for_order(r, .true.))
         ok = ok .and. bt%order >= r .and. bt%ssp_coefficient > 0._R_P
      endif
   enddo
   call check(ok, 'the starter of each order needed 1..10 has that order at least (SSP when asked, up to 4)')
   call check(len(starter_for_order(11_I4P, .false.)) == 0, 'no starter of order 11')
   ok = .true.
   do r=1, AB_MAX_STEPS
      nm = multistep_starter(ab_name(r))
      write(tg, '(I0)') r
      if (r <= 11) then
         bt = butcher(nm)
         ok = ok .and. bt%order >= r - 1
      else
         ok = ok .and. len(nm) == 0 .and. registers_needed(ab_name(r), FORM_MULTISTEP) == r
      endif
   enddo
   call check(ok, 'ab-<k>: the start-up has order >= k - 1 for k <= 11; none past (k registers)')
   endsubroutine starters

   subroutine start_up(k)
   !< ab-<k> from U(T0) with the built-in start-up, against the run from the exact history at T0 + (k - 1) dt.
   integer(I4P), intent(in)  :: k                  !< Steps.
   integer(I4P), parameter   :: NS = 100           !< Steps.
   character(:), allocatable :: name               !< Scheme.
   type(stepper)             :: st                 !< Stepper.
   real(R_P)                 :: u0(M), qs(1-NG:M+NG), qe(1-NG:M+NG), ts, te, es, ee
   real(R_P), allocatable    :: lev(:,:)           !< Exact levels.
   integer(I4P)              :: i, j, nl           !< Counters, levels.
   logical                   :: shape_ok           !< The start-up's stages.
   type(butcher_tableau)     :: bt                 !< The start-up scheme.

   name = ab_name(k)
   u0 = [(0.25_R_P + 0.0625_R_P * (i - 1), i=1, M)]
   call st%initialize(name, FORM_MULTISTEP, lb=[1_I4P-NG], ub=[M+NG], components=.false.)
   bt = butcher(multistep_starter(name))
   shape_ok = .not. st%history_is_ready() .and. st%stages() == bt%stages
   if (st%stages() > 1) shape_ok = shape_ok .and. .not. st%stage_state_is_q(2_I4P) .and. .not. st%state_aliases_q()
   call check(shape_ok, name//': a start-up step has the starter''s stages, those past the first in a register')
   qs = SQ ; qs(1:M) = exact(u0, T0) ; ts = T0
   call run(st, M, qs, ts, NS)
   call st%destroy
   call st%initialize(name, FORM_MULTISTEP, lb=[1_I4P-NG], ub=[M+NG], components=.false.)
   nl = st%history_levels()
   te = T0 + (k - 1) * DT
   allocate(lev(1-NG:M+NG, nl))
   do j=1, nl
      lev(:,j) = SH
      lev(1:M,j) = (te - j * DT) * exact(u0, te - j * DT)**2
   enddo
   call set_state(st, lev)
   qe = SQ ; qe(1:M) = exact(u0, te)
   call run(st, M, qe, te, NS - (k - 1))
   call st%destroy
   es = maxval(abs(qs(1:M) - qe(1:M))) ; ee = maxval(abs(qe(1:M) - exact(u0, te)))
   print '(A,2ES11.3)', '        '//name//': |start-up - exact history|, |exact history - u|', es, ee
   call check(es < ee, name//': the built-in start-up stays within the scheme''s own error')
   endsubroutine start_up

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
   real(R_P), pointer           :: q(:) => null(), r(:), us(:) !< Solution (device), residual register, stage state.
   integer(I4P)                 :: s, kk, ierr          !< Counters, status.

   call dev_alloc(fptr_dev=q, ubounds=[n+NG], lbounds=[1_I4P-NG], ierr=ierr)
   call dev_memcpy_to_device(dst=q, src=qh)
   bx = box_interior(lb=[1_I4P-NG], ub=[n+NG], ngc=NG, components=.false.)
   do s=1, steps
      call st%begin_step(bx, q)
      do kk=1, st%stages()
         call st%begin_stage(kk, bx, DT, q)
         call st%rhs_register_view(r)
         if (st%stage_state_is_q(kk)) then
            us => q
         else
            call st%stage_state_view(us)
         endif
         call residual(n, t + st%stage_time(kk) * DT, us, r)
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
