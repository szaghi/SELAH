!< SELAH test: residuals already in their register, on the host or the device: first-same-as-last and rejected steps.

#include "fundal.H"
program selah_test_fsal
!< SELAH test: residuals already in their register, on the host or the device: first-same-as-last and rejected steps.
!<
!< The Riccati equation u' = t u^2 on a rank-1 field of M cells (one ghost cell each side); the caller evaluates the
!< residual of stage k only when stage_needs_residual(k), and counts the evaluations.
!<+ **First same as last.** dopri-54 and calvo-65 (first_same_as_last) with fsal=.true.: s evaluations in the first
!<  step, s - 1 in each of the next 99; the solution after 100 steps equals the run that evaluates every stage within
!<  100 eps. The other embedded pairs are not first-same-as-last.
!<+ **A rejected step.** Every embedded pair, without fsal: a step whose stages and step_error are done, then begun
!<  again with dt/2 (no finish_step), evaluates s - 1 residuals, and its result is bitwise a fresh step of dt/2.
!<+ **Invalidation.** After an accepted fsal step, invalidate_residuals() (the caller changed q): stage 1 is evaluated
!<  again; after a rejected one, the same. A caller that writes the residual anyway gets bitwise the same step.
!<+ **The other forms.** stage_needs_residual is true for every stage of the two-register and 2N forms.
!<+ **Re-indexed, not copied (#15 2.3).** An accepted fsal step swaps the roles of registers 2 and s+1 instead of
!<  copying. dopri-54 and calvo-65 with fsal=.true. against the same scheme without, whose caller copies the last
!<  stage's residual (register s+1, kept by rhs_register at stage s) into stage 1's register, as the stepper did
!<  before: 12 steps, every third rejected once (step_error, begun again with dt/2), dense_output (dopri-54) and
!<  hermite_output after each accepted step: the solution, the outputs and emax bitwise equal, esum to rounding (a
!<  reduction: an OpenMP build orders it differently from call to call).
use penf, only : I4P, I8P, R8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
implicit none
integer(I4P), parameter :: M = 8                   !< Interior cells.
character(SCHEME_NAME_LEN), parameter :: PAIRS(5) = [character(SCHEME_NAME_LEN) :: SCHEME_HEUN_EULER_21, &
                                                     SCHEME_CASH_KARP_54, SCHEME_DOPRI_54, SCHEME_CALVO_65, &
                                                     SCHEME_FEAGIN_108]
integer(I4P) :: s

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
call fsal_run(SCHEME_DOPRI_54)
call fsal_run(SCHEME_CALVO_65)
do s=1, size(PAIRS)
   call rejected(trim(PAIRS(s)))
enddo
call invalidation
call other_forms
call reindexed(SCHEME_DOPRI_54, .true.)
call reindexed(SCHEME_CALVO_65, .false.) ! no continuous extension: hermite_output only

if (failures > 0) error stop 'selah_test_fsal: failed'
print '(A)', 'selah_test_fsal: ok'

contains
   subroutine new_field(u)
   !< u = 0.25 + 0.0625 j at the interior cells, 0 at the ghosts, in FUNDAL memory.
   real(R_P), pointer, intent(inout) :: u(:)
   real(R_P)                         :: h(0:M+1)
   integer(I4P)                      :: j, ierr

   h = 0._R_P
   h(1:M) = [(0.25_R_P + 0.0625_R_P * j, j=1, M)]
   call dev_alloc(fptr_dev=u, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=u, src=h)
   endsubroutine new_field

   function host(u) result(h)
   !< A host copy of the field.
   real(R_P), pointer, intent(in) :: u(:)
   real(R_P)                      :: h(0:M+1)

   call dev_memcpy_from_device(dst=h, src=u)
   endfunction host

   subroutine stages(st, bx, t, dt, u, nres, always)
   !< The stages of one step from t: the residual of stage k evaluated when stage_needs_residual(k) (always: every
   !< stage, as a caller that does not ask), nres counting the evaluations.
   type(stepper),      intent(inout) :: st
   type(box),          intent(in)    :: bx
   real(R_P),          intent(in)    :: t, dt
   real(R_P), pointer, intent(inout) :: u(:)
   integer(I4P),       intent(inout) :: nres
   logical,            intent(in)    :: always
   real(R_P), pointer                :: us(:), r(:)
   integer(I4P)                      :: k

   do k=1, st%stages()
      call st%begin_stage(k, bx, dt, u)
      if (st%stage_needs_residual(k) .or. always) then
         if (st%stage_state_is_q(k)) then
            us => u
         else
            call st%stage_state_view(us)
         endif
         call st%rhs_register_view(r)
         call riccati_residual(t + st%stage_time(k) * dt, us, r)
         nres = nres + 1_I4P
      endif
      call st%end_stage(k, bx, dt, u)
   enddo
   endsubroutine stages

   subroutine fsal_run(name)
   !< 100 steps with fsal=.true. against 100 steps evaluating every stage.
   character(*), intent(in) :: name
   integer(I4P), parameter  :: NSTEPS = 100
   real(R_P),    parameter  :: DT = 0.005_R_P
   type(stepper)            :: sa, sb
   type(box)                :: bx
   real(R_P), pointer       :: ua(:)=>null(), ub(:)=>null()
   real(R_P)                :: ha(0:M+1), hb(0:M+1), t
   integer(I4P)             :: n, na, nb, nfirst

   call new_field(ua) ; call new_field(ub)
   bx = box_interior(lb=[0_I4P], ub=[M+1], ngc=1_I4P, components=.false.)
   call sa%initialize(name, FORM_BUTCHER, lb=[0_I4P], ub=[M+1], components=.false., fsal=.true.)
   call sb%initialize(name, FORM_BUTCHER, lb=[0_I4P], ub=[M+1], components=.false.)
   call check(sa%first_same_as_last(), name//': first same as last')
   na = 0 ; nb = 0 ; t = 0._R_P ; nfirst = 0
   do n=1, NSTEPS
      call sa%begin_step(bx, ua) ; call stages(sa, bx, t, DT, ua, na, .false.) ; call sa%finish_step(bx, DT, ua)
      call sb%begin_step(bx, ub) ; call stages(sb, bx, t, DT, ub, nb, .false.) ; call sb%finish_step(bx, DT, ub)
      if (n == 1) nfirst = na
      t = t + DT
   enddo
   ha = host(ua) ; hb = host(ub)
   print '(A,I6,A,I6,A,ES10.2)', '        '//name//': evaluations with fsal', na, ', without', nb, &
                                 ', largest relative difference', maxval(abs(ha(1:M) - hb(1:M)) / abs(hb(1:M)))
   call check(nfirst == sa%stages() .and. na == sa%stages() + (NSTEPS - 1) * (sa%stages() - 1) .and. &
              nb == NSTEPS * sb%stages(), name//': s evaluations in the first step, s - 1 in each of the next')
   call check(all(abs(ha(1:M) - hb(1:M)) <= 100._R_P * epsilon(1._R_P) * abs(hb(1:M))), &
              name//': 100 steps equal the run evaluating every stage within 100 eps')
   call sa%destroy ; call sb%destroy
   call dev_free(ua) ; call dev_free(ub)
   endsubroutine fsal_run

   subroutine rejected(name)
   !< A step begun again after step_error, with dt/2: s - 1 evaluations, bitwise a fresh step of dt/2.
   character(*), intent(in) :: name
   type(stepper)            :: st, sf
   type(box)                :: bx
   real(R_P), pointer       :: u(:)=>null(), v(:)=>null()
   real(R_P)                :: emax, esum, hu(0:M+1), hv(0:M+1)
   integer(I8P)             :: ncells
   integer(I4P)             :: n1, n2, nf

   call new_field(u) ; call new_field(v)
   bx = box_interior(lb=[0_I4P], ub=[M+1], ngc=1_I4P, components=.false.)
   call st%initialize(name, FORM_BUTCHER, lb=[0_I4P], ub=[M+1], components=.false.)
   call sf%initialize(name, FORM_BUTCHER, lb=[0_I4P], ub=[M+1], components=.false.)
   call check(st%first_same_as_last() .eqv. (name == SCHEME_DOPRI_54 .or. name == SCHEME_CALVO_65), &
              name//': first_same_as_last as the tableau')
   n1 = 0 ; n2 = 0 ; nf = 0
   call st%begin_step(bx, u) ; call stages(st, bx, 0._R_P, 0.5_R_P, u, n1, .false.)
   call st%step_error(bx, 0.5_R_P, u, 1.e-6_R_P, 1.e-3_R_P, emax, esum, ncells)
   call st%begin_step(bx, u) ; call stages(st, bx, 0._R_P, 0.25_R_P, u, n2, .false.)
   call st%finish_step(bx, 0.25_R_P, u)
   call sf%begin_step(bx, v) ; call stages(sf, bx, 0._R_P, 0.25_R_P, v, nf, .false.)
   call sf%finish_step(bx, 0.25_R_P, v)
   hu = host(u) ; hv = host(v)
   call check(n1 == st%stages() .and. n2 == st%stages() - 1 .and. nf == st%stages(), &
              name//': the step begun again evaluates s - 1 residuals')
   call check(all(hu == hv), name//': the step begun again is bitwise a fresh step')
   call st%destroy ; call sf%destroy
   call dev_free(u) ; call dev_free(v)
   endsubroutine rejected

   subroutine invalidation
   !< invalidate_residuals after an accepted fsal step and after a rejected one; writing the residual anyway.
   type(stepper)      :: st, sw
   type(box)          :: bx
   real(R_P), pointer :: u(:)=>null(), w(:)=>null()
   real(R_P)          :: hu(0:M+1), hw(0:M+1), emax, esum
   integer(I8P)       :: ncells
   integer(I4P)       :: n, nw

   call new_field(u) ; call new_field(w)
   bx = box_interior(lb=[0_I4P], ub=[M+1], ngc=1_I4P, components=.false.)
   call st%initialize(SCHEME_DOPRI_54, FORM_BUTCHER, lb=[0_I4P], ub=[M+1], components=.false., fsal=.true.)
   call sw%initialize(SCHEME_DOPRI_54, FORM_BUTCHER, lb=[0_I4P], ub=[M+1], components=.false., fsal=.true.)
   n = 0 ; nw = 0
   call st%begin_step(bx, u) ; call stages(st, bx, 0._R_P, 0.1_R_P, u, n, .false.) ; call st%finish_step(bx, 0.1_R_P, u)
   call sw%begin_step(bx, w) ; call stages(sw, bx, 0._R_P, 0.1_R_P, w, nw, .true.) ; call sw%finish_step(bx, 0.1_R_P, w)
   call st%invalidate_residuals
   call st%begin_step(bx, u)
   call check(st%stage_needs_residual(1_I4P), 'invalidated after an accepted step: stage 1 evaluated again')
   call stages(st, bx, 0.1_R_P, 0.1_R_P, u, n, .false.)
   call st%step_error(bx, 0.1_R_P, u, 1.e-6_R_P, 1.e-3_R_P, emax, esum, ncells)
   call st%invalidate_residuals
   call st%begin_step(bx, u)
   call check(st%stage_needs_residual(1_I4P), 'invalidated after a rejected step: stage 1 evaluated again')
   call check(all([(st%stage_needs_residual(n), n=2, st%stages())]), 'stages 2 to s always evaluated')
   call st%destroy
   ! a caller writing every residual (sw, fsal on) against one that skips (a fresh st): bitwise
   call dev_free(u) ; call new_field(u) ; n = 0
   call st%initialize(SCHEME_DOPRI_54, FORM_BUTCHER, lb=[0_I4P], ub=[M+1], components=.false., fsal=.true.)
   call st%begin_step(bx, u) ; call stages(st, bx, 0._R_P, 0.1_R_P, u, n, .false.) ; call st%finish_step(bx, 0.1_R_P, u)
   call st%begin_step(bx, u) ; call stages(st, bx, 0.1_R_P, 0.1_R_P, u, n, .false.) ; call st%finish_step(bx, 0.1_R_P, u)
   call sw%begin_step(bx, w) ; call stages(sw, bx, 0.1_R_P, 0.1_R_P, w, nw, .true.) ; call sw%finish_step(bx, 0.1_R_P, w)
   hu = host(u) ; hw = host(w)
   call check(all(abs(hu - hw) <= 4._R_P * epsilon(1._R_P) * abs(hw)), &
              'writing the reused residual anyway: the same step within 4 eps (R(q^{n+1}) for R(Y_s))')
   call st%destroy ; call sw%destroy
   call dev_free(u) ; call dev_free(w)
   endsubroutine invalidation

   subroutine other_forms
   !< The forms without a residual kept: every stage evaluated.
   type(stepper) :: st
   integer(I4P)  :: k

   call st%initialize(SCHEME_SSP_33, FORM_SHU_OSHER_2R, lb=[0_I4P], ub=[M+1], components=.false.)
   call check(all([(st%stage_needs_residual(k), k=1, st%stages())]) .and. .not. st%first_same_as_last(), &
              'two-register form: every stage evaluated')
   call st%destroy
   call st%initialize(SCHEME_LSRK_54, FORM_WILLIAMSON_2N, lb=[0_I4P], ub=[M+1], components=.false.)
   call check(all([(st%stage_needs_residual(k), k=1, st%stages())]), '2N form: every stage evaluated')
   call st%destroy
   endsubroutine other_forms

   subroutine reindexed(name, dense)
   !< The re-indexed fsal against the copy it replaced (#15 2.3), with rejections and dense outputs: bitwise.
   character(*), intent(in) :: name
   logical,      intent(in) :: dense !< The scheme has a continuous extension (dense_output).
   integer(I4P), parameter  :: NSTEPS = 12
   real(R_P),    parameter  :: DT = 0.01_R_P
   type(stepper)            :: sa, sb
   type(box)                :: bx
   real(R_P), pointer       :: ua(:)=>null(), ub(:)=>null(), oa(:)=>null(), ob(:)=>null(), last(:)=>null()
   real(R_P)                :: t, h, ea(2), eb(2)
   integer(I8P)             :: nca, ncb
   integer(I4P)             :: n, att, na, nb
   logical                  :: same

   last => null() ! (its initialisation implies save: the run before left it on a freed register)
   call new_field(ua) ; call new_field(ub) ; call new_field(oa) ; call new_field(ob)
   bx = box_interior(lb=[0_I4P], ub=[M+1], ngc=1_I4P, components=.false.)
   call sa%initialize(name, FORM_BUTCHER, lb=[0_I4P], ub=[M+1], components=.false., fsal=.true.)
   call sb%initialize(name, FORM_BUTCHER, lb=[0_I4P], ub=[M+1], components=.false.)
   t = 0._R_P ; same = .true. ; na = 0 ; nb = 0
   do n=1, NSTEPS
      do att=1, merge(2, 1, mod(n, 3) == 0) ! every third step: rejected once, begun again with dt/2
         h = merge(DT, 0.5_R_P * DT, att == 1)
         call sa%begin_step(bx, ua) ; call stages(sa, bx, t, h, ua, na, .false.)
         call sb%begin_step(bx, ub) ; call stages_copy(sb, bx, t, h, ub, nb, last)
         call sa%step_error(bx, h, ua, 1.e-8_R_P, 1.e-6_R_P, ea(1), ea(2), nca)
         call sb%step_error(bx, h, ub, 1.e-8_R_P, 1.e-6_R_P, eb(1), eb(2), ncb)
         same = same .and. ea(1) == eb(1) .and. nca == ncb ! emax exact; esum a reduction (OpenMP: its order varies)
         same = same .and. abs(ea(2) - eb(2)) <= 64._R_P * epsilon(1._R_P) * abs(eb(2))
      enddo
      call sa%finish_step(bx, h, ua) ; call sb%finish_step(bx, h, ub)
      same = same .and. all(host(ua) == host(ub))
      if (dense) then
         call sa%dense_output(0.37_R_P, bx, h, ua, oa) ; call sb%dense_output(0.37_R_P, bx, h, ub, ob)
         same = same .and. all(host(oa) == host(ob))
      endif
      call sa%hermite_output(0.61_R_P, bx, h, ua, oa) ; call sb%hermite_output(0.61_R_P, bx, h, ub, ob)
      same = same .and. all(host(oa) == host(ob))
      t = t + h
   enddo
   call check(same, name//': re-indexed fsal == the copy it replaced (12 steps, 4 rejections, the dense outputs)')
   call check(na == nb, name//': both evaluate the same residuals (the copy stands for stage 1)')
   call sa%destroy ; call sb%destroy
   call dev_free(ua) ; call dev_free(ub) ; call dev_free(oa) ; call dev_free(ob)
   endsubroutine reindexed

   subroutine stages_copy(st, bx, t, dt, u, nres, last)
   !< stages() of a stepper without fsal whose caller does the copy fsal did before #15 2.3: stage 1's residual is the
   !< last stage's of the step before (its register, kept in last), copied, when the stepper asks for it.
   type(stepper),      intent(inout) :: st
   type(box),          intent(in)    :: bx
   real(R_P),          intent(in)    :: t, dt
   real(R_P), pointer, intent(inout) :: u(:)
   integer(I4P),       intent(inout) :: nres
   real(R_P), pointer, intent(inout) :: last(:)
   real(R_P), pointer                :: us(:), r(:)
   integer(I4P)                      :: k

   do k=1, st%stages()
      call st%begin_stage(k, bx, dt, u)
      if (st%stage_needs_residual(k)) then
         call st%rhs_register_view(r)
         if (k == 1_I4P .and. associated(last)) then
            call selah_copy(last, r)
         else
            if (st%stage_state_is_q(k)) then
               us => u
            else
               call st%stage_state_view(us)
            endif
            call riccati_residual(t + st%stage_time(k) * dt, us, r)
            nres = nres + 1_I4P
         endif
         if (k == st%stages()) last => r
      endif
      call st%end_stage(k, bx, dt, u)
   enddo
   endsubroutine stages_copy

   subroutine riccati_residual(tau, us, r)
   !< r = tau us^2 in the interior.
   real(R_P), intent(in)    :: tau
   real(R_P), intent(in)    :: us(0:)
   real(R_P), intent(inout) :: r(0:)
   integer(I4P)             :: j

   !$acc parallel loop independent DEVICEVAR(us, r)
   !$omp OMPLOOP DEVICEPTR(us, r)
   do j=1, M
      r(j) = tau * us(j)**2
   enddo
   endsubroutine riccati_residual
endprogram selah_test_fsal
