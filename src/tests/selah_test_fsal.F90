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
