!< SELAH test: the error estimate of an embedded pair through the stepper, on the host or the device.

#include "fundal.H"
program selah_test_embedded
!< SELAH test: the error estimate of an embedded pair through the stepper, on the host or the device.
!<
!< One step of the Riccati equation u' = t u² (a rank-1 field of M cells, one ghost cell each side) for each embedded
!< pair of the Butcher form (the five ported from FOODIE and those of issue #11), then stepper%step_error after the last end_stage:
!<+ **The partials against a host reference.** The caller's stage residuals are kept, and the scaled error
!<  w = dt sum_k (b_k - b_hat_k) R_k / (atol + rtol max(|q^n|, |q^n + dt sum_k b_k R_k|)) is formed on the host in the
!<  kernel's order: with gfortran and ifx on the host emax = max |w| bitwise and esum = sum w² within 64 eps (an OpenMP
!<  reduction adds in its own order); on a GPU and with nvfortran, both within 64 eps times the largest scaled
!<  sum_k |b_k - b_hat_k| |R_k|, the scale of e's rounding (its terms cancel). ncells exact.
!<+ **Two estimates.** dopri-853 and bs-54 carry b_hat2: step_error(second=.true.) gives the second estimate's partials,
!<  the reference's within the rounding of its cancelling sum.
!<+ **Ghost sentinels.** The ghost cells of q and of every residual register hold NaN: the partials stay finite.
!<+ **A rejected step leaves q.** After the stages and step_error, without finish_step, q is bitwise q^n; the step done
!<  again with dt/2 and finished equals a fresh step of dt/2, bitwise.
!<+ **The low-storage estimate.** ssp-43 (Kraaijevanger's SSP(4,3), Conde, Fekete & Shadid's 3(2) pair) in the
!<  two-register form, Kennedy, Carpenter & Lewis's pairs in their 2R+ and 3R+ forms (#14, 4 and 5 registers) and the
!<  3S* pairs (#14, 4 registers), accumulate dt sum_k (b_k - b_hat_k) R_k in a third register during the stages: its emax and esum
!<  equal the Butcher form's within 64 eps times the scaled sum of the terms' magnitudes (e cancels, summed in another
!<  order: 270 eps relative on esum with gfortran); reject_step puts q^n back bitwise; the step finished in each form agrees.
!<+ **Fehlberg's 7(8) on a quadrature.** b - b_hat lives on stages 1, 11, 12, 13, whose abscissas are 0, 1, 0, 1:
!<  when F depends on t only, the estimate is 0 to rounding (Fehlberg's known defect, #11 2.6); on the Riccati equation
!<  it is not.
!<+ **Mask.** With the even cells masked, ncells is the number of active cells, emax and esum the reference's over them.
!<+ **The step-size rule.** embedded_step_size keeps dt when err <= tol, and is 0.9 dt (tol/err)^(1/(p_hat+1)) above.
!<+ **Tolerances per component.** A rank-5 field of three components (both layouts) holding the same Riccati problem
!<  scaled by 1, 2^10 and 2^-10 (about 1e3 and 1e-3; powers of two make the scaling exact), with atol scaled alike and
!<  rtol uniform: each component's emax and esum (step_error on box_components) equal the first's within 4 eps, the
!<  whole box's emax is their max, and component 1 equals the scalar tolerances' result (same_partials: bitwise emax on a
!<  serial host build).
use penf, only : I4P, I8P, R8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
implicit none
integer(I4P), parameter :: M = 8                   !< Interior cells.
real(R_P),    parameter :: ATOL = 1.e-6_R_P, RTOL = 1.e-3_R_P
character(SCHEME_NAME_LEN), parameter :: PAIRS(39) = [character(SCHEME_NAME_LEN) :: SCHEME_HEUN_EULER_21, &
                                                      SCHEME_CASH_KARP_54, SCHEME_DOPRI_54, SCHEME_CALVO_65, &
                                                      SCHEME_FEAGIN_108, SCHEME_BS_32, SCHEME_FEHLBERG_45, &
                                                      SCHEME_TSITOURAS_54, SCHEME_STEPANOV_54, SCHEME_PP_54A, &
                                                      SCHEME_PP_54B, SCHEME_DOPRI_65, SCHEME_TSIT_PAP_64, &
                                                      SCHEME_VERNER_65A, SCHEME_VERNER_65R, SCHEME_TSIT_PAP_75, &
                                                      SCHEME_VERNER_76E, SCHEME_VERNER_76R, SCHEME_SHARP_SMART_76, &
                                                      SCHEME_FEHLBERG_78, SCHEME_VERNER_78A, SCHEME_TSIT_PAP_86, &
                                                      SCHEME_DOPRI_87, SCHEME_VERNER_87E, SCHEME_VERNER_87R, &
                                                      SCHEME_ENRIGHT_VER_87, SCHEME_FEHLBERG_89, &
                                                      SCHEME_VERNER_89, SCHEME_TSITOURAS_98, SCHEME_VERNER_98E, &
                                                      SCHEME_VERNER_98R, SCHEME_SHARP_98, SCHEME_DOPRI_853, &
                                                      SCHEME_BS_54, SCHEME_MERSON_43, SCHEME_ZONNEVELD_43, &
                                                      SCHEME_FEHLBERG_34, SCHEME_HIGHAM_HALL_54, SCHEME_HIGHAM_HALL_54S]
integer(I4P) :: s

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
do s=1, size(PAIRS)
   call partials(trim(PAIRS(s)), .false.)
   call partials(trim(PAIRS(s)), .true.)
   call rejected(trim(PAIRS(s)))
enddo
call low_storage(SCHEME_SSP_43, FORM_SHU_OSHER_2R, 3_I4P)
do s=1, size(KCL2R_SCHEMES) ! #14 2.3: Kennedy, Carpenter & Lewis's 2R+ and 3R+ pairs
   call low_storage(trim(KCL2R_SCHEMES(s)), FORM_KCL_2R, 4_I4P)
enddo
do s=1, size(KCL3R_SCHEMES)
   call low_storage(trim(KCL3R_SCHEMES(s)), FORM_KCL_3R, 5_I4P)
enddo
do s=1, size(KETCHESON3S_PAIRS) ! #14 2.4: the 3S* pairs (Ketcheson 2010; Ranocha, Dalcin, Parsani & Ketcheson 2022)
   call low_storage(trim(KETCHESON3S_PAIRS(s)), FORM_KETCHESON_3S, 4_I4P)
enddo
call quadrature(SCHEME_FEHLBERG_78)
call step_size_rule
call components(LAYOUT_V_FIRST)
call components(LAYOUT_V_LAST)

if (failures > 0) error stop 'selah_test_embedded: failed'
print '(A)', 'selah_test_embedded: ok'

contains
   subroutine one_step(st, bx, dt, u, rk, mk, masked, t0)
   !< The stages of one step from t = 0 (or t0; no finish_step), the residuals kept in rk(:, k); with the mask mk if
   !< masked.
   !< (No optional pointer dummy passed on as an optional actual: nvfortran 26.9 segfaults in its copy-in when it is
   !< absent.)
   type(stepper),      intent(inout) :: st
   type(box),          intent(in)    :: bx
   real(R_P),          intent(in)    :: dt
   real(R_P), pointer, intent(inout) :: u(:)
   real(R_P),          intent(out)   :: rk(0:, 1:)
   real(R_P), pointer, intent(in)    :: mk(:)
   logical,            intent(in)    :: masked
   real(R_P), optional, intent(in)   :: t0
   real(R_P), pointer                :: us(:), r(:)
   real(R_P)                         :: hr(0:M+1), tstart
   integer(I4P)                      :: k

   if (masked) then
      call st%begin_step(bx, u, mask=mk)
   else
      call st%begin_step(bx, u)
   endif
   do k=1, st%stages()
      if (masked) then
         call st%begin_stage(k, bx, dt, u, mask=mk)
      else
         call st%begin_stage(k, bx, dt, u)
      endif
      if (st%stage_state_is_q(k)) then
         us => u
      else
         call st%stage_state_view(us)
      endif
      call st%rhs_register_view(r)
      tstart = 0._R_P
      if (present(t0)) tstart = t0
      call riccati_residual(tstart + st%stage_time(k) * dt, us, r)
      call dev_memcpy_from_device(dst=hr, src=r)
      rk(:, k) = hr
      if (masked) then
         call st%end_stage(k, bx, dt, u, mask=mk)
      else
         call st%end_stage(k, bx, dt, u)
      endif
   enddo
   endsubroutine one_step

   subroutine partials(name, masked)
   !< step_error against the host reference, with the ghost sentinels; with the even cells masked if masked.
   character(*), intent(in) :: name
   logical,      intent(in) :: masked
   type(stepper)            :: st
   type(box)                :: bx
   type(butcher_tableau)    :: bt
   real(R_P), pointer       :: u(:)=>null(), mk(:)=>null()
   real(R_P)                :: h(0:M+1), hm(0:M+1), rk(0:M+1, 17), dt, emax, esum, rmax, rsum, d, e, w, nan
   real(R_P)                :: ea, wa, rabs !< sum |b - b_hat| |R|, its scaled value, its largest: the rounding's scale
   integer(I8P)             :: ncells, rcells
   integer(I4P)             :: j, k, ierr
   character(:), allocatable :: tag

   tag = name//merge(' masked  ', ' unmasked', masked)
   bt = butcher(name)
   nan = ieee_nan()
   h = nan
   h(1:M) = [(0.25_R_P + 0.0625_R_P * j, j=1, M)]
   hm = 1._R_P
   hm(1:M) = [(merge(1._R_P, -1._R_P, mod(j, 2_I4P) == 0 .and. masked), j=1, M)]
   call dev_alloc(fptr_dev=u, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=u, src=h)
   call dev_alloc(fptr_dev=mk, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=mk, src=hm)
   bx = box_interior(lb=[0_I4P], ub=[M+1], ngc=1_I4P, components=.false.)
   call st%initialize(name, FORM_BUTCHER, lb=[0_I4P], ub=[M+1], components=.false.)
   dt = 0.125_R_P
   call one_step(st, bx, dt, u, rk, mk, .true.)
   call st%step_error(bx, dt, u, ATOL, RTOL, emax, esum, ncells, mask=mk)
   call st%step_error(bx, dt, u, [ATOL], [RTOL], ea, wa, rcells, mask=mk)
   call check(same_partials(ea, emax, wa, esum) .and. rcells == ncells, tag//': uniform tolerance arrays = scalars')
   ! the host reference, in the kernel's order
   rmax = 0._R_P ; rsum = 0._R_P ; rcells = 0_I8P ; rabs = 0._R_P
   do j=1, M
      if (hm(j) >= 0._R_P) cycle
      d = 0._R_P ; e = 0._R_P ; ea = 0._R_P
      do k=1, bt%stages
         d = d + bt%b(k) * rk(j, k)
         e = e + (bt%b(k) - bt%b_hat(k)) * rk(j, k)
         ea = ea + abs((bt%b(k) - bt%b_hat(k)) * rk(j, k))
      enddo
      w = dt * e / (ATOL + RTOL * max(abs(h(j)), abs(h(j) + dt * d)))
      wa = dt * ea / (ATOL + RTOL * max(abs(h(j)), abs(h(j) + dt * d)))
      rmax = max(rmax, abs(w)) ; rsum = rsum + w * w ; rcells = rcells + 1_I8P ; rabs = max(rabs, wa)
   enddo
   print '(A,2ES12.4,I4)', '        '//tag//': emax, esum, ncells', emax, esum, ncells
   if (serial_host()) then
      call check(emax == rmax, tag//': emax bitwise the host reference')
      call check(abs(esum - rsum) <= 64._R_P * epsilon(1._R_P) * rsum, tag//': esum the reference within 64 eps')
   else ! e sums terms that cancel (b and b_hat agree to the pair's order): a rounding of its own moves it by eps times
      ! the sum of their magnitudes, rabs (the A30 in R4P: calvo-65 and feagin-108 not bitwise)
      call check(abs(emax - rmax) <= 64._R_P * epsilon(1._R_P) * rabs, tag//': emax the reference within 64 eps rabs')
      call check(abs(sqrt(esum) - sqrt(rsum)) <= 64._R_P * epsilon(1._R_P) * rabs * sqrt(real(rcells, R_P)), &
                 tag//': esum the reference within its rounding')
   endif
   call check(ncells == rcells .and. ncells == merge(M/2, M, masked), tag//': ncells the cells visited')
   if (allocated(bt%b_hat2)) then ! a pair with two estimates (dopri-853, bs-54): the second, b - b_hat2, as the first
      block
         real(R_P)    :: e2max, e2sum, r2max, r2sum, a2, w2abs
         integer(I8P) :: n2
   
         call st%step_error(bx, dt, u, ATOL, RTOL, e2max, e2sum, n2, mask=mk, second=.true.)
         r2max = 0._R_P ; r2sum = 0._R_P ; w2abs = 0._R_P
         do j=1, M
            if (hm(j) >= 0._R_P) cycle
            d = 0._R_P ; e = 0._R_P ; a2 = 0._R_P
            do k=1, bt%stages
               d = d + bt%b(k) * rk(j, k)
               e = e + (bt%b(k) - bt%b_hat2(k)) * rk(j, k)
               a2 = a2 + abs((bt%b(k) - bt%b_hat2(k)) * rk(j, k))
            enddo
            w = dt * e / (ATOL + RTOL * max(abs(h(j)), abs(h(j) + dt * d)))
            r2max = max(r2max, abs(w)) ; r2sum = r2sum + w * w
            w2abs = max(w2abs, dt * a2 / (ATOL + RTOL * max(abs(h(j)), abs(h(j) + dt * d))))
         enddo
         print '(A,2ES12.4)', '        '//tag//': the second estimate, emax and esum', e2max, e2sum
         call check(n2 == ncells .and. abs(e2max - r2max) <= 64._R_P * epsilon(1._R_P) * w2abs .and. &
                    abs(sqrt(e2sum) - sqrt(r2sum)) <= 64._R_P * epsilon(1._R_P) * w2abs * sqrt(real(n2, R_P)), &
                    tag//': the second estimate (b - b_hat2) is the reference within its rounding')
      endblock
   endif
   ! finite (emax may be 0: feagin-108's b and b_hat agree to R4P's rounding at this step)
   call check(emax == emax .and. esum == esum .and. emax <= huge(1._R_P), tag//': finite with NaN ghosts')
   call st%destroy
   call dev_free(u) ; call dev_free(mk)
   endsubroutine partials

   subroutine rejected(name)
   !< step_error without finish_step leaves q; the step redone with dt/2 equals a fresh one, bitwise.
   character(*), intent(in) :: name
   type(stepper)            :: st, sf
   type(box)                :: bx
   real(R_P), pointer       :: u(:)=>null(), v(:)=>null()
   real(R_P)                :: h0(0:M+1), h(0:M+1), hv(0:M+1), rk(0:M+1, 17), emax, esum
   integer(I8P)             :: ncells
   integer(I4P)             :: j, ierr

   h0 = 0._R_P
   h0(1:M) = [(0.25_R_P + 0.0625_R_P * j, j=1, M)]
   call dev_alloc(fptr_dev=u, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=v, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=u, src=h0) ; call dev_memcpy_to_device(dst=v, src=h0)
   bx = box_interior(lb=[0_I4P], ub=[M+1], ngc=1_I4P, components=.false.)
   call st%initialize(name, FORM_BUTCHER, lb=[0_I4P], ub=[M+1], components=.false.)
   call sf%initialize(name, FORM_BUTCHER, lb=[0_I4P], ub=[M+1], components=.false.)
   call one_step(st, bx, 0.5_R_P, u, rk, u, .false.)
   call st%step_error(bx, 0.5_R_P, u, ATOL, RTOL, emax, esum, ncells)
   call dev_memcpy_from_device(dst=h, src=u)
   call check(all(h == h0), name//': a rejected step leaves q bitwise')
   call one_step(st, bx, 0.25_R_P, u, rk, u, .false.) ; call st%finish_step(bx, 0.25_R_P, u)
   call one_step(sf, bx, 0.25_R_P, v, rk, v, .false.) ; call sf%finish_step(bx, 0.25_R_P, v)
   call dev_memcpy_from_device(dst=h, src=u) ; call dev_memcpy_from_device(dst=hv, src=v)
   call check(all(h == hv), name//': the step redone with dt/2 is bitwise a fresh one')
   call st%destroy ; call sf%destroy
   call dev_free(u) ; call dev_free(v)
   endsubroutine rejected

   subroutine low_storage(name, form, nreg)
   !< A pair in a low-storage form (its error accumulated in a register of its own) against the Butcher form.
   character(*), intent(in) :: name
   character(*), intent(in) :: form !< The low-storage form.
   integer(I4P), intent(in) :: nreg !< Its registers.
   type(stepper)            :: sb, sl
   type(box)                :: bx
   real(R_P), pointer       :: ub(:)=>null(), ul(:)=>null()
   real(R_P)                :: h0(0:M+1), hb(0:M+1), hl(0:M+1), rk(0:M+1, 17), dt, eb, sb2, el, sl2, et, st2, rabs
   type(butcher_tableau)    :: bt
   integer(I8P)             :: nb, nl, nt
   integer(I4P)             :: j, ierr

   h0 = 0._R_P
   ! negative values (|u| shrinks: the scale's max(|q^n|, |q^{n+1}|) is |q^n|) and t0 = 1/2 (every stage's residual,
   ! the first's included, enters the estimate): an accumulation or a scale gone wrong shows
   h0(1:M) = [(-(0.25_R_P + 0.0625_R_P * j), j=1, M)]
   call dev_alloc(fptr_dev=ub, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=ul, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=ub, src=h0) ; call dev_memcpy_to_device(dst=ul, src=h0)
   bx = box_interior(lb=[0_I4P], ub=[M+1], ngc=1_I4P, components=.false.)
   call sb%initialize(name, FORM_BUTCHER, lb=[0_I4P], ub=[M+1], components=.false.)
   call sl%initialize(name, form, lb=[0_I4P], ub=[M+1], components=.false.)
   call check(registers_needed(name, form) == nreg, name//' '//form//': its registers, the estimate''s included')
   dt = 0.25_R_P
   call one_step(sb, bx, dt, ub, rk, ub, .false., t0=0.5_R_P)
   call sb%step_error(bx, dt, ub, ATOL, RTOL, eb, sb2, nb)
   call sb%reject_step(bx, ub) ! the Butcher form never wrote q: nothing to put back
   call dev_memcpy_from_device(dst=hb, src=ub)
   call check(all(hb == h0), name//': reject_step leaves q^n (Butcher form)')
   call one_step(sl, bx, dt, ul, rk, ul, .false., t0=0.5_R_P)
   call sl%step_error(bx, dt, ul, ATOL, RTOL, el, sl2, nl)
   call sl%step_error(bx, dt, ul, [ATOL], [RTOL], et, st2, nt)
   print '(A,4ES12.4)', '        '//name//': emax, esum (Butcher; '//form//')', eb, sb2, el, sl2
   call check(eb > 0._R_P .and. nl == nb, name//': an estimate over every cell')
   ! e sums terms that cancel (b and b_hat agree to order 2) in another order: its rounding is eps times the sum of their
   ! magnitudes, rabs (the largest over the cells, scaled), as in partials
   bt = butcher(name)
   rabs = 0._R_P
   do j=1, M
      rabs = max(rabs, dt * sum(abs((bt%b - bt%b_hat) * rk(j, 1:bt%stages))) / (ATOL + RTOL * abs(hb(j))))
   enddo
   call check(abs(el - eb) <= 64._R_P * epsilon(1._R_P) * rabs, name//' '//form//': emax = Butcher emax within its rounding')
   call check(abs(sqrt(sl2) - sqrt(sb2)) <= 64._R_P * epsilon(1._R_P) * rabs * sqrt(real(nb, R_P)), &
              name//' '//form//': esum = Butcher esum within its rounding')
   call check(same_partials(et, el, st2, sl2) .and. nt == nl, name//' '//form//': uniform tolerance arrays = scalars')
   call sl%reject_step(bx, ul)
   call dev_memcpy_from_device(dst=hl, src=ul)
   call check(all(hl == h0), name//' '//form//': reject_step puts q^n back bitwise')
   call one_step(sl, bx, dt, ul, rk, ul, .false., t0=0.5_R_P) ; call sl%finish_step(bx, dt, ul)
   call sb%finish_step(bx, dt, ub)
   call dev_memcpy_from_device(dst=hl, src=ul) ; call dev_memcpy_from_device(dst=hb, src=ub)
   call check(maxval(abs(hl(1:M) - hb(1:M))) <= 64._R_P * epsilon(1._R_P) * maxval(abs(hb(1:M))), &
              name//': the step redone after reject_step = the Butcher form''s within 64 eps')
   call sb%destroy ; call sl%destroy
   call dev_free(ub) ; call dev_free(ul)
   endsubroutine low_storage

   subroutine quadrature(name)
   !< The estimate of a pair whose b - b_hat sits on stages of equal abscissas pairwise: 0 to rounding for u' = cos t.
   character(*), intent(in) :: name
   type(stepper)            :: st
   type(box)                :: bx
   real(R_P), pointer       :: u(:)=>null(), r(:)
   real(R_P)                :: h0(0:M+1), hr(0:M+1), rk(0:M+1, 17), dt, eq, sq, er, sr
   integer(I8P)             :: nc
   integer(I4P)             :: j, k, ierr

   h0 = 0._R_P
   h0(1:M) = [(0.25_R_P + 0.0625_R_P * j, j=1, M)]
   call dev_alloc(fptr_dev=u, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=u, src=h0)
   bx = box_interior(lb=[0_I4P], ub=[M+1], ngc=1_I4P, components=.false.)
   call st%initialize(name, FORM_BUTCHER, lb=[0_I4P], ub=[M+1], components=.false.)
   dt = 0.5_R_P
   call st%begin_step(bx, u)
   do k=1, st%stages()
      call st%begin_stage(k, bx, dt, u)
      call st%rhs_register_view(r)
      hr = 0._R_P
      hr(1:M) = cos(st%stage_time(k) * dt)                    ! F(t): no dependence on u
      call dev_memcpy_to_device(dst=r, src=hr)
      call st%end_stage(k, bx, dt, u)
   enddo
   call st%step_error(bx, dt, u, ATOL, RTOL, eq, sq, nc)
   call dev_memcpy_to_device(dst=u, src=h0)
   call one_step(st, bx, dt, u, rk, u, .false.)                ! the Riccati equation: an estimate of its own
   call st%step_error(bx, dt, u, ATOL, RTOL, er, sr, nc)
   print '(A,2ES12.4)', '        '//name//': emax for u'' = cos t, for u'' = t u^2', eq, er
   call check(eq <= 64._R_P * epsilon(1._R_P) * dt * 4._R_P * 41._R_P / 840._R_P / ATOL .and. er > 10._R_P * eq, &
              name//': the estimate is 0 to rounding on a quadrature, and not on the Riccati equation')
   call st%destroy
   call dev_free(u)
   endsubroutine quadrature

   subroutine components(layout)
   !< dopri-54 on three components scaled by 1, 2^10, 2^-10, atol scaled alike: equal scaled errors per component.
   integer(I4P), intent(in) :: layout
   real(R_P), parameter     :: SC(3) = [1._R_P, 1024._R_P, 1._R_P / 1024._R_P]
   type(stepper)            :: st
   type(box)                :: bx
   real(R_P), pointer       :: u(:,:,:,:,:)=>null(), us(:,:,:,:,:), r(:,:,:,:,:), mk(:,:,:,:,:)=>null()
   real(R_P), allocatable   :: h(:,:,:,:,:)
   real(R_P)                :: dt, em(3), es(3), emax, esum, e1, s1
   integer(I8P)             :: nc(3), ncells
   integer(I4P)             :: lb(5), ub(5), j, v, k, cd, ierr
   character(:), allocatable :: tag

   tag = 'components '//merge('v-first', 'v-last ', layout == LAYOUT_V_FIRST)
   bx = box_interior(layout, 3_I4P, M, 1_I4P, 1_I4P, 1_I4P, 1_I4P)
   cd = component_dim(bx)
   lb = bx%lb ; ub = bx%hi + 1_I4P ; ub(cd) = 3_I4P ; ub(merge(5, 1, cd == 1)) = 1_I4P
   allocate(h(lb(1):ub(1),lb(2):ub(2),lb(3):ub(3),lb(4):ub(4),lb(5):ub(5))) ; h = 0._R_P
   do v=1, 3
      do j=1, M
         if (cd == 1) then
            h(v,j,1,1,1) = SC(v) * (0.25_R_P + 0.0625_R_P * j)
         else
            h(1,j,1,1,v) = SC(v) * (0.25_R_P + 0.0625_R_P * j)
         endif
      enddo
   enddo
   call dev_alloc(fptr_dev=u, ubounds=ub, lbounds=lb, ierr=ierr)
   call dev_memcpy_to_device(dst=u, src=h)
   call st%initialize(SCHEME_DOPRI_54, FORM_BUTCHER, lb=lb, ub=ub)
   dt = 0.125_R_P
   call st%begin_step(bx, u)
   do k=1, st%stages()
      call st%begin_stage(k, bx, dt, u)
      if (st%stage_state_is_q(k)) then
         us => u
      else
         call st%stage_state_view(us)
      endif
      call st%rhs_register_view(r)
      call scaled_residual(st%stage_time(k) * dt, bx, us, r)
      call st%end_stage(k, bx, dt, u)
   enddo
   do v=1, 3
      call st%step_error(box_components(bx, v, v), dt, u, ATOL * SC, [RTOL, RTOL, RTOL], em(v), es(v), nc(v))
   enddo
   call st%step_error(bx, dt, u, ATOL * SC, [RTOL, RTOL, RTOL], emax, esum, ncells)
   call st%step_error(box_components(bx, 1_I4P, 1_I4P), dt, u, ATOL, RTOL, e1, s1, nc(1))
   h = -1._R_P ! every cell fluid: the masked variant of the layout gives the unmasked result
   call dev_alloc(fptr_dev=mk, ubounds=ub, lbounds=lb, ierr=ierr)
   call dev_memcpy_to_device(dst=mk, src=h)
   call st%step_error(bx, dt, u, ATOL * SC, [RTOL, RTOL, RTOL], em(1), es(1), nc(2), mask=mk)
   call check(same_partials(em(1), emax, es(1), esum) .and. nc(2) == ncells, tag//': masked, every cell fluid = unmasked')
   call dev_free(mk)
   do v=1, 3
      call st%step_error(box_components(bx, v, v), dt, u, ATOL * SC, [RTOL, RTOL, RTOL], em(v), es(v), nc(v))
   enddo
   print '(A,3ES12.4)', '        '//tag//': emax per component', em
   call check(all(abs(em - em(1)) <= 4._R_P * epsilon(1._R_P) * em(1)) .and. em(1) > 0._R_P, &
              tag//': emax per component equal within 4 eps')
   call check(all(abs(es - es(1)) <= 4._R_P * epsilon(1._R_P) * es(1)), tag//': esum per component equal within 4 eps')
   call check(emax == maxval(em) .and. ncells == 3 * M, tag//': the whole box: the max of the components, 3 M cells')
   call check(same_partials(e1, em(1), s1, es(1)), tag//': component 1 = the scalar tolerances')
   call st%destroy
   call dev_free(u)
   endsubroutine components

   subroutine scaled_residual(tau, bx, us, r)
   !< r = s_v tau (us / s_v)^2 at the interior cells, s_v = 1, 2^10, 2^-10 for the components v = 1, 2, 3.
   real(R_P),    intent(in)    :: tau
   type(box),    intent(in)    :: bx
   real(R_P),    intent(in)    :: us(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):)
   real(R_P),    intent(inout) :: r(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):)
   real(R_P)                   :: sv
   integer(I4P)                :: i1, i5, j, v1, v5, lo1, hi1, lo5, hi5

   lo1 = bx%lo(1) ; hi1 = bx%hi(1) ; lo5 = bx%lo(5) ; hi5 = bx%hi(5)
   v1 = merge(1_I4P, 0_I4P, bx%layout == LAYOUT_V_FIRST) ; v5 = 1_I4P - v1
   !$acc parallel loop independent collapse(3) DEVICEVAR(us, r) private(sv)
   !$omp OMPLOOP collapse(3) DEVICEPTR(us, r) private(sv)
   do i5=lo5, hi5
      do j=1, M
         do i1=lo1, hi1
            sv = merge(1._R_P, merge(1024._R_P, 1._R_P / 1024._R_P, v1 * i1 + v5 * i5 == 2), v1 * i1 + v5 * i5 == 1)
            r(i1,j,1,1,i5) = sv * tau * (us(i1,j,1,1,i5) / sv)**2
         enddo
      enddo
   enddo
   endsubroutine scaled_residual

   subroutine step_size_rule
   !< embedded_step_size: dt kept at err <= tol; FOODIE's 0.9 dt (tol/err)^(1/(p_hat+1)) above.
   call check(embedded_step_size(0.1_R_P, 0.5_R_P, 1._R_P, 4_I4P) == 0.1_R_P, 'step size: err < tol keeps dt')
   call check(embedded_step_size(0.1_R_P, 1._R_P, 1._R_P, 4_I4P) == 0.1_R_P, 'step size: err = tol keeps dt')
   call check(abs(embedded_step_size(0.1_R_P, 32._R_P, 1._R_P, 4_I4P) - 0.045_R_P) <= 4 * epsilon(1._R_P), &
              'step size: err = 32 tol, p_hat = 4: 0.9 dt / 2')
   endsubroutine step_size_rule

   subroutine riccati_residual(tau, us, r)
   !< r = tau us² in the interior; NaN in the ghost cells of the register (the sentinels the kernel must not read).
   real(R_P), intent(in)    :: tau
   real(R_P), intent(in)    :: us(0:)
   real(R_P), intent(inout) :: r(0:)
   real(R_P)                :: nan
   integer(I4P)             :: j

   nan = ieee_nan()
   !$acc parallel loop independent DEVICEVAR(us, r)
   !$omp OMPLOOP DEVICEPTR(us, r)
   do j=1, M
      r(j) = tau * us(j)**2
   enddo
   !$acc serial DEVICEVAR(r)
#if defined DEV_OMP
   !$omp target DEVICEPTR(r)
#endif
   r(0) = nan ; r(M+1) = nan
#if defined DEV_OMP
   !$omp end target
#endif
   !$acc end serial
   endsubroutine riccati_residual

   function ieee_nan() result(x)
   !< A quiet NaN of the working kind.
   use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
   real(R_P) :: x
   x = ieee_value(1._R_P, ieee_quiet_nan)
   endfunction ieee_nan
   logical function same_partials(ea, eb, sa, sb)
   !< Two variants of the error kernel (scalar and per-component tolerances, masked and not) on the same data: emax
   !< bitwise on a serial host build, esum within 64 eps (an OpenMP reduction adds in its own order). With nvfortran
   !< and on a GPU each loop body contracts its products into FMAs its own way, and e's terms cancel (here e is about
   !< 1e-6 of them): both within 1e6 eps (measured 3.8e-11 with nvfortran 26.9 in R8P).
   real(R_P), intent(in) :: ea, eb, sa, sb !< emax and esum of each variant.

   if (serial_host()) then
      same_partials = ea == eb .and. abs(sa - sb) <= 64._R_P * epsilon(1._R_P) * abs(sb)
   else
      same_partials = abs(ea - eb) <= 1.e6_R_P * epsilon(1._R_P) * abs(eb) .and. &
                      abs(sa - sb) <= 1.e6_R_P * epsilon(1._R_P) * abs(sb)
   endif
   endfunction same_partials

   logical function serial_host()
   !< A host build of gfortran or ifx: the kernel and this test's reference round alike, so emax is bitwise. On a GPU,
   !< and with nvfortran (it contracts products into FMAs in its own way), only to rounding.
   use, intrinsic :: iso_fortran_env, only : compiler_version
#if defined DEV_OAC || defined DEV_OMP
   serial_host = .false.
#else
   serial_host = index(compiler_version(), 'nvfortran') == 0
#endif
   endfunction serial_host
endprogram selah_test_embedded
