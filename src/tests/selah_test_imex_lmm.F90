!< SELAH test: the IMEX linear multistep schemes (#14 2.6) through the stepper, on the host or the device.

#include "fundal.H"
program selah_test_imex_lmm
!< SELAH test: the IMEX linear multistep schemes (#14 2.6) through the stepper, on the host or the device.
!<
!< The seven schemes of Ascher, Ruuth & Wetton (1995), `sbdf-1` .. `sbdf-4`, `cnab`, `mcnab`, `cnlf`, in
!< FORM_MULTISTEP: stage 1 on U^n takes R^E_n (rhs_register) and R^I_n when the scheme reads it
!< (rhs_implicit_register), the implicit stage solves U = E + dt g_0 R^I(U). On M cells, the split problem
!< u' = R^E + R^I, R^E = cos(t) (u - phi) + phi', R^I = lambda (u - phi), phi = 2 + sin(t + s_j) (s_j = j/8): its
!< exact solution is phi.
!<+ **Coefficients.** sum_j a_j = 1 (consistency); the order conditions sum_j a_j (-j)^q / q!-weights hold to the
!<  scheme's order on both residuals and fail at the next (exactness on t^q, below, is their stepper form).
!<+ **Registers.** registers_needed = 3 + the rings + the start-up pair's 2 s + 2 (sbdf-1: no start-up).
!<+ **Exact on t^q.** u = t^q (R^E = 0.3 q t^{q-1} + nu (u - t^q), R^I = 0.7 q t^{q-1} + lambda (u - t^q), nu = 1/4,
!<  lambda = -40), the history written exactly by the caller (resume_history, every level), one step from t = 1 of dt
!<  = 1/8 by the caller's solve: t^q at t = 9/8 within 64 eps for q <= the order; not for q = order + 1.
!<+ **Orders.** lambda = -1, t in [0, 1], 16 to 128 steps from the built-in start-up (an IMEX pair: ars-111, ars-222,
!<  ars-343), by the caller's exact solve (iterations=0) and by the default fixed-point stages: the observed order of
!<  the last halving within 0.15 of the scheme's (R4P: the last halving above 1e-4, within 0.4; none for sbdf-3 and
!<  sbdf-4, whose errors start below single precision's floor here).
!<+ **The stiff limit** (Ascher, Ruuth & Wetton's Section 3): lambda dt = -1e6 from a caller-written history off the
!<  slow manifold by (-1)^j, 20 steps of dt = 1/16 by the caller's solve: the SBDF schemes damp the layer (error below
!<  1e-3), CNAB keeps it (its implicit part, the trapezoidal rule, has |R(-inf)| = 1: error above 0.1). From the built-in
!<  start-up the layer is gone after one step: the start-up pair ars-111 is L-stable.
!<+ **Checkpoint.** After 8 steps the history levels are copied out, the stepper re-initialised, the levels written back
!<  and resume_history(dt) called: 8 more steps equal 16 uninterrupted, bitwise.
use penf, only : I4P, R8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
implicit none
integer(I4P), parameter :: M = 8 !< Cells.
integer(I4P) :: s

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
do s=1, size(IMEX_LMM_SCHEMES)
   call coefficients(trim(IMEX_LMM_SCHEMES(s)))
   call exactness(trim(IMEX_LMM_SCHEMES(s)))
   call orders(trim(IMEX_LMM_SCHEMES(s)), .true.)
   call orders(trim(IMEX_LMM_SCHEMES(s)), .false.)
enddo
call stiff
call checkpoint(SCHEME_SBDF_3)
call checkpoint(SCHEME_MCNAB)

if (failures > 0) error stop 'selah_test_imex_lmm: failed'
print '(A)', 'selah_test_imex_lmm: ok'

contains
   subroutine coefficients(name)
   !< Consistency, the order conditions, the registers.
   character(*), intent(in)    :: name
   type(imex_lmm_coefficients) :: c
   type(butcher_tableau)       :: bt
   real(R8P)                   :: ea, ei
   integer(I4P)                :: q, j, ms, mr, mi, n
   logical                     :: ok

   c = imex_lmm(name)
   call check(c%k >= 1_I4P .and. abs(sum(c%a) - 1._R_P) <= 8._R_P * epsilon(1._R_P), name//': consistent (sum a_j = 1)')
   ! u = t^q at t^{n+1} = 0, levels at t = -j: (0)^q = sum_j a_j (-j)^q + sum_j b_j q (-j)^{q-1} (+ g_j, implicit)
   ok = .true.
   do q=1, c%order + 1
      ea = merge(1._R8P, 0._R8P, q == 0)
      ei = ea
      do j=1, c%k
         ea = ea - c%a(j) * real(-j, R8P)**q - c%b(j) * q * real(-j, R8P)**(q-1)
         ei = ei - c%a(j) * real(-j, R8P)**q - c%g(j) * q * real(-j, R8P)**(q-1)
      enddo
      if (q == 1) ei = ei - c%g(0)                    ! g_0 q 0^{q-1}: 1 at q = 1
      if (q <= c%order) ok = ok .and. abs(ea) <= 64._R8P * epsilon(1._R_P) .and. abs(ei) <= 64._R8P * epsilon(1._R_P)
      if (q == c%order + 1) ok = ok .and. (abs(ea) > 1.e-3_R8P .or. abs(ei) > 1.e-3_R8P)
   enddo
   call check(ok, name//': the order conditions hold to the order on R^E and R^I, not beyond')
   call imex_lmm_history(c, ms, mr, mi)
   n = 3_I4P + mr + 1_I4P + ms
   if (mi >= 0_I4P) n = n + mr + 1_I4P
   if (len(imex_lmm_starter(name)) > 0) then
      bt = butcher(imex_lmm_starter(name))
      n = n + 2_I4P * bt%stages + 2_I4P
   endif
   call check(registers_needed(name, FORM_MULTISTEP) == n .and. registers_needed(name, FORM_BUTCHER) == -1_I4P, &
              name//': registers, the start-up pair''s included')
   endsubroutine coefficients

   subroutine exactness(name)
   !< t^q from an exact history, one step of the caller's solve.
   character(*), intent(in)    :: name
   type(imex_lmm_coefficients) :: c
   type(stepper)               :: st
   real(R_P), pointer          :: u(:)=>null(), h(:)
   real(R_P)                   :: hu(1:M), lev(1:M), dt, t1, err
   integer(I4P)                :: q, j, l, ierr, ms, mr, mi
   logical                     :: ok, beyond

   c = imex_lmm(name)
   call imex_lmm_history(c, ms, mr, mi)
   dt = 0.125_R_P ; t1 = 1._R_P
   call dev_alloc(fptr_dev=u, ubounds=[M], lbounds=[1_I4P], ierr=ierr)
   ok = .true. ; beyond = .false.
   do q=0, c%order + 1
      call st%initialize(name, FORM_MULTISTEP, lb=[1_I4P], ub=[M], components=.false., iterations=0_I4P)
      do l=1, st%history_levels() ! U^{n-j}, R^E_{n-j}, then R^I_{n-j}
         call st%history_view(h, l)
         if (l <= ms) then
            lev = (t1 - l * dt)**q
         elseif (l <= ms + mr) then
            lev = 0.3_R_P * q * (t1 - (l - ms) * dt)**max(q - 1, 0)
         else
            lev = 0.7_R_P * q * (t1 - (l - ms - mr) * dt)**max(q - 1, 0)
         endif
         if (q == 0) lev = merge(1._R_P, 0._R_P, l <= ms)
         call dev_memcpy_to_device(dst=h, src=lev)
      enddo
      if (c%k > 1) call st%resume_history(dt)
      hu = t1**q ; call dev_memcpy_to_device(dst=u, src=hu)
      call one_step(st, dt, t1, u, real(q, R_P), 0.25_R_P, -40._R_P, .true., .true.)
      call dev_memcpy_from_device(dst=hu, src=u)
      err = maxval(abs(hu - (t1 + dt)**q))
      if (q <= c%order) ok = ok .and. err <= 64._R_P * epsilon(1._R_P) * (t1 + dt)**q * 10._R_P
      if (q == c%order + 1) beyond = err > 1.e-6_R_P
      call st%destroy
   enddo
   call check(ok .and. beyond, name//': exact on t^q up to its order from an exact history, not beyond')
   call dev_free(u)
   endsubroutine exactness

   subroutine orders(name, solve)
   !< Observed orders from the built-in start-up, by the caller's solve or by the fixed-point stages.
   character(*), intent(in)    :: name
   logical,      intent(in)    :: solve
   type(imex_lmm_coefficients) :: c
   type(stepper)               :: st
   real(R_P), pointer          :: u(:)=>null()
   real(R_P)                   :: hu(1:M), err(4), dt, p, floor_e, slack
   integer(I4P)                :: n, j, k, ierr, last
   character(:), allocatable   :: tag

   c = imex_lmm(name)
   tag = name//merge(' (caller''s solve)', ' (fixed-point)   ', solve)
   floor_e = merge(1.e-12_R_P, 1.e-4_R_P, R_P == R8P) ; slack = merge(0.15_R_P, 0.4_R_P, R_P == R8P)
   call dev_alloc(fptr_dev=u, ubounds=[M], lbounds=[1_I4P], ierr=ierr)
   do k=1, 4
      n = 16_I4P * 2_I4P**(k - 1)
      dt = 1._R_P / real(n, R_P)
      hu = [(phi(0._R_P, j), j=1, M)] ; call dev_memcpy_to_device(dst=u, src=hu)
      if (solve) then
         call st%initialize(name, FORM_MULTISTEP, lb=[1_I4P], ub=[M], components=.false., iterations=0_I4P)
      else
         call st%initialize(name, FORM_MULTISTEP, lb=[1_I4P], ub=[M], components=.false.)
      endif
      do j=1, n
         call one_step(st, dt, real(j - 1, R_P) * dt, u, -1._R_P, 0._R_P, -1._R_P, solve, .false.)
      enddo
      call st%destroy
      call dev_memcpy_from_device(dst=hu, src=u)
      err(k) = maxval(abs(hu - [(phi(1._R_P, j), j=1, M)]))
   enddo
   last = 0
   do k=1, 3 ! R4P: a halving whose error still falls (its rounding grows with the steps)
      if (err(k+1) > floor_e .and. (R_P == R8P .or. err(k+1) < err(k))) last = k
   enddo
   p = 0._R_P
   if (last > 0) p = log(err(last) / err(last+1)) / log(2._R_P)
   print '(A,A,4ES10.2,A,F6.3)', '  ', tag, err, '  order', p
   if (last == 0 .and. R_P /= R8P) return ! R4P: every error below its rounding floor (sbdf-3, sbdf-4)
   call check(last > 0 .and. abs(p - real(c%order, R_P)) <= slack, tag//': the observed order within the slack')
   call dev_free(u)
   endsubroutine orders

   subroutine stiff
   !< lambda dt = -1e6 from a history off the slow manifold by (-1)^j (the trapezoidal rule's mode at -inf), written by
   !< the caller: SBDF damps the layer, CNAB keeps it. From the built-in start-up the layer is gone after the first
   !< step: the start-up pair (ars-111, IMEX Euler) is L-stable.
   type(stepper)      :: st
   real(R_P), pointer :: u(:)=>null(), h(:)
   real(R_P)          :: hu(1:M), lev(1:M), dt, err, lambda, t0
   integer(I4P)       :: s, j, l, ierr, ms, mr, mi, i
   type(imex_lmm_coefficients) :: c
   character(SCHEME_NAME_LEN), parameter :: NAMES(5) = [character(SCHEME_NAME_LEN) :: SCHEME_SBDF_1, SCHEME_SBDF_2, &
                                                         SCHEME_SBDF_3, SCHEME_SBDF_4, SCHEME_CNAB]

   call dev_alloc(fptr_dev=u, ubounds=[M], lbounds=[1_I4P], ierr=ierr)
   dt = 0.0625_R_P ; lambda = -1.e6_R_P / dt ; t0 = 1._R_P
   do s=1, size(NAMES)
      c = imex_lmm(trim(NAMES(s)))
      call imex_lmm_history(c, ms, mr, mi)
      call st%initialize(trim(NAMES(s)), FORM_MULTISTEP, lb=[1_I4P], ub=[M], components=.false., iterations=0_I4P)
      do l=1, st%history_levels() ! U^{n-j} = phi + (-1)^j, R^E_{n-j}, R^I_{n-j} = lambda (-1)^j
         call st%history_view(h, l)
         if (l <= ms) then
            lev = [(phi(t0 - l * dt, i) + (-1._R_P)**l, i=1, M)]
         elseif (l <= ms + mr) then
            lev = [(cos(t0 - (l - ms) * dt) * (-1._R_P)**(l - ms) + cos(t0 - (l - ms) * dt + real(i, R_P) / 8._R_P), i=1, M)]
         else
            lev = lambda * (-1._R_P)**(l - ms - mr)
         endif
         call dev_memcpy_to_device(dst=h, src=lev)
      enddo
      if (c%k > 1) call st%resume_history(dt)
      hu = [(phi(t0, i) + 1._R_P, i=1, M)] ; call dev_memcpy_to_device(dst=u, src=hu)
      do j=1, 20
         call one_step(st, dt, t0 + real(j - 1, R_P) * dt, u, -1._R_P, 0._R_P, lambda, .true., .false.)
      enddo
      call st%destroy
      call dev_memcpy_from_device(dst=hu, src=u)
      err = maxval(abs(hu - [(phi(t0 + 20._R_P * dt, i), i=1, M)]))
      print '(A,A8,A,ES10.2)', '  ', trim(NAMES(s)), ': error after 20 steps at lambda dt = -1e6:', err
      if (s < size(NAMES)) then
         call check(err < 1.e-3_R_P, trim(NAMES(s))//': damps the stiff layer (its implicit part, BDF, is L-stable)')
      else
         call check(err > 0.1_R_P, 'cnab: keeps the stiff layer (the trapezoidal rule, |R(-inf)| = 1)')
      endif
   enddo
   call dev_free(u)
   endsubroutine stiff

   subroutine checkpoint(name)
   !< The history copied out after 8 steps and written back to a new stepper: 16 steps bitwise.
   character(*), intent(in) :: name
   type(stepper)            :: st, s2
   real(R_P), pointer       :: u(:)=>null(), v(:)=>null(), h(:)
   real(R_P), allocatable   :: saved(:,:)
   real(R_P)                :: hu(1:M), hv(1:M), dt
   integer(I4P)             :: j, l, ierr

   dt = 0.0625_R_P
   call dev_alloc(fptr_dev=u, ubounds=[M], lbounds=[1_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=v, ubounds=[M], lbounds=[1_I4P], ierr=ierr)
   hu = [(phi(0._R_P, j), j=1, M)] ; call dev_memcpy_to_device(dst=u, src=hu) ; call dev_memcpy_to_device(dst=v, src=hu)
   call st%initialize(name, FORM_MULTISTEP, lb=[1_I4P], ub=[M], components=.false., iterations=0_I4P)
   call s2%initialize(name, FORM_MULTISTEP, lb=[1_I4P], ub=[M], components=.false., iterations=0_I4P)
   do j=1, 8
      call one_step(st, dt, real(j - 1, R_P) * dt, u, -1._R_P, 0._R_P, -2._R_P, .true., .false.)
      call one_step(s2, dt, real(j - 1, R_P) * dt, v, -1._R_P, 0._R_P, -2._R_P, .true., .false.)
   enddo
   allocate(saved(M, s2%history_levels()))
   do l=1, s2%history_levels()
      call s2%history_view(h, l) ; call dev_memcpy_from_device(dst=saved(:,l), src=h)
   enddo
   call s2%initialize(name, FORM_MULTISTEP, lb=[1_I4P], ub=[M], components=.false., iterations=0_I4P)
   do l=1, s2%history_levels()
      call s2%history_view(h, l) ; call dev_memcpy_to_device(dst=h, src=saved(:,l))
   enddo
   call s2%resume_history(dt)
   do j=9, 16
      call one_step(st, dt, real(j - 1, R_P) * dt, u, -1._R_P, 0._R_P, -2._R_P, .true., .false.)
      call one_step(s2, dt, real(j - 1, R_P) * dt, v, -1._R_P, 0._R_P, -2._R_P, .true., .false.)
   enddo
   call dev_memcpy_from_device(dst=hu, src=u) ; call dev_memcpy_from_device(dst=hv, src=v)
   call check(all(hu == hv) .and. s2%history_levels() >= 1_I4P, &
              name//': the history written back after a re-initialisation: 16 steps bitwise')
   call st%destroy ; call s2%destroy
   call dev_free(u) ; call dev_free(v)
   endsubroutine checkpoint

   pure function phi(t, j) result(v)
   !< The exact solution, 2 + sin(t + j/8).
   real(R_P),    intent(in) :: t
   integer(I4P), intent(in) :: j
   real(R_P)                :: v
   v = 2._R_P + sin(t + real(j, R_P) / 8._R_P)
   endfunction phi

   subroutine one_step(st, dt, t0, u, q, nu, lambda, solve, poly)
   !< One step from t0. poly: the t^q problem (R^E = 0.3 q t^{q-1} + nu (u - t^q), R^I = 0.7 q t^{q-1} + lambda (u - t^q));
   !< else the phi problem (R^E = cos(t) (u - phi) + phi', R^I = lambda (u - phi)). solve: the caller's exact solve of
   !< U = E + gamma R^I(U) wherever the stepper asks for it (stage_gamma > 0 and no implicit residual wanted).
   type(stepper),      intent(inout) :: st
   real(R_P),          intent(in)    :: dt, t0, q, nu, lambda
   real(R_P), pointer, intent(inout) :: u(:)
   logical,            intent(in)    :: solve, poly
   type(box)                         :: bx
   real(R_P), pointer                :: us(:), r(:), ri(:), e(:)
   real(R_P)                         :: te, ti, g, hs(1:M), he(1:M), hr(1:M)
   integer(I4P)                      :: k, j

   bx = box_interior(lb=[1_I4P], ub=[M], ngc=0_I4P, components=.false.)
   call st%begin_step(bx, u)
   do k=1, st%stages()
      call st%begin_stage(k, bx, dt, u)
      te = t0 + st%stage_time(k) * dt ; ti = t0 + st%stage_time_implicit(k) * dt
      if (st%stage_state_is_q(k)) then
         us => u
      else
         call st%stage_state_view(us)
      endif
      g = st%stage_gamma(k)
      if (solve .and. g > 0._R_P .and. .not. st%stage_needs_residual(k)) then ! U = E + dt g R^I(U), R^I linear in U
         call st%explicit_part_view(e)
         call dev_memcpy_from_device(dst=he, src=e)
         do j=1, M
            if (poly) then
               hs(j) = (he(j) + dt * g * (0.7_R_P * q * ti**max(q - 1._R_P, 0._R_P) - lambda * ti**q)) / &
                       (1._R_P - dt * g * lambda)
            else
               hs(j) = (he(j) - dt * g * lambda * phi(ti, j)) / (1._R_P - dt * g * lambda)
            endif
         enddo
         call dev_memcpy_to_device(dst=us, src=hs)
      endif
      call dev_memcpy_from_device(dst=hs, src=us)
      if (st%stage_needs_explicit_residual(k)) then
         call st%rhs_register_view(r)
         do j=1, M
            if (poly) then
               hr(j) = 0.3_R_P * q * te**max(q - 1._R_P, 0._R_P) + nu * (hs(j) - te**q)
               if (q == 0._R_P) hr(j) = nu * (hs(j) - 1._R_P)
            else
               hr(j) = cos(te) * (hs(j) - phi(te, j)) + cos(te + real(j, R_P) / 8._R_P)
            endif
         enddo
         call dev_memcpy_to_device(dst=r, src=hr)
      endif
      if (st%stage_needs_residual(k)) then
         call st%rhs_implicit_register_view(ri)
         if (associated(ri)) then
            do j=1, M
               if (poly) then
                  hr(j) = 0.7_R_P * q * ti**max(q - 1._R_P, 0._R_P) + lambda * (hs(j) - ti**q)
                  if (q == 0._R_P) hr(j) = lambda * (hs(j) - 1._R_P)
               else
                  hr(j) = lambda * (hs(j) - phi(ti, j))
               endif
            enddo
            call dev_memcpy_to_device(dst=ri, src=hr)
         endif
      endif
      call st%end_stage(k, bx, dt, u)
   enddo
   call st%finish_step(bx, dt, u)
   endsubroutine one_step
endprogram selah_test_imex_lmm
