!< SELAH test: the Runge-Kutta-Chebyshev schemes (#14, phase 3) in their five-register form, on the host or the device.

#include "fundal.H"
program selah_test_rkc
!< SELAH test: the Runge-Kutta-Chebyshev schemes (#14, phase 3) in their five-register form, on the host or the device.
!<
!< The 30 schemes `rkc1-<s>` and `rkc2-<s>`, 2 <= s <= 16, on the 1-D heat equation u_t = u_xx + 2 on (0, 1), u = 0 at
!< both ends (M cells, central differences, the steady state x (1 - x)), from x (1 - x) + sin(pi x) / 2 + sin(9 pi x) / 4:
!<+ **Names.** `rkc_name`, `rkc_kind_of` and `rkc_stages_of` agree; out-of-range and malformed names give 0.
!<+ **Registers.** FORM_RKC needs 5 registers for every s; the Butcher form s + 1.
!<+ **FORM_RKC = the Butcher form.** 100 steps of dt = 0.9 beta(s) / rho (rho = 4 / h^2 bounds the spectrum of the
!<  central difference: the stiff modes sit near the stability limit) in both forms agree within 500 eps relative to
!<  max |u|: the recurrence and its Butcher arrays (`butcher`, built from the same constants) are the same scheme.
!<+ **Stable at 0.9 beta, unstable at 1.1 beta.** 100 steps stay below 1 at 0.9 beta(s) / rho, and the highest mode
!<  grows tenfold within 400 steps at 1.1 beta(s) / rho (beta, the scheme's limit on the real axis).
!<+ **Stage count (#14, D5).** `rkc_stages(kind, rho_dt)` is the smallest s with beta(s) >= rho_dt: s at beta(s),
!<  s + 1 just above it, 0 above beta(16); safety scales rho_dt.
!<+ **The RKC2 estimate.** With fsal=.true. a step has s + 1 stages, the last evaluating F(Y_s) on q: step_error gives
!<  e = 4/5 (Y_0 - Y_s) + 2/5 dt (F(Y_0) + F(Y_s)) (Sommeijer, Shampine & Verwer 1997) scaled as every estimate, its
!<  emax and esum a host reference's within 64 eps of the scale of its terms (they cancel); on the smooth problem
!<  (x (1 - x) + sin(pi x), exact discrete modes) emax falls by 8 when dt halves (between 7 and 9: O(dt^3); R8P only:
!<  in R4P the estimate, near 1e-6, is below the rounding of its cancelling terms).
!<+ **s from step to step, one residual per stage.** A run of 12 steps of varying dt, s = rkc_stages(2, rho dt) set
!<  before each (rkc_set_stages), with fsal=.true., is bitwise a fresh stepper of that s per step; it evaluates
!<  1 + sum(s_n) residuals, stage 1 of every step after the first reused (stage_needs_residual false): the estimate
!<  costs none.
!<+ **A rejected step.** After step_error, reject_step puts q^n back bitwise, stage 1's residual is kept, and the step
!<  done again with dt/2 is bitwise a fresh stepper's.
!<+ **Mask.** With the even cells masked, the inactive cells of q are bitwise unchanged and the active ones equal the
!<  Butcher form's masked step (masked_q=.true.: FORM_RKC's stage states always hold q^n in the masked cells) within
!<  500 eps.
use penf, only : I4P, I8P, R8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
use gideon, only : gideon_fd_d2_c2      ! the space operator: GIDEON's centred second derivative
implicit none
integer(I4P), parameter :: M = 63                    !< Interior cells.
real(R_P),    parameter :: H = 1._R_P / real(M + 1, R_P) !< Cell size.
real(R_P),    parameter :: PI = acos(-1._R_P)        !< Pi.
real(R_P),    parameter :: TOL = 500._R_P * epsilon(1._R_P) !< Equality of the two forms, relative to max |u|.
integer(I4P) :: kind, s

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
call names
do kind=1, 2
   do s=2, RKC_MAX_STAGES
      call check(registers_needed(rkc_name(kind, s), FORM_RKC) == 5_I4P .and. &
                 registers_needed(rkc_name(kind, s), FORM_BUTCHER) == s + 1_I4P, &
                 rkc_name(kind, s)//': 5 registers (FORM_RKC), s + 1 (Butcher)')
      call forms(rkc_name(kind, s), .false.)
      call forms(rkc_name(kind, s), .true.)
      call limit(rkc_name(kind, s))
   enddo
enddo
call check(registers_needed(SCHEME_RK4, FORM_RKC) == -1_I4P, 'rk4 has no RKC form')
call stage_count
call estimate
call varying
call rejected

if (failures > 0) error stop 'selah_test_rkc: failed'
print '(A)', 'selah_test_rkc: ok'

contains
   subroutine names
   !< The name parsers against the writer, and the names they refuse.
   integer(I4P)   :: k, n
   logical        :: ok
   type(rkc_form) :: f

   ok = .true.
   do k=1, 2
      do n=2, RKC_MAX_STAGES
         f = rkc(rkc_name(k, n))
         ok = ok .and. rkc_kind_of(rkc_name(k, n)) == k .and. rkc_stages_of(rkc_name(k, n)) == n .and. &
              f%stages == n .and. f%kind == k
      enddo
   enddo
   call check(ok, 'rkc_name, rkc_kind_of, rkc_stages_of and rkc agree for every s of both kinds')
   call check(all([rkc_stages_of('rkc1-1'), rkc_stages_of('rkc1-17'), rkc_stages_of('rkc3-4'), rkc_stages_of('rkc1-02'), &
                   rkc_stages_of('rkc1-'), rkc_stages_of('rkc12'), rkc_stages_of('rkc2-4x'), rkc_kind_of('rk4')] == 0) &
              .and. rkc_name(3_I4P, 4_I4P) == '' .and. rkc_name(1_I4P, 17_I4P) == '', &
              'out-of-range and malformed RKC names give 0 (and rkc_name gives '''')')
   call check(rkc_stages_of(' rkc2-16 ') == 16_I4P, 'rkc_stages_of trims its argument')
   endsubroutine names

   subroutine forms(name, masked)
   !< 100 steps in FORM_RKC and in the Butcher form at 0.9 beta(s) / rho; with the even cells masked if masked.
   character(*), intent(in) :: name
   logical,      intent(in) :: masked
   type(stepper)            :: sr, sb
   real(R_P), pointer       :: ur(:)=>null(), ub(:)=>null(), mk(:)=>null()
   real(R_P)                :: h0(0:M+1), hr(0:M+1), hb(0:M+1), hm(0:M+1), dt
   type(rkc_form)           :: f
   integer(I4P)             :: j, n, ierr
   character(:), allocatable :: tag

   tag = name//merge(' masked', '       ', masked)
   call initial(h0)
   hm = -1._R_P                     ! active where the mask is negative
   if (masked) hm(2:M:2) = 1._R_P   ! the even cells inactive
   call dev_alloc(fptr_dev=ur, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=ub, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=mk, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=ur, src=h0) ; call dev_memcpy_to_device(dst=ub, src=h0)
   call dev_memcpy_to_device(dst=mk, src=hm)
   call sr%initialize(name, FORM_RKC, lb=[0_I4P], ub=[M+1], components=.false.)
   ! masked_q: the Butcher form's stage states hold q^n in the masked cells, as FORM_RKC's always do
   call sb%initialize(name, FORM_BUTCHER, lb=[0_I4P], ub=[M+1], components=.false., masked_q=masked)
   f = rkc(name)
   dt = 0.9_R_P * f%beta * H * H / 4._R_P
   do n=1, 100
      call one_step(sr, dt, ur, mk, masked)
      call one_step(sb, dt, ub, mk, masked)
   enddo
   call dev_memcpy_from_device(dst=hr, src=ur) ; call dev_memcpy_from_device(dst=hb, src=ub)
   print '(A,ES10.2)', '        '//tag//': max |FORM_RKC - Butcher| / max |u| =', &
         maxval(abs(hr(1:M) - hb(1:M))) / maxval(abs(hb(1:M)))
   print '(A,ES26.17)', '        '//tag//': checksum sum u (FORM_RKC; the A30 log against the host''s) =', sum(hr(1:M))
   call check(maxval(abs(hr(1:M) - hb(1:M))) <= TOL * maxval(abs(hb(1:M))), &
              tag//': FORM_RKC = the Butcher form over 100 steps within 500 eps')
   if (masked) then
      call check(all([(hr(j) == h0(j), j=2, M, 2)]), tag//': the inactive cells of q unchanged, bitwise')
   else
      call check(maxval(abs(hr(1:M))) < 1._R_P, tag//': stable at 0.9 beta(s) / rho')
   endif
   call sr%destroy ; call sb%destroy
   call dev_free(ur) ; call dev_free(ub) ; call dev_free(mk)
   endsubroutine forms

   subroutine limit(name)
   !< The highest mode grows past 10 in 100 steps at 1.1 beta(s) / rho (FORM_RKC).
   character(*), intent(in) :: name
   type(stepper)            :: sr
   real(R_P), pointer       :: ur(:)=>null(), mk(:)=>null()
   real(R_P)                :: h0(0:M+1), hr(0:M+1), dt
   integer(I4P)             :: j, n, ierr
   type(rkc_form)           :: f

   h0 = 0._R_P
   h0(1:M) = [(1.e-6_R_P * sin(real(M * j, R_P) * PI * H), j=1, M)] ! the highest mode, eigenvalue -4/h^2 sin^2(M pi h/2)
   call dev_alloc(fptr_dev=ur, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=mk, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=ur, src=h0)
   call sr%initialize(name, FORM_RKC, lb=[0_I4P], ub=[M+1], components=.false.)
   ! the highest mode's eigenvalue is 4/h^2 sin^2(M pi h / 2), 0.9994 rho: at 1.1 beta / rho its z = -1.099 beta
   f = rkc(name)
   dt = 1.1_R_P * f%beta * H * H / 4._R_P
   do n=1, 400 ! until the mode has grown tenfold (on, it would overflow)
      call one_step(sr, dt, ur, mk, .false., forcing=.false.)
      call dev_memcpy_from_device(dst=hr, src=ur)
      if (maxval(abs(hr(1:M))) > 10._R_P * 1.e-6_R_P) exit
   enddo
   call check(maxval(abs(hr(1:M))) > 10._R_P * 1.e-6_R_P, name//': unstable at 1.1 beta(s) / rho (the highest mode grows)')
   call sr%destroy
   call dev_free(ur) ; call dev_free(mk)
   endsubroutine limit

   subroutine stage_count
   !< rkc_stages against the typed limits.
   type(rkc_form) :: f, g
   integer(I4P)   :: k, n
   logical        :: ok

   ok = .true.
   do k=1, 2
      do n=2, RKC_MAX_STAGES
         f = rkc(rkc_name(k, n))
         ok = ok .and. rkc_stages(k, f%beta) == n
         if (n < RKC_MAX_STAGES) then
            ok = ok .and. rkc_stages(k, f%beta * (1._R_P + 4._R_P * epsilon(1._R_P))) == n + 1_I4P
         else
            ok = ok .and. rkc_stages(k, f%beta * (1._R_P + 4._R_P * epsilon(1._R_P))) == 0_I4P
         endif
         g = rkc(rkc_name(k, 2_I4P))
         ok = ok .and. rkc_stages(k, f%beta / 2._R_P, safety=2._R_P) == n .and. rkc_stages(k, 0._R_P) == 2_I4P
      enddo
   enddo
   call check(ok, 'rkc_stages: the smallest s with beta(s) >= safety rho dt, 0 above beta(16), both kinds')
   call check(rkc_stages(3_I4P, 1._R_P) == 0_I4P, 'rkc_stages: 0 for a kind other than 1 and 2')
   endsubroutine stage_count

   subroutine estimate
   !< step_error of rkc2-16 against the host reference, and its decay with dt on the smooth problem.
   type(stepper)            :: st
   real(R_P), pointer       :: u(:)=>null(), mk(:)=>null()
   real(R_P)                :: h0(0:M+1), hs(0:M+1), f0(0:M+1), fs(0:M+1), w(1:M), sc(1:M), dt, emax, esum, e(2), &
                               ref, refsum, scale
   integer(I8P)             :: nc
   integer(I4P)             :: j, n, ierr
   real(R_P), parameter     :: ATOL = 1.e-6_R_P, RTOL = 1.e-3_R_P

   call dev_alloc(fptr_dev=u, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=mk, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   do n=1, 2
      dt = 0.004_R_P / real(n, R_P)
      h0 = 0._R_P
      h0(1:M) = [(real(j, R_P) * H * (1._R_P - real(j, R_P) * H) + sin(PI * real(j, R_P) * H), j=1, M)]
      call dev_memcpy_to_device(dst=u, src=h0)
      call st%initialize('rkc2-16', FORM_RKC, lb=[0_I4P], ub=[M+1], components=.false., fsal=.true.)
      call check(st%stages() == 17_I4P, 'rkc2-16 with fsal=.true.: 17 stages (F(Y_s) the last)')
      call one_step(st, dt, u, mk, .false., finish=.false.)
      call st%step_error(bx1(), dt, u, ATOL, RTOL, emax, esum, nc)
      call dev_memcpy_from_device(dst=hs, src=u)
      call heat_host(2._R_P, h0, f0) ; call heat_host(2._R_P, hs, fs)
      do j=1, M
         sc(j) = ATOL + RTOL * max(abs(h0(j)), abs(hs(j)))
         w(j) = (0.8_R_P * (h0(j) - hs(j)) + 0.4_R_P * dt * (f0(j) + fs(j))) / sc(j)
      enddo
      ref = maxval(abs(w)) ; refsum = sum(w**2)
      scale = maxval([((0.8_R_P * (abs(h0(j)) + abs(hs(j))) + 0.4_R_P * dt * (abs(f0(j)) + abs(fs(j)))) / sc(j), j=1, M)])
      call check(abs(emax - ref) <= 64._R_P * epsilon(1._R_P) * scale .and. nc == M .and. &
                 abs(sqrt(esum) - sqrt(refsum)) <= 64._R_P * epsilon(1._R_P) * scale * sqrt(real(M, R_P)), &
                 'rkc2-16: step_error = the host reference of 4/5 (Y_0 - Y_s) + 2/5 dt (F_0 + F_s) within its rounding')
      e(n) = emax
      call st%finish_step(bx1(), dt, u)
      call st%destroy
   enddo
   print '(A,2ES12.4,F8.3)', '        rkc2-16 estimate at dt, dt/2 and their ratio:', e, e(1) / e(2)
   if (R_P == R8P) & ! in R4P the estimate (near 1e-6 here) is below the rounding of its cancelling terms (R4P: 1.17)
      call check(e(1) / e(2) > 7._R_P .and. e(1) / e(2) < 9._R_P, 'rkc2-16: the estimate falls by 8 when dt halves (O(dt^3))')
   call dev_free(u) ; call dev_free(mk)
   endsubroutine estimate

   subroutine varying
   !< s = rkc_stages(2, rho dt) per step with fsal=.true. against a fresh stepper per step, and the residuals counted.
   type(stepper)            :: st, sf
   real(R_P), pointer       :: u(:)=>null(), v(:)=>null(), mk(:)=>null()
   real(R_P)                :: h0(0:M+1), hu(0:M+1), hv(0:M+1), dt
   integer(I4P)             :: n, s, ierr, evals, total

   call initial(h0)
   call dev_alloc(fptr_dev=u, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=v, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=mk, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=u, src=h0) ; call dev_memcpy_to_device(dst=v, src=h0)
   call st%initialize('rkc2-2', FORM_RKC, lb=[0_I4P], ub=[M+1], components=.false., fsal=.true.)
   evals = 0 ; total = 1
   do n=1, 12
      dt = 0.002_R_P * (1._R_P + 0.9_R_P * sin(real(n, R_P)))
      s = rkc_stages(2_I4P, 4._R_P / (H * H) * dt)
      call st%rkc_set_stages(s)
      call one_step(st, dt, u, mk, .false., evals=evals)
      call sf%initialize(rkc_name(2_I4P, s), FORM_RKC, lb=[0_I4P], ub=[M+1], components=.false.)
      call one_step(sf, dt, v, mk, .false.)
      call sf%destroy
      total = total + s
   enddo
   call dev_memcpy_from_device(dst=hu, src=u) ; call dev_memcpy_from_device(dst=hv, src=v)
   call check(all(hu == hv), 'rkc_set_stages per step with fsal=.true. = a fresh stepper of that s per step, bitwise')
   call check(evals == total, 'one residual per stage: 1 + sum(s_n) evaluations over the run, the estimate''s included')
   call st%destroy
   call dev_free(u) ; call dev_free(v) ; call dev_free(mk)
   endsubroutine varying

   subroutine rejected
   !< reject_step puts q^n back; the step again with dt/2 is a fresh stepper's.
   type(stepper)            :: st, sf
   real(R_P), pointer       :: u(:)=>null(), v(:)=>null(), mk(:)=>null()
   real(R_P)                :: h0(0:M+1), hu(0:M+1), hv(0:M+1), dt, emax, esum
   integer(I8P)             :: nc
   integer(I4P)             :: ierr

   call initial(h0)
   call dev_alloc(fptr_dev=u, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=v, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=mk, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=u, src=h0) ; call dev_memcpy_to_device(dst=v, src=h0)
   call st%initialize('rkc2-9', FORM_RKC, lb=[0_I4P], ub=[M+1], components=.false., fsal=.true.)
   dt = 0.9_R_P * 53._R_P * H * H / 4._R_P
   call one_step(st, dt, u, mk, .false., finish=.false.)
   call st%step_error(bx1(), dt, u, 1.e-6_R_P, 1.e-3_R_P, emax, esum, nc)
   call st%reject_step(bx1(), u)
   call dev_memcpy_from_device(dst=hu, src=u)
   call check(all(hu == h0), 'rkc2-9: reject_step puts q^n back bitwise')
   call st%begin_step(bx1(), u)
   call check(.not. st%stage_needs_residual(1_I4P), 'rkc2-9: after reject_step, stage 1''s residual F(q^n) is kept')
   call st%invalidate_residuals
   call one_step(st, 0.5_R_P * dt, u, mk, .false.)
   call sf%initialize('rkc2-9', FORM_RKC, lb=[0_I4P], ub=[M+1], components=.false.)
   call one_step(sf, 0.5_R_P * dt, v, mk, .false.)
   call dev_memcpy_from_device(dst=hu, src=u) ; call dev_memcpy_from_device(dst=hv, src=v)
   call check(all(hu == hv), 'rkc2-9: the step again with dt/2 = a fresh stepper''s, bitwise')
   call st%destroy ; call sf%destroy
   call dev_free(u) ; call dev_free(v) ; call dev_free(mk)
   endsubroutine rejected

   function bx1() result(bx)
   !< The box of the field: the M interior cells, one ghost cell each side.
   type(box) :: bx
   bx = box_interior(lb=[0_I4P], ub=[M+1], ngc=1_I4P, components=.false.)
   endfunction bx1

   subroutine heat_host(f, u, r)
   !< The residual of heat_residual on the host.
   real(R_P), intent(in)  :: f, u(0:)
   real(R_P), intent(out) :: r(0:)
   real(R_P)              :: w(3), d
   integer(I4P)           :: j
   r = 0._R_P
   do j=1, M
      w(1) = u(j-1) ; w(2) = u(j) ; w(3) = u(j+1) ; call gideon_fd_d2_c2(w, H, d)
      r(j) = d + f
   enddo
   endsubroutine heat_host

   subroutine initial(h0)
   !< x (1 - x) + sin(pi x) / 2 + sin(9 pi x) / 4 at the cell centres; 0 in the ghost cells.
   real(R_P), intent(out) :: h0(0:)
   real(R_P)              :: x
   integer(I4P)           :: j

   h0 = 0._R_P
   do j=1, M
      x = real(j, R_P) * H
      h0(j) = x * (1._R_P - x) + 0.5_R_P * sin(PI * x) + 0.25_R_P * sin(9._R_P * PI * x)
   enddo
   endsubroutine initial

   subroutine one_step(st, dt, u, mk, masked, forcing, finish, evals)
   !< One step of u_t = u_xx (+ 2 with forcing, the default), u = 0 at both ends; with the mask mk if masked.
   !< (No optional pointer dummy passed on as an optional actual: nvfortran 26.9 segfaults in its copy-in when it is
   !< absent.)
   type(stepper),      intent(inout) :: st
   real(R_P),          intent(in)    :: dt
   real(R_P), pointer, intent(inout) :: u(:)
   real(R_P), pointer, intent(in)    :: mk(:)
   logical,            intent(in)    :: masked
   logical, optional,  intent(in)    :: forcing
   logical, optional,  intent(in)    :: finish   !< finish_step (default .true.).
   integer(I4P), optional, intent(inout) :: evals !< Residual evaluations, counted.
   type(box)                         :: bx
   real(R_P), pointer                :: us(:), r(:)
   real(R_P)                         :: f
   integer(I4P)                      :: k

   f = 2._R_P
   if (present(forcing)) f = merge(2._R_P, 0._R_P, forcing)
   bx = box_interior(lb=[0_I4P], ub=[M+1], ngc=1_I4P, components=.false.)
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
      if (st%stage_needs_residual(k)) then ! stage 1 after an accepted step with fsal=.true.: F(q^n) is in place
         if (st%stage_state_is_q(k)) then
            us => u
         else
            call st%stage_state_view(us)
         endif
         call st%rhs_register_view(r)
         call heat_residual(f, us, r)
         if (present(evals)) evals = evals + 1
      endif
      if (masked) then
         call st%end_stage(k, bx, dt, u, mask=mk)
      else
         call st%end_stage(k, bx, dt, u)
      endif
   enddo
   if (present(finish)) then
      if (.not. finish) return
   endif
   if (masked) then
      call st%finish_step(bx, dt, u, mask=mk)
   else
      call st%finish_step(bx, dt, u)
   endif
   endsubroutine one_step

   subroutine heat_residual(f, us, r)
   !< r = u_xx + f in the interior, GIDEON's centred second derivative; the ghost cells hold u = 0 (q's are 0, and the
   !< registers', zeroed at initialize, are never written: the kernels visit the box only).
   real(R_P), intent(in)    :: f
   real(R_P), intent(in)    :: us(0:)
   real(R_P), intent(inout) :: r(0:)
   real(R_P)                :: w(3), d
   integer(I4P)             :: j

   !$acc parallel loop independent DEVICEVAR(us, r) private(w, d)
   !$omp OMPLOOP DEVICEPTR(us, r) private(w, d)
   do j=1, M
      w(1) = us(j-1) ; w(2) = us(j) ; w(3) = us(j+1) ; call gideon_fd_d2_c2(w, H, d)
      r(j) = d + f
   enddo
   endsubroutine heat_residual
endprogram selah_test_rkc
