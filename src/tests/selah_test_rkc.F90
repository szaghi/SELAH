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
!<+ **Mask.** With the even cells masked, the inactive cells of q are bitwise unchanged and the active ones equal the
!<  Butcher form's masked step (masked_q=.true.: FORM_RKC's stage states always hold q^n in the masked cells) within
!<  500 eps.
use penf, only : I4P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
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

   subroutine one_step(st, dt, u, mk, masked, forcing)
   !< One step of u_t = u_xx (+ 2 with forcing, the default), u = 0 at both ends; with the mask mk if masked.
   !< (No optional pointer dummy passed on as an optional actual: nvfortran 26.9 segfaults in its copy-in when it is
   !< absent.)
   type(stepper),      intent(inout) :: st
   real(R_P),          intent(in)    :: dt
   real(R_P), pointer, intent(inout) :: u(:)
   real(R_P), pointer, intent(in)    :: mk(:)
   logical,            intent(in)    :: masked
   logical, optional,  intent(in)    :: forcing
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
      if (st%stage_state_is_q(k)) then
         us => u
      else
         call st%stage_state_view(us)
      endif
      call st%rhs_register_view(r)
      call heat_residual(f, us, r)
      if (masked) then
         call st%end_stage(k, bx, dt, u, mask=mk)
      else
         call st%end_stage(k, bx, dt, u)
      endif
   enddo
   if (masked) then
      call st%finish_step(bx, dt, u, mask=mk)
   else
      call st%finish_step(bx, dt, u)
   endif
   endsubroutine one_step

   subroutine heat_residual(f, us, r)
   !< r = (us(j-1) - 2 us(j) + us(j+1)) / h^2 + f in the interior, us = 0 beyond both ends (the ghost cells not read).
   real(R_P), intent(in)    :: f
   real(R_P), intent(in)    :: us(0:)
   real(R_P), intent(inout) :: r(0:)
   real(R_P)                :: left, right
   integer(I4P)             :: j

   !$acc parallel loop independent DEVICEVAR(us, r) private(left, right)
   !$omp OMPLOOP DEVICEPTR(us, r) private(left, right)
   do j=1, M
      left = 0._R_P ; right = 0._R_P
      if (j > 1) left = us(j-1)
      if (j < M) right = us(j+1)
      r(j) = (left - 2._R_P * us(j) + right) / (H * H) + f
   enddo
   endsubroutine heat_residual
endprogram selah_test_rkc
