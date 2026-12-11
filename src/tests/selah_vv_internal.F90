!< SELAH verification A5 (#14 1.2): the internal amplification of every explicit scheme, measured in the stepper.
program selah_vv_internal
!< SELAH verification A5 (#14 1.2): the internal amplification of every explicit scheme, measured in the stepper.
!<
!< notes/analysis-check.py predicts, for each scheme and each storage form the stepper runs it in, the point z* of the
!< stability region where a rounding error made in a register write is amplified most, and the first-order bound
!< B(z*) = sum_w |theta_w(z*)| w(z*) of one step's rounding error in units of eps |u|, w the sum of the absolute values
!< of the terms each write combines (selah_vv_internal_points.INC,
!< generated). This program takes one step of the stepper, in its own arithmetic (R_P), on u' = lambda u written as the
!< real 2 x 2 system of z* = lambda dt, from NS random initial values, and measures the error against the same form
!< stepped exactly (QP, with the same R_P coefficients: the coefficients' own rounding is not an error of the step).
!< Asserted, where QP is wider than R_P: the observed error, max over the samples in units of eps |u|, lies between
!< B(z*)/30 and 2 B(z*) at every point (R8P: 0.039 to 1.23), and observed and predicted rank the points alike
!< (Spearman's coefficient >= 0.8). The lower end was B/10 before #14: the bound sums every term's worst case, and the
!< Butcher forms of Ketcheson's SSPRK(s,2) sum up to s - 1 equal terms per row, whose roundings partly cancel: their
!< observed/B falls with s, from 0.10 (9 stages) to 0.039 (16).
use selah
use selah_test_tools, only : QP, check, failures
implicit none
include 'selah_vv_internal_points.INC'
integer,  parameter :: NS = 4096
real(QP), parameter :: UNIT_R = real(epsilon(1._R_P), QP) / 2._QP
real(QP)            :: obs(N_POINTS)
integer             :: p

if (precision(1._QP) <= precision(1._R_P)) then
   print '(A)', 'selah_vv_internal: QP is not wider than R_P here, nothing to measure: skipped'
   stop
endif
print '(A)', '        scheme                   form             z*                       observed     bound B   obs/B'
do p=1, N_POINTS
   obs(p) = one_step(trim(P_SCHEME(p)), trim(P_FORM(p)), cmplx(P_ZR(p), P_ZI(p), QP))
   print '(8X,A24,1X,A16,2F11.4,2ES12.3,F8.3)', P_SCHEME(p), P_FORM(p), P_ZR(p), P_ZI(p), obs(p), P_BOUND(p), &
         obs(p) / P_BOUND(p)
   call check(obs(p) <= 2._QP * P_BOUND(p) .and. obs(p) >= P_BOUND(p) / 30._QP, &
              trim(P_SCHEME(p))//' ('//trim(P_FORM(p))//'): B/30 <= error <= 2 B(z*)')
enddo
print '(A,F7.4)', '        Spearman rank correlation of observed and predicted: ', spearman(obs, P_BOUND)
call check(spearman(obs, P_BOUND) >= 0.8_QP, 'observed and predicted rank the points alike')
if (failures > 0) error stop 'selah_vv_internal: failed'
print '(A)', 'selah_vv_internal: ok'

contains
   function one_step(scheme, form_name, z) result(err)
   !< Max over NS samples of |stepper step - exact step of the form| / (UNIT_R |u|).
   character(*), intent(in)       :: scheme, form_name
   complex(QP),  intent(in)       :: z
   real(QP)                       :: err
   real(R_P), allocatable, target :: q(:,:,:,:,:)
   real(R_P), pointer             :: u(:,:,:,:,:), r(:,:,:,:,:)
   real(R_P)                      :: zr, zi, x(2, NS)
   complex(QP)                    :: u0, ref
   type(stepper)                  :: st
   type(box)                      :: bx
   character(16)                  :: form
   integer                        :: k, i, seed_size
   integer, allocatable           :: seed(:)

   select case(form_name)
   case('butcher')       ; form = FORM_BUTCHER
   case('shu-osher')     ; form = FORM_SHU_OSHER_2R
   case('williamson-2n') ; form = FORM_WILLIAMSON_2N
   endselect
   call random_seed(size=seed_size) ; allocate(seed(seed_size)) ; seed = 20261209
   call random_seed(put=seed)
   call random_number(x) ; x = 2._R_P * x - 1._R_P
   zr = real(real(z), R_P) ; zi = real(aimag(z), R_P)
   allocate(q(1:2, 1:NS, 1:1, 1:1, 1:1))
   q(:,:,1,1,1) = x
   bx = box_interior(int(lbound(q), I4P), int(ubound(q), I4P), 0_I4P, .true.)
   call st%initialize(scheme, trim(form), lb=lbound(q), ub=ubound(q))
   call st%begin_step(bx, q)
   do k=1, st%stages()
      call st%begin_stage(k, bx, 1._R_P, q)
      if (st%stage_state_is_q(k)) then
         u => q
      else
         u => st%stage_state()
      endif
      r => st%rhs_register()
      r(1,:,:,:,:) = zr * u(1,:,:,:,:) - zi * u(2,:,:,:,:)  ! lambda u, lambda = z (dt = 1), in R_P
      r(2,:,:,:,:) = zi * u(1,:,:,:,:) + zr * u(2,:,:,:,:)
      call st%end_stage(k, bx, 1._R_P, q)
   enddo
   call st%finish_step(bx, 1._R_P, q)
   call st%destroy
   err = 0._QP
   do i=1, NS
      u0 = cmplx(real(x(1,i), QP), real(x(2,i), QP), QP)
      ref = exact_step(scheme, form_name, z, cmplx(real(zr, QP), real(zi, QP), QP), u0)
      err = max(err, abs(cmplx(real(q(1,i,1,1,1), QP), real(q(2,i,1,1,1), QP), QP) - ref) / (UNIT_R * abs(u0)))
   enddo
   endfunction one_step

   function exact_step(scheme, form_name, z_exact, z, u0) result(u1)
   !< One step of the form in QP with its R_P coefficients, z the R_P-rounded lambda dt the stepper sees.
   character(*), intent(in) :: scheme, form_name
   complex(QP),  intent(in) :: z_exact, z, u0
   complex(QP)              :: u1, y, dq
   complex(QP), allocatable :: ys(:)
   type(butcher_tableau)    :: bt
   type(shu_osher_2r_form)  :: so
   type(williamson_2n_form) :: wn
   integer                  :: i, j

   if (abs(z_exact - z) < 0._QP) u1 = 0._QP  ! z_exact documents the point; the stepper sees z
   select case(form_name)
   case('butcher')
      bt = butcher(scheme)
      allocate(ys(bt%stages))
      do i=1, bt%stages
         ys(i) = u0
         do j=1, i-1
            ys(i) = ys(i) + real(bt%a(i,j), QP) * z * ys(j)
         enddo
      enddo
      u1 = u0
      do j=1, bt%stages
         u1 = u1 + real(bt%b(j), QP) * z * ys(j)
      enddo
   case('shu-osher')
      so = shu_osher_2r(scheme)
      y = u0
      do i=1, so%stages
         y = real(so%a(i), QP) * u0 + real(so%b(i), QP) * y + real(so%c(i), QP) * z * y
      enddo
      u1 = y
   case('williamson-2n')
      wn = williamson_2n(scheme)
      y = u0 ; dq = 0._QP
      do i=1, wn%stages
         dq = real(wn%a(i), QP) * dq + z * y
         y = y + real(wn%b(i), QP) * dq
      enddo
      u1 = y
   endselect
   endfunction exact_step

   function spearman(a, b) result(rho)
   !< Spearman's rank correlation of a and b (no ties expected).
   real(QP), intent(in) :: a(:), b(:)
   real(QP)             :: rho
   real(QP)             :: ra(size(a)), rb(size(b))
   integer              :: i, n

   n = size(a)
   do i=1, n
      ra(i) = real(count(a < a(i)), QP) ; rb(i) = real(count(b < b(i)), QP)
   enddo
   rho = 1._QP - 6._QP * sum((ra - rb)**2) / (real(n, QP) * (real(n, QP)**2 - 1._QP))
   endfunction spearman
endprogram selah_vv_internal
