!< SELAH test: the downwind stages of Ruuth & Spiteri's SSP schemes (#16), through `use selah` only.

#include "fundal.H"
program selah_test_downwind
!< SELAH test: the downwind stages of Ruuth & Spiteri's SSP schemes (#16), through `use selah` only.
!<
!< `stage_residual_is_downwind(k)` is true exactly on the stages with b_k < 0 of the three downwind schemes (stage 3 of
!< ssp-downwind-75, stage 5 of ssp-downwind-85 and ssp-downwind-95: Ruuth & Spiteri 2004, Tables 1-3), false on every
!< stage of every other explicit scheme of the catalogue, of a diagonally implicit scheme, an IMEX pair and a splitting,
!< and outside the stages. `one_sign_columns`, the check initialize applies to a downwind scheme, accepts the three
!< tableaux and refuses them once a column has both signs, or a non-zero column has b_k = 0.
!< `ssp_coefficient()` of the three is the printed C with F~ (#16 1.3), `requires_downwind()` true for them only, and
!< `stage_euler_fraction(k)` 1/C on every stage: each stage's residual is used, and the canonical Shu-Osher form at r = C
!< has every ratio beta/alpha = 1/C.
!<
!< The verification (#16 1.4), on the host or the device, as notes/downwind-proto.F90 on the library:
!<+ TVD: u_t + u_x = 0, 200 periodic cells, a square wave and a negative bump (total variation 3); F_j = -(u_j -
!<  u_{j-1})/h (forward Euler TVD for dt <= h), F~_j = -(u_{j+1} - u_j)/h (u - dt F~ TVD for dt <= h), both from
!<  GIDEON's first-order face value (the upwind cell's for F, the downwind cell's for F~), F~ written on the stages
!<  `stage_residual_is_downwind(k)` names. In 400 steps at dt = C h no step raises the total variation by more than
!<  1e-12 times its start (TVD, step by step); with F written on every stage instead (the caller's mistake the
!<  contract warns of) it grows at C h, by more than 1e-8 times its start, for SSP(7,5) and SSP(8,5) (SSP(9,5)'s does
!<  not on this problem); the onset of growth with F~ is swept (f C h, f = 1.01 .. 2) and printed.
!<+ Order: y' = y (1 - y), y(0) = 1/2, to t = 2 (F~ = F: no upwinding), 4 to 64 steps against the exact solution: the
!<  order of the last halving whose error stays above 1e-12 within 0.1 of 5 (R8P; in R4P every error is at the
!<  rounding, 6e-8, from 4 steps on: printed, not checked).
!<+ Checksums after the 400 steps at C (sum of u, sum of u^2) and the logistic's error at 64 steps, printed to 16
!<  digits: the device's equal the host's within 1e-13 (compared from the logs, docs/verification/contracts/device.md).
!< Report mode (SELAH_VV_DIR): each step's change of the total variation at C and at the onset, with F~, and at C with F only
!< (downwind-tv.dat), for the figure of P1 (docs/scripts/make_doc_figures.py).
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
use selah_vv_cases, only : vv_report, vv_open
use gideon, only : gideon_fv_face_ul1 ! the space operator: GIDEON's first-order face value
implicit none
character(SCHEME_NAME_LEN), parameter :: DOWNWIND(3) = [character(SCHEME_NAME_LEN) :: SCHEME_SSP_DOWNWIND_75, &
                                                        SCHEME_SSP_DOWNWIND_85, SCHEME_SSP_DOWNWIND_95]
integer(I4P),               parameter :: STAGE(3) = [3_I4P, 5_I4P, 5_I4P] !< The F~ stage of each.
logical,                    parameter :: GROWS_WITH_F(3) = [.true., .true., .false.] !< TV at C with F only (see verify).
real(R_P),                  parameter :: C_PRINTED(3) = [1.178508348471858_R_P, 1.875684961641323_R_P, &
                                                         2.695788289294857_R_P] !< Ruuth & Spiteri (2004), Tables 1-3.
real(R_P),                  parameter :: C_TOL = merge(1.e-13_R_P, 1.e-4_R_P, R_P == R8P) !< R4P: 2.2e-5 seen.
integer(I4P),               parameter :: N = 200_I4P      !< Cells of the advection problem.
integer(I4P),               parameter :: NSTEPS = 400_I4P !< Steps at each CFL number.
type(stepper)         :: st
type(butcher_tableau) :: bt
integer(I4P)          :: s, k, n_down
logical               :: ok, expected
integer               :: u_rep !< Report file (SELAH_VV_DIR): downwind-tv.dat.

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.) ! every device test starts the device first (the OpenMP-offload runtime needs it)
print '(A)', 'device build'
#endif
do s=1, size(DOWNWIND)
   call st%initialize(trim(DOWNWIND(s)), FORM_BUTCHER, lb=[1_I4P], ub=[1_I4P], components=.false.)
   ok = .true.
   do k=0, st%stages()+1
      ok = ok .and. (st%stage_residual_is_downwind(k) .eqv. (k == STAGE(s)))
   enddo
   call check(ok, trim(DOWNWIND(s))//': F~ on stage '//achar(48 + STAGE(s))//' only (b_k < 0)')
   call check(one_sign_columns(st%bt), trim(DOWNWIND(s))//': one sign in every column')
   call check(st%requires_downwind(), trim(DOWNWIND(s))//': requires_downwind()')
   print '(A,ES23.15,A,ES9.2)', '        '//trim(DOWNWIND(s))//': ssp_coefficient() =', st%ssp_coefficient(), &
         ', printed - computed =', C_PRINTED(s) - st%ssp_coefficient()
   call check(abs(st%ssp_coefficient() - C_PRINTED(s)) <= C_TOL, &
              trim(DOWNWIND(s))//': ssp_coefficient() is the printed C with F~ (|K|, Kraaijevanger)')
   call check(abs(downwind_ssp_coefficient(st%bt) - st%ssp_coefficient()) <= 0._R_P, &
              trim(DOWNWIND(s))//': the stepper reports downwind_ssp_coefficient of its tableau')
   ok = .true.
   do k=1, st%stages()
      ok = ok .and. abs(st%stage_euler_fraction(k) * st%ssp_coefficient() - 1._R_P) <= 4._R_P * epsilon(1._R_P)
   enddo
   call check(ok, trim(DOWNWIND(s))//': stage_euler_fraction(k) = 1/C on every stage (the canonical form at r = C)')
   call st%destroy
enddo

ok = .true. ; n_down = 0_I4P
do s=1, size(RK_SCHEMES)
   call st%initialize(trim(RK_SCHEMES(s)), FORM_BUTCHER, lb=[1_I4P], ub=[1_I4P], components=.false.)
   expected = any(DOWNWIND == RK_SCHEMES(s))
   do k=1, st%stages()
      if (st%stage_residual_is_downwind(k)) n_down = n_down + 1_I4P
      if (st%stage_residual_is_downwind(k) .and. .not. expected) ok = .false.
   enddo
   if (st%requires_downwind() .neqv. expected) ok = .false.
   call st%destroy
enddo
call check(ok .and. n_down == 3_I4P, 'every other explicit scheme of the catalogue: no downwind stage (3 in all), ' // &
           'requires_downwind() false')
call st%initialize(trim(DIRK_SCHEMES(1)), FORM_BUTCHER, lb=[1_I4P], ub=[1_I4P], components=.false.)
call check(.not. any([(st%stage_residual_is_downwind(k), k=1, st%stages())]), 'a DIRK: no downwind stage')
call st%destroy
call st%initialize(trim(IMEX_SCHEMES(1)), FORM_BUTCHER, lb=[1_I4P], ub=[1_I4P], components=.false.)
call check(.not. any([(st%stage_residual_is_downwind(k), k=1, st%stages())]), 'an IMEX pair: no downwind stage')
call st%destroy
call st%initialize(SCHEME_STRANG, FORM_SPLITTING, lb=[1_I4P, 1_I4P], ub=[2_I4P, 1_I4P], components=.true., &
                   partitions=reshape([1_I4P, 1_I4P, 2_I4P, 2_I4P], [2, 2]))
call check(.not. any([(st%stage_residual_is_downwind(k), k=1, st%stages())]), 'a splitting: no downwind stage')
call st%destroy

bt = butcher(SCHEME_SSP_DOWNWIND_75)
bt%a(7,3) = -bt%a(7,3)
call check(.not. one_sign_columns(bt), 'ssp-downwind-75 with a(7,3) > 0 (column 3 of both signs): refused')
call check(downwind_ssp_coefficient(bt) == 0._R_P, 'ssp-downwind-75 with a(7,3) > 0: downwind C = 0')
bt = butcher(SCHEME_SSP_54)
call check(abs(downwind_ssp_coefficient(bt) - 1.508180049_R_P) <= max(1.e-5_R_P, C_TOL), &
           'ssp-54 (every column >= 0): downwind_ssp_coefficient is its C, 1.508180049')
bt = butcher(SCHEME_RK4)
call check(downwind_ssp_coefficient(bt) == 0._R_P, 'rk4 (one sign per column, not SSP): downwind C = 0')
bt = butcher(SCHEME_SSP_DOWNWIND_85)
bt%b(5) = 0._R_P
call check(.not. one_sign_columns(bt), 'ssp-downwind-85 with b_5 = 0 and a non-zero column 5: refused')
bt = butcher(SCHEME_SSP_DOWNWIND_95)
bt%b(2) = -bt%b(2)
call check(.not. one_sign_columns(bt), 'ssp-downwind-95 with b_2 < 0 under a positive column 2: refused')

if (vv_report()) call vv_open('downwind-tv.dat', u_rep, 'scheme nu/C residuals(Ftilde|F|Ftilde-onset) step (TV(n)-TV(n-1))/TV0')
do s=1, size(DOWNWIND)
   call verify(trim(DOWNWIND(s)), GROWS_WITH_F(s))
enddo
if (vv_report()) close(u_rep)

if (failures > 0) error stop 'selah_test_downwind: failed'
print '(A)', 'selah_test_downwind: ok'

contains
   subroutine verify(name, grows)
   !< TVD at C with F~, its loss with F only, the onset of growth, the order on the logistic equation, the checksums.
   !< grows: with F on every stage the total variation grows at C on this problem (SSP(7,5), SSP(8,5): 4.8e-3 and
   !< 5.2e-3 of TV0); SSP(9,5)'s, whose F~ stage weighs b_5 = -0.06, does not grow there (0), so only the first two
   !< can show the caller's mistake on this problem: its growth is printed, not checked.
   character(*), intent(in) :: name
   logical,      intent(in) :: grows
   type(stepper)            :: sc
   real(R_P)                :: c, growth, tv0, sums(2), f, onset, e(5), ob
   integer(I4P)             :: l, i

   call sc%initialize(name, FORM_BUTCHER, lb=[1_I4P], ub=[1_I4P], components=.false.)
   c = sc%ssp_coefficient()
   call sc%destroy
   call advect(name, c, .true., growth, tv0, sums, 'Ftilde')
   print '(A,F9.6,A,ES9.2,A,2ES24.16)', '        '//name//': C =', c, ', largest one-step TV growth at C dt_FE with F~ ', &
         growth / tv0, '; checksums', sums
   call check(growth <= 1.e-12_R_P * tv0 .or. R_P /= R8P, name//': TVD at C dt_FE with F~ (400 steps, 1e-12 TV0)')
   if (R_P /= R8P) call check(growth <= 1.e-5_R_P * tv0, name//': TVD at C dt_FE with F~ (R4P: 1e-5 TV0)')
   call advect(name, c, .false., growth, tv0, sums, 'F')
   print '(A,ES9.2)', '        '//name//': largest one-step TV growth at C dt_FE with F on every stage ', growth / tv0
   if (grows) call check(growth > 1.e-8_R_P * tv0, name//': F on every stage: the total variation grows at C dt_FE')
   onset = 0._R_P
   do l=1, 100
      f = 1._R_P + 0.01_R_P * l
      call advect(name, f * c, .true., growth, tv0, sums)
      if (growth > 1.e-8_R_P * tv0) then
         onset = f
         exit
      endif
   enddo
   if (onset > 0._R_P) then
      print '(A,F5.2,A)', '        '//name//': TV first grows at ', onset, ' C dt_FE'
      call advect(name, onset * c, .true., growth, tv0, sums, 'Ftilde-onset', onset)
   else
      print '(A)', '        '//name//': TV does not grow up to 2 C dt_FE on this problem'
   endif
   do i=1, 5
      e(i) = logistic(name, 4_I4P * 2_I4P**(i - 1))
   enddo
   ob = 0._R_P
   do i=2, 5 ! the last halving above 1e-12 (R8P)
      if (R_P == R8P .and. e(i) > 1.e-12_R_P) then
         ob = log(e(i-1) / e(i)) / log(2._R_P)
      endif
   enddo
   print '(A,5ES10.2,A,F7.3,A,ES24.16)', '        '//name//': logistic, 4 to 64 steps', e, '; order', ob, &
         '; error at 64 steps', e(5)
   if (R_P == R8P) then ! R4P: every error is at the rounding (6e-8 from 4 steps on): no order to observe
      call check(abs(ob - 5._R_P) <= 0.1_R_P, name//': observed order 5 on y'' = y (1 - y)')
   endif
   endsubroutine verify

   subroutine advect(name, nu, down, growth, tv0, sums, label, f)
   !< NSTEPS steps of u_t + u_x = 0 at dt = nu h: F~ on the downwind stages when down, F on every stage otherwise. The
   !< largest one-step growth TV(u^n) - TV(u^(n-1)) over the steps (TVD: never positive), TV(u^0), and the checksums of
   !< u^NSTEPS. label: report each step's growth.
   character(*), intent(in)           :: name
   real(R_P),    intent(in)           :: nu
   logical,      intent(in)           :: down
   real(R_P),    intent(out)          :: growth, tv0, sums(2)
   character(*), intent(in), optional :: label
   real(R_P),    intent(in), optional :: f
   real(R_P), pointer                 :: q(:,:,:,:,:)=>null(), u(:,:,:,:,:), r(:,:,:,:,:)
   real(R_P)                          :: hq(1,0:N+1,0:2,0:2,1), dt, tv_old, tv_new
   type(stepper)                      :: sa
   type(box)                          :: bx
   integer(I4P)                       :: step, k, i, ierr
   real(R_P)                          :: fr !< The CFL number as a fraction of C, for the report.

   fr = 1._R_P
   if (present(f)) fr = f
   call dev_alloc(fptr_dev=q, lbounds=[1_I4P, 0_I4P, 0_I4P, 0_I4P, 1_I4P], ubounds=[1_I4P, N+1, 2_I4P, 2_I4P, 1_I4P], &
                  ierr=ierr)
   hq = 0._R_P
   do i=1, N
      if (i >= N/4 .and. i <= N/2) hq(1,i,1,1,1) = 1._R_P
      if (i >= 3*N/5 .and. i <= 3*N/5+10) hq(1,i,1,1,1) = -0.5_R_P
   enddo
   call dev_memcpy_to_device(dst=q, src=hq)
   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, N, 1_I4P, 1_I4P, 1_I4P, 1_I4P)
   call sa%initialize(name, FORM_BUTCHER, lb=lbound(q), ub=ubound(q))
   dt = nu / N
   tv0 = tv(hq) ; tv_old = tv0 ; growth = 0._R_P
   do step=1, NSTEPS
      call sa%begin_step(bx, q)
      do k=1, sa%stages()
         call sa%begin_stage(k, bx, dt, q)
         if (sa%stage_state_is_q(k)) then
            u => q
         else
            u => sa%stage_state()
         endif
         r => sa%rhs_register()
         call residual(u, r, down .and. sa%stage_residual_is_downwind(k))
         call sa%end_stage(k, bx, dt, q)
      enddo
      call sa%finish_step(bx, dt, q)
      call dev_memcpy_from_device(dst=hq, src=q)
      tv_new = tv(hq)
      growth = max(growth, tv_new - tv_old)
      if (present(label) .and. vv_report()) write(u_rep, '(A,F6.2,1X,A,I5,ES17.8E3)') name, fr, label, &
                                                  step, (tv_new - tv_old) / tv0
      tv_old = tv_new
   enddo
   sums = [sum(hq(1,1:N,1,1,1)), sum(hq(1,1:N,1,1,1)**2)]
   call sa%destroy
   call dev_free(q)
   endsubroutine advect

   subroutine residual(u, r, down)
   !< The periodic ghosts of u, then r = F(u) or F~(u), h = 1/N, in flux form with GIDEON's first-order face value:
   !< F takes the face value from the upwind cell (the left one, u_t + u_x = 0), F~ from the downwind cell.
   real(R_P), intent(inout) :: u(1:,0:,0:,0:,1:)
   real(R_P), intent(inout) :: r(1:,0:,0:,0:,1:)
   logical,   intent(in)    :: down
   real(R_P)                :: fl, fr !< Face values at i - 1/2 and i + 1/2.
   real(R_P)                :: wl(0:0), wr(0:0) !< GIDEON's windows, filled element by element (nvfortran B3, issue #1).
   integer(I4P)             :: i, o   !< Cell, the offset of the face's cell (0 upwind, 1 downwind).

   !$acc serial DEVICEVAR(u)
#if defined DEV_OMP
   !$omp target DEVICEPTR(u)
#endif
   u(1,0,1,1,1) = u(1,N,1,1,1)
   u(1,N+1,1,1,1) = u(1,1,1,1,1)
#if defined DEV_OMP
   !$omp end target
#endif
   !$acc end serial
   o = merge(1_I4P, 0_I4P, down)
   !$acc parallel loop private(fl, fr, wl, wr) DEVICEVAR(u, r)
#if defined DEV_OMP
   !$omp target teams distribute parallel do private(fl, fr, wl, wr) DEVICEPTR(u, r)
#endif
   do i=1, N
      wl(0) = u(1,i-1+o,1,1,1) ; wr(0) = u(1,i+o,1,1,1)
      call gideon_fv_face_ul1(wl, fl)
      call gideon_fv_face_ul1(wr, fr)
      r(1,i,1,1,1) = -(fr - fl) * N
   enddo
   endsubroutine residual

   pure function tv(hq) result(v)
   !< Total variation of the periodic cells.
   real(R_P), intent(in) :: hq(1,0:N+1,0:2,0:2,1)
   real(R_P)             :: v
   v = abs(hq(1,1,1,1,1) - hq(1,N,1,1,1)) + sum(abs(hq(1,2:N,1,1,1) - hq(1,1:N-1,1,1,1)))
   endfunction tv

   function logistic(name, nsteps) result(err)
   !< |y(2) - exact| after nsteps steps of y' = y (1 - y), y(0) = 1/2, one cell (F~ = F).
   character(*), intent(in)  :: name
   integer(I4P), intent(in)  :: nsteps
   real(R_P)                 :: err
   integer(I4P), parameter   :: L5(5) = 1_I4P
   real(R_P), pointer        :: y(:,:,:,:,:)=>null(), u(:,:,:,:,:), r(:,:,:,:,:)
   real(R_P)                 :: hy(1,1,1,1,1), dt
   type(stepper)             :: sl
   type(box)                 :: bx
   integer(I4P)              :: step, k, ierr

   call dev_alloc(fptr_dev=y, ubounds=L5, lbounds=L5, ierr=ierr)
   hy = 0.5_R_P
   call dev_memcpy_to_device(dst=y, src=hy)
   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, 1_I4P, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   call sl%initialize(name, FORM_BUTCHER, lb=L5, ub=L5)
   dt = 2._R_P / nsteps
   do step=1, nsteps
      call sl%begin_step(bx, y)
      do k=1, sl%stages()
         call sl%begin_stage(k, bx, dt, y)
         if (sl%stage_state_is_q(k)) then
            u => y
         else
            u => sl%stage_state()
         endif
         r => sl%rhs_register()
         call logistic_residual(u, r)
         call sl%end_stage(k, bx, dt, y)
      enddo
      call sl%finish_step(bx, dt, y)
   enddo
   call dev_memcpy_from_device(dst=hy, src=y)
   err = abs(hy(1,1,1,1,1) - 1._R_P / (1._R_P + exp(-2._R_P)))
   call sl%destroy
   call dev_free(y)
   endfunction logistic

   subroutine logistic_residual(u, r)
   !< r = u (1 - u), one cell.
   real(R_P), intent(in)    :: u(1:,1:,1:,1:,1:)
   real(R_P), intent(inout) :: r(1:,1:,1:,1:,1:)

   !$acc serial DEVICEVAR(u, r)
#if defined DEV_OMP
   !$omp target DEVICEPTR(u, r)
#endif
   r(1,1,1,1,1) = u(1,1,1,1,1) * (1._R_P - u(1,1,1,1,1))
#if defined DEV_OMP
   !$omp end target
#endif
   !$acc end serial
   endsubroutine logistic_residual
endprogram selah_test_downwind
