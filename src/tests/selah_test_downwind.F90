!< SELAH test: the downwind stages of Ruuth & Spiteri's SSP schemes (#16), through `use selah` only.
program selah_test_downwind
!< SELAH test: the downwind stages of Ruuth & Spiteri's SSP schemes (#16), through `use selah` only.
!<
!< `stage_residual_is_downwind(k)` is true exactly on the stages with b_k < 0 of the three downwind schemes (stage 3 of
!< ssp-downwind-75, stage 5 of ssp-downwind-85 and ssp-downwind-95: Ruuth & Spiteri 2004, Tables 1-3), false on every
!< stage of every other explicit scheme of the catalogue, of a diagonally implicit scheme, an IMEX pair and a splitting,
!< and outside the stages. `one_sign_columns`, the check initialize applies to a downwind scheme, accepts the three
!< tableaux and refuses them once a column has both signs, or a non-zero column has b_k = 0.
!< `ssp_coefficient()` of the three is the printed C with F~ (#16 1.3), `requires_downwind()` true for them only.
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
implicit none
character(SCHEME_NAME_LEN), parameter :: DOWNWIND(3) = [character(SCHEME_NAME_LEN) :: SCHEME_SSP_DOWNWIND_75, &
                                                        SCHEME_SSP_DOWNWIND_85, SCHEME_SSP_DOWNWIND_95]
integer(I4P),               parameter :: STAGE(3) = [3_I4P, 5_I4P, 5_I4P] !< The F~ stage of each.
real(R_P),                  parameter :: C_PRINTED(3) = [1.178508348471858_R_P, 1.875684961641323_R_P, &
                                                         2.695788289294857_R_P] !< Ruuth & Spiteri (2004), Tables 1-3.
real(R_P),                  parameter :: C_TOL = merge(1.e-13_R_P, 1.e-4_R_P, R_P == R8P) !< R4P: 2.2e-5 seen.
type(stepper)         :: st
type(butcher_tableau) :: bt
integer(I4P)          :: s, k, n_down
logical               :: ok, expected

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

if (failures > 0) error stop 'selah_test_downwind: failed'
print '(A)', 'selah_test_downwind: ok'
endprogram selah_test_downwind
