!< SELAH test: the buffers each storage form needs, through `use selah` only.
program selah_test_storage
!< SELAH test: the buffers each storage form needs, through `use selah` only.
!<
!< The counts of every scheme in every form it has, -1 for a form it does not have, and ADAM's memory as the check:
!< its SSP path holds nrk stage buffers plus dq (ssp-54: 6 = s + 1), its low-storage path q_rk(1) plus dq (2).
!< Using only `use selah` also checks that the facade exports the whole of L0.
use selah
use selah_test_tools, only : check, failures
implicit none
type(butcher_tableau) :: bt
integer(I4P)          :: s

do s=1, size(RK_SCHEMES)
   bt = butcher(RK_SCHEMES(s))
   call check(registers_needed(RK_SCHEMES(s), FORM_BUTCHER) == bt%stages + 1, &
              trim(RK_SCHEMES(s))//': Butcher form needs stages + 1')
enddo
call check(registers_needed(SCHEME_SSP_54, FORM_BUTCHER) == 6, 'ssp-54 Butcher: 6, as ADAM (5 stage buffers + dq)')
call check(registers_needed(SCHEME_SSP_33, FORM_SHU_OSHER_2R) == 2, 'ssp-33 two-register: 2, as ADAM runge-kutta-3')
call check(registers_needed(SCHEME_EULER, FORM_SHU_OSHER_2R) == 2, 'euler two-register: 2')
call check(registers_needed(SCHEME_LSRK_54, FORM_WILLIAMSON_2N) == 2, 'lsrk-54 2N: 2')
call check(registers_needed(SCHEME_SSP_104, FORM_KETCHESON_2R) == 2, 'ssp-104 Ketcheson two-register: 2')
call check(registers_needed(SCHEME_SSP_104, FORM_BUTCHER) == 11, 'ssp-104 Butcher: 11 (why its 2-register form matters)')
call check(registers_needed(SCHEME_SSPRK_162, FORM_SHU_OSHER_2R) == 2 .and. registers_needed(SCHEME_SSPRK_32, &
           FORM_SHU_OSHER_2R) == 2, 'ssprk-<s>2 two-register: 2 (Ketcheson 2008, 2N*: u^n kept)')
call check(registers_needed(SCHEME_SSPRK_93, FORM_KETCHESON_2R) == 2 .and. registers_needed(SCHEME_SSPRK_163, &
           FORM_KETCHESON_2R) == 2, 'ssprk-93, ssprk-163 Ketcheson two-register: 2 (Ketcheson 2008, 2N)')
call check(all([registers_needed(SCHEME_KCL_32_2R, FORM_KCL_2R), registers_needed(SCHEME_KCL_43_2R, FORM_KCL_2R), &
                registers_needed(SCHEME_KCL_54_2R, FORM_KCL_2R)] == 4) .and. all([registers_needed(SCHEME_KCL_43_3R, &
                FORM_KCL_3R), registers_needed(SCHEME_KCL_54_3R, FORM_KCL_3R)] == 5), &
           'kcl-*-2r: 4 registers, kcl-*-3r: 5 (the next state, the residual, the estimate, u^n; 3R: the carried part)')
call check(registers_needed(SCHEME_KCL_54_2R, FORM_BUTCHER) == 10 .and. registers_needed(SCHEME_KCL_43_3R, FORM_KCL_2R) &
           == -1 .and. registers_needed(SCHEME_KCL_43_2R, FORM_KCL_3R) == -1, &
           'kcl-54-2r Butcher: 10; a 3R pair has no 2R form and the reverse')
call check(all([registers_needed(SCHEME_PKD_53_3S, FORM_KETCHESON_3S), registers_needed(SCHEME_PKD_94_3S, &
                FORM_KETCHESON_3S), registers_needed(SCHEME_PKD_105_3S, FORM_KETCHESON_3S)] == 3) .and. &
           all([registers_needed(SCHEME_KETCHESON_43_3S, FORM_KETCHESON_3S), registers_needed(SCHEME_RDPK_32_3S, &
                FORM_KETCHESON_3S), registers_needed(SCHEME_RDPK_43_3S, FORM_KETCHESON_3S), &
                registers_needed(SCHEME_RDPK_54_3S, FORM_KETCHESON_3S)] == 4), &
           '3S*: 3 registers (S2, the residual, S3 = u^n), 4 for a pair (its error accumulator)')
call check(registers_needed(SCHEME_PKD_105_3S, FORM_BUTCHER) == 11 .and. registers_needed(SCHEME_RK4, &
           FORM_KETCHESON_3S) == -1, 'pkd-105-3s Butcher: 11; rk4 has no 3S* form')
call check(registers_needed(SCHEME_SSPRK_163, FORM_BUTCHER) == 17 .and. registers_needed(SCHEME_SSP_63, &
           FORM_SHU_OSHER_2R) == -1, 'ssprk-163 Butcher: 17; ssp-63: no two-register form')
do s=1, size(SPLITTING_SCHEMES)
   call check(registers_needed(SPLITTING_SCHEMES(s), FORM_SPLITTING) == 1, trim(SPLITTING_SCHEMES(s))//': 1 buffer')
enddo
call check(registers_needed(SCHEME_SSP_54, FORM_SHU_OSHER_2R) == -1, 'ssp-54 has no two-register form: -1')
call check(registers_needed(SCHEME_RK4, FORM_WILLIAMSON_2N) == -1, 'rk4 has no 2N form in the catalogue: -1')
call check(registers_needed(SCHEME_YOSHIDA_4, FORM_BUTCHER) == -1, 'a splitting has no Butcher form: -1')
call check(registers_needed('no-such-scheme', FORM_BUTCHER) == -1, 'unknown scheme: -1')
call check(registers_needed(SCHEME_SSP_54, 'no-such-form') == -1, 'unknown form: -1')
! every listed name is shorter than the lists' length (a name of that length may be a truncated one), and its storage
! lookup finds it: the lists of the library are not truncating any name (SCHEME_NAME_LEN)
do s=1, size(RK_SCHEMES)
   call check(len_trim(RK_SCHEMES(s)) < SCHEME_NAME_LEN .and. registers_needed(trim(RK_SCHEMES(s)), FORM_BUTCHER) > 0, &
              trim(RK_SCHEMES(s))//': the name fits and is found')
enddo
do s=1, size(SPLITTING_SCHEMES)
   call check(len_trim(SPLITTING_SCHEMES(s)) < SCHEME_NAME_LEN, trim(SPLITTING_SCHEMES(s))//': the name fits')
enddo
do s=1, size(LEAPFROG_SCHEMES)
   call check(len_trim(LEAPFROG_SCHEMES(s)) < SCHEME_NAME_LEN .and. &
              registers_needed(trim(LEAPFROG_SCHEMES(s)), FORM_LEAPFROG) > 0, &
              trim(LEAPFROG_SCHEMES(s))//': the name fits and is found')
enddo
call check(registers_needed('lsrk-54-and-more', FORM_WILLIAMSON_2N) == -1, &
           'a 16-character name that extends a known one is not found (no truncation in the lookup)')

if (failures > 0) error stop 'selah_test_storage: failed'
print '(A)', 'selah_test_storage: ok'
endprogram selah_test_storage
