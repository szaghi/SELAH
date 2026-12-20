!< SELAH regression C4: the values themselves, pinned in a golden file written once and never edited.
program selah_test_golden
!< SELAH regression C4: the values themselves, pinned in a golden file written once and never edited.
!<
!< The verification cases assert orders, properties and bounds; a change of a few ulp, or an error growing inside its
!< bound, passes them. This test pins the values: every Runge–Kutta scheme in every storage form it has (3 steps of a
!< linear system), every splitting (3 steps of a partitioned linear system), and every kernel (box, both layouts,
!< masked and unmasked; flat), on inputs exact in binary (dyadic values and coefficients: no libm, no random numbers),
!< so that the inputs are the same bits on every compiler and option. The linear system's operator is GIDEON's centred
!< second derivative plus a reaction term, 0.25 d2u/dx2 + 0.125 u (issue #2: the space operators come from GIDEON).
!< v2 (2026-11-19): that operator rounds 12 of the 1312 values 1 ulp away from v1's (the operator written by hand).
!< v3 (2026-12-01, issue #8): v2's 41 cases unchanged, first and in v2's order, then the code of v0.3.0 on the same
!< kind of inputs: the leapfrog form (the start-up, then filtered and unfiltered steps, and the history), the exact decay
!< through the stepper (`decay=`, every Runge–Kutta scheme), the stage currents (`lookahead` of a companion,
!< `stage_current` of its field, every Runge–Kutta scheme), each pusher in both layouts, and the kernels added by v0.3.0
!< (leapfrog, stage current, the exponential stage and step of selah_kernels_exp, the masked_q fill). v2's files are
!< kept and never edited; nothing reads them.
!<
!< Usage: selah_test_golden            compare with the golden file of the build's precision
!<        selah_test_golden write FILE write a new golden file (refuses to overwrite an existing one)
!< v5 (2026-12-03, #10 phases 2 and 3): v4's 160 lines unchanged and first, then the multistep schemes through
!< FORM_MULTISTEP on the same linear system: ab-1 .. ab-16, the eight SSP linear multistep schemes and the three
!< multistep-multistage ones, each with its built-in start-up (ab-12 .. ab-16, which have none, from a history written
!< by the test: every residual level R(y0)), the start-up then 3 steps of the scheme; and the five variable-step SSP
!< schemes again on a step alternating dt and 3/2 dt. dt is dyadic and inside the scheme's stability on the system's
!< eigenvalues (0.125 .. -0.875): the largest power of 2 at most half the real-axis bound over 0.875, and at most 1/16
!< (1/16 for a real-axis bound of 0). At 1/16 for all, ab-7 and up grew exponentially and nvfortran's ab-12 .. ab-16
!< differed from gfortran's by up to 4e-7 relative: the pin of a growing run is the pin of its rounding.
!<
!< v6 (2026-12-03, #10 phase 4): v5's 192 lines unchanged and first, then the implicit multistep schemes by fixed-point
!< stages with their default iterations: am-0 .. am-15, abm-1 .. abm-16, bdf-1 .. bdf-6, as v5's (the start-up, or the
!< history written: am-12 .. am-15 and abm-12 .. abm-16 have no starter; dt inside the bounds of the iterated step).
!<
!< v7 (2026-12-04, #11 phase 2): v6's 230 lines unchanged and first, then the explicit Runge-Kutta tableaux of #11 (the
!< RK_SCHEMES after v4's 18), 3 steps of the linear system in every form each has (ssp-43 also in the two-register
!< form, its error accumulator not in the result).
!<
!< v8 (2026-12-04, #11 phase 5): v7's 276 lines unchanged and first, then the Nordsieck form (nordsieck_stepper):
!< Adams of orders 1 to 12 and BDF of orders 1 to 5 on the same linear system, each started at its order from the
!< exact Taylor columns (z_j = h^j L^j y0 / j!), then 4 steps of the scripted sequence 1/16, 3/32, 1/16, 1/32 (the
!< columns rescaled between steps), the implicit stage by the default fixed-point stages.
!<
!< v9 (2026-12-04, #11 phase 6): v8's 293 lines unchanged and first, then the second-order systems on q'' = L q (the
!< same operator): each Runge-Kutta-Nystrom scheme of NYSTROM_SCHEMES, 3 steps of 1/16 from q0 and p0 = q0 / 2 (both
!< dyadic), its q and its p; each stormer-k and cowell-k, k = 1 .. 16, 4 steps of 1/16 from the history
!< y_{-1} = q0, f_{-j} = L q0, the implicit stage by the default fixed-point stages.
!<
!< v10 (2026-12-04, #6 2.4): v9's 331 lines unchanged and first, then the commutator-free Magnus schemes
!< (magnus_stepper): each scheme of MAGNUS_SCHEMES with the dense action on 16 cells of a 2 x 2 block, A_k = [[-1/8,
!< 1/4 + i/64 + c_k/8], [-1/4, 1/16]] at node k in cell i (dyadic but for the node times), 3 steps of 1/16 from
!< (y_1, y_2) = dyadic; cf4-2 and cf8-11 with the Krylov action on y' = (1 + t/2) L y (L the linear system's operator),
!< 3 steps of 1/16 (the sums of one box: nothing to reduce).
!<
!< v11 (2026-12-05, #13 2.4): v10's 340 lines unchanged and first, then the diagonally implicit Runge-Kutta schemes
!< (DIRK_SCHEMES), two cases each: 3 steps of 1/16 of the linear system with the default fixed-point stages ('dirk
!< <name> fixed-point'), and 3 steps of 1/16 of y' = -4 y per cell from dyadic values with the caller's exact solve of
!< every implicit stage, U = E / (1 + dt a_ii 4), the stage's derivative recovered by the stepper ('dirk <name> solve').
!<
!< v12 (2026-12-06, #13 3.4): v11's 378 lines unchanged and first, then the IMEX (additive) pairs (IMEX_SCHEMES), two
!< cases each, 3 steps of 1/16 of y' = L y - 4 y, L the linear system's operator taken explicitly and -4 y implicitly:
!< with the default fixed-point stages ('imex <name> fixed-point'), and with the caller's exact solve of every implicit
!< stage, U = E / (1 + 4 dt a_ii), then L U ('imex <name> solve').
!<
!< v13 (2026-12-06, #13 4.3): v12's 410 lines unchanged and first, then the schemes added after v12: the DIRKs after
!< DIRK_SCHEMES' first 19 (Kennedy and Carpenter's 2019 ESDIRKs) as v11's two cases, the IMEX pairs after
!< IMEX_SCHEMES' first 16 (the low-storage pairs of 4.1, Kennedy and Carpenter's 2019 pairs) as v12's two cases, and
!< every pair of depth 2 or 3 (imex_low_storage_depth) once more in FORM_IMEX_LOW_STORAGE, the same two cases ('imex
!< <name> low-storage fixed-point', 'imex <name> low-storage solve').
!<
!< v14 (2026-12-10, #14 phase 2): v13's 474 lines unchanged and first, then the explicit schemes added after v13 in
!< every form each has (the KCL 2R+/3R+ and 3S* forms included), the DIRKs added after it (tr-bdf2, norsett-sdirk-34,
!< the sspirk families) as v11's two cases, and the Nystrom and Milne-Simpson schemes as v5's multistep cases.
!<
!< v15 (2026-12-11, #14 phase 3): v14's 633 lines unchanged and first, then the Runge-Kutta-Chebyshev schemes
!< (rkc1-<s>, rkc2-<s>, 2 <= s <= 16) as v2's rk case, in FORM_RKC and in the Butcher form.
!<
!< v16 (2026-12-11, #14 2.6): v15's 693 lines unchanged and first, then the IMEX multistep schemes (IMEX_LMM_SCHEMES)
!< as v12's two cases over 6 steps, the start-up's included ('imex <name> multistep solve', '... fixed-point').
!< v17 (2026-12-14, #16 G1): v16's 707 lines unchanged and first, then the downwind SSP schemes of #16 (RK_SCHEMES
!< after the first 103) as v14's explicit schemes, in every form each has (the Butcher form): a regression of their
!< tableaux, with the caller's residual on every stage (the golden problem has no upwinding to reverse).
!< v18 (2026-12-14, #18 1.3): v17's 710 lines unchanged and first, then the extrapolation and deferred-correction
!< schemes of #18 (RK_SCHEMES after the first 106) as v14's explicit schemes, in every form each has (the Butcher form).
!< v19 (2026-12-15, #17 G2): v18's 719 lines unchanged and first, then the fully implicit schemes of #17
!< (FIRK_SCHEMES) with SELAH's solve: y' = B_i y on 16 cells of 2 components, B_i = [[-1/8, 1/4 + i/64], [-1/4,
!< -1/16]] (dyadic), its block as the frozen Jacobian, 3 steps of 1/16, two windows per step (iterations=2, no
!< convergence test: the same work on every compiler), y ('firk <name> solve').
!< v20 (2026-12-16, #19 G2): v19's 728 lines unchanged and first, then the four-stage fully implicit schemes of #19
!< (gauss-4, radau-iia-4, lobatto-iiic-4: two complex blocks per cell) as v19's case ('firk <name> solve').
!< v21 (2026-12-19): a fresh write of today's code. v20's 728 cases first, in v20's order (the nine Magnus lines, which
!< v19 and v20 copied from v18, at today's values; the other 719 lines byte for byte v20's), then the per-cell Newton
!< kernels, which no case reached before (selah_golden_newton.INC, the fields through dev_alloc): one NEWTON_BLOCK
!< update of 2 cells for every block width 1 to 16, both layouts ('newton block w<n> <layout>', y: 2 n values, the
!< elimination pivoting), and one newton_firk_update of 2 cells for every width 1 to 16, both layouts, with gauss-2,
!< radau-iia-3 and radau-iia-4 (the kernels of 2, 3 and 4 stages; 'newton firk <scheme> w<n> <layout> <part>', Z: 2 s n
!< values, 32 a line), dyadic inputs.
!< The golden file is src/tests/golden/selah_golden_v21.txt (R8P) or selah_golden_r4_v21.txt (R4P), looked up from the
!< working directory, then from $SELAH_SRC. Tolerance: 1000 eps(R_P), relative to max(|value|, 1). A deliberate change
!< of results, or new cases, get a new file (v3, ...) and a new default path here; an existing file is never edited.
use, intrinsic :: iso_fortran_env, only : compiler_version, compiler_options
use selah
use selah_test_tools, only : check, failures
use selah_kernels_exp, only : stage_state_exp_box, step_update_exp_box
use gideon, only : gideon_fd_d2_c2
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
implicit none
integer(I4P), parameter   :: N=32
real(R_P),    parameter   :: TOL = 1000._R_P * epsilon(1._R_P)
character(*), parameter   :: GOLDEN_R8 = 'src/tests/golden/selah_golden_v21.txt'
character(*), parameter   :: GOLDEN_R4 = 'src/tests/golden/selah_golden_r4_v21.txt'
integer,      parameter   :: MAXREC=1000
integer,      parameter   :: RK_V13=63 !< The explicit Runge–Kutta schemes of v7 .. v13: RK_SCHEMES(1:63).
integer,      parameter   :: RK_V14=103 !< The explicit Runge–Kutta schemes up to v14: RK_SCHEMES(1:103).
integer,      parameter   :: RK_V17=106 !< The explicit Runge–Kutta schemes up to v17: RK_SCHEMES(1:106).
character(64)             :: labels(MAXREC) ! fixed capacity: growing a character array by concatenation lost every
real(R_P)                 :: values(N,MAXREC) ! element but the last with nvfortran 26.9
integer                   :: nrec = 0
character(512)            :: arg, path
integer                   :: nlines

call compute_all
if (command_argument_count() >= 2) then
   call get_command_argument(1, arg) ; call get_command_argument(2, path)
   if (trim(arg) /= 'write') error stop 'usage: selah_test_golden [write FILE]'
   call write_golden(trim(path))
else
   if (R_P == R8P) then
      call compare_golden(locate(GOLDEN_R8))
   else
      call compare_golden(locate(GOLDEN_R4))
   endif
endif
if (failures > 0) error stop 'selah_test_golden: failed'
print '(A)', 'selah_test_golden: ok'

contains
   subroutine record(label, v)
   !< Append one line of N values.
   character(*), intent(in) :: label
   real(R_P),    intent(in) :: v(:)

   if (nrec == MAXREC) error stop 'selah_test_golden: raise MAXREC'
   nrec = nrec + 1
   labels(nrec) = label
   values(:, nrec) = 0._R_P
   values(1:size(v), nrec) = v
   endsubroutine record

   pure function dyadic(i, seed) result(v)
   !< A value exact in binary, in [-1, 1]: (((i * 37 + seed * 11) mod 61) - 30) / 32.
   integer, intent(in) :: i, seed
   real(R_P)           :: v
   v = real(modulo(i * 37 + seed * 11, 61) - 30, R_P) / 32._R_P
   endfunction dyadic

   subroutine compute_all
   !< Every scheme in every form, every splitting, every kernel (v2's cases, in v2's order); then v3's; then v4's.
   character(FORM_NAME_LEN), parameter :: FORMS(4) = [character(FORM_NAME_LEN) :: FORM_BUTCHER, FORM_SHU_OSHER_2R, &
                                                      FORM_WILLIAMSON_2N, FORM_KETCHESON_2R]
   character(FORM_NAME_LEN), parameter :: FORMS_V14(7) = [character(FORM_NAME_LEN) :: FORM_BUTCHER, FORM_SHU_OSHER_2R, &
                                                          FORM_WILLIAMSON_2N, FORM_KETCHESON_2R, FORM_KCL_2R, &
                                                          FORM_KCL_3R, FORM_KETCHESON_3S]
   ! v2's and v3's Runge-Kutta schemes, in their order: their cases keep their place in the file
   character(SCHEME_NAME_LEN), parameter :: GOLDEN_RK(8) = [character(SCHEME_NAME_LEN) :: SCHEME_EULER, SCHEME_SSP_22, &
                                                            SCHEME_SSP_33, SCHEME_SSP_54, SCHEME_SSP_104, SCHEME_RK4, &
                                                            SCHEME_LSRK_33, SCHEME_LSRK_54]
   character(FORM_NAME_LEN), parameter :: FORMS_V4(5) = [character(FORM_NAME_LEN) :: FORM_BUTCHER, &
                                                         FORM_SHU_OSHER_2R, FORM_WILLIAMSON_2N, FORM_KETCHESON_2R, &
                                                         FORM_LINEAR_SSP_2R]
   character(SCHEME_NAME_LEN), parameter :: V4_RK(12) = [character(SCHEME_NAME_LEN) :: SCHEME_LSRK_64, SCHEME_LSRK_74, &
                                                         SCHEME_LSRK_124, SCHEME_LSRK_134, SCHEME_LSRK_144, &
                                                         SCHEME_HEUN_EULER_21, SCHEME_CASH_KARP_54, SCHEME_DOPRI_54, &
                                                         SCHEME_CALVO_65, SCHEME_FEAGIN_108, 'lssp-5', 'lssp-13-1']
   integer :: s, f
   character(SCHEME_NAME_LEN) :: nm !< A scheme name built at run time.
   do s=1, size(GOLDEN_RK)
      do f=1, size(FORMS)
         if (registers_needed(trim(GOLDEN_RK(s)), trim(FORMS(f))) < 0) cycle
         call record('rk '//trim(GOLDEN_RK(s))//' '//trim(FORMS(f)), rk_run(trim(GOLDEN_RK(s)), trim(FORMS(f))))
      enddo
   enddo
   do s=1, size(SPLITTING_SCHEMES)
      call record('split '//trim(SPLITTING_SCHEMES(s)), split_run(trim(SPLITTING_SCHEMES(s))))
   enddo
   call kernels
   ! v3: the code of v0.3.0
   do s=1, size(LEAPFROG_SCHEMES)
      call leapfrog_run(trim(LEAPFROG_SCHEMES(s)))
   enddo
   do s=1, size(GOLDEN_RK)
      call record('decay '//trim(GOLDEN_RK(s)), decay_run(trim(GOLDEN_RK(s))))
   enddo
   do s=1, size(GOLDEN_RK)
      call current_run(trim(GOLDEN_RK(s)))
   enddo
   do s=1, 4
      call push_run(int(s, I4P), LAYOUT_V_FIRST)
      call push_run(int(s, I4P), LAYOUT_V_LAST)
   enddo
   call kernels_v3
   ! v4: the Runge-Kutta schemes ported from FOODIE (#10, phase 1), every form each has (the linear-SSP family by two
   ! members), then the exact decay and the stage currents of the schemes whose J_k stay well inside the 1000 eps the
   ! file is compared to: each J_k is divided by a(k+1,k), and between gfortran and nvfortran (#10, G1) the sums of the
   ! J_k differed by 822, 266 and 72 eps for lsrk-144, -134, -124, beyond 1000 eps for feagin-108 in R4P and for
   ! lssp-13-1 (theta = 1/2: 2^s), against at most 33 eps for the four kept
   do s=1, size(V4_RK)
      do f=1, size(FORMS_V4)
         if (registers_needed(trim(V4_RK(s)), trim(FORMS_V4(f))) < 0) cycle
         call record('rk '//trim(V4_RK(s))//' '//trim(FORMS_V4(f)), rk_run(trim(V4_RK(s)), trim(FORMS_V4(f))))
      enddo
   enddo
   do s=1, size(V4_RK)
      call record('decay '//trim(V4_RK(s)), decay_run(trim(V4_RK(s))))
   enddo
   do s=1, size(V4_RK)
      if (any(trim(V4_RK(s)) == [character(SCHEME_NAME_LEN) :: SCHEME_LSRK_64, SCHEME_LSRK_74, SCHEME_HEUN_EULER_21, &
                                 SCHEME_CASH_KARP_54])) call current_run(trim(V4_RK(s)))
   enddo
   ! v5: the multistep schemes (#10, phases 2 and 3)
   do s=1, AB_MAX_STEPS
      call record('multistep '//ab_name(int(s, I4P)), multistep_run(ab_name(int(s, I4P)), .false.))
   enddo
   do s=1, size(LMM_SSP_SCHEMES)
      call record('multistep '//trim(LMM_SSP_SCHEMES(s)), multistep_run(trim(LMM_SSP_SCHEMES(s)), .false.))
   enddo
   do s=1, size(LMM_SSP_SCHEMES)
      if (index(LMM_SSP_SCHEMES(s), '-vss-') == 0) cycle
      call record('multistep '//trim(LMM_SSP_SCHEMES(s))//' varying step', &
                  multistep_run(trim(LMM_SSP_SCHEMES(s)), .true.))
   enddo
   do s=1, size(MSRK_SSP_SCHEMES)
      call record('multistep '//trim(MSRK_SSP_SCHEMES(s)), multistep_run(trim(MSRK_SSP_SCHEMES(s)), .false.))
   enddo
   ! v6: the implicit multistep schemes (#10, phase 4), by fixed-point stages with their default iterations
   do s=0, AM_MAX_STEPS
      call record('multistep '//am_name(int(s, I4P)), multistep_run(am_name(int(s, I4P)), .false.))
   enddo
   do s=1, ABM_MAX_STEPS
      call record('multistep '//abm_name(int(s, I4P)), multistep_run(abm_name(int(s, I4P)), .false.))
   enddo
   do s=1, BDF_MAX_STEPS
      call record('multistep '//bdf_name(int(s, I4P)), multistep_run(bdf_name(int(s, I4P)), .false.))
   enddo
   ! v7: the explicit Runge-Kutta tableaux of #11 (phase 2), the RK_SCHEMES after the 18 of v4, in every form each has
   do s=19, RK_V13 ! RK_SCHEMES' first 63, those of v7 .. v13 (#14 appends its schemes in v14's block, at the end)
      do f=1, size(FORMS)
         if (registers_needed(trim(RK_SCHEMES(s)), trim(FORMS(f))) < 0) cycle
         call record('rk '//trim(RK_SCHEMES(s))//' '//trim(FORMS(f)), rk_run(trim(RK_SCHEMES(s)), trim(FORMS(f))))
      enddo
   enddo
   ! v8: the Nordsieck form (#11, phase 5), Adams 1 .. 12 and BDF 1 .. 5 on a scripted step sequence
   do s=1, NORDSIECK_ADAMS_MAX_ORDER
      call record('nordsieck adams '//trim(str(s)), nordsieck_run(NORDSIECK_ADAMS, int(s, I4P)))
   enddo
   do s=1, NORDSIECK_BDF_MAX_ORDER
      call record('nordsieck bdf '//trim(str(s)), nordsieck_run(NORDSIECK_BDF, int(s, I4P)))
   enddo
   ! v9: second-order systems (#11, phase 6)
   do s=1, size(NYSTROM_SCHEMES)
      call nystrom_run(trim(NYSTROM_SCHEMES(s)))
   enddo
   do s=1, STORMER_MAX_STEPS
      call record('stormer stormer-'//trim(str(s)), stormer_run('stormer-'//trim(str(s))))
   enddo
   do s=1, STORMER_MAX_STEPS
      call record('stormer cowell-'//trim(str(s)), stormer_run('cowell-'//trim(str(s))))
   enddo
   ! v10: the commutator-free Magnus schemes (#6)
   do s=1, size(MAGNUS_SCHEMES)
      call record('magnus '//trim(MAGNUS_SCHEMES(s))//' dense', magnus_dense_run(trim(MAGNUS_SCHEMES(s))))
   enddo
   call record('magnus cf4-2 krylov', magnus_krylov_run('cf4-2'))
   call record('magnus cf8-11 krylov', magnus_krylov_run('cf8-11'))
   ! v11: the diagonally implicit Runge-Kutta schemes of #13's phase 2, DIRK_SCHEMES' first 19 (those added after them are
   ! not in v11: a file is never edited)
   do s=1, 19
      call record('dirk '//trim(DIRK_SCHEMES(s))//' fixed-point', rk_run(trim(DIRK_SCHEMES(s)), FORM_BUTCHER))
      call record('dirk '//trim(DIRK_SCHEMES(s))//' solve', dirk_solve_run(trim(DIRK_SCHEMES(s))))
   enddo
   ! v12: the IMEX (additive) pairs of #13's phase 3, IMEX_SCHEMES' first 16 (the low-storage pairs of 4.1, added after
   ! them, are not in v12: a file is never edited)
   do s=1, 16
      call record('imex '//trim(IMEX_SCHEMES(s))//' fixed-point', imex_run(trim(IMEX_SCHEMES(s)), .false.))
      call record('imex '//trim(IMEX_SCHEMES(s))//' solve', imex_run(trim(IMEX_SCHEMES(s)), .true.))
   enddo
   ! v13: the schemes added after v12 (#13's 4.1, Kennedy and Carpenter's 2019 pairs and ESDIRKs), then every pair of
   ! depth 2 or 3 in the low-storage form (the loops fixed to v13's schemes: a file is never edited)
   do s=20, 21
      call record('dirk '//trim(DIRK_SCHEMES(s))//' fixed-point', rk_run(trim(DIRK_SCHEMES(s)), FORM_BUTCHER))
      call record('dirk '//trim(DIRK_SCHEMES(s))//' solve', dirk_solve_run(trim(DIRK_SCHEMES(s))))
   enddo
   do s=17, 27
      call record('imex '//trim(IMEX_SCHEMES(s))//' fixed-point', imex_run(trim(IMEX_SCHEMES(s)), .false.))
      call record('imex '//trim(IMEX_SCHEMES(s))//' solve', imex_run(trim(IMEX_SCHEMES(s)), .true.))
   enddo
   do s=1, 27
      if (registers_needed(trim(IMEX_SCHEMES(s)), FORM_IMEX_LOW_STORAGE) < 0) cycle
      call record('imex '//trim(IMEX_SCHEMES(s))//' low-storage fixed-point', &
                  imex_run(trim(IMEX_SCHEMES(s)), .false., FORM_IMEX_LOW_STORAGE))
      call record('imex '//trim(IMEX_SCHEMES(s))//' low-storage solve', &
                  imex_run(trim(IMEX_SCHEMES(s)), .true., FORM_IMEX_LOW_STORAGE))
   enddo
   ! v14: the schemes of #14's phase 2 after v13's (a file is never edited): the explicit ones after RK_SCHEMES' first
   ! 63 in every form each has (the KCL and 3S* forms included), the DIRKs after DIRK_SCHEMES' first 21, then the
   ! Nystrom and the Milne-Simpson schemes as v5's and v6's multistep cases
   do s=RK_V13+1, RK_V14 ! the schemes after v14's (#16) join v17
      do f=1, size(FORMS_V14)
         if (registers_needed(trim(RK_SCHEMES(s)), trim(FORMS_V14(f))) < 0) cycle
         call record('rk '//trim(RK_SCHEMES(s))//' '//trim(FORMS_V14(f)), rk_run(trim(RK_SCHEMES(s)), trim(FORMS_V14(f))))
      enddo
   enddo
   do s=22, size(DIRK_SCHEMES)
      call record('dirk '//trim(DIRK_SCHEMES(s))//' fixed-point', rk_run(trim(DIRK_SCHEMES(s)), FORM_BUTCHER))
      call record('dirk '//trim(DIRK_SCHEMES(s))//' solve', dirk_solve_run(trim(DIRK_SCHEMES(s))))
   enddo
   do s=3, NYSTROM_MAX_STEPS
      call record('multistep '//nystrom_name(int(s, I4P)), multistep_run(nystrom_name(int(s, I4P)), .false.))
   enddo
   do s=2, MILNE_SIMPSON_MAX_STEPS
      if (s == 3) cycle
      call record('multistep '//milne_simpson_name(int(s, I4P)), multistep_run(milne_simpson_name(int(s, I4P)), .false.))
   enddo
   ! v15: the Runge-Kutta-Chebyshev schemes of #14's phase 3, in their form and in the Butcher form
   do f=1, 2
      do s=2, RKC_MAX_STAGES ! the name in a variable first: nvfortran 26.9 garbles rkc_name's result in an expression
         nm = rkc_name(int(f, I4P), int(s, I4P))
         call record('rk '//trim(nm)//' '//FORM_RKC, rk_run(trim(nm), FORM_RKC))
         call record('rk '//trim(nm)//' '//FORM_BUTCHER, rk_run(trim(nm), FORM_BUTCHER))
      enddo
   enddo
   ! v16: the IMEX multistep schemes of #14 2.6, by the caller's solve and by the fixed-point stages
   do s=1, size(IMEX_LMM_SCHEMES)
      call record('imex '//trim(IMEX_LMM_SCHEMES(s))//' multistep solve', imex_lmm_run(trim(IMEX_LMM_SCHEMES(s)), .true.))
      call record('imex '//trim(IMEX_LMM_SCHEMES(s))//' multistep fixed-point', &
                  imex_lmm_run(trim(IMEX_LMM_SCHEMES(s)), .false.))
   enddo
   ! v17: the downwind SSP schemes of #16, after RK_SCHEMES' first 103, in every form each has
   do s=RK_V14+1, RK_V17 ! the schemes after v17's (#18) join v18
      do f=1, size(FORMS_V14)
         if (registers_needed(trim(RK_SCHEMES(s)), trim(FORMS_V14(f))) < 0) cycle
         call record('rk '//trim(RK_SCHEMES(s))//' '//trim(FORMS_V14(f)), rk_run(trim(RK_SCHEMES(s)), trim(FORMS_V14(f))))
      enddo
   enddo
   ! v18: the extrapolation and deferred-correction schemes of #18, after RK_SCHEMES' first 106, in every form each has
   do s=RK_V17+1, size(RK_SCHEMES)
      do f=1, size(FORMS_V14)
         if (registers_needed(trim(RK_SCHEMES(s)), trim(FORMS_V14(f))) < 0) cycle
         call record('rk '//trim(RK_SCHEMES(s))//' '//trim(FORMS_V14(f)), rk_run(trim(RK_SCHEMES(s)), trim(FORMS_V14(f))))
      enddo
   enddo
   ! v19: the fully implicit schemes of #17 with SELAH's transformed solve
   do s=1, size(FIRK_SCHEMES)
      if (registers_needed(trim(FIRK_SCHEMES(s)), FORM_FULLY_IMPLICIT) > 9_I4P) cycle ! v19's: up to three stages
      call record('firk '//trim(FIRK_SCHEMES(s))//' solve', firk_solve_run(trim(FIRK_SCHEMES(s))))
   enddo
   ! v20: the four-stage schemes of #19 (12 registers), after v19's lines
   do s=1, size(FIRK_SCHEMES)
      if (registers_needed(trim(FIRK_SCHEMES(s)), FORM_FULLY_IMPLICIT) <= 9_I4P) cycle
      call record('firk '//trim(FIRK_SCHEMES(s))//' solve', firk_solve_run(trim(FIRK_SCHEMES(s))))
   enddo
   ! v21: the per-cell Newton kernels, every block width, after v20's lines
   call newton_v21
   endsubroutine compute_all

#include "selah_golden_newton.INC"


   function imex_lmm_run(name, solve) result(v)
   !< 6 steps of imex_run's y' = L y - 4 y, dt = 1/16, by an IMEX multistep scheme (FORM_MULTISTEP), its start-up
   !< steps the built-in IMEX pair's: with solve, each implicit stage solved exactly by the caller, U = E / (1 + 4 dt
   !< gamma), wherever a stage has gamma > 0 and wants no implicit residual; else the default fixed-point stages.
   character(*), intent(in)       :: name
   logical,      intent(in)       :: solve
   real(R_P)                      :: v(N)
   real(R_P), allocatable, target :: y(:,:,:,:,:)
   real(R_P), pointer             :: u(:,:,:,:,:), r(:,:,:,:,:), ri(:,:,:,:,:), e(:,:,:,:,:)
   type(stepper)                  :: st
   type(box)                      :: bx
   integer(I4P)                   :: step, k

   allocate(y(1:1, 0:N+1, 0:2, 0:2, 1:1)) ; y = 0._R_P
   y(1,1:N,1,1,1) = [(dyadic(int(k), 3), k=1, N)]
   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, N, 1_I4P, 1_I4P, 1_I4P, 1_I4P)
   if (solve) then
      call st%initialize(name, FORM_MULTISTEP, lb=lbound(y), ub=ubound(y), iterations=0_I4P)
   else
      call st%initialize(name, FORM_MULTISTEP, lb=lbound(y), ub=ubound(y))
   endif
   do step=1, 6
      call st%begin_step(bx, y)
      do k=1, st%stages()
         call st%begin_stage(k, bx, 0.0625_R_P, y)
         if (st%stage_state_is_q(k)) then ; u => y ; else ; u => st%stage_state() ; endif
         r => st%rhs_register() ; ri => st%rhs_implicit_register()
         if (st%stage_needs_residual(k)) then
            if (associated(ri)) ri(1,1:N,1,1,1) = -4._R_P * u(1,1:N,1,1,1)
         elseif (solve .and. st%stage_gamma(k) > 0._R_P) then
            e => st%explicit_part()
            u(1,1:N,1,1,1) = e(1,1:N,1,1,1) / (1._R_P + 4._R_P * 0.0625_R_P * st%stage_gamma(k))
         endif
         if (st%stage_needs_explicit_residual(k)) call linear_residual(u, r)
         call st%end_stage(k, bx, 0.0625_R_P, y)
      enddo
      call st%finish_step(bx, 0.0625_R_P, y)
   enddo
   v = y(1,1:N,1,1,1)
   call st%destroy
   endfunction imex_lmm_run

   function imex_run(name, solve, form) result(v)
   !< 3 steps of y' = L y - 4 y, dt = 1/16, L the linear system's operator (explicit, rhs_register) and -4 y implicit
   !< (rhs_implicit_register): with solve, each implicit stage solved exactly by the caller, U = E / (1 + 4 dt a_ii), no
   !< implicit residual written; else the default fixed-point stages. In the Butcher form, or the form given (v13).
   character(*), intent(in)           :: name
   logical,      intent(in)           :: solve
   character(*), intent(in), optional :: form
   real(R_P)                      :: v(N)
   real(R_P), allocatable, target :: y(:,:,:,:,:)
   real(R_P), pointer             :: u(:,:,:,:,:), r(:,:,:,:,:), ri(:,:,:,:,:), e(:,:,:,:,:)
   type(stepper)                  :: st
   type(box)                      :: bx
   integer(I4P)                   :: step, k
   character(FORM_NAME_LEN)       :: fm

   allocate(y(1:1, 0:N+1, 0:2, 0:2, 1:1)) ; y = 0._R_P
   y(1,1:N,1,1,1) = [(dyadic(int(k), 3), k=1, N)]
   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, N, 1_I4P, 1_I4P, 1_I4P, 1_I4P)
   fm = FORM_BUTCHER ; if (present(form)) fm = form
   if (solve) then
      call st%initialize(name, trim(fm), lb=lbound(y), ub=ubound(y), iterations=0_I4P)
   else
      call st%initialize(name, trim(fm), lb=lbound(y), ub=ubound(y))
   endif
   do step=1, 3
      call st%begin_step(bx, y)
      do k=1, st%stages()
         call st%begin_stage(k, bx, 0.0625_R_P, y)
         if (st%stage_state_is_q(k)) then ; u => y ; else ; u => st%stage_state() ; endif
         r => st%rhs_register() ; ri => st%rhs_implicit_register()
         if (st%stage_needs_residual(k)) then
            ri(1,1:N,1,1,1) = -4._R_P * u(1,1:N,1,1,1)
         elseif (solve) then
            e => st%explicit_part()
            u(1,1:N,1,1,1) = e(1,1:N,1,1,1) / (1._R_P + 4._R_P * 0.0625_R_P * st%stage_gamma(k))
         endif
         if (st%stage_needs_explicit_residual(k)) call linear_residual(u, r)
         call st%end_stage(k, bx, 0.0625_R_P, y)
      enddo
      call st%finish_step(bx, 0.0625_R_P, y)
   enddo
   v = y(1,1:N,1,1,1)
   call st%destroy
   endfunction imex_run

   function dirk_solve_run(name) result(v)
   !< 3 steps of y' = -4 y per cell, dt = 1/16, y0 dyadic, each implicit stage solved exactly by the caller,
   !< U = E / (1 + 4 dt a_ii), no residual written (the stepper recovers the derivative).
   character(*), intent(in)       :: name
   real(R_P)                      :: v(N)
   real(R_P), allocatable, target :: y(:,:,:,:,:)
   real(R_P), pointer             :: u(:,:,:,:,:), r(:,:,:,:,:), e(:,:,:,:,:)
   type(stepper)                  :: st
   type(box)                      :: bx
   integer(I4P)                   :: step, k

   allocate(y(1:1, 0:N+1, 0:2, 0:2, 1:1)) ; y = 0._R_P
   y(1,1:N,1,1,1) = [(dyadic(int(k), 4), k=1, N)]
   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, N, 1_I4P, 1_I4P, 1_I4P, 1_I4P)
   call st%initialize(name, FORM_BUTCHER, lb=lbound(y), ub=ubound(y), iterations=0_I4P)
   do step=1, 3
      call st%begin_step(bx, y)
      do k=1, st%stages()
         call st%begin_stage(k, bx, 0.0625_R_P, y)
         if (st%stage_state_is_q(k)) then ; u => y ; else ; u => st%stage_state() ; endif
         r => st%rhs_register()
         if (st%stage_needs_residual(k)) then
            r(1,1:N,1,1,1) = -4._R_P * u(1,1:N,1,1,1)
         else
            e => st%explicit_part()
            u(1,1:N,1,1,1) = e(1,1:N,1,1,1) / (1._R_P + 4._R_P * 0.0625_R_P * st%stage_gamma(k))
         endif
         call st%end_stage(k, bx, 0.0625_R_P, y)
      enddo
      call st%finish_step(bx, 0.0625_R_P, y)
   enddo
   v = y(1,1:N,1,1,1)
   endfunction dirk_solve_run

   function firk_solve_run(name) result(v)
   !< y' = B_i y on 16 cells of 2 components, B_i = [[-1/8, 1/4 + i/64], [-1/4, -1/16]], 3 steps of 1/16 by SELAH's
   !< solve (iterations=2: two windows per step, B_i the frozen block): y (32 values).
   character(*), intent(in)       :: name
   real(R_P)                      :: v(N)
   real(R_P), allocatable, target :: y(:,:,:,:,:), jac(:,:,:,:,:,:)
   real(R_P), pointer             :: u(:,:,:,:,:), r(:,:,:,:,:)
   type(stepper)                  :: st
   type(box)                      :: bx
   real(R_P)                      :: dmax
   integer(I4P)                   :: step, it, k, i

   allocate(y(1:2, 1:N/2, 1:1, 1:1, 1:1), jac(1:2, 1:N/2, 1:1, 1:1, 1:1, 1:2))
   y(1,:,1,1,1) = [(dyadic(int(i), 8), i=1, N/2)] ; y(2,:,1,1,1) = [(dyadic(int(i), 9), i=1, N/2)]
   do i=1, N/2
      jac(1,i,1,1,1,1) = -0.125_R_P ; jac(1,i,1,1,1,2) = 0.25_R_P + real(i, R_P) / 64._R_P
      jac(2,i,1,1,1,1) = -0.25_R_P  ; jac(2,i,1,1,1,2) = -0.0625_R_P
   enddo
   bx = box_interior(LAYOUT_V_FIRST, 2_I4P, int(N/2, I4P), 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   call st%initialize(name, FORM_FULLY_IMPLICIT, lb=lbound(y), ub=ubound(y), iterations=2_I4P)
   do step=1, 3
      call st%begin_step(bx, y)
      do it=1, 2
         call st%begin_iteration(int(it, I4P), bx, y)
         do k=1, st%stages()
            u => st%stage_state(int(k, I4P)) ; r => st%rhs_register(int(k, I4P))
            r(1,:,1,1,1) = jac(1,:,1,1,1,1) * u(1,:,1,1,1) + jac(1,:,1,1,1,2) * u(2,:,1,1,1)
            r(2,:,1,1,1) = jac(2,:,1,1,1,1) * u(1,:,1,1,1) + jac(2,:,1,1,1,2) * u(2,:,1,1,1)
         enddo
         call st%solve_iteration(bx, 0.0625_R_P, jac, dmax)
         call st%end_iteration(int(it, I4P))
      enddo
      call st%finish_step(bx, 0.0625_R_P, y)
   enddo
   v(1:N/2) = y(1,:,1,1,1) ; v(N/2+1:N) = y(2,:,1,1,1)
   call st%destroy
   endfunction firk_solve_run

   function magnus_dense_run(name) result(v)
   !< 16 cells of a 2 x 2 block A_k = [[-1/8, 1/4 + i/64 + c_k/8], [-1/4, 1/16]], 3 steps of 1/16: y (32 values).
   character(*), intent(in)       :: name
   real(R_P)                      :: v(N)
   real(R_P), allocatable, target :: y(:,:,:,:,:)
   real(R_P), pointer             :: yp(:,:,:,:,:), blk(:,:,:,:,:,:)
   type(magnus_stepper)           :: mg
   type(box)                      :: bx
   integer(I4P)                   :: step, i
   integer(I4P)                   :: lb5(5), ub5(5)

   allocate(y(1:2, 1:N/2, 1:1, 1:1, 1:1))
   y(1,:,1,1,1) = [(dyadic(i, 5), i=1, N/2)] ; y(2,:,1,1,1) = [(dyadic(i, 6), i=1, N/2)]
   yp => y
   bx%lb = 1_I4P ; bx%lo = 1_I4P ; bx%hi = [2_I4P, int(N/2, I4P), 1_I4P, 1_I4P, 1_I4P]
   lb5 = lbound(y) ; ub5 = ubound(y) ! named arrays: LFortran's UBOUND to an explicit-shape dummy (lfortran#18495)
   call mg%initialize(name, lb5, ub5, MAGNUS_DENSE, ncomp=2_I4P)
   do step=1, 3
      call mg%begin_step(bx, 0.0625_R_P, yp)
      do while (mg%request() /= MAGNUS_DONE)
         blk => mg%block_register()
         do i=1, N/2
            blk(1,i,1,1,1,1) = -0.125_R_P ; blk(1,i,1,1,1,2) = 0.25_R_P + i / 64._R_P + mg%node_time(mg%node()) / 8._R_P
            blk(2,i,1,1,1,1) = -0.25_R_P  ; blk(2,i,1,1,1,2) = 0.0625_R_P
         enddo
         call mg%advance(bx)
      enddo
   enddo
   v(1:N/2) = y(1,:,1,1,1) ; v(N/2+1:N) = y(2,:,1,1,1)
   call mg%destroy
   endfunction magnus_dense_run

   function magnus_krylov_run(name) result(v)
   !< y' = (1 + t/2) L y by the Krylov action, 3 steps of 1/16 from y0 = dyadic: y.
   character(*), intent(in)       :: name
   real(R_P)                      :: v(N)
   real(R_P), allocatable, target :: y(:,:,:,:,:)
   real(R_P), pointer             :: yp(:,:,:,:,:), x(:,:,:,:,:), w(:,:,:,:,:)
   type(magnus_stepper)           :: mg
   type(box)                      :: bx
   real(R_P)                      :: t, c
   integer(I4P)                   :: step, i, k
   integer(I4P)                   :: lb5(5), ub5(5)

   allocate(y(1:1, 0:N+1, 0:2, 0:2, 1:1)) ; y = 0._R_P
   y(1,1:N,1,1,1) = [(dyadic(i, 7), i=1, N)]
   yp => y
   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, N, 1_I4P, 1_I4P, 1_I4P, 1_I4P)
   lb5 = lbound(y) ; ub5 = ubound(y) ! named arrays: LFortran's UBOUND to an explicit-shape dummy (lfortran#18495)
   call mg%initialize(name, lb5, ub5, MAGNUS_KRYLOV)
   do step=1, 3
      t = (step - 1) * 0.0625_R_P
      call mg%begin_step(bx, 0.0625_R_P, yp)
      do while (mg%request() /= MAGNUS_DONE)
         if (mg%request() == MAGNUS_APPLY) then
            c = 0._R_P
            do k=1, mg%nodes()
               c = c + mg%weight(mg%exponential(), k) * (1._R_P + 0.5_R_P * (t + mg%node_time(k) * 0.0625_R_P))
            enddo
            x => mg%apply_in() ; w => mg%apply_out()
            call linear_residual(x, w)
            w(1,1:N,1,1,1) = c * w(1,1:N,1,1,1)
         endif
         call mg%advance(bx)
      enddo
   enddo
   v = y(1,1:N,1,1,1)
   call mg%destroy
   endfunction magnus_krylov_run

   subroutine nystrom_run(name)
   !< q'' = L q by the RKN scheme name, 3 steps of 1/16 from q0 and p0 = q0 / 2: records q and p.
   character(*), intent(in)       :: name
   real(R_P), allocatable, target :: q(:,:,:,:,:), p(:,:,:,:,:)
   real(R_P), pointer             :: u(:,:,:,:,:), r(:,:,:,:,:)
   type(nystrom_stepper)          :: ns
   type(box)                      :: bx
   integer(I4P)                   :: step, k, i
   integer(I4P)                   :: lb5(5), ub5(5)

   allocate(q(1:1, 0:N+1, 0:2, 0:2, 1:1), p(1:1, 0:N+1, 0:2, 0:2, 1:1)) ; q = 0._R_P ; p = 0._R_P
   q(1,1:N,1,1,1) = [(dyadic(i, 3), i=1, N)] ; p = 0.5_R_P * q
   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, N, 1_I4P, 1_I4P, 1_I4P, 1_I4P)
   lb5 = lbound(q) ; ub5 = ubound(q) ! named arrays: LFortran's UBOUND to an explicit-shape dummy (lfortran#18495)
   call ns%initialize(name, lb=lb5, ub=ub5)
   do step=1, 3
      call ns%begin_step
      do k=1, ns%stages()
         call ns%begin_stage(k, bx, 0.0625_R_P, q, p)
         u => ns%stage_state() ; r => ns%rhs_register()
         call linear_residual(u, r)
         call ns%end_stage(k)
      enddo
      call ns%finish_step(bx, 0.0625_R_P, q, p)
   enddo
   call record('nystrom '//name//' q', q(1,1:N,1,1,1))
   call record('nystrom '//name//' p', p(1,1:N,1,1,1))
   call ns%destroy
   endsubroutine nystrom_run

   function stormer_run(name) result(v)
   !< q'' = L q by stormer-k or cowell-k, 4 steps of 1/16 from the history y_{-1} = q0, f_{-j} = L q0.
   character(*), intent(in)       :: name
   real(R_P)                      :: v(N)
   real(R_P), allocatable, target :: q(:,:,:,:,:), w(:,:,:,:,:)
   real(R_P), pointer             :: u(:,:,:,:,:), r(:,:,:,:,:), h(:,:,:,:,:)
   type(stormer_stepper)          :: ss
   type(box)                      :: bx
   integer(I4P)                   :: step, k, i, j
   integer(I4P)                   :: lb5(5), ub5(5)

   allocate(q(1:1, 0:N+1, 0:2, 0:2, 1:1), w(1:1, 0:N+1, 0:2, 0:2, 1:1)) ; q = 0._R_P ; w = 0._R_P
   q(1,1:N,1,1,1) = [(dyadic(i, 3), i=1, N)]
   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, N, 1_I4P, 1_I4P, 1_I4P, 1_I4P)
   lb5 = lbound(q) ; ub5 = ubound(q) ! named arrays: LFortran's UBOUND to an explicit-shape dummy (lfortran#18495)
   call ss%initialize(name, lb=lb5, ub=ub5)
   h => ss%history(0_I4P) ; h = q
   do j=1, ss%k - 1
      h => ss%history(j) ; w = q ; call linear_residual(w, h)
   enddo
   call ss%resume
   do step=1, 4
      call ss%begin_step
      do k=1, ss%stages()
         call ss%begin_stage(k, bx, 0.0625_R_P, q)
         if (ss%stage_state_is_q(k)) then ; u => q ; else ; u => ss%stage_state() ; endif
         r => ss%rhs_register()
         call linear_residual(u, r)
         call ss%end_stage(k)
      enddo
      call ss%finish_step(bx, 0.0625_R_P, q)
   enddo
   v = q(1,1:N,1,1,1)
   call ss%destroy
   endfunction stormer_run

   pure function str(i) result(c)
   !< An integer's digits.
   integer, intent(in) :: i
   character(8)        :: c

   write(c, '(I0)') i
   endfunction str

   function nordsieck_run(family, nq) result(v)
   !< y' = L y as rk_run, the Nordsieck form at order nq: z_j = h^j L^j y0 / j! at h = 1/16, then 4 steps of
   !< 1/16, 3/32, 1/16, 1/32 (set_step between them), the default stages (the fixed-point iteration).
   character(*), intent(in)       :: family
   integer(I4P), intent(in)       :: nq
   real(R_P)                      :: v(N)
   real(R_P), parameter           :: HS(4) = [0.0625_R_P, 0.09375_R_P, 0.0625_R_P, 0.03125_R_P]
   real(R_P), allocatable, target :: y(:,:,:,:,:), w(:,:,:,:,:), hf(:,:,:,:,:)
   real(R_P), pointer             :: u(:,:,:,:,:), r(:,:,:,:,:), z(:,:,:,:,:)
   type(nordsieck_stepper)        :: ns
   type(box)                      :: bx
   integer(I4P)                   :: step, k, i, j
   integer(I4P)                   :: lb5(5), ub5(5)

   allocate(y(1:1, 0:N+1, 0:2, 0:2, 1:1), w(1:1, 0:N+1, 0:2, 0:2, 1:1), hf(1:1, 0:N+1, 0:2, 0:2, 1:1))
   y = 0._R_P ; w = 0._R_P ; hf = 0._R_P
   y(1,1:N,1,1,1) = [(dyadic(i, 3), i=1, N)]
   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, N, 1_I4P, 1_I4P, 1_I4P, 1_I4P)
   lb5 = lbound(y) ; ub5 = ubound(y) ! named arrays: LFortran's UBOUND to an explicit-shape dummy (lfortran#18495)
   call ns%initialize(family, lb=lb5, ub=ub5, qmax=nq)
   w = y
   call linear_residual(w, hf)                       ! L y0
   hf = HS(1) * hf
   call ns%start(bx, HS(1), hf, order=nq)
   w = hf
   do j=2, nq                                        ! z_j = (h L)^j y0 / j! = h L z_{j-1} / j
      z => ns%column(j)
      call linear_residual(w, z)
      z = HS(1) * z / j
      w = z
   enddo
   do step=1, 4
      call ns%set_step(bx, HS(step))
      call ns%begin_step(bx, y)
      do k=1, ns%stages()
         call ns%begin_stage(k, bx)
         u => ns%stage_state() ; r => ns%rhs_register()
         call linear_residual(u, r)
         call ns%end_stage(k)
      enddo
      call ns%finish_step(bx, y)
   enddo
   v = y(1,1:N,1,1,1)
   call ns%destroy
   endfunction nordsieck_run

   function multistep_run(name, varying) result(v)
   !< y' = L y as rk_run, FORM_MULTISTEP: the start-up (or, without one, the history written: every residual level
   !< R(y0)), then 3 steps of the scheme; dt = 1/16, or alternating 1/16 and 3/32 (varying).
   character(*), intent(in)       :: name
   logical,      intent(in)       :: varying
   real(R_P)                      :: v(N)
   real(R_P), allocatable, target :: y(:,:,:,:,:)
   real(R_P), pointer             :: u(:,:,:,:,:), r(:,:,:,:,:), h(:,:,:,:,:)
   real(R_P)                      :: dt, dt0
   type(stepper)                  :: st
   type(box)                      :: bx
   integer(I4P)                   :: step, k, i, nsteps

   allocate(y(1:1, 0:N+1, 0:2, 0:2, 1:1)) ; y = 0._R_P
   y(1,1:N,1,1,1) = [(dyadic(i, 3), i=1, N)]
   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, N, 1_I4P, 1_I4P, 1_I4P, 1_I4P)
   call st%initialize(name, FORM_MULTISTEP, lb=lbound(y), ub=ubound(y))
   nsteps = st%history_levels() + 4_I4P ! at least the start-up's steps, then 3 or more of the scheme
   dt0 = 0.0625_R_P                     ! a stable dyadic step (see the module's doc)
   if (st%real_axis_bound() > 0._R_P) then
      do while (dt0 * 0.875_R_P > 0.5_R_P * st%real_axis_bound())
         dt0 = 0.5_R_P * dt0
      enddo
   endif
   if (len(multistep_starter(name)) == 0) then
      do k=1, st%history_levels()
         h => st%history(k)
         call linear_residual(y, h)
      enddo
      call st%resume_history(dt0)
   endif
   do step=1, nsteps
      dt = dt0
      if (varying .and. mod(step, 2_I4P) == 0_I4P) dt = 1.5_R_P * dt0
      call st%begin_step(bx, y)
      do k=1, st%stages()
         call st%begin_stage(k, bx, dt, y)
         if (st%stage_state_is_q(k)) then ; u => y ; else ; u => st%stage_state() ; endif
         r => st%rhs_register()
         call linear_residual(u, r)
         call st%end_stage(k, bx, dt, y)
      enddo
      call st%finish_step(bx, dt, y)
   enddo
   v = y(1,1:N,1,1,1)
   call st%destroy
   endfunction multistep_run


   subroutine linear_residual(u, r)
   !< r = 0.25 d2u/dx2 + 0.125 u on cells 1..N of u(1,:,1,1,1), the operator of rk_run (its periodic ghosts filled here).
   real(R_P), intent(inout) :: u(1:,0:,0:,0:,1:)
   real(R_P), intent(inout) :: r(1:,0:,0:,0:,1:)
   real(R_P)                :: d
   integer                  :: i

   u(1,0,1,1,1) = u(1,N,1,1,1) ; u(1,N+1,1,1,1) = u(1,1,1,1,1)
   do i=1, N
      call gideon_fd_d2_c2([u(1,i-1,1,1,1), u(1,i,1,1,1), u(1,i+1,1,1,1)], 1._R_P, d)
      r(1,i,1,1,1) = 0.25_R_P * d + 0.125_R_P * u(1,i,1,1,1)
   enddo
   endsubroutine linear_residual

   subroutine leapfrog_run(name)
   !< The leapfrog form on rk_run's system, dt = 1/16: the start-up step (ssp-22), then 3 leapfrog steps. Records q after
   !< the start-up, q after the 4 steps and the history (the filtered U^3) after them.
   character(*), intent(in)       :: name
   real(R_P), allocatable, target :: y(:,:,:,:,:)
   real(R_P), pointer             :: r(:,:,:,:,:), h(:,:,:,:,:)
   type(stepper)                  :: st
   type(box)                      :: bx
   integer(I4P)                   :: step, k, i

   allocate(y(1:1, 0:N+1, 0:2, 0:2, 1:1)) ; y = 0._R_P
   y(1,1:N,1,1,1) = [(dyadic(i, 1), i=1, N)]
   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, N, 1_I4P, 1_I4P, 1_I4P, 1_I4P)
   call st%initialize(name, FORM_LEAPFROG, lb=lbound(y), ub=ubound(y))
   do step=1, 4
      call st%begin_step(bx, y)
      do k=1, st%stages() ! 2 at the start-up, then 1; the state of every stage is q
         call st%begin_stage(k, bx, 0.0625_R_P, y)
         r => st%rhs_register()
         call linear_residual(y, r)
         call st%end_stage(k, bx, 0.0625_R_P, y)
      enddo
      call st%finish_step(bx, 0.0625_R_P, y)
      if (step == 1) call record('leapfrog '//name//' start-up', y(1,1:N,1,1,1))
   enddo
   call record('leapfrog '//name//' step 4 q', y(1,1:N,1,1,1))
   h => st%history()
   call record('leapfrog '//name//' step 4 history', h(1,1:N,1,1,1))
   call st%destroy
   endsubroutine leapfrog_run

   function decay_run(name) result(v)
   !< 3 steps, dt = 1/16, of y' = L y - lambda y (Butcher form, decay=lambda; the residual is L y alone): lambda = 0 on
   !< every 4th cell (the explicit kernels' branch), else 2^(i mod 11), up to 1024: lambda dt from 1/16 to 64, through
   !< both branches of phi_1.
   character(*), intent(in)       :: name
   real(R_P)                      :: v(N)
   real(R_P), allocatable, target :: y(:,:,:,:,:), lam(:,:,:,:,:)
   real(R_P), pointer             :: u(:,:,:,:,:), r(:,:,:,:,:)
   type(stepper)                  :: st
   type(box)                      :: bx
   integer(I4P)                   :: step, k, i

   allocate(y(1:1, 0:N+1, 0:2, 0:2, 1:1)) ; y = 0._R_P
   allocate(lam, mold=y) ; lam = 0._R_P
   y(1,1:N,1,1,1) = [(dyadic(i, 1), i=1, N)]
   lam(1,1:N,1,1,1) = [(decay_rate(i), i=1, N)]
   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, N, 1_I4P, 1_I4P, 1_I4P, 1_I4P)
   call st%initialize(name, FORM_BUTCHER, lb=lbound(y), ub=ubound(y))
   do step=1, 3
      call st%begin_step(bx, y)
      do k=1, st%stages()
         call st%begin_stage(k, bx, 0.0625_R_P, y, decay=lam)
         u => st%stage_state()
         r => st%rhs_register()
         call linear_residual(u, r)
         call st%end_stage(k, bx, 0.0625_R_P, y)
      enddo
      call st%finish_step(bx, 0.0625_R_P, y, decay=lam)
   enddo
   v = y(1,1:N,1,1,1)
   call st%destroy
   endfunction decay_run

   pure function decay_rate(i) result(lam)
   !< 0 on every 4th cell (i mod 4 = 1), else 2^(i mod 11).
   integer, intent(in) :: i
   real(R_P)           :: lam
   lam = 0._R_P
   if (mod(i, 4) /= 1) lam = 2._R_P**mod(i, 11)
   endfunction decay_rate

   subroutine current_run(name)
   !< The stage currents, as a particle-in-cell code drives them: rk_run's system is a companion (the "particles") of a
   !< field D, D' = -J (Butcher form, dt = 1/16, 3 steps). At stage k, after the companion's residual, its lookahead(k)
   !< U, the "deposit" H = (U^2 - y^2)/dt (y the companion at the start of the step), the field's stage_current(k) J_k,
   !< the field's residual -J_k. Records the sum of the look-ahead states and the sum of the stage currents, over every
   !< stage of every step in that order (the individual J_k: a wrong look-ahead row moves them, not their weighted
   !< sum), and D after the 3 steps (D + y^2 is conserved to round-off).
   character(*), intent(in)       :: name
   real(R_P), parameter           :: DT=0.0625_R_P
   real(R_P), allocatable, target :: y(:,:,:,:,:), d(:,:,:,:,:), yn(:,:,:,:,:), la(:,:,:,:,:), h(:,:,:,:,:)
   real(R_P), allocatable, target :: jk(:,:,:,:,:), jr(:,:,:,:,:,:)
   real(R_P), pointer             :: u(:,:,:,:,:), r(:,:,:,:,:)
   real(R_P)                      :: sla(N), sj(N)
   type(stepper)                  :: st, sp
   type(box)                      :: bx
   integer(I4P)                   :: step, k, i

   allocate(y(1:1, 0:N+1, 0:2, 0:2, 1:1)) ; y = 0._R_P
   allocate(d, yn, la, h, jk, mold=y) ; d = 0._R_P ; yn = 0._R_P ; la = 0._R_P ; h = 0._R_P ; jk = 0._R_P
   y(1,1:N,1,1,1) = [(dyadic(i, 1), i=1, N)]
   d(1,1:N,1,1,1) = [(dyadic(i, 12), i=1, N)]
   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, N, 1_I4P, 1_I4P, 1_I4P, 1_I4P)
   call st%initialize(name, FORM_BUTCHER, lb=lbound(d), ub=ubound(d))
   call sp%initialize_companion(st, lb=lbound(y), ub=ubound(y))
   allocate(jr(1:1, 0:N+1, 0:2, 0:2, 1:1, 1:st%stages())) ; jr = 0._R_P
   sla = 0._R_P ; sj = 0._R_P
   do step=1, 3
      yn = y
      call st%begin_step(bx, d) ; call sp%begin_step(bx, y)
      do k=1, st%stages()
         call st%begin_stage(k, bx, DT, d) ; call sp%begin_stage(k, bx, DT, y)
         u => sp%stage_state()
         r => sp%rhs_register()
         call linear_residual(u, r)
         call sp%lookahead(k, bx, DT, y, la)
         h(1,1:N,1,1,1) = (la(1,1:N,1,1,1)**2 - yn(1,1:N,1,1,1)**2) / DT
         call st%stage_current(k, bx, h, jr, jk)
         jr(:,:,:,:,:,k) = jk
         r => st%rhs_register()
         r(1,1:N,1,1,1) = -jk(1,1:N,1,1,1)
         sla = sla + la(1,1:N,1,1,1)
         sj = sj + jk(1,1:N,1,1,1)
         call st%end_stage(k, bx, DT, d) ; call sp%end_stage(k, bx, DT, y)
      enddo
      call st%finish_step(bx, DT, d) ; call sp%finish_step(bx, DT, y)
   enddo
   call record('current '//name//' lookahead sum', sla)
   call record('current '//name//' stage_current sum', sj)
   call record('current '//name//' field', d(1,1:N,1,1,1))
   call st%destroy ; call sp%destroy
   endsubroutine current_run

   subroutine push_run(pusher, layout)
   !< 3 steps, dt = 1/8, c = 2, of 16 particles in fixed fields (x at components 1:3, v or u at 4:6, q and m at 7, 8;
   !< each layout its own inputs). Records the particles' (x, u), particle after particle, in 3 lines of 32 values.
   integer(I4P), intent(in) :: pusher, layout
   integer,      parameter  :: NP=16
   character(18), parameter :: NAMES(4) = [character(18) :: 'boris', 'boris-relativistic', 'vay', 'higuera-cary']
   real(R_P)                :: p8(8,NP), e3(3,NP), b3(3,NP), p8t(NP,8), e3t(NP,3), b3t(NP,3), xu(6*NP)
   integer                  :: i, j, s, step
   character(:), allocatable :: t

   s = merge(20, 40, layout == LAYOUT_V_FIRST)
   do i=1, NP
      do j=1, 3
         p8(j,i) = dyadic(i, s + j)                      ! x
         p8(3+j,i) = 0.5_R_P * dyadic(i, s + 3 + j)      ! v or u, |.| <= 1/2
         e3(j,i) = 0.5_R_P * dyadic(i, s + 6 + j)
         b3(j,i) = 2._R_P * dyadic(i, s + 9 + j)
      enddo
      p8(7,i) = merge(1._R_P, -1._R_P, mod(i, 2) == 0) * real(1 + mod(i, 4), R_P) / 4._R_P ! q
      p8(8,i) = real(1 + mod(i, 3), R_P) / 2._R_P                                          ! m
   enddo
   if (layout == LAYOUT_V_FIRST) then ! fixed-size arrays: nvfortran 26.9 faulted on p = transpose(p8), p allocatable
      do step=1, 3
         call selah_push(pusher, layout, int(NP, I4P), 0.125_R_P, 1_I4P, 4_I4P, 7_I4P, 8_I4P, p8, e3, b3, c=2._R_P)
      enddo
      t = 'v-first'
   else
      do i=1, NP
         p8t(i,:) = p8(:,i) ; e3t(i,:) = e3(:,i) ; b3t(i,:) = b3(:,i)
      enddo
      do step=1, 3
         call selah_push(pusher, layout, int(NP, I4P), 0.125_R_P, 1_I4P, 4_I4P, 7_I4P, 8_I4P, p8t, e3t, b3t, c=2._R_P)
      enddo
      do i=1, NP
         p8(:,i) = p8t(i,:)
      enddo
      t = 'v-last'
   endif
   xu = reshape(p8(1:6,:), [6*NP])
   t = 'push '//trim(NAMES(pusher))//' '//t
   call record(t//' values 1-32', xu(1:32))
   call record(t//' values 33-64', xu(33:64))
   call record(t//' values 65-96', xu(65:96))
   endsubroutine push_run

   subroutine kernels_v3
   !< The kernels of v0.3.0 on kernels' inputs: leapfrog (filtered, nu = 1/4 and alpha = 3/4, and unfiltered), stage
   !< current, the exponential stage state (c = 1/2) and step (decay_rate per value: both branches of phi_1, and 0) on
   !< the box V_FIRST unmasked; leapfrog and the stage state with masked_q on the box V_LAST masked; leapfrog flat.
   real(R_P), parameter   :: COEF(3) = [0.25_R_P, -0.5_R_P, 0.75_R_P], DT=0.125_R_P, NU=0.25_R_P, ALPHA=0.75_R_P
   real(R_P), allocatable :: x(:,:,:,:,:), y(:,:,:,:,:), q(:,:,:,:,:), r(:,:,:,:,:), m(:,:,:,:,:), lam(:,:,:,:,:)
   real(R_P), allocatable :: regs(:,:,:,:,:,:)
   real(R_P)              :: fx(N), fy(N), fq(N), fr(N), fregs(N,3), fm(N), fl(N), fh(N), fd(N)
   type(box)              :: bx
   integer                :: ly, i, k
   character(:), allocatable :: t

   do i=1, N
      fx(i) = dyadic(i, 4) ; fy(i) = dyadic(i, 5) ; fq(i) = dyadic(i, 6) ; fr(i) = dyadic(i, 7)
      fm(i) = merge(1._R_P, -1._R_P, mod(i, 3) == 0)
      fl(i) = decay_rate(i)
      do k=1, 3
         fregs(i,k) = dyadic(i, 7 + k)
      enddo
   enddo
   do ly=LAYOUT_V_FIRST, LAYOUT_V_LAST
      bx = box_interior(ly, 2_I4P, 4_I4P, 1_I4P, 1_I4P, 1_I4P, 4_I4P)
      call field(x, fx, ly) ; call field(y, fy, ly) ; call field(q, fq, ly) ; call field(r, fr, ly)
      call field(m, fm, ly) ; call field(lam, fl, ly)
      allocate(regs(lbound(x,1):ubound(x,1), lbound(x,2):ubound(x,2), lbound(x,3):ubound(x,3), lbound(x,4):ubound(x,4), &
                    lbound(x,5):ubound(x,5), 3))
      do k=1, 3
         call field(q, fregs(:,k), ly)
         regs(:,:,:,:,:,k) = q
      enddo
      call field(q, fq, ly)
      if (ly == LAYOUT_V_FIRST) then
         t = 'box v-first '
         call selah_leapfrog_step(bx, DT, NU, ALPHA, x, r, y) ! h = x, q = y
         call record(t//'leapfrog q', cells(y, ly))
         call record(t//'leapfrog h', cells(x, ly))
         call field(x, fx, ly) ; call field(y, fy, ly)
         call selah_leapfrog_step(bx, DT, 0._R_P, ALPHA, x, r, y)
         call record(t//'leapfrog nu=0 q', cells(y, ly))
         call field(x, fx, ly) ; call field(y, fy, ly)
         call selah_stage_current(bx, 3_I4P, COEF, x, regs, y)
         call record(t//'stage_current', cells(y, ly))
         call field(y, fy, ly)
         call stage_state_exp_box(bx, 3_I4P, DT, COEF, 0.5_R_P, q, regs, lam, y)
         call record(t//'stage_state_exp', cells(y, ly))
         call field(y, fy, ly)
         call step_update_exp_box(bx, 3_I4P, DT, COEF, regs, lam, y)
         call record(t//'step_update_exp', cells(y, ly))
      else
         t = 'box v-last masked '
         call selah_leapfrog_step(bx, DT, NU, ALPHA, x, r, y, m)
         call record(t//'leapfrog q', cells(y, ly))
         call record(t//'leapfrog h', cells(x, ly))
         call field(x, fx, ly) ; call field(y, fy, ly)
         call selah_leapfrog_step(bx, DT, 0._R_P, ALPHA, x, r, y, m)
         call record(t//'leapfrog nu=0 q', cells(y, ly))
         call record(t//'leapfrog nu=0 h', cells(x, ly))
         call field(y, fy, ly)
         call selah_stage_state(bx, 3_I4P, DT, COEF, q, regs, y, mask=m, masked_q=.true.)
         call record(t//'stage_state masked_q', cells(y, ly))
      endif
      deallocate(regs, x, y, q, r, m, lam)
   enddo
   fh = fx ; fd = fy ; call selah_leapfrog_step(DT, NU, ALPHA, fh, fr, fd)
   call record('flat leapfrog q', fd)
   call record('flat leapfrog h', fh)
   fh = fx ; fd = fy ; call selah_leapfrog_step(DT, 0._R_P, ALPHA, fh, fr, fd)
   call record('flat leapfrog nu=0 q', fd)
   endsubroutine kernels_v3

   function rk_run(name, form) result(v)
   !< 3 steps of y' = L y, L periodic tridiagonal (1/4, -1/2 + 1/8, 1/4), dt = 1/16, y0 dyadic.
   character(*), intent(in)       :: name, form
   real(R_P)                      :: v(N)
   real(R_P), allocatable, target :: y(:,:,:,:,:)
   real(R_P), pointer             :: u(:,:,:,:,:), r(:,:,:,:,:)
   real(R_P)                      :: d
   type(stepper)                  :: st
   type(box)                      :: bx
   integer(I4P)                   :: step, k, i

   allocate(y(1:1, 0:N+1, 0:2, 0:2, 1:1)) ; y = 0._R_P
   y(1,1:N,1,1,1) = [(dyadic(i, 1), i=1, N)]
   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, N, 1_I4P, 1_I4P, 1_I4P, 1_I4P)
   call st%initialize(name, form, lb=lbound(y), ub=ubound(y))
   do step=1, 3
      call st%begin_step(bx, y)
      do k=1, st%stages()
         call st%begin_stage(k, bx, 0.0625_R_P, y)
         if (st%stage_state_is_q(k)) then ; u => y ; else ; u => st%stage_state() ; endif
         r => st%rhs_register()
         u(1,0,1,1,1) = u(1,N,1,1,1) ; u(1,N+1,1,1,1) = u(1,1,1,1,1)
         do i=1, N                                ! 0.25 d2u/dx2 (GIDEON's centred FD, dx = 1) + 0.125 u
            call gideon_fd_d2_c2([u(1,i-1,1,1,1), u(1,i,1,1,1), u(1,i+1,1,1,1)], 1._R_P, d)
            r(1,i,1,1,1) = 0.25_R_P * d + 0.125_R_P * u(1,i,1,1,1)
         enddo
         call st%end_stage(k, bx, 0.0625_R_P, y)
      enddo
      call st%finish_step(bx, 0.0625_R_P, y)
   enddo
   v = y(1,1:N,1,1,1)
   call st%destroy
   endfunction rk_run

   function split_run(name) result(v)
   !< 3 steps, dt = 1/8, of q' = p/2, p' = -q/4 on N/2 cells (q, p dyadic); v = (q, p).
   character(*), intent(in)       :: name
   real(R_P)                      :: v(N)
   real(R_P), allocatable, target :: y(:,:,:,:,:)
   real(R_P), pointer             :: r(:,:,:,:,:)
   type(stepper)                  :: st
   type(box)                      :: bx
   integer(I4P)                   :: step, k, i

   allocate(y(1:2, 0:N/2+1, 0:2, 0:2, 1:1)) ; y = 0._R_P
   y(1,1:N/2,1,1,1) = [(dyadic(i, 2), i=1, N/2)] ; y(2,1:N/2,1,1,1) = [(dyadic(i, 3), i=1, N/2)]
   bx = box_interior(LAYOUT_V_FIRST, 2_I4P, N/2, 1_I4P, 1_I4P, 1_I4P, 1_I4P)
   call st%initialize(name, FORM_SPLITTING, lb=lbound(y), ub=ubound(y), partitions=reshape([1, 1, 2, 2], [2, 2]))
   do step=1, 3
      call st%begin_step(bx, y)
      do k=1, st%stages()
         call st%begin_stage(k, bx, 0.125_R_P, y)
         r => st%rhs_register()
         if (st%stage_partition(k) == 1) then
            r(1,1:N/2,1,1,1) = 0.5_R_P * y(2,1:N/2,1,1,1)
         else
            r(2,1:N/2,1,1,1) = -0.25_R_P * y(1,1:N/2,1,1,1)
         endif
         call st%end_stage(k, bx, 0.125_R_P, y)
      enddo
      call st%finish_step(bx, 0.125_R_P, y)
   enddo
   v = [y(1,1:N/2,1,1,1), y(2,1:N/2,1,1,1)]
   call st%destroy
   endfunction split_run

   subroutine kernels
   !< Every kernel on dyadic inputs: box (V_FIRST unmasked, V_LAST masked: 2 components x 4 cells x 4 blocks = 32
   !< values) and flat (32 values).
   real(R_P), parameter   :: COEF(3) = [0.25_R_P, -0.5_R_P, 0.75_R_P], DT=0.125_R_P
   real(R_P), allocatable :: x(:,:,:,:,:), y(:,:,:,:,:), q(:,:,:,:,:), r(:,:,:,:,:), m(:,:,:,:,:), regs(:,:,:,:,:,:)
   real(R_P)              :: fx(N), fy(N), fq(N), fr(N), fregs(N,3), fd(N), fm(N)
   type(box)              :: bx
   integer                :: ly, i, k
   character(:), allocatable :: t

   do i=1, N
      fx(i) = dyadic(i, 4) ; fy(i) = dyadic(i, 5) ; fq(i) = dyadic(i, 6) ; fr(i) = dyadic(i, 7)
      fm(i) = merge(1._R_P, -1._R_P, mod(i, 3) == 0)
      do k=1, 3
         fregs(i,k) = dyadic(i, 7 + k)
      enddo
   enddo
   do ly=LAYOUT_V_FIRST, LAYOUT_V_LAST
      bx = box_interior(ly, 2_I4P, 4_I4P, 1_I4P, 1_I4P, 1_I4P, 4_I4P)
      call field(x, fx, ly) ; call field(y, fy, ly) ; call field(q, fq, ly) ; call field(r, fr, ly)
      call field(m, fm, ly)
      allocate(regs(lbound(x,1):ubound(x,1), lbound(x,2):ubound(x,2), lbound(x,3):ubound(x,3), lbound(x,4):ubound(x,4), &
                    lbound(x,5):ubound(x,5), 3))
      do k=1, 3
         call field(q, fregs(:,k), ly)
         regs(:,:,:,:,:,k) = q
      enddo
      call field(q, fq, ly)
      if (ly == LAYOUT_V_FIRST) then
         t = 'box v-first '
         call selah_copy(bx, x, y)
         call record(t//'copy', cells(y, ly))
         call field(y, fy, ly)
         call selah_axpy(bx, 0.75_R_P, x, y)
         call record(t//'axpy', cells(y, ly))
         call field(y, fy, ly)
         call selah_lincomb(bx, 0.5_R_P, x, -0.25_R_P, y)
         call record(t//'lincomb', cells(y, ly))
         call field(y, fy, ly)
         call selah_stage_state(bx, 3_I4P, DT, COEF, q, regs, y)
         call record(t//'stage_state', cells(y, ly))
         call field(y, fy, ly)
         call selah_step_update(bx, 3_I4P, DT, COEF, regs, y, r)
         call record(t//'step_update q', cells(y, ly))
         call record(t//'step_update dq', cells(r, ly))
         call field(y, fy, ly) ; call field(r, fr, ly)
         call selah_shu_osher_2r_stage(bx, DT, 0.75_R_P, 0.25_R_P, 0.25_R_P, q, r, y)
         call record(t//'shu_osher_2r_stage', cells(y, ly))
         call field(y, fy, ly)
         call selah_williamson_2n_stage(bx, DT, -0.5_R_P, 0.75_R_P, r, x, y)
         call record(t//'williamson_2n_stage q', cells(y, ly))
         call record(t//'williamson_2n_stage dq', cells(x, ly))
      else
         t = 'box v-last masked '
         call selah_copy(bx, x, y, m)
         call record(t//'copy', cells(y, ly))
         call field(y, fy, ly)
         call selah_axpy(bx, 0.75_R_P, x, y, m)
         call record(t//'axpy', cells(y, ly))
         call field(y, fy, ly)
         call selah_lincomb(bx, 0.5_R_P, x, -0.25_R_P, y, m)
         call record(t//'lincomb', cells(y, ly))
         call field(y, fy, ly)
         call selah_stage_state(bx, 3_I4P, DT, COEF, q, regs, y, m)
         call record(t//'stage_state', cells(y, ly))
         call field(y, fy, ly) ; call field(r, fr, ly)
         call selah_step_update(bx, 3_I4P, DT, COEF, regs, y, r, m)
         call record(t//'step_update q', cells(y, ly))
         call record(t//'step_update dq', cells(r, ly))
         call field(y, fy, ly) ; call field(r, fr, ly)
         call selah_shu_osher_2r_stage(bx, DT, 0.75_R_P, 0.25_R_P, 0.25_R_P, q, r, y, m)
         call record(t//'shu_osher_2r_stage', cells(y, ly))
         call field(y, fy, ly)
         call selah_williamson_2n_stage(bx, DT, 0._R_P, 0.75_R_P, r, x, y, m)
         call record(t//'williamson_2n_stage a=0 q', cells(y, ly))
      endif
      deallocate(regs, x, y, q, r, m)
   enddo
   fd = fy ; call selah_copy(fx, fd) ; call record('flat copy', fd)
   fd = fy ; call selah_axpy(0.75_R_P, fx, fd) ; call record('flat axpy', fd)
   fd = fy ; call selah_lincomb(0.5_R_P, fx, -0.25_R_P, fd) ; call record('flat lincomb', fd)
   fd = fy ; call selah_stage_state(3_I4P, DT, COEF, fq, fregs, fd) ; call record('flat stage_state', fd)
   fd = fy ; fx = fr ; call selah_step_update(3_I4P, DT, COEF, fregs, fd, fx) ; call record('flat step_update q', fd)
   call record('flat step_update dq', fx)
   endsubroutine kernels

   subroutine field(a, v, layout)
   !< The 32 values v into the box's cells (component, cell, block order), 0 elsewhere.
   real(R_P), allocatable, intent(inout) :: a(:,:,:,:,:)
   real(R_P),              intent(in)    :: v(:)
   integer,                intent(in)    :: layout
   integer                               :: c, i, b, n
   if (.not. allocated(a)) then
      if (layout == LAYOUT_V_FIRST) then
         allocate(a(1:2, 0:5, 0:2, 0:2, 1:4))
      else
         allocate(a(1:4, 0:5, 0:2, 0:2, 1:2))
      endif
   endif
   a = 0._R_P ; n = 0
   do b=1, 4 ; do i=1, 4 ; do c=1, 2
      n = n + 1
      if (layout == LAYOUT_V_FIRST) then ; a(c,i,1,1,b) = v(n) ; else ; a(b,i,1,1,c) = v(n) ; endif
   enddo ; enddo ; enddo
   endsubroutine field

   function cells(a, layout) result(v)
   real(R_P), intent(in) :: a(:,0:,0:,0:,:)
   integer,   intent(in) :: layout
   real(R_P)             :: v(N)
   integer               :: c, i, b, n
   n = 0
   do b=1, 4 ; do i=1, 4 ; do c=1, 2
      n = n + 1
      if (layout == LAYOUT_V_FIRST) then ; v(n) = a(c,i,1,1,b) ; else ; v(n) = a(b,i,1,1,c) ; endif
   enddo ; enddo ; enddo
   endfunction cells

   function locate(rel) result(p)
   !< The golden file: rel from the working directory, else from $SELAH_SRC.
   character(*), intent(in)  :: rel
   character(:), allocatable :: p
   character(512)            :: src
   integer                   :: l, st
   logical                   :: there

   p = rel
   inquire(file=p, exist=there)
   if (there) return
   call get_environment_variable('SELAH_SRC', src, l, st)
   if (st == 0 .and. l > 0) p = trim(src)//'/'//rel
   endfunction locate

   subroutine write_golden(file)
   character(*), intent(in) :: file
   integer                  :: u, l, ios

   open(newunit=u, file=file, status='new', action='write', iostat=ios)
   if (ios /= 0) error stop 'selah_test_golden: the golden file exists (never overwrite it) or cannot be created'
   write(u, '(A)') '# SELAH golden values, '//file(index(file, '/', back=.true.)+1:)//': '//compiler_version()
   write(u, '(A)') '# options: '//compiler_options()
   write(u, '(A,I0,A)') '# one line per case: label, then ', N, ' values (ES26.17)'
   do l=1, nrec
      write(u, '(A64,*(ES26.17))') labels(l), values(:,l)
   enddo
   close(u)
   print '(A,I0,A)', 'selah_test_golden: wrote ', nrec, ' lines to '//file
   endsubroutine write_golden

   subroutine compare_golden(file)
   character(*), intent(in) :: file
   character(64)            :: lab
   character(4096)          :: line
   real(R_P)                :: ref(N), worst
   integer                  :: u, ios, l, nbit, nval, nmiss
   logical                  :: there

   inquire(file=file, exist=there)
   if (.not. there) error stop 'selah_test_golden: golden file not found (run from the source root, or set SELAH_SRC)'
   open(newunit=u, file=file, status='old', action='read')
   nlines = 0 ; nbit = 0 ; nval = 0 ; nmiss = 0 ; worst = 0._R_P
   do
      read(u, '(A)', iostat=ios) line
      if (ios /= 0) exit
      if (line(1:1) == '#') cycle
      lab = line(1:64)
      read(line(65:), *) ref
      nlines = nlines + 1
      l = 0
      do ios=1, nrec ! not findloc on a character array (portability)
         if (labels(ios) == lab) then
            l = ios ; exit
         endif
      enddo
      ios = 0
      if (l == 0) then
         nmiss = nmiss + 1 ; print '(A)', '  FAIL  golden case no longer computed: '//trim(lab) ; cycle
      endif
      nval = nval + N
      nbit = nbit + count(values(:,l) == ref)
      worst = max(worst, maxval(abs(values(:,l) - ref) / max(abs(ref), 1._R_P)))
      call check(all(abs(values(:,l) - ref) <= TOL * max(abs(ref), 1._R_P)), 'golden '//trim(lab))
   enddo
   close(u)
   call check(nlines == nrec .and. nmiss == 0, 'every computed case is in the golden file, and the reverse')
   print '(A,I0,A,I0,A,ES9.2)', 'golden: ', nbit, ' of ', nval, ' values bitwise equal; worst relative difference ', worst
   endsubroutine compare_golden
endprogram selah_test_golden
