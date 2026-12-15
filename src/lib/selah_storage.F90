!< SELAH, L0: the storage forms of the schemes and the field-sized buffers each one needs.
module selah_storage
!< SELAH, L0: the storage forms of the schemes and the field-sized buffers each one needs.
!<
!< `registers_needed(scheme, form)` counts the field-sized buffers an integration step needs besides the solution
!< itself, **including the buffer the residual is written to**. It is known before anything is allocated, so a solver
!< can size its memory budget first (ADAM sizes its block pool this way). For comparison, ADAM's SSP path holds `nrk`
!< stage buffers plus `dq`, which is the Butcher count s + 1, and its low-storage path holds `q_rk(1)` plus `dq`, which
!< is the two-register count 2.
!<
!<| Form | Buffers | Schemes | What they hold |
!<|------|---------|---------|----------------|
!<| `FORM_BUTCHER`       | s + 1 | every RK scheme | the stage state and the s stage residuals (a DIRK: s + 2, with E_i; an IMEX pair: 2s + 2, K^E and K^I of each stage, E_i) |
!<| `FORM_SHU_OSHER_2R`  | 2 (3) | euler, ssp-22, ssp-33, `ssprk-<s>2` (ssp-43) | u^n and the residual (the current stage is the solution); ssp-43's error accumulator |
!<| `FORM_WILLIAMSON_2N` | 2     | lsrk-33, lsrk-54, lsrk-64, lsrk-74, lsrk-124, lsrk-134, lsrk-144 | Delta Q and the residual |
!<| `FORM_KETCHESON_2R`  | 2     | ssp-104, ssprk-93, ssprk-163 | the second register q2 and the residual |
!<| `FORM_SPLITTING`     | 1     | every splitting scheme | the residual of the partition being advanced |
!<| `FORM_LEAPFROG`      | 2     | leapfrog, leapfrog-raw | the history (filtered U^{n-1}, kept across steps) and the residual |
!<| `FORM_LINEAR_SSP_2R` | 2     | `lssp-<s>`, `lssp-<s>-1` | the running combination sum alpha_k u(k) and the residual (the chain is the solution) |
!<| `FORM_MULTISTEP`     | mr + 1 + ms | `ab-<k>` (k) | the residual ring (R^n and the mr residual levels) and the solution ring (the ms solution levels), kept across steps |
!<| `FORM_IMEX_LOW_STORAGE` | 2r | the IMEX pairs of depth r = 2, 3 (19 of the 27: `cb-*`, `cn-rkw3`, the shorter `ars-*` and `pr-*`) | the stage state, E_i, K^E and K^I of the r - 1 stages before |
!<| `FORM_KCL_2R` | 4 | `kcl-32-2r`, `kcl-43-2r`, `kcl-54-2r` | the next stage's state, the residual, the error accumulator, u^n |
!<| `FORM_KCL_3R` | 5 | `kcl-43-3r`, `kcl-54-3r` | the same, and the part of a residual the stage after the next reads |
!<| `FORM_RKC` | 5 | `rkc1-<s>`, `rkc2-<s>` (2 <= s <= 16) | Y_0 = u^n, the residual, F(Y_0), Y_{j-1} and Y_{j-2} (swapping roles by index) |
!<| `FORM_KETCHESON_3S` | 3 (4) | `ketcheson-43-3s`, `pkd-*-3s`, `rdpk-*-3s` | S2, the residual, S3 = u^n (a pair's error accumulator) |
!<| `FORM_FULLY_IMPLICIT` | 3s | the fully implicit schemes (FIRK_SCHEMES, #17) | the increments Z_i, the residuals R(Y_i), the stage states Y_i |
!<
!< A scheme that has no such form gives -1.
use penf, only : I4P
use selah_kind_parameters, only : SCHEME_NAME_LEN
use selah_tableaux, only : butcher_tableau, is_explicit, is_additive, is_fully_implicit, imex_low_storage_depth
use selah_schemes
use selah_splittings
use selah_leapfrog, only : LEAPFROG_SCHEMES
use selah_lmm, only : multistep_registers
implicit none
private
public :: FORM_BUTCHER, FORM_SHU_OSHER_2R, FORM_WILLIAMSON_2N, FORM_KETCHESON_2R, FORM_SPLITTING, FORM_LEAPFROG
public :: FORM_LINEAR_SSP_2R, FORM_MULTISTEP, FORM_IMEX_LOW_STORAGE, FORM_KCL_2R, FORM_KCL_3R, FORM_KETCHESON_3S
public :: FORM_RKC, FORM_FULLY_IMPLICIT
public :: registers_needed

character(*), parameter :: FORM_BUTCHER       = 'butcher'       !< Stage state plus every stage residual.
character(*), parameter :: FORM_SHU_OSHER_2R  = 'shu-osher-2r'  !< Two-register Shu–Osher (u^n and the residual).
character(*), parameter :: FORM_WILLIAMSON_2N = 'williamson-2n' !< Williamson 2N (Delta Q and the residual).
character(*), parameter :: FORM_KETCHESON_2R  = 'ketcheson-2r'  !< Ketcheson's two-register SSPRK(10,4) and SSPRK(n^2,3).
character(*), parameter :: FORM_SPLITTING     = 'splitting'     !< One partition residual.
character(*), parameter :: FORM_LEAPFROG      = 'leapfrog'      !< The history and the residual.
character(*), parameter :: FORM_LINEAR_SSP_2R = 'linear-ssp-2r' !< The linear-SSP chain: the combination and the residual.
character(*), parameter :: FORM_MULTISTEP     = 'multistep'     !< The rings of the history and the stage registers.
character(*), parameter :: FORM_IMEX_LOW_STORAGE = 'imex-low-storage' !< An IMEX pair of depth 2 or 3 (#13, D5).
character(*), parameter :: FORM_KCL_2R = 'kcl-2r' !< Kennedy–Carpenter–Lewis 2R+ (#14): X, R, E, u^n.
character(*), parameter :: FORM_KCL_3R = 'kcl-3r' !< Kennedy–Carpenter–Lewis 3R+ (#14): X, R, E, u^n, T.
character(*), parameter :: FORM_KETCHESON_3S = 'ketcheson-3s' !< Ketcheson's 3S* (#14): S2, R, S3 = u^n (E, a pair).
character(*), parameter :: FORM_RKC = 'rkc' !< Runge-Kutta-Chebyshev (#14): Y_0, R, F(Y_0), Y_{j-1}, Y_{j-2}.
character(*), parameter :: FORM_FULLY_IMPLICIT = 'fully-implicit' !< Coupled stages (#17): Z_i, R(Y_i), Y_i.

contains
   pure function registers_needed(scheme, form) result(n)
   !< Field-sized buffers a step of `scheme` in `form` needs besides the solution, the residual buffer included.
   character(*), intent(in) :: scheme !< Scheme name.
   character(*), intent(in) :: form   !< Storage form.
   integer(I4P)             :: n      !< Buffers, -1 if the scheme has no such form.
   type(butcher_tableau)    :: bt     !< Tableau of an RK scheme.
   character(:), allocatable :: name  !< Trimmed scheme name.

   n = -1_I4P
   name = trim(adjustl(scheme))
   select case(trim(adjustl(form)))
   case(FORM_BUTCHER)
      bt = butcher(name)
      if (bt%stages > 0) n = bt%stages + 1_I4P
      if (bt%stages > 0) then ! a DIRK keeps E_i, the explicit part of its implicit stage, besides (#13)
         if (.not. is_explicit(bt)) n = bt%stages + 2_I4P
         if (is_additive(bt)) n = 2_I4P * bt%stages + 2_I4P ! an IMEX pair: K^E_i and K^I_i per stage, and E_i
         if (is_fully_implicit(bt)) n = -1_I4P ! coupled stages (#17): no Butcher form, no stage after the other
      endif
   case(FORM_SHU_OSHER_2R)
      if (any(name == [character(SCHEME_NAME_LEN) :: SCHEME_EULER, SCHEME_SSP_22, SCHEME_SSP_33])) n = 2_I4P
      if (name == SCHEME_SSP_43) n = 3_I4P ! u^n, the residual, the error accumulator of its embedded pair
      if (any(name == SSPRK2_SCHEMES)) n = 2_I4P ! Ketcheson's SSPRK(s,2): u^n kept (2N*)
   case(FORM_WILLIAMSON_2N)
      if (any(name == [character(SCHEME_NAME_LEN) :: SCHEME_LSRK_33, SCHEME_LSRK_54, SCHEME_LSRK_64, &
                         SCHEME_LSRK_74, SCHEME_LSRK_124, SCHEME_LSRK_134, SCHEME_LSRK_144])) n = 2_I4P
   case(FORM_KETCHESON_2R)
      if (any(name == [character(SCHEME_NAME_LEN) :: SCHEME_SSP_104, SCHEME_SSPRK_93, SCHEME_SSPRK_163])) n = 2_I4P
   case(FORM_SPLITTING)
      if (any(name == SPLITTING_SCHEMES)) n = 1_I4P
   case(FORM_LEAPFROG)
      if (any(name == LEAPFROG_SCHEMES)) n = 2_I4P
   case(FORM_LINEAR_SSP_2R)
      if (lssp_stages(name) > 0_I4P) n = 2_I4P
   case(FORM_MULTISTEP)
      n = multistep_registers(name)
   case(FORM_KETCHESON_3S) ! S2, the residual, S3 = u^n; a pair's error accumulator besides
      if (any(name == KETCHESON3S_SCHEMES)) n = 3_I4P
      if (any(name == KETCHESON3S_PAIRS)) n = 4_I4P
   case(FORM_RKC) ! Y_0 = u^n, the residual, F(Y_0), Y_{j-1}, Y_{j-2}: five for every s
      if (rkc_stages_of(name) > 0_I4P) n = 5_I4P
   case(FORM_KCL_2R) ! the next stage's state, the residual, the error accumulator, u^n (for a rejected step)
      if (any(name == KCL2R_SCHEMES)) n = 4_I4P
   case(FORM_KCL_3R) ! the same and T, the part of a residual the stage after the next reads
      if (any(name == KCL3R_SCHEMES)) n = 5_I4P
   case(FORM_IMEX_LOW_STORAGE) ! the stage state, E_i, K^E and K^I of the r - 1 stages before (Cavaglieri & Bewley)
      bt = butcher(name)
      if (bt%stages > 0) then
         if (any(imex_low_storage_depth(bt) == [2_I4P, 3_I4P])) n = 2_I4P * imex_low_storage_depth(bt)
      endif
   case(FORM_FULLY_IMPLICIT) ! the increments Z_i, the residuals R(Y_i), the stage states Y_i (#17)
      bt = butcher(name)
      if (bt%stages > 0) then
         if (is_fully_implicit(bt)) n = 3_I4P * bt%stages
      endif
   endselect
   endfunction registers_needed
endmodule selah_storage
