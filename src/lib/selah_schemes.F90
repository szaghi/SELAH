!< SELAH, L0: the Runge–Kutta scheme catalogue.
module selah_schemes
!< SELAH, L0: the Runge–Kutta scheme catalogue.
!<
!< Each scheme is stored in the form its source publishes, and its other forms are derived from that one:
!<
!<| Scheme | Stages | Order | SSP coefficient | Primary form | Other forms | Source |
!<|--------|--------|-------|-----------------|--------------|-------------|--------|
!<| `euler`   | 1  | 1 | 1     | Butcher | Shu–Osher, two-register | — |
!<| `ssp-22`  | 2  | 2 | 1     | Butcher | Shu–Osher, two-register | Shu & Osher (1988) |
!<| `ssp-33`  | 3  | 3 | 1     | Butcher | Shu–Osher, two-register | Shu & Osher (1988) |
!<| `ssp-54`  | 5  | 4 | 1.508 | Shu–Osher | Butcher | Spiteri & Ruuth (2002), digits of Isherwood, Grant & Gottlieb (2018) |
!<| `ssp-104` | 10 | 4 | 6     | Shu–Osher | Butcher | Ketcheson (2008) |
!<| `rk4`     | 4  | 4 | 0     | Butcher | — | Kutta (1901) |
!<| `lsrk-33` | 3  | 3 | 0     | Williamson 2N | Butcher | Williamson (1980) |
!<| `lsrk-54` | 5  | 4 | 0     | Williamson 2N | Butcher | Carpenter & Kennedy (1994) |
!<| `lsrk-64` | 6  | 4 | 0     | Williamson 2N | Butcher | Allampalli, Hixon, Nallasamy & Sawyer (2009), HALE-RK 6 |
!<| `lsrk-74` | 7  | 4 | 0     | Williamson 2N | Butcher | Allampalli, Hixon, Nallasamy & Sawyer (2009), HALE-RK 7 |
!<| `lsrk-124`| 12 | 4 | 0     | Williamson 2N | Butcher | Niegemann, Diehl & Busch (2012) |
!<| `lsrk-134`| 13 | 4 | 0     | Williamson 2N | Butcher | Niegemann, Diehl & Busch (2012) |
!<| `lsrk-144`| 14 | 4 | 0     | Williamson 2N | Butcher | Niegemann, Diehl & Busch (2012) |
!<| `heun-euler-21` | 2  | 2(1)  | 0 | Butcher | — | Heun's method, forward Euler embedded |
!<| `cash-karp-54`  | 6  | 5(4)  | 0 | Butcher | — | Cash & Karp (1990) |
!<| `dopri-54`      | 7  | 5(4)  | 0 | Butcher | — | Dormand & Prince (1980) |
!<| `calvo-65`      | 9  | 6(5)  | 0 | Butcher | — | Calvo, Montijano & Rández (1990) |
!<| `feagin-108`    | 17 | 10(8) | 0 | Butcher | — | Feagin (2007) |
!<| `runge-2`   | 2 | 2 | 0 | Butcher | — | Runge (1895) |
!<| `heun-2`    | 2 | 2 | 0 | Butcher | — | Heun (1900) |
!<| `kutta-3`   | 3 | 3 | 0 | Butcher | — | Kutta (1901) |
!<| `ralston-4` | 4 | 4 | 0 | Butcher | — | Ralston (1962) |
!<| `shanks-4`  | 4 | 4 | 0 | Butcher | — | Shanks (1966) |
!<| `butcher-6` | 7 | 6 | 0 | Butcher | — | Butcher (1964) |
!<| `ssp-53`    | 5 | 3 | 2.651 | Shu–Osher | Butcher | Ruuth (2006) |
!<| `jiang-shu-4` | 4 | 4 | 0 | Shu–Osher | Butcher | Jiang & Shu (1996) |
!<| `ssp-43`    | 4 | 3(2) | 2 | two-register (3 with its estimate) | Butcher, Shu–Osher | Kraaijevanger (1991); Conde, Fekete & Shadid (2018) |
!<| `heun-3`    | 3 | 3 | 0 | Butcher | — | Heun (1900) |
!<| `ralston-2` | 2 | 2 | 0 | Butcher | — | Ralston (1962) |
!<| `wang-spiteri-21`, `-32`, `-33`, `-53` | 2, 3, 3, 5 | 1, 2, 3, 3 | 0 | Butcher | — | Wang & Spiteri (2007), NSSP |
!<| `merson-43`, `zonneveld-43` | 5 | 4(3) | 0 | Butcher | — | Merson (1957), Zonneveld (1964) |
!<| `fehlberg-34` | 5 | 3(4) | 0 | Butcher | — | Fehlberg (1969), RK3(4); advances at order 3 as published |
!<| `higham-hall-54`, `-54s` | 7 | 5(4) | 0 | Butcher | — | Higham & Hall (1990), RK5(4)7FEq1 and Eq3 |
!<| `ssprk-<s>2`, 3 <= s <= 16 | s | 2 | s - 1 | Shu–Osher | Butcher, two-register | Ketcheson (2008), SSPRK(s,2) |
!<| `ssprk-93`, `ssprk-163` | 9, 16 | 3 | 6, 12 | Shu–Osher | Butcher, Ketcheson two-register | Ketcheson (2008), SSPRK(n^2,3) |
!<| `ssp-63`    | 6 | 3 | 3.518 | Shu–Osher | Butcher | Ruuth (2006) |
!<| `kcl-32-2r`, `kcl-43-2r`, `kcl-54-2r` | 4, 5, 9 | 3(2), 4(3), 5(4) | 0 | Butcher | KCL 2R+ | Kennedy, Carpenter & Lewis (2000) |
!<| `kcl-43-3r`, `kcl-54-3r` | 5, 8 | 4(3), 5(4) | 0 | Butcher | KCL 3R+ | Kennedy, Carpenter & Lewis (2000) |
!<
!< The SSP coefficient is computed from the Shu–Osher form (`ssp_coefficient`), never typed in. The Butcher literals
!< of `euler`, `ssp-22` and `ssp-33` and the Shu–Osher digits of `ssp-54` are written as in ADAM's `ssp_tableau`, so
!< the two give the same tableaux bitwise. An unknown name returns a form of 0 stages.
!<
!< The five 2N schemes of 6 to 14 stages are FOODIE's (issue #10): their stability regions are optimised, and their
!< coefficients come from notes/foodie-port-check.py, which refines the Niegemann–Diehl–Busch doubles to meet the order
!< conditions to 60 digits (each moved by less than 1e-16) and checks every set against the next order.
!<
!< The linear-SSP family is FOODIE's (Gottlieb, Shu & Tadmor 2001): `lssp-<s>`, s Euler steps of dt chained, of order s,
!< and `lssp-<s>-1`, s Euler steps of dt/2, of order s - 1, for 2 <= s <= LSSP_MAX_STAGES, the step a combination of the
!< chain's states with FOODIE's weights alpha (computed in R_P: FOODIE's default-integer factorial overflowed at 13
!< stages). Their order holds on linear autonomous problems only (the order conditions of the nonlinear trees fail
!< beyond order 2), so `butcher_tableau%order` is the linear order. Butcher form, and the two-register
!< FORM_LINEAR_SSP_2R (the chain in q, the combination in the other register). Their name is parsed (`lssp_stages`,
!< `lssp_order_s`); `lssp_name(s, order_s)` writes it.
!<
!< The Runge-Kutta-Chebyshev family of #14 (phase 3): `rkc1-<s>` (van der Houwen & Sommeijer 1980, first order) and
!< `rkc2-<s>` (Sommeijer, Shampine & Verwer 1997, second order), 2 <= s <= RKC_MAX_STAGES, damped (eps = 0.05, 2/13):
!< a three-term stage recurrence whose real-axis limit grows as s^2 (`notes/rkc.md`). Their coefficients are typed
!< constants (selah_schemes_chebyshev, generated by notes/rkc-check.py): no recurrence at run time. The name is parsed
!< (`rkc_kind_of`, `rkc_stages_of`); `rkc_name(kind, s)` writes it; `rkc(name)` gives the coefficients; `butcher(name)`
!< the Butcher arrays of the recurrence. Butcher form, and FORM_RKC (five registers for every s).
!<
!< The five embedded pairs are FOODIE's too: each advances with its higher-order weights b, and carries the embedded
!< weights b_hat of order `embedded_order` for an error estimate. The rationals of Heun–Euler, Cash–Karp,
!< Dormand–Prince and Calvo–Montijano–Rández are typed as published; Feagin's 10(8) to FOODIE's 21 digits.
!<
!< The tableaux of issue #11 (from `runge-2` on) are re-implemented from their papers: `notes/methods/<name>.json` holds
!< each as published, notes/methods-check.py checks it against every order condition in 100-digit arithmetic and writes
!< its literals into selah_schemes_fixed (fixed step) and selah_schemes_pairs (embedded pairs), which `butcher` reaches
!< for these names. The classical tableaux and pairs of #14 (step 2.1, from `heun-3` on) are generated the same way.
use penf, only : I4P
use selah_kind_parameters, only : R_P, SCHEME_NAME_LEN
use selah_tableaux
use selah_schemes_fixed, only : butcher_fixed
use selah_schemes_pairs, only : butcher_pairs
use selah_schemes_dirk, only : butcher_dirk
use selah_schemes_firk, only : butcher_firk
use selah_schemes_imex, only : butcher_imex
use selah_schemes_chebyshev, only : rkc_coefficients
implicit none
private
public :: SCHEME_EULER, SCHEME_SSP_22, SCHEME_SSP_33, SCHEME_SSP_54, SCHEME_SSP_104
public :: SCHEME_RK4, SCHEME_LSRK_33, SCHEME_LSRK_54
public :: SCHEME_LSRK_64, SCHEME_LSRK_74, SCHEME_LSRK_124, SCHEME_LSRK_134, SCHEME_LSRK_144
public :: SCHEME_HEUN_EULER_21, SCHEME_CASH_KARP_54, SCHEME_DOPRI_54, SCHEME_CALVO_65, SCHEME_FEAGIN_108
! the tableaux of #11 (phase 2)
public :: SCHEME_RUNGE_2, SCHEME_HEUN_2, SCHEME_KUTTA_3, SCHEME_RALSTON_4, SCHEME_SHANKS_4, SCHEME_BUTCHER_6
public :: SCHEME_SSP_53, SCHEME_JIANG_SHU_4, SCHEME_SSP_43, SCHEME_SHANKS_7, SCHEME_SHANKS_7B, SCHEME_SHANKS_8
public :: SCHEME_COOPER_VERNER_8, SCHEME_TMY_7S, SCHEME_STEPANOV_10, SCHEME_ZHANG_10, SCHEME_BS_32, SCHEME_FEHLBERG_45
public :: SCHEME_TSITOURAS_54, SCHEME_STEPANOV_54, SCHEME_PP_54A, SCHEME_PP_54B, SCHEME_DOPRI_65, SCHEME_TSIT_PAP_64
public :: SCHEME_VERNER_65A, SCHEME_VERNER_65R, SCHEME_TSIT_PAP_75, SCHEME_VERNER_76E, SCHEME_VERNER_76R
public :: SCHEME_SHARP_SMART_76, SCHEME_FEHLBERG_78, SCHEME_VERNER_78A, SCHEME_TSIT_PAP_86, SCHEME_DOPRI_87
public :: SCHEME_VERNER_87E, SCHEME_VERNER_87R, SCHEME_ENRIGHT_VER_87, SCHEME_FEHLBERG_89, SCHEME_VERNER_89
public :: SCHEME_TSITOURAS_98, SCHEME_VERNER_98E, SCHEME_VERNER_98R, SCHEME_SHARP_98, SCHEME_DOPRI_853, SCHEME_BS_54
! the schemes of #14 (phase 2)
public :: SCHEME_HEUN_3, SCHEME_RALSTON_2, SCHEME_WANG_SPITERI_21, SCHEME_WANG_SPITERI_32, SCHEME_WANG_SPITERI_33
public :: SCHEME_WANG_SPITERI_53, SCHEME_MERSON_43, SCHEME_ZONNEVELD_43, SCHEME_FEHLBERG_34, SCHEME_HIGHAM_HALL_54
public :: SCHEME_HIGHAM_HALL_54S, SCHEME_SSPRK_32, SCHEME_SSPRK_42, SCHEME_SSPRK_52, SCHEME_SSPRK_62, SCHEME_SSPRK_72
public :: SCHEME_SSPRK_82, SCHEME_SSPRK_92, SCHEME_SSPRK_102, SCHEME_SSPRK_112, SCHEME_SSPRK_122, SCHEME_SSPRK_132
public :: SCHEME_SSPRK_142, SCHEME_SSPRK_152, SCHEME_SSPRK_162, SCHEME_SSPRK_93, SCHEME_SSPRK_163, SCHEME_SSP_63
public :: SCHEME_KCL_32_2R, SCHEME_KCL_43_2R, SCHEME_KCL_54_2R, SCHEME_KCL_43_3R, SCHEME_KCL_54_3R
public :: SCHEME_KETCHESON_43_3S, SCHEME_PKD_53_3S, SCHEME_PKD_94_3S, SCHEME_PKD_105_3S, SCHEME_RDPK_32_3S
public :: SCHEME_RDPK_43_3S, SCHEME_RDPK_54_3S
public :: SCHEME_SSP_DOWNWIND_75, SCHEME_SSP_DOWNWIND_85, SCHEME_SSP_DOWNWIND_95
public :: SCHEME_EULER_EX_3, SCHEME_EULER_EX_4, SCHEME_EULER_EX_5, SCHEME_EULER_EX_6, SCHEME_MIDPOINT_EX_4
public :: SCHEME_MIDPOINT_EX_6, SCHEME_MIDPOINT_EX_8, SCHEME_IDC_3, SCHEME_IDC_4
public :: LSSP_MAX_STAGES, lssp_name, lssp_stages, lssp_order_s, lssp_alpha
public :: RKC_MAX_STAGES, rkc_name, rkc_kind_of, rkc_stages_of, rkc, rkc_stages
public :: RK_SCHEMES
public :: DIRK_SCHEMES
public :: FIRK_SCHEMES
public :: IMEX_SCHEMES
public :: butcher
public :: shu_osher
public :: shu_osher_2r
public :: williamson_2n
public :: ssprk2_stages, SSPRK2_SCHEMES, KCL2R_SCHEMES, KCL3R_SCHEMES
public :: KETCHESON3S_SCHEMES, KETCHESON3S_PAIRS, ketcheson_3s

character(*), parameter :: SCHEME_EULER   = 'euler'   !< Forward Euler.
character(*), parameter :: SCHEME_SSP_22  = 'ssp-22'  !< SSP, 2 stages, order 2 (Heun).
character(*), parameter :: SCHEME_SSP_33  = 'ssp-33'  !< SSP, 3 stages, order 3.
character(*), parameter :: SCHEME_SSP_54  = 'ssp-54'  !< SSP, 5 stages, order 4.
character(*), parameter :: SCHEME_SSP_104 = 'ssp-104' !< SSP, 10 stages, order 4, low storage.
character(*), parameter :: SCHEME_RK4     = 'rk4'     !< Classic 4-stage, order 4.
character(*), parameter :: SCHEME_LSRK_33 = 'lsrk-33' !< Williamson 2N, 3 stages, order 3.
character(*), parameter :: SCHEME_LSRK_54 = 'lsrk-54' !< Carpenter–Kennedy 2N, 5 stages, order 4.
character(*), parameter :: SCHEME_LSRK_64  = 'lsrk-64'  !< HALE-RK 2N, 6 stages, order 4.
character(*), parameter :: SCHEME_LSRK_74  = 'lsrk-74'  !< HALE-RK 2N, 7 stages, order 4.
character(*), parameter :: SCHEME_LSRK_124 = 'lsrk-124' !< Niegemann–Diehl–Busch 2N, 12 stages, order 4.
character(*), parameter :: SCHEME_LSRK_134 = 'lsrk-134' !< Niegemann–Diehl–Busch 2N, 13 stages, order 4.
character(*), parameter :: SCHEME_LSRK_144 = 'lsrk-144' !< Niegemann–Diehl–Busch 2N, 14 stages, order 4.
character(*), parameter :: SCHEME_HEUN_EULER_21 = 'heun-euler-21' !< Embedded pair 2(1), 2 stages.
character(*), parameter :: SCHEME_CASH_KARP_54  = 'cash-karp-54'  !< Embedded pair 5(4), 6 stages.
character(*), parameter :: SCHEME_DOPRI_54      = 'dopri-54'      !< Embedded pair 5(4), 7 stages (first same as last).
character(*), parameter :: SCHEME_CALVO_65      = 'calvo-65'      !< Embedded pair 6(5), 9 stages (first same as last).
character(*), parameter :: SCHEME_FEAGIN_108    = 'feagin-108'    !< Embedded pair 10(8), 17 stages.
! the tableaux of #11 (phase 2): notes/methods/<name>.json, checked by notes/methods-check.py
character(*), parameter :: SCHEME_RUNGE_2         = 'runge-2'         !< Runge (1895): 2 stages, order 2.
character(*), parameter :: SCHEME_HEUN_2          = 'heun-2'          !< Heun (1900): 2 stages, order 2.
character(*), parameter :: SCHEME_KUTTA_3         = 'kutta-3'         !< Kutta (1901): 3 stages, order 3.
character(*), parameter :: SCHEME_RALSTON_4       = 'ralston-4'       !< Ralston (1962): 4 stages, order 4.
character(*), parameter :: SCHEME_SHANKS_4        = 'shanks-4'        !< Shanks (1966): 4 stages, order 4.
character(*), parameter :: SCHEME_BUTCHER_6       = 'butcher-6'       !< Butcher (1964): 7 stages, order 6.
character(*), parameter :: SCHEME_SSP_53          = 'ssp-53'          !< Ruuth (2006): 5 stages, order 3.
character(*), parameter :: SCHEME_JIANG_SHU_4     = 'jiang-shu-4'     !< Jiang & Shu (1996): 4 stages, order 4.
character(*), parameter :: SCHEME_SSP_43          = 'ssp-43'          !< Kraaijevanger (1991): 4 stages, order 3(2).
character(*), parameter :: SCHEME_SHANKS_7        = 'shanks-7'        !< Shanks (1966): 9 stages, order 7.
character(*), parameter :: SCHEME_SHANKS_7B       = 'shanks-7b'       !< Shanks (1966): 10 stages, order 7.
character(*), parameter :: SCHEME_SHANKS_8        = 'shanks-8'        !< Shanks (1966): 12 stages, order 8.
character(*), parameter :: SCHEME_COOPER_VERNER_8 = 'cooper-verner-8' !< Cooper & Verner (1972): 11 stages, order 8.
character(*), parameter :: SCHEME_TMY_7S          = 'tmy-7s'          !< Tanaka, Muramatsu & Yamashita (1992): 9 stages, order 7.
character(*), parameter :: SCHEME_STEPANOV_10     = 'stepanov-10'     !< Stepanov (2025): 15 stages, order 10.
character(*), parameter :: SCHEME_ZHANG_10        = 'zhang-10'        !< Zhang (2019): 16 stages, order 10.
character(*), parameter :: SCHEME_BS_32           = 'bs-32'           !< Bogacki & Shampine (1989): 4 stages, order 3(2).
character(*), parameter :: SCHEME_FEHLBERG_45     = 'fehlberg-45'     !< Fehlberg (1969): 6 stages, order 4(5).
character(*), parameter :: SCHEME_TSITOURAS_54    = 'tsitouras-54'    !< Tsitouras (2011): 7 stages, order 5(4).
character(*), parameter :: SCHEME_STEPANOV_54     = 'stepanov-54'     !< Stepanov (2022): 7 stages, order 5(4).
character(*), parameter :: SCHEME_PP_54A          = 'pp-54a'          !< Papakostas & Papageorgiou (1996): 7 stages, order 5(4).
character(*), parameter :: SCHEME_PP_54B          = 'pp-54b'          !< Papakostas & Papageorgiou (1996): 6 stages, order 5(4).
character(*), parameter :: SCHEME_DOPRI_65        = 'dopri-65'        !< Prince & Dormand (1981): 8 stages, order 6(5).
character(*), parameter :: SCHEME_TSIT_PAP_64     = 'tsit-pap-64'     !< Tsitouras & Papakostas (1999): 7 stages, order 6(4).
character(*), parameter :: SCHEME_VERNER_65A      = 'verner-65a'      !< Verner (1978): 8 stages, order 6(5).
character(*), parameter :: SCHEME_VERNER_65R      = 'verner-65r'      !< Verner (2010): 9 stages, order 6(5).
character(*), parameter :: SCHEME_TSIT_PAP_75     = 'tsit-pap-75'     !< Tsitouras & Papakostas (1999): 9 stages, order 7(5).
character(*), parameter :: SCHEME_VERNER_76E      = 'verner-76e'      !< Verner (2010): 10 stages, order 7(6).
character(*), parameter :: SCHEME_VERNER_76R      = 'verner-76r'      !< Verner (2010): 10 stages, order 7(6).
character(*), parameter :: SCHEME_SHARP_SMART_76  = 'sharp-smart-76'  !< Sharp & Smart (1993): 11 stages, order 7(6).
character(*), parameter :: SCHEME_FEHLBERG_78     = 'fehlberg-78'     !< Fehlberg (1968): 13 stages, order 7(8).
character(*), parameter :: SCHEME_VERNER_78A      = 'verner-78a'      !< Verner (1978): 13 stages, order 7(8).
character(*), parameter :: SCHEME_TSIT_PAP_86     = 'tsit-pap-86'     !< Tsitouras & Papakostas (1999): 12 stages, order 8(6).
character(*), parameter :: SCHEME_DOPRI_87        = 'dopri-87'        !< Prince & Dormand (1981): 13 stages, order 8(7).
character(*), parameter :: SCHEME_VERNER_87E      = 'verner-87e'      !< Verner (2010): 13 stages, order 8(7).
character(*), parameter :: SCHEME_VERNER_87R      = 'verner-87r'      !< Verner (2010): 13 stages, order 8(7).
character(*), parameter :: SCHEME_ENRIGHT_VER_87  = 'enright-ver-87'  !< Enright (1993): 13 stages, order 8(7).
character(*), parameter :: SCHEME_FEHLBERG_89     = 'fehlberg-89'     !< Fehlberg (1968): 17 stages, order 8(9).
character(*), parameter :: SCHEME_VERNER_89       = 'verner-89'       !< Verner (1978): 16 stages, order 8(9).
character(*), parameter :: SCHEME_TSITOURAS_98    = 'tsitouras-98'    !< Tsitouras (2001): 16 stages, order 9(8).
character(*), parameter :: SCHEME_VERNER_98E      = 'verner-98e'      !< Verner (2010): 16 stages, order 9(8).
character(*), parameter :: SCHEME_VERNER_98R      = 'verner-98r'      !< Verner (2010): 16 stages, order 9(8).
character(*), parameter :: SCHEME_SHARP_98        = 'sharp-98'        !< Sharp (2000): 16 stages, order 9(8).
character(*), parameter :: SCHEME_DOPRI_853       = 'dopri-853'       !< Hairer, Nørsett & Wanner (1993): 12 stages, order 8(5).
character(*), parameter :: SCHEME_BS_54           = 'bs-54'           !< Bogacki & Shampine (1996): 8 stages, order 5(4).
character(*), parameter :: SCHEME_HEUN_3          = 'heun-3'          !< #14: Heun (1900): 3 stages, order 3.
character(*), parameter :: SCHEME_RALSTON_2       = 'ralston-2'       !< #14: Ralston (1962): 2 stages, order 2.
character(*), parameter :: SCHEME_WANG_SPITERI_21 = 'wang-spiteri-21' !< #14: Wang & Spiteri (2007), NSSP(2,1): 2 stages, order 1.
character(*), parameter :: SCHEME_WANG_SPITERI_32 = 'wang-spiteri-32' !< #14: Wang & Spiteri (2007), NSSP(3,2): 3 stages, order 2.
character(*), parameter :: SCHEME_WANG_SPITERI_33 = 'wang-spiteri-33' !< #14: Wang & Spiteri (2007), NSSP(3,3): 3 stages, order 3.
character(*), parameter :: SCHEME_WANG_SPITERI_53 = 'wang-spiteri-53' !< #14: Wang & Spiteri (2007), NSSP(5,3): 5 stages, order 3.
character(*), parameter :: SCHEME_MERSON_43       = 'merson-43'       !< #14: Merson (1957): 5 stages, order 4(3).
character(*), parameter :: SCHEME_ZONNEVELD_43    = 'zonneveld-43'    !< #14: Zonneveld (1964): 5 stages, order 4(3).
character(*), parameter :: SCHEME_FEHLBERG_34     = 'fehlberg-34'     !< #14: Fehlberg (1969), RK3(4) Formula 1: 5 stages, order 3(4).
character(*), parameter :: SCHEME_HIGHAM_HALL_54  = 'higham-hall-54'  !< #14: Higham & Hall (1990), RK5(4)7FEq1: 7 stages, order 5(4).
character(*), parameter :: SCHEME_HIGHAM_HALL_54S = 'higham-hall-54s' !< #14: Higham & Hall (1990), RK5(4)7FEq3: 7 stages, order 5(4).
character(*), parameter :: SCHEME_SSPRK_32        = 'ssprk-32'        !< #14: Ketcheson (2008), SSPRK(3,2): 3 stages, order 2, C = 2.
character(*), parameter :: SCHEME_SSPRK_42        = 'ssprk-42'        !< #14: Ketcheson (2008), SSPRK(4,2): 4 stages, order 2, C = 3.
character(*), parameter :: SCHEME_SSPRK_52        = 'ssprk-52'        !< #14: Ketcheson (2008), SSPRK(5,2): 5 stages, order 2, C = 4.
character(*), parameter :: SCHEME_SSPRK_62        = 'ssprk-62'        !< #14: Ketcheson (2008), SSPRK(6,2): 6 stages, order 2, C = 5.
character(*), parameter :: SCHEME_SSPRK_72        = 'ssprk-72'        !< #14: Ketcheson (2008), SSPRK(7,2): 7 stages, order 2, C = 6.
character(*), parameter :: SCHEME_SSPRK_82        = 'ssprk-82'        !< #14: Ketcheson (2008), SSPRK(8,2): 8 stages, order 2, C = 7.
character(*), parameter :: SCHEME_SSPRK_92        = 'ssprk-92'        !< #14: Ketcheson (2008), SSPRK(9,2): 9 stages, order 2, C = 8.
character(*), parameter :: SCHEME_SSPRK_102       = 'ssprk-102'       !< #14: Ketcheson (2008), SSPRK(10,2): 10 stages, order 2, C = 9.
character(*), parameter :: SCHEME_SSPRK_112       = 'ssprk-112'       !< #14: Ketcheson (2008), SSPRK(11,2): 11 stages, order 2, C = 10.
character(*), parameter :: SCHEME_SSPRK_122       = 'ssprk-122'       !< #14: Ketcheson (2008), SSPRK(12,2): 12 stages, order 2, C = 11.
character(*), parameter :: SCHEME_SSPRK_132       = 'ssprk-132'       !< #14: Ketcheson (2008), SSPRK(13,2): 13 stages, order 2, C = 12.
character(*), parameter :: SCHEME_SSPRK_142       = 'ssprk-142'       !< #14: Ketcheson (2008), SSPRK(14,2): 14 stages, order 2, C = 13.
character(*), parameter :: SCHEME_SSPRK_152       = 'ssprk-152'       !< #14: Ketcheson (2008), SSPRK(15,2): 15 stages, order 2, C = 14.
character(*), parameter :: SCHEME_SSPRK_162       = 'ssprk-162'       !< #14: Ketcheson (2008), SSPRK(16,2): 16 stages, order 2, C = 15.
character(*), parameter :: SCHEME_SSPRK_93        = 'ssprk-93'        !< #14: Ketcheson (2008), SSPRK(9,3): 9 stages, order 3, C = 6.
character(*), parameter :: SCHEME_SSPRK_163       = 'ssprk-163'       !< #14: Ketcheson (2008), SSPRK(16,3): 16 stages, order 3, C = 12.
character(*), parameter :: SCHEME_SSP_63          = 'ssp-63'          !< #14: Ruuth (2006), SSP(6,3): 6 stages, order 3, C = 3.518.
character(*), parameter :: SCHEME_KCL_32_2R       = 'kcl-32-2r'       !< #14: Kennedy, Carpenter & Lewis (2000), RK3(2)4[2R+]C: 4 stages, order 3(2).
character(*), parameter :: SCHEME_KCL_43_2R       = 'kcl-43-2r'       !< #14: Kennedy, Carpenter & Lewis (2000), RK4(3)5[2R+]C: 5 stages, order 4(3).
character(*), parameter :: SCHEME_KCL_54_2R       = 'kcl-54-2r'       !< #14: Kennedy, Carpenter & Lewis (2000), RK5(4)9[2R+]S: 9 stages, order 5(4).
character(*), parameter :: SCHEME_KCL_43_3R       = 'kcl-43-3r'       !< #14: Kennedy, Carpenter & Lewis (2000), RK4(3)5[3R+]C: 5 stages, order 4(3).
character(*), parameter :: SCHEME_KCL_54_3R       = 'kcl-54-3r'       !< #14: Kennedy, Carpenter & Lewis (2000), RK5(4)8[3R+]C: 8 stages, order 5(4).
character(*), parameter :: SCHEME_KETCHESON_43_3S = 'ketcheson-43-3s' !< #14: Ketcheson (2010), RK4(3)5[3S*]: 5 stages, order 4(3).
character(*), parameter :: SCHEME_PKD_53_3S       = 'pkd-53-3s'       !< #14: Parsani, Ketcheson & Deconinck (2013), ERK(5,3): 5 stages, order 3.
character(*), parameter :: SCHEME_PKD_94_3S       = 'pkd-94-3s'       !< #14: Parsani, Ketcheson & Deconinck (2013), ERK(9,4): 9 stages, order 4.
character(*), parameter :: SCHEME_PKD_105_3S      = 'pkd-105-3s'      !< #14: Parsani, Ketcheson & Deconinck (2013), ERK(10,5): 10 stages, order 5.
character(*), parameter :: SCHEME_RDPK_32_3S      = 'rdpk-32-3s'      !< #14: Ranocha, Dalcin, Parsani & Ketcheson (2022), RK3(2)5[3S*+]: 5 stages, order 3(2).
character(*), parameter :: SCHEME_RDPK_43_3S      = 'rdpk-43-3s'      !< #14: Ranocha, Dalcin, Parsani & Ketcheson (2022), RK4(3)9[3S*+]: 9 stages, order 4(3).
character(*), parameter :: SCHEME_RDPK_54_3S      = 'rdpk-54-3s'      !< #14: Ranocha, Dalcin, Parsani & Ketcheson (2022), RK5(4)10[3S*+]: 10 stages, order 5(4).
character(*), parameter :: SCHEME_SSP_DOWNWIND_75 = 'ssp-downwind-75' !< #16: Ruuth & Spiteri (2004), downwind-biased SSP(7,5): 7 stages, order 5.
character(*), parameter :: SCHEME_SSP_DOWNWIND_85 = 'ssp-downwind-85' !< #16: Ruuth & Spiteri (2004), downwind-biased SSP(8,5): 8 stages, order 5.
character(*), parameter :: SCHEME_SSP_DOWNWIND_95 = 'ssp-downwind-95' !< #16: Ruuth & Spiteri (2004), downwind-biased SSP(9,5): 9 stages, order 5.
character(*), parameter :: SCHEME_EULER_EX_3      = 'euler-ex-3'      !< #18: Euler extrapolation (harmonic sequence 1, 2, 3): 4 stages, order 3(2).
character(*), parameter :: SCHEME_EULER_EX_4      = 'euler-ex-4'      !< #18: Euler extrapolation (1, 2, 3, 4): 7 stages, order 4(3).
character(*), parameter :: SCHEME_EULER_EX_5      = 'euler-ex-5'      !< #18: Euler extrapolation (1, .., 5): 11 stages, order 5(4).
character(*), parameter :: SCHEME_EULER_EX_6      = 'euler-ex-6'      !< #18: Euler extrapolation (1, .., 6): 16 stages, order 6(5).
character(*), parameter :: SCHEME_MIDPOINT_EX_4   = 'midpoint-ex-4'   !< #18: Gragg midpoint extrapolation (2, 4): 5 stages, order 4(2).
character(*), parameter :: SCHEME_MIDPOINT_EX_6   = 'midpoint-ex-6'   !< #18: Gragg midpoint extrapolation (2, 4, 6): 10 stages, order 6(4).
character(*), parameter :: SCHEME_MIDPOINT_EX_8   = 'midpoint-ex-8'   !< #18: Gragg midpoint extrapolation (2, .., 8): 17 stages, order 8(6).
character(*), parameter :: SCHEME_IDC_3           = 'idc-3'           !< #18: integral deferred correction, 2 substeps, 2 corrections: 6 stages, order 3.
character(*), parameter :: SCHEME_IDC_4           = 'idc-4'           !< #18: integral deferred correction, 3 substeps, 3 corrections: 12 stages, order 4.
integer(I4P), parameter :: LSSP_MAX_STAGES = 20_I4P !< The largest stage count of the linear-SSP family.
integer(I4P), parameter :: RKC_MAX_STAGES = 16_I4P  !< The largest stage count of the Runge-Kutta-Chebyshev family.
character(SCHEME_NAME_LEN), parameter :: RK_SCHEMES(115) = [character(SCHEME_NAME_LEN) :: &
                                                           SCHEME_EULER, SCHEME_SSP_22, &
                                                           SCHEME_SSP_33, SCHEME_SSP_54, &
                                                           SCHEME_SSP_104, SCHEME_RK4, &
                                                           SCHEME_LSRK_33, SCHEME_LSRK_54, &
                                                           SCHEME_LSRK_64, SCHEME_LSRK_74, &
                                                           SCHEME_LSRK_124, SCHEME_LSRK_134, &
                                                           SCHEME_LSRK_144, &
                                                           SCHEME_HEUN_EULER_21, &
                                                           SCHEME_CASH_KARP_54, SCHEME_DOPRI_54, &
                                                           SCHEME_CALVO_65, SCHEME_FEAGIN_108, &
                                                           SCHEME_RUNGE_2, SCHEME_HEUN_2, &
                                                           SCHEME_KUTTA_3, SCHEME_RALSTON_4, &
                                                           SCHEME_SHANKS_4, SCHEME_BUTCHER_6, &
                                                           SCHEME_SSP_53, SCHEME_JIANG_SHU_4, &
                                                           SCHEME_SSP_43, SCHEME_SHANKS_7, &
                                                           SCHEME_SHANKS_7B, SCHEME_SHANKS_8, &
                                                           SCHEME_COOPER_VERNER_8, &
                                                           SCHEME_TMY_7S, SCHEME_STEPANOV_10, &
                                                           SCHEME_ZHANG_10, SCHEME_BS_32, &
                                                           SCHEME_FEHLBERG_45, &
                                                           SCHEME_TSITOURAS_54, &
                                                           SCHEME_STEPANOV_54, SCHEME_PP_54A, &
                                                           SCHEME_PP_54B, SCHEME_DOPRI_65, &
                                                           SCHEME_TSIT_PAP_64, &
                                                           SCHEME_VERNER_65A, SCHEME_VERNER_65R, &
                                                           SCHEME_TSIT_PAP_75, &
                                                           SCHEME_VERNER_76E, SCHEME_VERNER_76R, &
                                                           SCHEME_SHARP_SMART_76, &
                                                           SCHEME_FEHLBERG_78, &
                                                           SCHEME_VERNER_78A, &
                                                           SCHEME_TSIT_PAP_86, SCHEME_DOPRI_87, &
                                                           SCHEME_VERNER_87E, SCHEME_VERNER_87R, &
                                                           SCHEME_ENRIGHT_VER_87, &
                                                           SCHEME_FEHLBERG_89, SCHEME_VERNER_89, &
                                                           SCHEME_TSITOURAS_98, &
                                                           SCHEME_VERNER_98E, SCHEME_VERNER_98R, &
                                                           SCHEME_SHARP_98, SCHEME_DOPRI_853, &
                                                           SCHEME_BS_54, &
                                                           SCHEME_HEUN_3, SCHEME_RALSTON_2, SCHEME_WANG_SPITERI_21, &
                                                           SCHEME_WANG_SPITERI_32, SCHEME_WANG_SPITERI_33, &
                                                           SCHEME_WANG_SPITERI_53, SCHEME_MERSON_43, &
                                                           SCHEME_ZONNEVELD_43, SCHEME_FEHLBERG_34, &
                                                           SCHEME_HIGHAM_HALL_54, SCHEME_HIGHAM_HALL_54S, &
                                                           SCHEME_SSPRK_32, SCHEME_SSPRK_42, SCHEME_SSPRK_52, &
                                                           SCHEME_SSPRK_62, SCHEME_SSPRK_72, SCHEME_SSPRK_82, &
                                                           SCHEME_SSPRK_92, SCHEME_SSPRK_102, SCHEME_SSPRK_112, &
                                                           SCHEME_SSPRK_122, SCHEME_SSPRK_132, SCHEME_SSPRK_142, &
                                                           SCHEME_SSPRK_152, SCHEME_SSPRK_162, SCHEME_SSPRK_93, &
                                                           SCHEME_SSPRK_163, SCHEME_SSP_63, SCHEME_KCL_32_2R, &
                                                           SCHEME_KCL_43_2R, SCHEME_KCL_54_2R, SCHEME_KCL_43_3R, &
                                                           SCHEME_KCL_54_3R, SCHEME_KETCHESON_43_3S, &
                                                           SCHEME_PKD_53_3S, SCHEME_PKD_94_3S, SCHEME_PKD_105_3S, &
                                                           SCHEME_RDPK_32_3S, SCHEME_RDPK_43_3S, SCHEME_RDPK_54_3S, &
                                                           SCHEME_SSP_DOWNWIND_75, SCHEME_SSP_DOWNWIND_85, &
                                                           SCHEME_SSP_DOWNWIND_95, &
                                                           SCHEME_EULER_EX_3, SCHEME_EULER_EX_4, SCHEME_EULER_EX_5, &
                                                           SCHEME_EULER_EX_6, SCHEME_MIDPOINT_EX_4, &
                                                           SCHEME_MIDPOINT_EX_6, SCHEME_MIDPOINT_EX_8, SCHEME_IDC_3, &
                                                           SCHEME_IDC_4] !< Every RK scheme.
! Ketcheson's SSPRK(s,2), 3 <= s <= 16 (#14 2.2): every one runs in two registers (FORM_SHU_OSHER_2R)
character(SCHEME_NAME_LEN), parameter :: SSPRK2_SCHEMES(14) = [character(SCHEME_NAME_LEN) :: &
                                                                SCHEME_SSPRK_32, SCHEME_SSPRK_42, SCHEME_SSPRK_52, &
                                                                SCHEME_SSPRK_62, SCHEME_SSPRK_72, SCHEME_SSPRK_82, &
                                                                SCHEME_SSPRK_92, SCHEME_SSPRK_102, SCHEME_SSPRK_112, &
                                                                SCHEME_SSPRK_122, SCHEME_SSPRK_132, SCHEME_SSPRK_142, &
                                                                SCHEME_SSPRK_152, SCHEME_SSPRK_162] !< SSPRK(s,2).
! Kennedy, Carpenter & Lewis's low-storage pairs (#14 2.3), by the form they run in (FORM_KCL_2R, FORM_KCL_3R)
character(SCHEME_NAME_LEN), parameter :: KCL2R_SCHEMES(3) = [character(SCHEME_NAME_LEN) :: SCHEME_KCL_32_2R, &
                                                               SCHEME_KCL_43_2R, SCHEME_KCL_54_2R] !< The 2R+ pairs.
character(SCHEME_NAME_LEN), parameter :: KCL3R_SCHEMES(2) = [character(SCHEME_NAME_LEN) :: SCHEME_KCL_43_3R, &
                                                               SCHEME_KCL_54_3R] !< The 3R+ pairs.
! the 3S* schemes (#14 2.4): FORM_KETCHESON_3S
character(SCHEME_NAME_LEN), parameter :: KETCHESON3S_SCHEMES(7) = [character(SCHEME_NAME_LEN) :: &
                                                                     SCHEME_KETCHESON_43_3S, SCHEME_PKD_53_3S, &
                                                                     SCHEME_PKD_94_3S, SCHEME_PKD_105_3S, &
                                                                     SCHEME_RDPK_32_3S, SCHEME_RDPK_43_3S, &
                                                                     SCHEME_RDPK_54_3S] !< The 3S* schemes.
character(SCHEME_NAME_LEN), parameter :: KETCHESON3S_PAIRS(4) = [character(SCHEME_NAME_LEN) :: SCHEME_KETCHESON_43_3S, &
                                                                   SCHEME_RDPK_32_3S, SCHEME_RDPK_43_3S, &
                                                                   SCHEME_RDPK_54_3S] !< The 3S* pairs (an estimate).
! the diagonally implicit Runge–Kutta schemes of issue #13 (selah_schemes_dirk, generated by notes/dirk-imex-check.py):
! implicit, so outside RK_SCHEMES, whose every element is explicit
character(SCHEME_NAME_LEN), parameter :: DIRK_SCHEMES(53) = [character(SCHEME_NAME_LEN) :: &
                                                              'backward-euler', 'gauss-1', 'trapezoid', &
                                                              'alexander-2', 'crouzeix-3', 'alexander-3', &
                                                              'kc-sdirk-3', 'hw-sdirk-43', 'kc-sdirk-43', &
                                                              'kc-sdirk-5', 'kc-esdirk-3', 'kc-esdirk-4', &
                                                              'kc-esdirk-5', 'wso-432', 'wso-433', 'wso-643', &
                                                              'wso-744', 'wso-1254', 'wso-1255', 'kc-esdirk-437', &
                                                              'kc-esdirk-548', & ! #14 (step 2.5):
                                                              'tr-bdf2', 'norsett-sdirk-34', 'sspirk-22', &
                                                              'sspirk-32', 'sspirk-42', 'sspirk-52', 'sspirk-62', &
                                                              'sspirk-72', 'sspirk-82', 'sspirk-92', 'sspirk-102', &
                                                              'sspirk-112', 'sspirk-122', 'sspirk-132', &
                                                              'sspirk-142', 'sspirk-152', 'sspirk-162', &
                                                              'sspirk-23', 'sspirk-33', 'sspirk-43', 'sspirk-53', &
                                                              'sspirk-63', 'sspirk-73', 'sspirk-83', 'sspirk-93', &
                                                              'sspirk-103', 'sspirk-113', 'sspirk-123', &
                                                              'sspirk-133', 'sspirk-143', 'sspirk-153', 'sspirk-163'] !< Every DIRK.
! the fully implicit Runge–Kutta schemes of issue #17 (selah_schemes_firk, generated by notes/dirk-imex-check.py): every
! stage coupled to every other (is_fully_implicit), so outside RK_SCHEMES and DIRK_SCHEMES
character(SCHEME_NAME_LEN), parameter :: FIRK_SCHEMES(9) = [character(SCHEME_NAME_LEN) :: &
                                                              'gauss-2', 'gauss-3', 'gauss-4', 'radau-iia-2', &
                                                              'radau-iia-3', 'radau-iia-4', 'lobatto-iiic-2', &
                                                              'lobatto-iiic-3', 'lobatto-iiic-4'] !< Every FIRK.
! the IMEX (additive) Runge–Kutta pairs of issue #13 (selah_schemes_imex, generated by notes/dirk-imex-check.py)
character(SCHEME_NAME_LEN), parameter :: IMEX_SCHEMES(27) = [character(SCHEME_NAME_LEN) :: &
                                                               'ars-111', 'ars-121', 'ars-122', 'ars-222', 'ars-232', &
                                                               'ars-233', 'ars-343', 'ars-443', &
                                                               'kc-ark-3', 'kc-ark-4', 'kc-ark-5', &
                                                               'pr-ssp2-222', 'pr-ssp2-322', 'pr-ssp2-332', &
                                                               'pr-ssp3-332', 'pr-ssp3-433', &
                                                               'cb-2', 'cb-3a', 'cb-3b', 'cb-3c', 'cb-3d', 'cb-3e', &
                                                               'cb-3f', 'cb-4', 'cn-rkw3', 'kc-ark-437', &
                                                               'kc-ark-548'] !< Every IMEX pair.
integer, parameter :: NAME_LEN_CHECK = 1/merge(1, 0, maxval([len(SCHEME_EULER), &
                                                             len(SCHEME_SSP_22), &
                                                             len(SCHEME_SSP_33), &
                                                             len(SCHEME_SSP_54), &
                                                             len(SCHEME_SSP_104), &
                                                             len(SCHEME_RK4), &
                                                             len(SCHEME_LSRK_33), &
                                                             len(SCHEME_LSRK_54), &
                                                             len(SCHEME_LSRK_64), &
                                                             len(SCHEME_LSRK_74), &
                                                             len(SCHEME_LSRK_124), &
                                                             len(SCHEME_LSRK_134), &
                                                             len(SCHEME_LSRK_144), &
                                                             len(SCHEME_HEUN_EULER_21), &
                                                             len(SCHEME_CASH_KARP_54), &
                                                             len(SCHEME_DOPRI_54), &
                                                             len(SCHEME_CALVO_65), &
                                                             len(SCHEME_FEAGIN_108), &
                                                             len(SCHEME_RUNGE_2), &
                                                             len(SCHEME_HEUN_2), &
                                                             len(SCHEME_KUTTA_3), &
                                                             len(SCHEME_RALSTON_4), &
                                                             len(SCHEME_SHANKS_4), &
                                                             len(SCHEME_BUTCHER_6), &
                                                             len(SCHEME_SSP_53), &
                                                             len(SCHEME_JIANG_SHU_4), &
                                                             len(SCHEME_SSP_43), &
                                                             len(SCHEME_SHANKS_7), &
                                                             len(SCHEME_SHANKS_7B), &
                                                             len(SCHEME_SHANKS_8), &
                                                             len(SCHEME_COOPER_VERNER_8), &
                                                             len(SCHEME_TMY_7S), &
                                                             len(SCHEME_STEPANOV_10), &
                                                             len(SCHEME_ZHANG_10), &
                                                             len(SCHEME_BS_32), &
                                                             len(SCHEME_FEHLBERG_45), &
                                                             len(SCHEME_TSITOURAS_54), &
                                                             len(SCHEME_STEPANOV_54), &
                                                             len(SCHEME_PP_54A), &
                                                             len(SCHEME_PP_54B), &
                                                             len(SCHEME_DOPRI_65), &
                                                             len(SCHEME_TSIT_PAP_64), &
                                                             len(SCHEME_VERNER_65A), &
                                                             len(SCHEME_VERNER_65R), &
                                                             len(SCHEME_TSIT_PAP_75), &
                                                             len(SCHEME_VERNER_76E), &
                                                             len(SCHEME_VERNER_76R), &
                                                             len(SCHEME_SHARP_SMART_76), &
                                                             len(SCHEME_FEHLBERG_78), &
                                                             len(SCHEME_VERNER_78A), &
                                                             len(SCHEME_TSIT_PAP_86), &
                                                             len(SCHEME_DOPRI_87), &
                                                             len(SCHEME_VERNER_87E), &
                                                             len(SCHEME_VERNER_87R), &
                                                             len(SCHEME_ENRIGHT_VER_87), &
                                                             len(SCHEME_FEHLBERG_89), &
                                                             len(SCHEME_VERNER_89), &
                                                             len(SCHEME_TSITOURAS_98), &
                                                             len(SCHEME_VERNER_98E), &
                                                             len(SCHEME_VERNER_98R), &
                                                             len(SCHEME_SHARP_98), &
                                                             len(SCHEME_DOPRI_853), &
                                                             len(SCHEME_BS_54), &
                                                             len(SCHEME_HEUN_3), &
                                                             len(SCHEME_RALSTON_2), &
                                                             len(SCHEME_WANG_SPITERI_21), &
                                                             len(SCHEME_WANG_SPITERI_32), &
                                                             len(SCHEME_WANG_SPITERI_33), &
                                                             len(SCHEME_WANG_SPITERI_53), &
                                                             len(SCHEME_MERSON_43), &
                                                             len(SCHEME_ZONNEVELD_43), &
                                                             len(SCHEME_FEHLBERG_34), &
                                                             len(SCHEME_HIGHAM_HALL_54), &
                                                             len(SCHEME_HIGHAM_HALL_54S), &
                                                             len(SCHEME_SSPRK_32), &
                                                             len(SCHEME_SSPRK_42), &
                                                             len(SCHEME_SSPRK_52), &
                                                             len(SCHEME_SSPRK_62), &
                                                             len(SCHEME_SSPRK_72), &
                                                             len(SCHEME_SSPRK_82), &
                                                             len(SCHEME_SSPRK_92), &
                                                             len(SCHEME_SSPRK_102), &
                                                             len(SCHEME_SSPRK_112), &
                                                             len(SCHEME_SSPRK_122), &
                                                             len(SCHEME_SSPRK_132), &
                                                             len(SCHEME_SSPRK_142), &
                                                             len(SCHEME_SSPRK_152), &
                                                             len(SCHEME_SSPRK_162), &
                                                             len(SCHEME_SSPRK_93), &
                                                             len(SCHEME_SSPRK_163), &
                                                             len(SCHEME_SSP_63), &
                                                             len(SCHEME_KCL_32_2R), &
                                                             len(SCHEME_KCL_43_2R), &
                                                             len(SCHEME_KCL_54_2R), &
                                                             len(SCHEME_KCL_43_3R), &
                                                             len(SCHEME_KCL_54_3R), &
                                                             len(SCHEME_KETCHESON_43_3S), &
                                                             len(SCHEME_PKD_53_3S), &
                                                             len(SCHEME_PKD_94_3S), &
                                                             len(SCHEME_PKD_105_3S), &
                                                             len(SCHEME_RDPK_32_3S), &
                                                             len(SCHEME_RDPK_43_3S), &
                                                             len(SCHEME_RDPK_54_3S), &
                                                             len(SCHEME_SSP_DOWNWIND_75), &
                                                             len(SCHEME_SSP_DOWNWIND_85), &
                                                             len(SCHEME_SSP_DOWNWIND_95), &
                                                             len(SCHEME_EULER_EX_3), &
                                                             len(SCHEME_EULER_EX_4), &
                                                             len(SCHEME_EULER_EX_5), &
                                                             len(SCHEME_EULER_EX_6), &
                                                             len(SCHEME_MIDPOINT_EX_4), &
                                                             len(SCHEME_MIDPOINT_EX_6), &
                                                             len(SCHEME_MIDPOINT_EX_8), &
                                                             len(SCHEME_IDC_3), &
                                                             len(SCHEME_IDC_4)]) < SCHEME_NAME_LEN)
                                                             !< Stops the build if a name does not fit the lists.

contains
   pure function butcher(scheme) result(bt)
   !< Butcher tableau of a scheme.
   character(*), intent(in) :: scheme !< Scheme name.
   type(butcher_tableau)    :: bt     !< Tableau (0 stages if the name is unknown).

   select case(trim(adjustl(scheme)))
   case(SCHEME_EULER)
      bt = zero_tableau(1_I4P, 1_I4P)
      bt%b(1) = 1._R_P
      bt%ssp_coefficient = ssp_coefficient(shu_osher(scheme))
   case(SCHEME_SSP_22)
      bt = zero_tableau(2_I4P, 2_I4P)
      bt%b(1) = 0.5_R_P
      bt%b(2) = 0.5_R_P
      bt%a(2,1) = 1._R_P
      bt%c(2) = 1._R_P
      bt%ssp_coefficient = ssp_coefficient(shu_osher(scheme))
   case(SCHEME_SSP_33)
      bt = zero_tableau(3_I4P, 3_I4P)
      bt%b(1) = 1._R_P/6._R_P
      bt%b(2) = 1._R_P/6._R_P
      bt%b(3) = 2._R_P/3._R_P
      bt%a(2,1) = 1._R_P
      bt%a(3,1) = 0.25_R_P ; bt%a(3,2) = 0.25_R_P
      bt%c(2) = 1._R_P
      bt%c(3) = 0.5_R_P
      bt%ssp_coefficient = ssp_coefficient(shu_osher(scheme))
   case(SCHEME_SSP_54, SCHEME_SSP_104, SCHEME_JIANG_SHU_4)
      bt = butcher_from_shu_osher(shu_osher(scheme), order=4_I4P)
   case(SCHEME_SSP_53, SCHEME_SSP_63, SCHEME_SSPRK_93, SCHEME_SSPRK_163)
      bt = butcher_from_shu_osher(shu_osher(scheme), order=3_I4P)
   case(SCHEME_SSPRK_32, SCHEME_SSPRK_42, SCHEME_SSPRK_52, SCHEME_SSPRK_62, SCHEME_SSPRK_72, SCHEME_SSPRK_82, &
        SCHEME_SSPRK_92, SCHEME_SSPRK_102, SCHEME_SSPRK_112, SCHEME_SSPRK_122, SCHEME_SSPRK_132, SCHEME_SSPRK_142, &
        SCHEME_SSPRK_152, SCHEME_SSPRK_162)
      bt = butcher_from_shu_osher(shu_osher(scheme), order=2_I4P)
   case(SCHEME_SSP_43)
      ! Kraaijevanger (1991, BIT 31, 482), SSP(4,3), C = 2, from its two-register form; the embedded second-order
      ! weights b_hat = 1/4 of Conde, Fekete & Shadid (2018, arXiv:1806.08693, section 2.2, b_hat_2)
      bt = butcher_from_shu_osher_2r(shu_osher_2r(scheme), order=3_I4P)
      bt%ssp_coefficient = ssp_coefficient(shu_osher(scheme))
      allocate(bt%b_hat(4)) ; bt%b_hat = 0.25_R_P
      bt%embedded_order = 2_I4P
   case(SCHEME_RK4)
      bt = zero_tableau(4_I4P, 4_I4P)
      bt%a(2,1) = 0.5_R_P
      bt%a(3,2) = 0.5_R_P
      bt%a(4,3) = 1._R_P
      bt%b = [1._R_P/6._R_P, 1._R_P/3._R_P, 1._R_P/3._R_P, 1._R_P/6._R_P]
      bt%c = [0._R_P, 0.5_R_P, 0.5_R_P, 1._R_P]
   case(SCHEME_LSRK_33)
      bt = butcher_from_williamson_2n(williamson_2n(scheme), order=3_I4P)
   case(SCHEME_LSRK_54, SCHEME_LSRK_64, SCHEME_LSRK_74, SCHEME_LSRK_124, SCHEME_LSRK_134, SCHEME_LSRK_144)
      bt = butcher_from_williamson_2n(williamson_2n(scheme), order=4_I4P)
   case(SCHEME_HEUN_EULER_21)
      ! Heun–Euler 2(1): Heun's method advancing, forward Euler embedded
      bt = zero_tableau(2_I4P, 2_I4P)
      allocate(bt%b_hat(2)) ; bt%b_hat = 0._R_P
      bt%embedded_order = 1_I4P
      bt%a(2,1) = 1._R_P
      bt%b(1) = 0.5_R_P
      bt%b(2) = 0.5_R_P
      bt%b_hat(1) = 1._R_P
      bt%c(2) = 1._R_P
   case(SCHEME_CASH_KARP_54)
      ! Cash & Karp (1990, ACM Trans. Math. Softw. 16, 201), 5(4), advancing with the fifth-order row
      bt = zero_tableau(6_I4P, 5_I4P)
      allocate(bt%b_hat(6)) ; bt%b_hat = 0._R_P
      bt%embedded_order = 4_I4P
      bt%a(2,1) = 1._R_P/5._R_P
      bt%a(3,1) = 3._R_P/40._R_P
      bt%a(3,2) = 9._R_P/40._R_P
      bt%a(4,1) = 3._R_P/10._R_P
      bt%a(4,2) = -9._R_P/10._R_P
      bt%a(4,3) = 6._R_P/5._R_P
      bt%a(5,1) = -11._R_P/54._R_P
      bt%a(5,2) = 5._R_P/2._R_P
      bt%a(5,3) = -70._R_P/27._R_P
      bt%a(5,4) = 35._R_P/27._R_P
      bt%a(6,1) = 1631._R_P/55296._R_P
      bt%a(6,2) = 175._R_P/512._R_P
      bt%a(6,3) = 575._R_P/13824._R_P
      bt%a(6,4) = 44275._R_P/110592._R_P
      bt%a(6,5) = 253._R_P/4096._R_P
      bt%b(1) = 37._R_P/378._R_P
      bt%b(3) = 250._R_P/621._R_P
      bt%b(4) = 125._R_P/594._R_P
      bt%b(6) = 512._R_P/1771._R_P
      bt%b_hat(1) = 2825._R_P/27648._R_P
      bt%b_hat(3) = 18575._R_P/48384._R_P
      bt%b_hat(4) = 13525._R_P/55296._R_P
      bt%b_hat(5) = 277._R_P/14336._R_P
      bt%b_hat(6) = 1._R_P/4._R_P
      bt%c(2) = 1._R_P/5._R_P
      bt%c(3) = 3._R_P/10._R_P
      bt%c(4) = 3._R_P/5._R_P
      bt%c(5) = 1._R_P
      bt%c(6) = 7._R_P/8._R_P
   case(SCHEME_DOPRI_54)
      ! Dormand & Prince (1980, J. Comput. Appl. Math. 6, 19), 5(4), advancing with the fifth-order row (local
      ! extrapolation; FOODIE names it order 4); first same as last: a(7,:) = b
      bt = zero_tableau(7_I4P, 5_I4P)
      allocate(bt%b_hat(7)) ; bt%b_hat = 0._R_P
      bt%embedded_order = 4_I4P
      bt%a(2,1) = 1._R_P/5._R_P
      bt%a(3,1) = 3._R_P/40._R_P
      bt%a(3,2) = 9._R_P/40._R_P
      bt%a(4,1) = 44._R_P/45._R_P
      bt%a(4,2) = -56._R_P/15._R_P
      bt%a(4,3) = 32._R_P/9._R_P
      bt%a(5,1) = 19372._R_P/6561._R_P
      bt%a(5,2) = -25360._R_P/2187._R_P
      bt%a(5,3) = 64448._R_P/6561._R_P
      bt%a(5,4) = -212._R_P/729._R_P
      bt%a(6,1) = 9017._R_P/3168._R_P
      bt%a(6,2) = -355._R_P/33._R_P
      bt%a(6,3) = 46732._R_P/5247._R_P
      bt%a(6,4) = 49._R_P/176._R_P
      bt%a(6,5) = -5103._R_P/18656._R_P
      bt%a(7,1) = 35._R_P/384._R_P
      bt%a(7,3) = 500._R_P/1113._R_P
      bt%a(7,4) = 125._R_P/192._R_P
      bt%a(7,5) = -2187._R_P/6784._R_P
      bt%a(7,6) = 11._R_P/84._R_P
      bt%b(1) = 35._R_P/384._R_P
      bt%b(3) = 500._R_P/1113._R_P
      bt%b(4) = 125._R_P/192._R_P
      bt%b(5) = -2187._R_P/6784._R_P
      bt%b(6) = 11._R_P/84._R_P
      bt%b_hat(1) = 5179._R_P/57600._R_P
      bt%b_hat(3) = 7571._R_P/16695._R_P
      bt%b_hat(4) = 393._R_P/640._R_P
      bt%b_hat(5) = -92097._R_P/339200._R_P
      bt%b_hat(6) = 187._R_P/2100._R_P
      bt%b_hat(7) = 1._R_P/40._R_P
      bt%c(2) = 1._R_P/5._R_P
      bt%c(3) = 3._R_P/10._R_P
      bt%c(4) = 4._R_P/5._R_P
      bt%c(5) = 8._R_P/9._R_P
      bt%c(6) = 1._R_P
      bt%c(7) = 1._R_P
      ! the continuous extension of order 4 (Dormand & Prince 1986, as Hairer's DOPRI5 forms it; notes/dense-check.py
      ! derives b_i(theta) in exact rationals and checks it): no extra stage
      bt%dense_order = 4_I4P
      allocate(bt%b_dense(7,4)) ; bt%b_dense = 0._R_P
      bt%b_dense(1,1) = 1._R_P
      bt%b_dense(1,2) = -2.853580065386283467282505315415869494686_R_P
      bt%b_dense(1,3) = 3.071743464105900267898343964165072322705_R_P
      bt%b_dense(1,4) = -1.127017565386283467282505315415869494686_R_P
      bt%b_dense(3,2) = 4.023133379230304145880341789035883970884_R_P
      bt%b_dense(3,3) = -6.24932156528900002581279498867374458148_R_P
      bt%b_dense(3,4) = 2.675424484351597946419425346987366450668_R_P
      bt%b_dense(4,2) = -3.732401961588504018475159462476084840576_R_P
      bt%b_dense(4,3) = 10.06897058984367470361698559161883634782_R_P
      bt%b_dense(4,4) = -5.685526961588504018475159462476084840576_R_P
      bt%b_dense(5,2) = 2.554803830184942319751681600273709148641_R_P
      bt%b_dense(5,3) = -6.399112377351016714975061313754965467093_R_P
      bt%b_dense(5,4) = 3.521932367920791376355455185179369525999_R_P
      bt%b_dense(6,2) = -1.374424114218602541660381909993020084934_R_P
      bt%b_dense(6,3) = 3.272657752246728892844573343795563979392_R_P
      bt%b_dense(6,4) = -1.767281257075745398803239052850162942077_R_P
      bt%b_dense(7,2) = 1.382468931778143561786023298575381300671_R_P
      bt%b_dense(7,3) = -3.764937863556287123572046597150762601342_R_P
      bt%b_dense(7,4) = 2.382468931778143561786023298575381300671_R_P
   case(SCHEME_CALVO_65)
      ! Calvo, Montijano & Rández (1990, Comput. Math. Appl. 20, 15), 6(5), their published rationals (order
      ! conditions met to 1.1e-15: notes/foodie-port-check.txt); first same as last: a(9,:) = b
      bt = zero_tableau(9_I4P, 6_I4P)
      allocate(bt%b_hat(9)) ; bt%b_hat = 0._R_P
      bt%embedded_order = 5_I4P
      bt%a(2,1) = 2._R_P/15._R_P
      bt%a(3,1) = 1._R_P/20._R_P
      bt%a(3,2) = 3._R_P/20._R_P
      bt%a(4,1) = 3._R_P/40._R_P
      bt%a(4,3) = 9._R_P/40._R_P
      bt%a(5,1) = 86727015._R_P/196851553._R_P
      bt%a(5,2) = -60129073._R_P/52624712._R_P
      bt%a(5,3) = 957436434._R_P/1378352377._R_P
      bt%a(5,4) = 83886832._R_P/147842441._R_P
      bt%a(6,1) = -86860849._R_P/45628967._R_P
      bt%a(6,2) = 111022885._R_P/25716487._R_P
      bt%a(6,3) = 108046682._R_P/101167669._R_P
      bt%a(6,4) = -141756746._R_P/36005461._R_P
      bt%a(6,5) = 73139862._R_P/60170633._R_P
      bt%a(7,1) = 77759591._R_P/16096467._R_P
      bt%a(7,2) = -49252809._R_P/6452555._R_P
      bt%a(7,3) = -381680111._R_P/51572984._R_P
      bt%a(7,4) = 879269579._R_P/66788831._R_P
      bt%a(7,5) = -90453121._R_P/33722162._R_P
      bt%a(7,6) = 111179552._R_P/157155827._R_P
      bt%a(8,1) = 237564263._R_P/39280295._R_P
      bt%a(8,2) = -100523239._R_P/10677940._R_P
      bt%a(8,3) = -265574846._R_P/27330247._R_P
      bt%a(8,4) = 317978411._R_P/18988713._R_P
      bt%a(8,5) = -124494385._R_P/35453627._R_P
      bt%a(8,6) = 86822444._R_P/100138635._R_P
      bt%a(8,7) = -12873523._R_P/724232625._R_P
      bt%a(9,1) = 17572349._R_P/289262523._R_P
      bt%a(9,3) = 57513011._R_P/201864250._R_P
      bt%a(9,4) = 15587306._R_P/354501571._R_P
      bt%a(9,5) = 71783021._R_P/234982865._R_P
      bt%a(9,6) = 29672000._R_P/180480167._R_P
      bt%a(9,7) = 65567621._R_P/127060952._R_P
      bt%a(9,8) = -79074570._R_P/210557597._R_P
      bt%b(1) = 17572349._R_P/289262523._R_P
      bt%b(3) = 57513011._R_P/201864250._R_P
      bt%b(4) = 15587306._R_P/354501571._R_P
      bt%b(5) = 71783021._R_P/234982865._R_P
      bt%b(6) = 29672000._R_P/180480167._R_P
      bt%b(7) = 65567621._R_P/127060952._R_P
      bt%b(8) = -79074570._R_P/210557597._R_P
      bt%b_hat(1) = 15231665._R_P/510830334._R_P
      bt%b_hat(3) = 59452991._R_P/116050448._R_P
      bt%b_hat(4) = -28398517._R_P/122437738._R_P
      bt%b_hat(5) = 56673824._R_P/137010559._R_P
      bt%b_hat(6) = 68003849._R_P/426673583._R_P
      bt%b_hat(7) = 7097631._R_P/37564021._R_P
      bt%b_hat(8) = -71226429._R_P/583093742._R_P
      bt%b_hat(9) = 1._R_P/20._R_P
      bt%c(2) = 2._R_P/15._R_P
      bt%c(3) = 1._R_P/5._R_P
      bt%c(4) = 3._R_P/10._R_P
      bt%c(5) = 14._R_P/25._R_P
      bt%c(6) = 19._R_P/25._R_P
      bt%c(7) = 35226607._R_P/35688279._R_P
      bt%c(8) = 1._R_P
      bt%c(9) = 1._R_P
   case(SCHEME_FEAGIN_108)
      ! Feagin (2007, IAENG Conf. on Scientific Computing), 10(8), to FOODIE's 21 digits (order conditions met to
      ! 2e-21: notes/foodie-port-check.txt)
      bt = zero_tableau(17_I4P, 10_I4P)
      allocate(bt%b_hat(17)) ; bt%b_hat = 0._R_P
      bt%embedded_order = 8_I4P
      bt%a(2,1) = 0.1_R_P
      bt%a(3,1) = -0.915176561375291440520_R_P
      bt%a(3,2) = 1.454534402178273228052_R_P
      bt%a(4,1) = 0.202259190301118170324_R_P
      bt%a(4,3) = 0.606777570903354510974_R_P
      bt%a(5,1) = 0.184024714708643575149_R_P
      bt%a(5,3) = 0.197966831227192369068_R_P
      bt%a(5,4) = -0.072954784731363262918_R_P
      bt%a(6,1) = 0.087900734020668133731_R_P
      bt%a(6,4) = 0.410459702520260645318_R_P
      bt%a(6,5) = 0.482713753678866489204_R_P
      bt%a(7,1) = 0.085970050490246030218_R_P
      bt%a(7,4) = 0.330885963040722183948_R_P
      bt%a(7,5) = 0.489662957309450192844_R_P
      bt%a(7,6) = -0.073185637507085073678_R_P
      bt%a(8,1) = 0.120930449125333720660_R_P
      bt%a(8,5) = 0.260124675758295622809_R_P
      bt%a(8,6) = 0.032540262154909133015_R_P
      bt%a(8,7) = -0.059578021181736100156_R_P
      bt%a(9,1) = 0.110854379580391483508_R_P
      bt%a(9,6) = -0.060576148825500558762_R_P
      bt%a(9,7) = 0.321763705601778390100_R_P
      bt%a(9,8) = 0.510485725608063031577_R_P
      bt%a(10,1) = 0.112054414752879004829_R_P
      bt%a(10,6) = -0.144942775902865915672_R_P
      bt%a(10,7) = -0.333269719096256706589_R_P
      bt%a(10,8) = 0.499269229556880061353_R_P
      bt%a(10,9) = 0.509504608929686104236_R_P
      bt%a(11,1) = 0.113976783964185986138_R_P
      bt%a(11,6) = -0.076881336420335693858_R_P
      bt%a(11,7) = 0.239527360324390649107_R_P
      bt%a(11,8) = 0.397774662368094639047_R_P
      bt%a(11,9) = 0.010755895687360745555_R_P
      bt%a(11,10) = -0.327769124164018874147_R_P
      bt%a(12,1) = 0.079831452828019604635_R_P
      bt%a(12,6) = -0.052032968680060307651_R_P
      bt%a(12,7) = -0.057695414616854888173_R_P
      bt%a(12,8) = 0.194781915712104164976_R_P
      bt%a(12,9) = 0.145384923188325069727_R_P
      bt%a(12,10) = -0.078294271035167077755_R_P
      bt%a(12,11) = -0.114503299361098912184_R_P
      bt%a(13,1) = 0.985115610164857280120_R_P
      bt%a(13,4) = 0.330885963040722183948_R_P
      bt%a(13,5) = 0.489662957309450192844_R_P
      bt%a(13,6) = -1.378964865748435675821_R_P
      bt%a(13,7) = -0.861164195027635666673_R_P
      bt%a(13,8) = 5.784288136375372200229_R_P
      bt%a(13,9) = 3.288077619851035668904_R_P
      bt%a(13,10) = -2.386339050931363840134_R_P
      bt%a(13,11) = -3.254793424836439186545_R_P
      bt%a(13,12) = -2.163435416864229823539_R_P
      bt%a(14,1) = 0.895080295771632891049_R_P
      bt%a(14,3) = 0.197966831227192369068_R_P
      bt%a(14,4) = -0.072954784731363262918_R_P
      bt%a(14,6) = -0.851236239662007619739_R_P
      bt%a(14,7) = 0.398320112318533301719_R_P
      bt%a(14,8) = 3.639372631810356060294_R_P
      bt%a(14,9) = 1.548228770398303223653_R_P
      bt%a(14,10) = -2.122217147040537160260_R_P
      bt%a(14,11) = -1.583503985453261727133_R_P
      bt%a(14,12) = -1.715616082859362649220_R_P
      bt%a(14,13) = -0.024403640575012745213_R_P
      bt%a(15,1) = -0.915176561375291440520_R_P
      bt%a(15,2) = 1.454534402178273228052_R_P
      bt%a(15,5) = -0.777333643644968233538_R_P
      bt%a(15,7) = -0.091089566215517606959_R_P
      bt%a(15,13) = 0.091089566215517606959_R_P
      bt%a(15,14) = 0.777333643644968233538_R_P
      bt%a(16,1) = 0.1_R_P
      bt%a(16,3) = -0.157178665799771163367_R_P
      bt%a(16,15) = 0.157178665799771163367_R_P
      bt%a(17,1) = 0.181781300700095283888_R_P
      bt%a(17,2) = 0.675_R_P
      bt%a(17,3) = 0.342758159847189839942_R_P
      bt%a(17,5) = 0.259111214548322744512_R_P
      bt%a(17,6) = -0.358278966717952089048_R_P
      bt%a(17,7) = -1.045948959408833060950_R_P
      bt%a(17,8) = 0.930327845415626983292_R_P
      bt%a(17,9) = 1.779509594317081024461_R_P
      bt%a(17,10) = 0.1_R_P
      bt%a(17,11) = -0.282547569539044081612_R_P
      bt%a(17,12) = -0.159327350119972549169_R_P
      bt%a(17,13) = -0.145515894647001510860_R_P
      bt%a(17,14) = -0.259111214548322744512_R_P
      bt%a(17,15) = -0.342758159847189839942_R_P
      bt%a(17,16) = -0.675_R_P
      bt%b(1) = 0.033333333333333333333_R_P
      bt%b(2) = 0.025_R_P
      bt%b(3) = 0.033333333333333333333_R_P
      bt%b(5) = 0.05_R_P
      bt%b(7) = 0.04_R_P
      bt%b(9) = 0.189237478148923490158_R_P
      bt%b(10) = 0.277429188517743176508_R_P
      bt%b(11) = 0.277429188517743176508_R_P
      bt%b(12) = 0.189237478148923490158_R_P
      bt%b(13) = -0.04_R_P
      bt%b(14) = -0.05_R_P
      bt%b(15) = -0.033333333333333333333_R_P
      bt%b(16) = -0.025_R_P
      bt%b(17) = 0.033333333333333333333_R_P
      bt%b_hat(1) = 0.033333333333333333333_R_P
      bt%b_hat(2) = 1._R_P/36._R_P
      bt%b_hat(3) = 0.033333333333333333333_R_P
      bt%b_hat(5) = 0.05_R_P
      bt%b_hat(7) = 0.04_R_P
      bt%b_hat(9) = 0.189237478148923490158_R_P
      bt%b_hat(10) = 0.277429188517743176508_R_P
      bt%b_hat(11) = 0.277429188517743176508_R_P
      bt%b_hat(12) = 0.189237478148923490158_R_P
      bt%b_hat(13) = -0.04_R_P
      bt%b_hat(14) = -0.05_R_P
      bt%b_hat(15) = -0.033333333333333333333_R_P
      bt%b_hat(16) = -1._R_P/36._R_P
      bt%b_hat(17) = 0.033333333333333333333_R_P
      bt%c(2) = 0.1_R_P
      bt%c(3) = 0.539357840802981787532_R_P
      bt%c(4) = 0.809036761204472681298_R_P
      bt%c(5) = 0.309036761204472681298_R_P
      bt%c(6) = 0.981074190219795268254_R_P
      bt%c(7) = 0.833333333333333333333_R_P
      bt%c(8) = 0.354017365856802376329_R_P
      bt%c(9) = 0.882527661964732346425_R_P
      bt%c(10) = 0.642615758240322548157_R_P
      bt%c(11) = 0.357384241759677451842_R_P
      bt%c(12) = 0.117472338035267653574_R_P
      bt%c(13) = 0.833333333333333333333_R_P
      bt%c(14) = 0.309036761204472681298_R_P
      bt%c(15) = 0.539357840802981787532_R_P
      bt%c(16) = 0.1_R_P
      bt%c(17) = 1._R_P
   case default
      block
         integer(I4P) :: s
         s = lssp_stages(scheme)
         if (s > 0_I4P) then
            bt = lssp_tableau(s, lssp_order_s(scheme))
            bt%ssp_coefficient = ssp_coefficient(shu_osher(scheme))
         elseif (rkc_stages_of(scheme) > 0_I4P) then
            bt = rkc_tableau(rkc(scheme))
         else ! the tableaux of #11, generated from their papers' coefficients (notes/methods-check.py)
            bt = butcher_fixed(scheme)
            if (bt%stages == 0_I4P) bt = butcher_pairs(scheme)
            if (bt%stages == 0_I4P) bt = butcher_dirk(scheme) ! the DIRKs of #13 (implicit: is_explicit false)
            if (bt%stages == 0_I4P) bt = butcher_imex(scheme) ! the IMEX pairs of #13 (is_additive)
            if (bt%stages == 0_I4P) bt = butcher_firk(scheme) ! the fully implicit schemes of #17 (is_fully_implicit)
         endif
      endblock
   endselect
   endfunction butcher

   pure function lssp_name(s, order_s) result(name)
   !< The name of the linear-SSP scheme of s stages: `lssp-<s>` (order s) or `lssp-<s>-1` (order s - 1); '' when s is
   !< out of 2..LSSP_MAX_STAGES.
   integer(I4P), intent(in)  :: s       !< Stages.
   logical,      intent(in)  :: order_s !< Order s (else s - 1).
   character(:), allocatable :: name    !< Name.
   character(8)              :: digits  !< s as text.

   name = ''
   if (s < 2_I4P .or. s > LSSP_MAX_STAGES) return
   write(digits, '(I0)') s
   name = 'lssp-'//trim(digits)
   if (.not. order_s) name = name//'-1'
   endfunction lssp_name

   pure function lssp_stages(scheme) result(s)
   !< The stage count of a linear-SSP name (`lssp-<s>` or `lssp-<s>-1`, 2 <= s <= LSSP_MAX_STAGES), 0 for any other
   !< name.
   character(*), intent(in)  :: scheme !< Scheme name.
   integer(I4P)              :: s      !< Stages, 0 if not a linear-SSP name.
   character(:), allocatable :: name, rest !< Trimmed name, its part after the prefix.
   integer                   :: ios, dash  !< I/O status, position of a second dash.
   integer(I4P)              :: n          !< The digits read.

   s = 0_I4P
   name = trim(adjustl(scheme))
   if (len(name) < 6) return
   if (name(1:5) /= 'lssp-') return
   rest = name(6:)
   dash = index(rest, '-')
   if (dash > 0) then
      if (rest(dash:) /= '-1') return
      rest = rest(:dash-1)
   endif
   if (len(rest) == 0 .or. verify(rest, '0123456789') /= 0) return
   read(rest, *, iostat=ios) n
   if (ios /= 0) return
   if (n < 2_I4P .or. n > LSSP_MAX_STAGES) return
   if (lssp_name(n, dash == 0) /= name) return ! no leading zeros
   s = n
   endfunction lssp_stages

   pure function lssp_order_s(scheme) result(order_s)
   !< True for `lssp-<s>` (order s), false for `lssp-<s>-1` (order s - 1); meaningful when lssp_stages(scheme) > 0.
   character(*), intent(in) :: scheme  !< Scheme name.
   logical                  :: order_s !< Order s.

   order_s = index(trim(adjustl(scheme)), '-', back=.true.) <= 5
   endfunction lssp_order_s

   pure function lssp_alpha(s, order_s) result(alpha)
   !< FOODIE's weights of the linear-SSP scheme of s stages (initialize_order_s, initialize_order_s_1), in R_P: the
   !< factorial of order s computed in the working real, not in a default integer (FOODIE's overflowed at 13 stages).
   integer(I4P), intent(in) :: s        !< Stages.
   logical,      intent(in) :: order_s  !< Order s (else s - 1).
   real(R_P)                :: alpha(s) !< Weights of the chain's states.
   integer(I4P)             :: i, j     !< Counters.

   alpha = 0._R_P
   if (order_s) then
      alpha(1) = 1._R_P
      do i=2, s
         alpha(i) = 1._R_P / product([(real(j, R_P), j=1, i)])
         do j=i-1, 2, -1
            alpha(j) = 1._R_P / real(j - 1, R_P) * alpha(j-1)
         enddo
         alpha(1) = 1._R_P - sum(alpha(2:i))
      enddo
   else
      alpha(2) = 1._R_P
      do i=3, s
         alpha(i) = 2._R_P / real(i, R_P) * alpha(i-1)
         do j=i-1, 2, -1
            alpha(j) = 2._R_P / real(j - 1, R_P) * alpha(j-1)
         enddo
         alpha(1) = 1._R_P - sum(alpha(2:i))
      enddo
   endif
   endfunction lssp_alpha

   pure function lssp_tableau(s, order_s) result(bt)
   !< The Butcher tableau of a linear-SSP scheme: stage k is k - 1 Euler steps of theta dt (theta = 1, or 1/2 for the
   !< order s - 1 variant), so a(k,j) = theta for j < k and c_k = theta (k - 1); the step is sum_{k<s} alpha_k Y_k +
   !< alpha_s (Y_s + theta dt R_s), so b_j = theta (sum_{j<k<s} alpha_k + alpha_s) for j < s and b_s = theta alpha_s.
   integer(I4P), intent(in) :: s       !< Stages.
   logical,      intent(in) :: order_s !< Order s (else s - 1).
   type(butcher_tableau)    :: bt      !< Tableau.
   real(R_P)                :: alpha(s), theta !< Weights; the Euler step's fraction.
   integer(I4P)             :: j, k    !< Counters.

   alpha = lssp_alpha(s, order_s)
   theta = merge(1._R_P, 0.5_R_P, order_s)
   bt = zero_tableau(s, merge(s, s - 1_I4P, order_s))
   do k=2, s
      bt%a(k,1:k-1) = theta
      bt%c(k) = theta * real(k - 1, R_P)
   enddo
   do j=1, s - 1
      bt%b(j) = theta * (sum(alpha(j+1:s-1)) + alpha(s))
   enddo
   bt%b(s) = theta * alpha(s)
   endfunction lssp_tableau

   pure function shu_osher(scheme) result(so)
   !< Shu–Osher form of a scheme published in it (euler, ssp-22, ssp-33, ssp-43, ssp-53, ssp-54, ssp-104, jiang-shu-4).
   character(*), intent(in) :: scheme !< Scheme name.
   type(shu_osher_form)     :: so     !< Shu–Osher form (0 stages if the scheme has none).
   integer(I4P)             :: i      !< Counter.

   select case(trim(adjustl(scheme)))
   case(SCHEME_EULER, SCHEME_SSP_22, SCHEME_SSP_33, SCHEME_SSP_43)
      so = shu_osher_from_2r(shu_osher_2r(scheme))
   case(SCHEME_SSP_53)
      ! Ruuth (2006, Math. Comp. 75, 183, Table 2, s = 5), the globally optimal SSP(5,3), 15 decimals (his preprint):
      ! SSP coefficient 2.65062919143939, order conditions met to 5e-16 (notes/methods/ssp-53.json). Spiteri & Ruuth's
      ! 2002 digits of SSP(5,3) meet them to 3e-10 only (notes/methods/rejected/).
      so = zero_shu_osher(5_I4P)
      so%alpha(2,1) = 1._R_P ; so%beta(2,1) = 0.377268915331368_R_P
      so%alpha(3,2) = 1._R_P ; so%beta(3,2) = 0.377268915331368_R_P
      so%alpha(4,1) = 0.355909775063327_R_P ; so%alpha(4,3) = 0.644090224936674_R_P
      so%beta(4,3) = 0.242995220537396_R_P
      so%alpha(5,1) = 0.367933791638137_R_P ; so%alpha(5,4) = 0.632066208361863_R_P
      so%beta(5,4) = 0.23845893284629_R_P
      so%alpha(6,3) = 0.237593836598569_R_P ; so%alpha(6,5) = 0.762406163401431_R_P
      so%beta(6,5) = 0.287632146308408_R_P
   case(SCHEME_SSP_63)
      ! Ruuth (2006, Math. Comp. 75, 183, Table 1, s = 6, p. 196), the globally optimal SSP(6,3), 15 decimals: SSP
      ! coefficient 3.51839230899685, order conditions met to 1.6e-15 (notes/methods/ssp-63.json)
      so = zero_shu_osher(6_I4P)
      so%alpha(2,1) = 1._R_P ; so%beta(2,1) = 0.284220721334261_R_P
      so%alpha(3,2) = 1._R_P ; so%beta(3,2) = 0.284220721334261_R_P
      so%alpha(4,3) = 1._R_P ; so%beta(4,3) = 0.284220721334261_R_P
      so%alpha(5,1) = 0.476769811285196_R_P ; so%alpha(5,2) = 0.098511733286064_R_P
      so%alpha(5,4) = 0.424718455428740_R_P ; so%beta(5,4) = 0.120713785765930_R_P
      so%alpha(6,5) = 1._R_P ; so%beta(6,5) = 0.284220721334261_R_P
      so%alpha(7,3) = 0.155221702560091_R_P ; so%alpha(7,6) = 0.844778297439909_R_P
      so%beta(7,6) = 0.240103497065900_R_P
   case(SCHEME_SSPRK_93, SCHEME_SSPRK_163)
      ! Ketcheson (2008, SIAM J. Sci. Comput. 30, 2113, Theorem 3, eq. 3.10), SSPRK(n^2,3), C = n^2 - n = r: Euler
      ! steps of dt/r, but the stage n(n+1)/2, the combination (n-1)/(2n-1) of the Euler step and n/(2n-1) of the
      ! stage (n-1)(n-2)/2 + 1 (Shu-Osher rows: stage i+1 of SELAH is the paper's y_i, y_0 = u^n)
      block
         integer(I4P) :: n, s, r, m, kc
         n = merge(3_I4P, 4_I4P, trim(adjustl(scheme)) == SCHEME_SSPRK_93)
         s = n * n ; r = s - n ; m = (n - 1_I4P) * (n - 2_I4P) / 2_I4P ; kc = n * (n + 1_I4P) / 2_I4P
         so = zero_shu_osher(s)
         do i=2, s+1
            so%alpha(i,i-1) = 1._R_P
            so%beta(i,i-1) = 1._R_P / real(r, R_P)
         enddo
         so%alpha(kc+1,kc) = real(n - 1_I4P, R_P) / real(2_I4P * n - 1_I4P, R_P)
         so%beta(kc+1,kc) = real(n - 1_I4P, R_P) / real((2_I4P * n - 1_I4P) * r, R_P)
         so%alpha(kc+1,m+1) = real(n, R_P) / real(2_I4P * n - 1_I4P, R_P)
      endblock
   case(SCHEME_JIANG_SHU_4)
      ! Jiang & Shu (1996, J. Comput. Phys. 126, 202, eq. 1.4): the classical rk4 written in Shu-Osher form, alpha(5,1) =
      ! -1/3 < 0, hence not SSP (coefficient 0); it needs every stage (no form with fewer registers than Butcher's)
      so = zero_shu_osher(4_I4P)
      so%alpha(2,1) = 1._R_P ; so%beta(2,1) = 1._R_P/2._R_P
      so%alpha(3,1) = 1._R_P ; so%beta(3,2) = 1._R_P/2._R_P
      so%alpha(4,1) = 1._R_P ; so%beta(4,3) = 1._R_P
      so%alpha(5,1) = -1._R_P/3._R_P ; so%alpha(5,2) = 1._R_P/3._R_P ; so%alpha(5,3) = 2._R_P/3._R_P
      so%alpha(5,4) = 1._R_P/3._R_P ; so%beta(5,4) = 1._R_P/6._R_P
   case(SCHEME_SSP_54)
      ! Spiteri & Ruuth (2002, SIAM J. Numer. Anal. 40, 469), SSP coefficient 1.508; the 15 digits printed by
      ! Isherwood, Grant & Gottlieb (2018, arXiv:1810.04800, section 4), as in ADAM's ssp_tableau. Every coefficient is
      ! non-negative and each row of alpha sums to 1.
      so = zero_shu_osher(5_I4P)
      so%alpha(2,1) = 1._R_P
      so%beta(2,1) = 0.391752226571890_R_P
      so%alpha(3,1) = 0.444370493651235_R_P ; so%alpha(3,2) = 0.555629506348765_R_P
      so%beta(3,2) = 0.368410593050371_R_P
      so%alpha(4,1) = 0.620101851488403_R_P ; so%alpha(4,3) = 0.379898148511597_R_P
      so%beta(4,3) = 0.251891774271694_R_P
      so%alpha(5,1) = 0.178079954393132_R_P ; so%alpha(5,4) = 0.821920045606868_R_P
      so%beta(5,4) = 0.544974750228521_R_P
      so%alpha(6,3) = 0.517231671970585_R_P ; so%alpha(6,4) = 0.096059710526147_R_P
      so%alpha(6,5) = 0.386708617503268_R_P
      so%beta(6,4) = 0.063692468666290_R_P ; so%beta(6,5) = 0.226007483236906_R_P
   case(SCHEME_SSP_104)
      ! Ketcheson (2008, SIAM J. Sci. Comput. 30, 2113), SSPRK(10,4), SSP coefficient 6. Its low-storage recipe, with
      ! u^n = Y1: five forward-Euler steps of dt/6; q2 = (u^n + 9 q1)/25 and q1 = 15 q2 - 5 q1; four more Euler steps;
      ! u^{n+1} = q2 + 3/5 q1 + dt/10 F(q1). Written as Shu–Osher stages, the stage after the fifth Euler step is
      ! Y6 = 3/5 Y1 + 2/5 Y5 + dt/15 F(Y5) and u^{n+1} = Y11 = 1/25 Y1 + 9/25 Y5 + 3/5 Y10 + dt (3/50 F(Y5) + 1/10 F(Y10)).
      so = zero_shu_osher(10_I4P)
      do i=2, 5
         so%alpha(i,i-1) = 1._R_P
         so%beta(i,i-1) = 1._R_P/6._R_P
      enddo
      so%alpha(6,1) = 3._R_P/5._R_P ; so%alpha(6,5) = 2._R_P/5._R_P
      so%beta(6,5) = 1._R_P/15._R_P
      do i=7, 10
         so%alpha(i,i-1) = 1._R_P
         so%beta(i,i-1) = 1._R_P/6._R_P
      enddo
      so%alpha(11,1) = 1._R_P/25._R_P ; so%alpha(11,5) = 9._R_P/25._R_P ; so%alpha(11,10) = 3._R_P/5._R_P
      so%beta(11,5) = 3._R_P/50._R_P ; so%beta(11,10) = 1._R_P/10._R_P
   case(SCHEME_SSPRK_32, SCHEME_SSPRK_42, SCHEME_SSPRK_52, SCHEME_SSPRK_62, SCHEME_SSPRK_72, SCHEME_SSPRK_82, &
        SCHEME_SSPRK_92, SCHEME_SSPRK_102, SCHEME_SSPRK_112, SCHEME_SSPRK_122, SCHEME_SSPRK_132, SCHEME_SSPRK_142, &
        SCHEME_SSPRK_152, SCHEME_SSPRK_162)
      so = shu_osher_from_2r(shu_osher_2r(scheme))
   case default
      block
         integer(I4P) :: s, k
         real(R_P)    :: alpha(LSSP_MAX_STAGES), theta
         s = lssp_stages(scheme)
         if (s > 0_I4P) then ! u(k+1) = u(k) + theta dt F(u(k)), k < s; u(s+1) = sum alpha_k u(k) + alpha_s theta dt F(u(s))
            alpha(1:s) = lssp_alpha(s, lssp_order_s(scheme))
            theta = merge(1._R_P, 0.5_R_P, lssp_order_s(scheme))
            so = zero_shu_osher(s)
            do k=2, s
               so%alpha(k,k-1) = 1._R_P ; so%beta(k,k-1) = theta
            enddo
            so%alpha(s+1,1:s) = alpha(1:s) ; so%beta(s+1,s) = theta * alpha(s)
         endif
      endblock
   endselect
   endfunction shu_osher

   pure function shu_osher_2r(scheme) result(r)
   !< Two-register Shu–Osher form (euler, ssp-22, ssp-33: ADAM's `runge-kutta-1/2/3` ark, brk, crk; ssp-43).
   character(*), intent(in) :: scheme !< Scheme name.
   type(shu_osher_2r_form)  :: r      !< Two-register form (0 stages if the scheme has none).

   select case(trim(adjustl(scheme)))
   case(SCHEME_EULER)
      r = shu_osher_2r_form(stages=1_I4P, a=[1._R_P], b=[0._R_P], c=[1._R_P])
   case(SCHEME_SSP_22)
      r = shu_osher_2r_form(stages=2_I4P, a=[1._R_P, 0.5_R_P], b=[0._R_P, 0.5_R_P], c=[1._R_P, 0.5_R_P])
   case(SCHEME_SSP_33)
      r = shu_osher_2r_form(stages=3_I4P, a=[1._R_P, 0.75_R_P, 1._R_P/3._R_P], b=[0._R_P, 0.25_R_P, 2._R_P/3._R_P], &
                            c=[1._R_P, 0.25_R_P, 2._R_P/3._R_P])
   case(SCHEME_SSPRK_32, SCHEME_SSPRK_42, SCHEME_SSPRK_52, SCHEME_SSPRK_62, SCHEME_SSPRK_72, SCHEME_SSPRK_82, &
        SCHEME_SSPRK_92, SCHEME_SSPRK_102, SCHEME_SSPRK_112, SCHEME_SSPRK_122, SCHEME_SSPRK_132, SCHEME_SSPRK_142, &
        SCHEME_SSPRK_152, SCHEME_SSPRK_162)
      ! Ketcheson (2008, eq. 3.8 and Pseudocode 1), SSPRK(s,2), C = s - 1: s - 1 Euler steps of dt/(s-1), then
      ! u^{n+1} = u^n/s + (s-1)/s (q + dt/(s-1) F(q))
      block ! local arrays filled element by element: nvfortran 26.9 stops (an internal error, "nonconstant array lower
         integer(I4P)           :: s          ! bound") on a constructor nesting implied-do loops of a run-time length,
         real(R_P), allocatable :: va(:), vb(:), vc(:) ! and ifx refuses an allocate of the result's components here
         s = ssprk2_stages(scheme)
         allocate(va(s), vb(s), vc(s))
         va = 0._R_P ; vb = 1._R_P ; vc = 1._R_P / real(s - 1_I4P, R_P)
         va(1) = 1._R_P ; vb(1) = 0._R_P
         va(s) = 1._R_P / real(s, R_P) ; vb(s) = real(s - 1_I4P, R_P) / real(s, R_P) ; vc(s) = 1._R_P / real(s, R_P)
         r = shu_osher_2r_form(stages=s, a=va, b=vb, c=vc)
      endblock
   case(SCHEME_SSP_43)
      ! Kraaijevanger's SSP(4,3): Y2 = Y1 + dt/2 F(Y1), Y3 = Y2 + dt/2 F(Y2), Y4 = 2/3 Y1 + 1/3 Y3 + dt/6 F(Y3),
      ! Y5 = Y4 + dt/2 F(Y4) (Spiteri & Ruuth 2002, Table A.1)
      r = shu_osher_2r_form(stages=4_I4P, a=[1._R_P, 0._R_P, 2._R_P/3._R_P, 0._R_P], &
                            b=[0._R_P, 1._R_P, 1._R_P/3._R_P, 1._R_P], c=[0.5_R_P, 0.5_R_P, 1._R_P/6._R_P, 0.5_R_P])
   endselect
   endfunction shu_osher_2r

   pure function rkc_name(kind, s) result(name)
   !< The name of the Runge-Kutta-Chebyshev scheme `RKC<kind>` of s stages, `rkc<kind>-<s>`; '' out of range.
   integer(I4P), intent(in)  :: kind   !< 1 or 2.
   integer(I4P), intent(in)  :: s      !< Stages.
   character(:), allocatable :: name   !< Name.
   character(8)              :: digits !< s as text.

   name = ''
   if (s < 2_I4P .or. s > RKC_MAX_STAGES .or. (kind /= 1_I4P .and. kind /= 2_I4P)) return
   write(digits, '(I0)') s
   name = 'rkc'//achar(48 + kind)//'-'//trim(digits)
   endfunction rkc_name

   pure function rkc_kind_of(scheme) result(kind)
   !< 1 or 2 for the name of an RKC1 or RKC2 scheme (`rkc1-<s>`, `rkc2-<s>`, 2 <= s <= RKC_MAX_STAGES), 0 otherwise.
   character(*), intent(in)  :: scheme !< Scheme name.
   integer(I4P)              :: kind   !< 1, 2 or 0.
   character(:), allocatable :: name   !< Trimmed name.

   kind = 0_I4P
   name = trim(adjustl(scheme))
   if (rkc_stages_of(name) > 0_I4P) kind = iachar(name(4:4)) - 48_I4P
   endfunction rkc_kind_of

   pure function rkc_stages_of(scheme) result(s)
   !< The stage count of an RKC name (`rkc1-<s>`, `rkc2-<s>`, 2 <= s <= RKC_MAX_STAGES), 0 for any other name.
   character(*), intent(in)  :: scheme !< Scheme name.
   integer(I4P)              :: s      !< Stages, 0 if not an RKC name.
   character(:), allocatable :: name   !< Trimmed name.
   integer                   :: ios    !< I/O status.
   integer(I4P)              :: n, k   !< The digits read, the kind.

   s = 0_I4P
   name = trim(adjustl(scheme))
   if (len(name) < 6) return
   if (name(1:3) /= 'rkc' .or. name(5:5) /= '-') return
   if (name(4:4) /= '1' .and. name(4:4) /= '2') return
   if (verify(name(6:), '0123456789') /= 0) return
   read(name(6:), *, iostat=ios) n
   if (ios /= 0) return
   k = iachar(name(4:4)) - 48
   if (rkc_name(k, n) /= name) return ! in range, no leading zeros
   s = n
   endfunction rkc_stages_of

   pure function rkc(scheme) result(f)
   !< The coefficients of an RKC scheme (selah_schemes_chebyshev); 0 stages for any other name.
   character(*), intent(in) :: scheme !< Scheme name.
   type(rkc_form)           :: f      !< Coefficients.

   if (rkc_stages_of(scheme) == 0_I4P) return
   f = rkc_coefficients(rkc_kind_of(scheme), rkc_stages_of(scheme))
   endfunction rkc

   pure function rkc_stages(kind, rho_dt, safety) result(s)
   !< The stage count of `RKC<kind>` for a step whose spectral radius times dt is rho_dt (#14, D5): the smallest s with
   !< beta(s) >= safety rho_dt, 2 <= s <= RKC_MAX_STAGES; 0 when even s = RKC_MAX_STAGES is too short (the caller then
   !< lowers dt). Host scalar arithmetic on the typed limits: no recurrence, nothing on the device. The caller's rho is
   !< a bound of the real spectrum of its residual's Jacobian (Gershgorin's, or 4 nu / h^2 per direction for central
   !< diffusion); safety > 1 (default 1) when it is an estimate.
   integer(I4P), intent(in)           :: kind   !< 1 (RKC1) or 2 (RKC2).
   real(R_P),    intent(in)           :: rho_dt !< rho(J) dt, >= 0.
   real(R_P),    intent(in), optional :: safety !< The margin on beta (default 1).
   integer(I4P)                       :: s      !< Stages, 0 if none is long enough.
   type(rkc_form)                     :: f      !< Coefficients of a candidate.
   real(R_P)                          :: need   !< safety rho_dt.
   integer(I4P)                       :: n      !< Candidate.

   s = 0_I4P
   if (kind /= 1_I4P .and. kind /= 2_I4P) return
   need = rho_dt
   if (present(safety)) need = safety * rho_dt
   do n=2, RKC_MAX_STAGES
      f = rkc_coefficients(kind, n)
      if (f%beta >= need) then
         s = n
         return
      endif
   enddo
   endfunction rkc_stages

   pure function rkc_tableau(f) result(bt)
   !< The Butcher arrays of an RKC recurrence: stage i evaluates F at Y_{i-1}, so row i of A holds Y_{i-1}'s weights
   !< of F(Y_0..Y_{i-2}), and b holds Y_s's.
   type(rkc_form), intent(in) :: f       !< Coefficients.
   type(butcher_tableau)      :: bt      !< Tableau.
   real(R_P)                  :: w(0:f%stages, f%stages) !< Y_j's weights of F(Y_0..Y_{s-1}).
   integer(I4P)               :: i, j    !< Counters.

   bt = zero_tableau(f%stages, f%kind)
   w = 0._R_P
   w(1,1) = f%mut(1)
   do j=2, f%stages
      w(j,:) = f%mu(j) * w(j-1,:) + f%nu(j) * w(j-2,:)
      w(j,j) = w(j,j) + f%mut(j)
      w(j,1) = w(j,1) + f%gamt(j)
   enddo
   do i=2, f%stages
      bt%a(i,1:i-1) = w(i-1,1:i-1)
      bt%c(i) = sum(w(i-1,1:i-1))
   enddo
   bt%b = w(f%stages,:)
   endfunction rkc_tableau

   pure function ketcheson_3s(scheme) result(f)
   !< The 3S* form of a scheme (#14 2.4), the coefficients as their sources print them (`notes/methods/<name>.json`, whose
   !< Butcher arrays notes' generator computes from these in 50 digits); 0 stages if the scheme has none.
   character(*), intent(in) :: scheme !< Scheme name.
   type(ketcheson_3s_form)  :: f      !< 3S* form.

   select case(trim(adjustl(scheme)))
   case('ketcheson-43-3s')
      call allocate_3s(f, 5_I4P)
      f%g1(1) = 0.000000000000000_R_P
      f%g1(2) = -0.497531095840104_R_P
      f%g1(3) = 1.010070514199942_R_P
      f%g1(4) = -3.196559004608766_R_P
      f%g1(5) = 1.717835630267259_R_P
      f%g2(1) = 1.000000000000000_R_P
      f%g2(2) = 1.384996869124138_R_P
      f%g2(3) = 3.878155713328178_R_P
      f%g2(4) = -2.324512951813145_R_P
      f%g2(5) = -0.514633322274467_R_P
      f%g3(1) = 0.000000000000000_R_P
      f%g3(2) = 0.000000000000000_R_P
      f%g3(3) = 0.000000000000000_R_P
      f%g3(4) = 1.642598936063715_R_P
      f%g3(5) = 0.188295940828347_R_P
      f%beta(1) = 0.075152045700771_R_P
      f%beta(2) = 0.211361016946069_R_P
      f%beta(3) = 1.100713347634329_R_P
      f%beta(4) = 0.728537814675568_R_P
      f%beta(5) = 0.393172889823198_R_P
      f%delta(1) = 1.000000000000000_R_P
      f%delta(2) = 0.081252332929194_R_P
      f%delta(3) = -1.083849060586449_R_P
      f%delta(4) = -1.096110881845602_R_P
      f%delta(5) = 2.859440022030827_R_P
   case('pkd-53-3s')
      call allocate_3s(f, 5_I4P)
      f%g1(1) = 0.0000000000000000e+00_R_P
      f%g1(2) = 2.5876919610938998e-01_R_P
      f%g1(3) = -1.3243708384977859e-01_R_P
      f%g1(4) = 5.0556648948362981e-02_R_P
      f%g1(5) = 5.6705507883024708e-01_R_P
      f%g2(1) = 1.0000000000000000e+00_R_P
      f%g2(2) = 5.5284013909611196e-01_R_P
      f%g2(3) = 6.7318513326032769e-01_R_P
      f%g2(4) = 2.8031054965521607e-01_R_P
      f%g2(5) = 5.5215115815918758e-01_R_P
      f%g3(1) = 0.0000000000000000e+00_R_P
      f%g3(2) = 0.0000000000000000e+00_R_P
      f%g3(3) = 0.0000000000000000e+00_R_P
      f%g3(4) = 2.7525797946334213e-01_R_P
      f%g3(5) = -8.9505445022148511e-01_R_P
      f%beta(1) = 2.3002859824852059e-01_R_P
      f%beta(2) = 3.0214498165167158e-01_R_P
      f%beta(3) = 8.0256010238856679e-01_R_P
      f%beta(4) = 4.3621618871511753e-01_R_P
      f%beta(5) = 1.1292705979513513e-01_R_P
      f%delta(1) = 1.0000000000000000e+00_R_P
      f%delta(2) = 3.4076878915216791e-01_R_P
      f%delta(3) = 3.4143871647890728e-01_R_P
      f%delta(4) = 7.2292984084963252e-01_R_P
      f%delta(5) = 0.0000000000000000e+00_R_P
   case('pkd-94-3s')
      call allocate_3s(f, 9_I4P)
      f%g1(1) = 0.0000000000000000e+00_R_P
      f%g1(2) = -4.6556413837561301e+00_R_P
      f%g1(3) = -7.7202649689034453e-01_R_P
      f%g1(4) = -4.0244202720632174e+00_R_P
      f%g1(5) = -2.1296873883702272e-02_R_P
      f%g1(6) = -2.4350219407769953e+00_R_P
      f%g1(7) = 1.9856336960249132e-02_R_P
      f%g1(8) = -2.8107894116913812e-01_R_P
      f%g1(9) = 1.6894354373677900e-01_R_P
      f%g2(1) = 1.0000000000000000e+00_R_P
      f%g2(2) = 2.4992627683300688e+00_R_P
      f%g2(3) = 5.8668202764174726e-01_R_P
      f%g2(4) = 1.2051419816240785e+00_R_P
      f%g2(5) = 3.4747937498564541e-01_R_P
      f%g2(6) = 1.3213458736302766e+00_R_P
      f%g2(7) = 3.1196363453264964e-01_R_P
      f%g2(8) = 4.3514189245414447e-01_R_P
      f%g2(9) = 2.3596980658341213e-01_R_P
      f%g3(1) = 0.0000000000000000e+00_R_P
      f%g3(2) = 0.0000000000000000e+00_R_P
      f%g3(3) = 0.0000000000000000e+00_R_P
      f%g3(4) = 7.6209857891449362e-01_R_P
      f%g3(5) = -1.9811817832965520e-01_R_P
      f%g3(6) = -6.2289587091629484e-01_R_P
      f%g3(7) = -3.7522475499063573e-01_R_P
      f%g3(8) = -3.3554373281046146e-01_R_P
      f%g3(9) = -4.5609629702116454e-02_R_P
      f%beta(1) = 2.8363432481011769e-01_R_P
      f%beta(2) = 9.7364980747486463e-01_R_P
      f%beta(3) = 3.3823592364196498e-01_R_P
      f%beta(4) = -3.5849518935750763e-01_R_P
      f%beta(5) = -4.1139587569859462e-03_R_P
      f%beta(6) = 1.4279689871485013e+00_R_P
      f%beta(7) = 1.8084680519536503e-02_R_P
      f%beta(8) = 1.6057708856060501e-01_R_P
      f%beta(9) = 2.9522267863254809e-01_R_P
      f%delta(1) = 1.0000000000000000e+00_R_P
      f%delta(2) = 1.2629238731608268e+00_R_P
      f%delta(3) = 7.5749675232391733e-01_R_P
      f%delta(4) = 5.1635907196195419e-01_R_P
      f%delta(5) = -2.7463346616574083e-02_R_P
      f%delta(6) = -4.3826743572318672e-01_R_P
      f%delta(7) = 1.2735870231839268e+00_R_P
      f%delta(8) = -6.2947382217730230e-01_R_P
      f%delta(9) = 0.0000000000000000e+00_R_P
   case('pkd-105-3s')
      call allocate_3s(f, 10_I4P)
      f%g1(1) = 0.0000000000000000e+00_R_P
      f%g1(2) = 4.0436600785287713e-01_R_P
      f%g1(3) = -8.5034274641295027e-01_R_P
      f%g1(4) = -6.9508941671218478e+00_R_P
      f%g1(5) = 9.2387652252320684e-01_R_P
      f%g1(6) = -2.5631780399589106e+00_R_P
      f%g1(7) = 2.5457448699988827e-01_R_P
      f%g1(8) = 3.1258317336761454e-01_R_P
      f%g1(9) = -7.0071148003175443e-01_R_P
      f%g1(10) = 4.8396209710057070e-01_R_P
      f%g2(1) = 1.0000000000000000e+00_R_P
      f%g2(2) = 6.8714670697294733e-01_R_P
      f%g2(3) = 1.0930247604585732e+00_R_P
      f%g2(4) = 3.2259753823377983e+00_R_P
      f%g2(5) = 1.0411537008416110e+00_R_P
      f%g2(6) = 1.2928214888638039e+00_R_P
      f%g2(7) = 7.3914627692888835e-01_R_P
      f%g2(8) = 1.2391292570651462e-01_R_P
      f%g2(9) = 1.8427534793568445e-01_R_P
      f%g2(10) = 5.7127889427161162e-02_R_P
      f%g3(1) = 0.0000000000000000e+00_R_P
      f%g3(2) = 0.0000000000000000e+00_R_P
      f%g3(3) = 0.0000000000000000e+00_R_P
      f%g3(4) = -2.3934051593398129e+00_R_P
      f%g3(5) = -1.9028544220991284e+00_R_P
      f%g3(6) = -2.8200422105835639e+00_R_P
      f%g3(7) = -1.8326984641282289e+00_R_P
      f%g3(8) = -2.1990945108072310e-01_R_P
      f%g3(9) = -4.0824306603783045e-01_R_P
      f%g3(10) = -1.3776697911236280e-01_R_P
      f%beta(1) = 2.5978835757039448e-01_R_P
      f%beta(2) = 1.7770088002098183e-02_R_P
      f%beta(3) = 2.4816366373161344e-01_R_P
      f%beta(4) = 7.9417368275785671e-01_R_P
      f%beta(5) = 3.8853912968701337e-01_R_P
      f%beta(6) = 1.4550516642704694e-01_R_P
      f%beta(7) = 1.5875173794655811e-01_R_P
      f%beta(8) = 1.6506056315937651e-01_R_P
      f%beta(9) = 2.1180932999328042e-01_R_P
      f%beta(10) = 1.5593923403495016e-01_R_P
      f%delta(1) = 1.0000000000000000e+00_R_P
      f%delta(2) = -1.3317784091400336e-01_R_P
      f%delta(3) = 8.2604227852898304e-01_R_P
      f%delta(4) = 1.5137004305165804e+00_R_P
      f%delta(5) = -1.3058100631721905e+00_R_P
      f%delta(6) = 3.0366787893355149e+00_R_P
      f%delta(7) = -1.4494582670831953e+00_R_P
      f%delta(8) = 3.8343138733685103e+00_R_P
      f%delta(9) = 4.1222939718018692e+00_R_P
      f%delta(10) = 0.0000000000000000e+00_R_P
   case('rdpk-32-3s')
      call allocate_3s(f, 5_I4P)
      f%g1(1) = 0.0000000000000000e+00_R_P
      f%g1(2) = 2.5876690703520788e-01_R_P
      f%g1(3) = -1.3243668739945030e-01_R_P
      f%g1(4) = 5.0556012314603993e-02_R_P
      f%g1(5) = 5.6705528079028777e-01_R_P
      f%g2(1) = 1.0000000000000000e+00_R_P
      f%g2(2) = 5.5284187451021605e-01_R_P
      f%g2(3) = 6.7318444003896738e-01_R_P
      f%g2(4) = 2.8031038045076351e-01_R_P
      f%g2(5) = 5.5215088735073936e-01_R_P
      f%g3(1) = 0.0000000000000000e+00_R_P
      f%g3(2) = 0.0000000000000000e+00_R_P
      f%g3(3) = 0.0000000000000000e+00_R_P
      f%g3(4) = 2.7525858134466369e-01_R_P
      f%g3(5) = -8.9505487092797853e-01_R_P
      f%beta(1) = 2.300285062878154351930669430512780706e-01_R_P
      f%beta(2) = 3.021457892454169700189445968126242994e-01_R_P
      f%beta(3) = 8.025601039472704213300183888573974531e-01_R_P
      f%beta(4) = 4.362158997637629844305216319994356355e-01_R_P
      f%beta(5) = 1.129268494470295369172265188216779157e-01_R_P
      f%delta(1) = 1.0000000000000000e+00_R_P
      f%delta(2) = 3.4076872093214550e-01_R_P
      f%delta(3) = 3.4143992805846252e-01_R_P
      f%delta(4) = 7.2293027328755899e-01_R_P
      f%delta(5) = 0.0000000000000000e+00_R_P
   case('rdpk-43-3s')
      call allocate_3s(f, 9_I4P)
      f%g1(1) = 0.0000000000000000e+00_R_P
      f%g1(2) = -4.6556413012591804e+00_R_P
      f%g1(3) = -7.7202649248360644e-01_R_P
      f%g1(4) = -4.0244232134197242e+00_R_P
      f%g1(5) = -2.1296852467390187e-02_R_P
      f%g1(6) = -2.4350225192344701e+00_R_P
      f%g1(7) = 1.9856274809861678e-02_R_P
      f%g1(8) = -2.8107901128852841e-01_R_P
      f%g1(9) = 1.6894348958355357e-01_R_P
      f%g2(1) = 1.0000000000000000e+00_R_P
      f%g2(2) = 2.4992627526078262e+00_R_P
      f%g2(3) = 5.8668203654361373e-01_R_P
      f%g2(4) = 1.2051413654126708e+00_R_P
      f%g2(5) = 3.4747937967008691e-01_R_P
      f%g2(6) = 1.3213461401287232e+00_R_P
      f%g2(7) = 3.1196363243793707e-01_R_P
      f%g2(8) = 4.3514190558940874e-01_R_P
      f%g2(9) = 2.3596982994407883e-01_R_P
      f%g3(1) = 0.0000000000000000e+00_R_P
      f%g3(2) = 0.0000000000000000e+00_R_P
      f%g3(3) = 0.0000000000000000e+00_R_P
      f%g3(4) = 7.6210371111381703e-01_R_P
      f%g3(5) = -1.9811821590872183e-01_R_P
      f%g3(6) = -6.2289607063175667e-01_R_P
      f%g3(7) = -3.7522469934326264e-01_R_P
      f%g3(8) = -3.3554365390009466e-01_R_P
      f%g3(9) = -4.5609631107174843e-02_R_P
      f%beta(1) = 2.836343531977826022543660465926414772e-01_R_P
      f%beta(2) = 9.736497978646965372894268287659773644e-01_R_P
      f%beta(3) = 3.382358566377620380505126936670933370e-01_R_P
      f%beta(4) = -3.584937820217850715182820651063453804e-01_R_P
      f%beta(5) = -4.113955814725134294322006403954822487e-03_R_P
      f%beta(6) = 1.427968962196019024010757034274849198e+00_R_P
      f%beta(7) = 1.808467712038743032991177525728915926e-02_R_P
      f%beta(8) = 1.605771316794521018947553625079465692e-01_R_P
      f%beta(9) = 2.952226811394310028003810072027839487e-01_R_P
      f%delta(1) = 1.0000000000000000e+00_R_P
      f%delta(2) = 1.2629238543878065e+00_R_P
      f%delta(3) = 7.5749671775608729e-01_R_P
      f%delta(4) = 5.1635911581112226e-01_R_P
      f%delta(5) = -2.7463337920428273e-02_R_P
      f%delta(6) = -4.3826746539417710e-01_R_P
      f%delta(7) = 1.2735871036683928e+00_R_P
      f%delta(8) = -6.2947400454427949e-01_R_P
      f%delta(9) = 0.0000000000000000e+00_R_P
   case('rdpk-54-3s')
      call allocate_3s(f, 10_I4P)
      f%g1(1) = 0.0000000000000000e+00_R_P
      f%g1(2) = 4.0436600785046961e-01_R_P
      f%g1(3) = -8.5034274642631846e-01_R_P
      f%g1(4) = -6.9508941670724198e+00_R_P
      f%g1(5) = 9.2387652253282782e-01_R_P
      f%g1(6) = -2.5631780399574042e+00_R_P
      f%g1(7) = 2.5457448699663476e-01_R_P
      f%g1(8) = 3.1258317338631691e-01_R_P
      f%g1(9) = -7.0071148005675854e-01_R_P
      f%g1(10) = 4.8396209709807264e-01_R_P
      f%g2(1) = 1.0000000000000000e+00_R_P
      f%g2(2) = 6.8714670697523461e-01_R_P
      f%g2(3) = 1.0930247604688987e+00_R_P
      f%g2(4) = 3.2259753823301613e+00_R_P
      f%g2(5) = 1.0411537008413965e+00_R_P
      f%g2(6) = 1.2928214888647027e+00_R_P
      f%g2(7) = 7.3914627692970059e-01_R_P
      f%g2(8) = 1.2391292570393000e-01_R_P
      f%g2(9) = 1.8427534793667669e-01_R_P
      f%g2(10) = 5.7127889426970779e-02_R_P
      f%g3(1) = 0.0000000000000000e+00_R_P
      f%g3(2) = 0.0000000000000000e+00_R_P
      f%g3(3) = 0.0000000000000000e+00_R_P
      f%g3(4) = -2.3934051593421395e+00_R_P
      f%g3(5) = -1.9028544220959867e+00_R_P
      f%g3(6) = -2.8200422105832073e+00_R_P
      f%g3(7) = -1.8326984641305650e+00_R_P
      f%g3(8) = -2.1990945107506979e-01_R_P
      f%g3(9) = -4.0824306603848765e-01_R_P
      f%g3(10) = -1.3776697911212080e-01_R_P
      f%beta(1) = 2.597883575710995826783320802193635406e-01_R_P
      f%beta(2) = 1.777008800169541694837687556103565007e-02_R_P
      f%beta(3) = 2.481636637328140606807905234325691851e-01_R_P
      f%beta(4) = 7.941736827560429420202759490815682546e-01_R_P
      f%beta(5) = 3.885391296871822541486945325814526190e-01_R_P
      f%beta(6) = 1.455051664264339366757555740296587660e-01_R_P
      f%beta(7) = 1.587517379462528932413419955691782412e-01_R_P
      f%beta(8) = 1.650605631567659573994022720500446501e-01_R_P
      f%beta(9) = 2.118093299943235065178000892467421832e-01_R_P
      f%beta(10) = 1.559392340339606299335442956580114440e-01_R_P
      f%delta(1) = 1.0000000000000000e+00_R_P
      f%delta(2) = -1.3317784091338497e-01_R_P
      f%delta(3) = 8.2604227852460299e-01_R_P
      f%delta(4) = 1.5137004305133324e+00_R_P
      f%delta(5) = -1.3058100631770482e+00_R_P
      f%delta(6) = 3.0366787893425076e+00_R_P
      f%delta(7) = -1.4494582670745926e+00_R_P
      f%delta(8) = 3.8343138733209576e+00_R_P
      f%delta(9) = 4.1222939719233249e+00_R_P
      f%delta(10) = 0.0000000000000000e+00_R_P
   endselect
   endfunction ketcheson_3s

   pure subroutine allocate_3s(f, s)
   !< A 3S* form of s stages, its coefficients zero.
   type(ketcheson_3s_form), intent(inout) :: f !< Form.
   integer(I4P),            intent(in)    :: s !< Stages.

   f%stages = s
   allocate(f%g1(s), f%g2(s), f%g3(s), f%beta(s), f%delta(s))
   f%g1 = 0._R_P ; f%g2 = 0._R_P ; f%g3 = 0._R_P ; f%beta = 0._R_P ; f%delta = 0._R_P
   endsubroutine allocate_3s

   pure function ssprk2_stages(scheme) result(s)
   !< The stages of Ketcheson's SSPRK(s,2), `ssprk-<s>2` (3 <= s <= 16; s = 2 is ssp-22), 0 for any other name.
   character(*), intent(in) :: scheme !< Scheme name.
   integer(I4P)             :: s      !< Stages, 0 if not such a name.
   integer(I4P)             :: k      !< A candidate.

   s = 0_I4P
   do k=1, size(SSPRK2_SCHEMES)
      if (trim(adjustl(scheme)) == trim(SSPRK2_SCHEMES(k))) s = k + 2_I4P
   enddo
   endfunction ssprk2_stages

   pure function williamson_2n(scheme) result(w)
   !< Williamson 2N form (lsrk-33, lsrk-54, lsrk-64, lsrk-74, lsrk-124, lsrk-134, lsrk-144).
   character(*), intent(in) :: scheme !< Scheme name.
   type(williamson_2n_form) :: w      !< 2N form (0 stages if the scheme has none).

   select case(trim(adjustl(scheme)))
   case(SCHEME_LSRK_33)
      ! Williamson (1980, J. Comput. Phys. 35, 48)
      w = williamson_2n_form(stages=3_I4P, a=[0._R_P, -5._R_P/9._R_P, -153._R_P/128._R_P], &
                             b=[1._R_P/3._R_P, 15._R_P/16._R_P, 8._R_P/15._R_P])
   case(SCHEME_LSRK_54)
      ! Carpenter & Kennedy (1994, NASA TM-109112), the five-stage fourth-order 2N scheme (solution 3)
      w = williamson_2n_form(stages=5_I4P,                                                                     &
                             a=[0._R_P,                                       -567301805773._R_P/1357537059087._R_P, &
                                -2404267990393._R_P/2016746695238._R_P,      -3550918686646._R_P/2091501179385._R_P, &
                                -1275806237668._R_P/842570457699._R_P],                                      &
                             b=[1432997174477._R_P/9575080441755._R_P,       5161836677717._R_P/13612068292357._R_P, &
                                1720146321549._R_P/2090206949498._R_P,       3134564353537._R_P/4481467310338._R_P,  &
                                2277821191437._R_P/14882151754819._R_P])
   case(SCHEME_LSRK_64)
      ! Allampalli, Hixon, Nallasamy & Sawyer (2009, J. Comput. Phys. 228, 3837), HALE-RK 6: the published 12 digits
      ! refined by FOODIE to meet the order-4 conditions exactly (notes/foodie-port-check.txt)
      w = williamson_2n_form(stages=6_I4P, &
                             a=[0._R_P, &
                                -0.691750960670129380621710005102948835_R_P, &
                                -1.72712740521097955580482282874732599_R_P, &
                                -0.694890150986328367690385735277670688_R_P, &
                                -1.03994275619665098271443911787421138_R_P, &
                                -1.53197744761113997033324585478248351_R_P], &
                             b=[0.122000000000000000000000000000000000_R_P, &
                                0.477263056357729117232129222677095734_R_P, &
                                0.381941220319650432858898612142976167_R_P, &
                                0.447757195744362611755353063823587292_R_P, &
                                0.498614246821663195298212316422333102_R_P, &
                                0.186648570846205665540822539444519653_R_P])
   case(SCHEME_LSRK_74)
      ! Allampalli, Hixon, Nallasamy & Sawyer (2009), HALE-RK 7: the published digits refined by FOODIE
      w = williamson_2n_form(stages=7_I4P, &
                             a=[0._R_P, &
                                -0.647900745934023517810188388019123048_R_P, &
                                -2.70476086320398741600520611265299329_R_P, &
                                -0.460080550117981102899097189547247350_R_P, &
                                -0.500581787785235808293235053129087308_R_P, &
                                -1.90653225591303735717740976496379421_R_P, &
                                -1.45000000000000000000000000000000000_R_P], &
                             b=[0.117322146869265279599929181687546365_R_P, &
                                0.503270262127331765852060010778248143_R_P, &
                                0.233663281658049858437220194247642509_R_P, &
                                0.283419634624866221138974675697912082_R_P, &
                                0.540367414022780771920442359368406553_R_P, &
                                0.371499414620238482317395112252704138_R_P, &
                                0.136670099385240850505093243661877713_R_P])
   case(SCHEME_LSRK_124)
      ! Niegemann, Diehl & Busch (2012, J. Comput. Phys. 231, 364), RK(12,4): the published doubles refined by
      ! a minimum-norm Newton projection onto the order-4 conditions, each moved by < 1e-16 (notes/foodie-port-check.txt)
      w = williamson_2n_form(stages=12_I4P, &
                             a=[0._R_P, &
                                -0.0923311242368072326627481331251896518_R_P, &
                                -0.944105658115881869081672456844531188_R_P, &
                                -4.32712732475763940169245623645532343_R_P, &
                                -2.15577713290260719766361785831412985_R_P, &
                                -0.977072719018906200307502674280964255_R_P, &
                                -0.758183534257113871225462559032152232_R_P, &
                                -1.79775254708254990784620255726969277_R_P, &
                                -2.69156679727007699891810621423092589_R_P, &
                                -4.64667989602681430015140448502012436_R_P, &
                                -0.15396137838251887286053422649561623_R_P, &
                                -0.594329390183061587779600925905478794_R_P], &
                             b=[0.0650008435125904230721062096489119417_R_P, &
                                0.0161459902249841813886959708064919684_R_P, &
                                0.575862717835815895596829626619628217_R_P, &
                                0.164975884836167091194258644369638466_R_P, &
                                0.393461949424818202591390370586349621_R_P, &
                                0.044350964160271941072535185563853385_R_P, &
                                0.207450426840877788769065965056943521_R_P, &
                                0.691424743301510186715318366465268437_R_P, &
                                0.376664688345044881940067208608062147_R_P, &
                                0.0757190350155483364325920209681764338_R_P, &
                                0.202786203105408828536830734570779038_R_P, &
                                0.216702936563184181632195505060429043_R_P])
   case(SCHEME_LSRK_134)
      ! Niegemann, Diehl & Busch (2012), RK(13,4): refined as lsrk-124
      w = williamson_2n_form(stages=13_I4P, &
                             a=[0._R_P, &
                                -0.616017865017056493590889979607424548_R_P, &
                                -0.444948706077411804090758444435800171_R_P, &
                                -1.09520333452761778989791178645668932_R_P, &
                                -1.22560307859591869933772272522749766_R_P, &
                                -0.274018222233280498199820217377972012_R_P, &
                                -0.0411952089052646904439118415947236349_R_P, &
                                -0.179708489915356043790282576072655505_R_P, &
                                -1.17715306520642876673381753641374297_R_P, &
                                -0.407883146312087793784131031964385365_R_P, &
                                -0.829563642619177743489403983090275909_R_P, &
                                -4.78959705842522879621396235953858633_R_P, &
                                -0.660667143296450399320587769111076738_R_P], &
                             b=[0.0271990297818803373812148490428794879_R_P, &
                                0.177248881990510806450948894117630866_R_P, &
                                0.037852841894969442205730911486060045_R_P, &
                                0.608643183014299104586640548012144105_R_P, &
                                0.21543139743160999397325961548352576_R_P, &
                                0.206615256388584297435075834304708572_R_P, &
                                0.0415864076069796976020679375955263258_R_P, &
                                0.0219891884310924732122612617224296368_R_P, &
                                0.989308122265099302175072781512634032_R_P, &
                                0.00631990198598261519394374175258302103_R_P, &
                                0.374964072110531819131606796545490767_R_P, &
                                1.60802351510031950340964044336784702_R_P, &
                                0.096120912381818933135491706904441624_R_P])
   case(SCHEME_LSRK_144)
      ! Niegemann, Diehl & Busch (2012), RK(14,4): refined as lsrk-124
      w = williamson_2n_form(stages=14_I4P, &
                             a=[0._R_P, &
                                -0.718801210867240990806961443584980298_R_P, &
                                -0.778533117342156999752428347288951968_R_P, &
                                -0.0053282796654044002700616630883654833_R_P, &
                                -0.855297993402928163740330766626261246_R_P, &
                                -3.95641382457745649754233434433963653_R_P, &
                                -1.57805753805873850436949573945579132_R_P, &
                                -2.08370945525740539860032430423789601_R_P, &
                                -0.748333418276161000339910895957938281_R_P, &
                                -0.703286110656335900154813668546225659_R_P, &
                                0.00139170961176807722354234347954939049_R_P, &
                                -0.0932075369637459852120229310623858571_R_P, &
                                -0.951420047087594815693279566262634851_R_P, &
                                -7.11515716939225479985167445296341431_R_P], &
                             b=[0.0367762454319672520327170456138921919_R_P, &
                                0.313629660755395898425998041907778935_R_P, &
                                0.153184869186902702174308690077299731_R_P, &
                                0.0030097086818181498596939448223672154_R_P, &
                                0.332629379064611000988331340439099711_R_P, &
                                0.244025140535086397138565383586403736_R_P, &
                                0.371887923959227702990174162374558337_R_P, &
                                0.620412622158244400151288742361678159_R_P, &
                                0.152404317302874098667705793325072908_R_P, &
                                0.0760894927419266048236347643464793945_R_P, &
                                0.00776042140409784639617668048435139929_R_P, &
                                0.00246472847553823677998581205502636295_R_P, &
                                0.0780348340049385873626409088671944696_R_P, &
                                5.5059777270269627999323841695057052_R_P])
   endselect
   endfunction williamson_2n

   ! private procedures
   pure function zero_tableau(s, p) result(bt)
   !< A zero Butcher tableau of s stages and declared order p.
   !<
   !< A module procedure, not an internal one: an internal procedure of a pure function is pure, and a pure procedure
   !< may not define the host's result through host association (ifx 2026.2 rejects it; gfortran 16.2 and nvfortran
   !< 26.9 accept it silently).
   integer(I4P), intent(in) :: s  !< Stages.
   integer(I4P), intent(in) :: p  !< Order.
   type(butcher_tableau)    :: bt !< Tableau.

   bt%stages = s
   bt%order = p
   allocate(bt%a(s,s), bt%b(s), bt%c(s))
   bt%a = 0._R_P
   bt%b = 0._R_P
   bt%c = 0._R_P
   endfunction zero_tableau

   pure function zero_shu_osher(s) result(so)
   !< A zero Shu–Osher form of s stages (a module procedure: see zero_tableau).
   integer(I4P), intent(in) :: s  !< Stages.
   type(shu_osher_form)     :: so !< Shu–Osher form.

   so%stages = s
   allocate(so%alpha(s+1,s), so%beta(s+1,s))
   so%alpha = 0._R_P
   so%beta = 0._R_P
   endfunction zero_shu_osher
endmodule selah_schemes
