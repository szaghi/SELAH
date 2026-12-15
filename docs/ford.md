---
project: SELAH
summary: Stage-wise Evolution Library for Accelerators and HPC: time-evolution operators for block-structured field solvers
project_url: https://szaghi.github.io/SELAH
author: Stefano Zaghi
email: stefano.zaghi@gmail.com
src_dir: ../src
exclude_dir: ../src/third_party
             ../src/tests
             ../src/bench
include: ../src/third_party/FUNDAL/src/lib
project_github: https://github.com/szaghi/SELAH
docmark: <
display: public
proc_internals: false
coloured_edges: true
graph_maxdepth: 6
---

`use selah` gives the whole public API, and nothing else: the [[selah]] module re-exports every name below from the
module that defines it (its page lists them all, each linked to its definition). The pages of the modules carry every
procedure's signature, arguments and preconditions; this page is the map. Worked examples: the
[Tutorial](/tutorial/), chapters 1 (the kernels by hand), 2 (the catalogue), 3 (a field and a box) and 4 (the stepper).

## Kinds

`R_P` is the working real kind, chosen at build time: R8P by default, R4P with `-D_R_P_IS_R4P` (the `*-r4` modes),
see [Precision](/reference/precision). `I4P`, `I8P`, `R4P` and `R8P` are re-exported from PENF; [[selah_kind_parameters]]
ties SELAH's kind to PENF's. `SCHEME_NAME_LEN` and `FORM_NAME_LEN` (16) are the length of every list of scheme and
storage-form names ([Schemes](/reference/schemes#runge–kutta-schemes)).

## L0: coefficients

The coefficients of a scheme, built once, before any field exists.

| Module | What |
|--------|------|
| [[selah_tableaux]] | the coefficient forms (Butcher, Shu–Osher, two-register, Williamson 2N) and the conversions between them; a `butcher_tableau` also holds an embedded pair's second weights and an IMEX pair's implicit tableau (`a_im`, `b_im`, `c_im`); `is_explicit`, `is_additive`, `imex_low_storage_depth` |
| [[selah_schemes]] | the Runge–Kutta catalogue: `butcher(scheme)`, `shu_osher`, `shu_osher_2r`, `williamson_2n`; the lists `RK_SCHEMES`, `DIRK_SCHEMES`, `IMEX_SCHEMES` |
| [[selah_schemes_fixed]], [[selah_schemes_dirk]], [[selah_schemes_imex]] | the generated tableaux of the fixed-step explicit schemes, the diagonally implicit schemes and the IMEX pairs, which `butcher(scheme)` returns |
| [[selah_splittings]] | the splitting schemes, `splitting(scheme[, first])`, and their `splitting_composition` |
| [[selah_leapfrog]] | the leapfrog schemes, `leapfrog(scheme)` and its `leapfrog_filter`, the roots of its amplification (`leapfrog_roots`) and its axis bounds |
| [[selah_lmm]] | the linear multistep schemes: `ab-<k>`, `am-<k>`, `abm-<k>`, `bdf-<k>` (`ab_name(k)`, ...), the SSP linear multistep and multistep-multistage schemes, their coefficients, orders, roots and axis bounds |
| [[selah_storage]] | the storage forms and `registers_needed(scheme, form)`, the field-sized buffers a step needs |
| [[selah_step_control]] | `step_controller`: the next step from an embedded pair's error (`CONTROL_ELEMENTARY`, `CONTROL_PI`, `CONTROL_H211B`, `CONTROL_PI42`, `CONTROL_CUSTOM`) |
| [[selah_events]] | `event_locator`: an event located inside a step, between the caller's steps |
| [[selah_foodie_names]] | `selah_scheme_name`: FOODIE's scheme names in SELAH's |

### The integrators

Every scheme the API exports, by its constant: pass it to `stepper%initialize` with one of its storage forms (the
field-sized registers each needs in brackets, `registers_needed`). Tableaux, derivations and verification:
[Schemes](/reference/schemes).

| Runge–Kutta | Name | Stages | Order | SSP coefficient | Storage forms | Source |
|---|---|---|---|---|---|---|
| `SCHEME_EULER`   | `'euler'`   | 1  | 1 | 1           | Butcher (2), two-register (2) | forward Euler |
| `SCHEME_SSP_22`  | `'ssp-22'`  | 2  | 2 | 1           | Butcher (3), two-register (2) | Shu & Osher (1988) |
| `SCHEME_SSP_33`  | `'ssp-33'`  | 3  | 3 | 1           | Butcher (4), two-register (2) | Shu & Osher (1988) |
| `SCHEME_SSP_54`  | `'ssp-54'`  | 5  | 4 | 1.508180049 | Butcher (6) | Spiteri & Ruuth (2002) |
| `SCHEME_SSP_104` | `'ssp-104'` | 10 | 4 | 6           | Butcher (11), Ketcheson (2) | Ketcheson (2008) |
| `SCHEME_RK4`     | `'rk4'`     | 4  | 4 | —           | Butcher (5) | Kutta (1901) |
| `SCHEME_LSRK_33` | `'lsrk-33'` | 3  | 3 | —           | Butcher (4), Williamson 2N (2) | Williamson (1980) |
| `SCHEME_LSRK_54` | `'lsrk-54'` | 5  | 4 | —           | Butcher (6), Williamson 2N (2) | Carpenter & Kennedy (1994) |
| `SCHEME_LSRK_64` | `'lsrk-64'` | 6  | 4 | —           | Butcher (7), Williamson 2N (2) | Allampalli et al. (2009), HALE-RK |
| `SCHEME_LSRK_74` | `'lsrk-74'` | 7  | 4 | —           | Butcher (8), Williamson 2N (2) | Allampalli et al. (2009), HALE-RK |
| `SCHEME_LSRK_124` | `'lsrk-124'` | 12 | 4 | —          | Butcher (13), Williamson 2N (2) | Niegemann, Diehl & Busch (2012) |
| `SCHEME_LSRK_134` | `'lsrk-134'` | 13 | 4 | —          | Butcher (14), Williamson 2N (2) | Niegemann, Diehl & Busch (2012) |
| `SCHEME_LSRK_144` | `'lsrk-144'` | 14 | 4 | —          | Butcher (15), Williamson 2N (2) | Niegemann, Diehl & Busch (2012) |
| `SCHEME_HEUN_EULER_21` | `'heun-euler-21'` | 2 | 2(1) | — | Butcher (3) | Heun, forward Euler embedded |
| `SCHEME_CASH_KARP_54` | `'cash-karp-54'` | 6 | 5(4) | — | Butcher (7) | Cash & Karp (1990) |
| `SCHEME_DOPRI_54` | `'dopri-54'` | 7 | 5(4) | — | Butcher (8) | Dormand & Prince (1980) |
| `SCHEME_CALVO_65` | `'calvo-65'` | 9 | 6(5) | — | Butcher (10) | Calvo, Montijano & Rández (1990) |
| `SCHEME_FEAGIN_108` | `'feagin-108'` | 17 | 10(8) | — | Butcher (18) | Feagin (2007) |
| `SCHEME_RUNGE_2` | `'runge-2'` | 2 | 2 | — | Butcher (3) | Runge (1895) |
| `SCHEME_HEUN_2` | `'heun-2'` | 2 | 2 | — | Butcher (3) | Heun (1900) |
| `SCHEME_KUTTA_3` | `'kutta-3'` | 3 | 3 | — | Butcher (4) | Kutta (1901) |
| `SCHEME_RALSTON_4` | `'ralston-4'` | 4 | 4 | — | Butcher (5) | Ralston (1962) |
| `SCHEME_SHANKS_4` | `'shanks-4'` | 4 | 4 | — | Butcher (5) | Shanks (1966) |
| `SCHEME_BUTCHER_6` | `'butcher-6'` | 7 | 6 | — | Butcher (8) | Butcher (1964) |
| `SCHEME_SSP_53` | `'ssp-53'` | 5 | 3 | 2.650629191 | Butcher (6) | Ruuth (2006) |
| `SCHEME_JIANG_SHU_4` | `'jiang-shu-4'` | 4 | 4 | — | Butcher (5) | Jiang & Shu (1996) |
| `SCHEME_SSP_43` | `'ssp-43'` | 4 | 3(2) | 2 | Butcher (5), two-register (3) | Kraaijevanger (1991) |
| `SCHEME_SHANKS_7` | `'shanks-7'` | 9 | 7 | — | Butcher (10) | Shanks (1966) |
| `SCHEME_SHANKS_7B` | `'shanks-7b'` | 10 | 7 | — | Butcher (11) | Shanks (1966) |
| `SCHEME_SHANKS_8` | `'shanks-8'` | 12 | 8 | — | Butcher (13) | Shanks (1966) |
| `SCHEME_COOPER_VERNER_8` | `'cooper-verner-8'` | 11 | 8 | — | Butcher (12) | Cooper & Verner (1972) |
| `SCHEME_TMY_7S` | `'tmy-7s'` | 9 | 7 | — | Butcher (10) | Tanaka, Muramatsu & Yamashita (1992) |
| `SCHEME_STEPANOV_10` | `'stepanov-10'` | 15 | 10 | — | Butcher (16) | Stepanov (2025) |
| `SCHEME_ZHANG_10` | `'zhang-10'` | 16 | 10 | — | Butcher (17) | Zhang (2019) |
| `SCHEME_BS_32` | `'bs-32'` | 4 | 3(2) | — | Butcher (5) | Bogacki & Shampine (1989) |
| `SCHEME_FEHLBERG_45` | `'fehlberg-45'` | 6 | 4(5) | — | Butcher (7) | Fehlberg (1969) |
| `SCHEME_TSITOURAS_54` | `'tsitouras-54'` | 7 | 5(4) | — | Butcher (8) | Tsitouras (2011) |
| `SCHEME_STEPANOV_54` | `'stepanov-54'` | 7 | 5(4) | — | Butcher (8) | Stepanov (2022) |
| `SCHEME_PP_54A` | `'pp-54a'` | 7 | 5(4) | — | Butcher (8) | Papakostas & Papageorgiou (1996) |
| `SCHEME_PP_54B` | `'pp-54b'` | 6 | 5(4) | — | Butcher (7) | Papakostas & Papageorgiou (1996) |
| `SCHEME_DOPRI_65` | `'dopri-65'` | 8 | 6(5) | — | Butcher (9) | Prince & Dormand (1981) |
| `SCHEME_TSIT_PAP_64` | `'tsit-pap-64'` | 7 | 6(4) | — | Butcher (8) | Tsitouras & Papakostas (1999) |
| `SCHEME_VERNER_65A` | `'verner-65a'` | 8 | 6(5) | — | Butcher (9) | Verner (1978) |
| `SCHEME_VERNER_65R` | `'verner-65r'` | 9 | 6(5) | — | Butcher (10) | Verner (2010) |
| `SCHEME_TSIT_PAP_75` | `'tsit-pap-75'` | 9 | 7(5) | — | Butcher (10) | Tsitouras & Papakostas (1999) |
| `SCHEME_VERNER_76E` | `'verner-76e'` | 10 | 7(6) | — | Butcher (11) | Verner (2010) |
| `SCHEME_VERNER_76R` | `'verner-76r'` | 10 | 7(6) | — | Butcher (11) | Verner (2010) |
| `SCHEME_SHARP_SMART_76` | `'sharp-smart-76'` | 11 | 7(6) | — | Butcher (12) | Sharp & Smart (1993) |
| `SCHEME_FEHLBERG_78` | `'fehlberg-78'` | 13 | 7(8) | — | Butcher (14) | Fehlberg (1968) |
| `SCHEME_VERNER_78A` | `'verner-78a'` | 13 | 7(8) | — | Butcher (14) | Verner (1978) |
| `SCHEME_TSIT_PAP_86` | `'tsit-pap-86'` | 12 | 8(6) | — | Butcher (13) | Tsitouras & Papakostas (1999) |
| `SCHEME_DOPRI_87` | `'dopri-87'` | 13 | 8(7) | — | Butcher (14) | Prince & Dormand (1981) |
| `SCHEME_VERNER_87E` | `'verner-87e'` | 13 | 8(7) | — | Butcher (14) | Verner (2010) |
| `SCHEME_VERNER_87R` | `'verner-87r'` | 13 | 8(7) | — | Butcher (14) | Verner (2010) |
| `SCHEME_ENRIGHT_VER_87` | `'enright-ver-87'` | 13 | 8(7) | — | Butcher (14) | Enright (1993) |
| `SCHEME_FEHLBERG_89` | `'fehlberg-89'` | 17 | 8(9) | — | Butcher (18) | Fehlberg (1968) |
| `SCHEME_VERNER_89` | `'verner-89'` | 16 | 8(9) | — | Butcher (17) | Verner (1978) |
| `SCHEME_TSITOURAS_98` | `'tsitouras-98'` | 16 | 9(8) | — | Butcher (17) | Tsitouras (2001) |
| `SCHEME_VERNER_98E` | `'verner-98e'` | 16 | 9(8) | — | Butcher (17) | Verner (2010) |
| `SCHEME_VERNER_98R` | `'verner-98r'` | 16 | 9(8) | — | Butcher (17) | Verner (2010) |
| `SCHEME_SHARP_98` | `'sharp-98'` | 16 | 9(8) | — | Butcher (17) | Sharp (2000) |
| `SCHEME_DOPRI_853` | `'dopri-853'` | 12 | 8(5,3) | — | Butcher (13) | Hairer, Nørsett & Wanner (1993) |
| `SCHEME_BS_54` | `'bs-54'` | 8 | 5(4,4) | — | Butcher (9) | Bogacki & Shampine (1996) |
| `SCHEME_HEUN_3` | `'heun-3'` | 3 | 3 | — | Butcher (4) | Heun (1900) |
| `SCHEME_RALSTON_2` | `'ralston-2'` | 2 | 2 | — | Butcher (3) | Ralston (1962) |
| `SCHEME_WANG_SPITERI_21` | `'wang-spiteri-21'` | 2 | 1 | — | Butcher (3) | Wang & Spiteri (2007) |
| `SCHEME_WANG_SPITERI_32` | `'wang-spiteri-32'` | 3 | 2 | — | Butcher (4) | Wang & Spiteri (2007) |
| `SCHEME_WANG_SPITERI_33` | `'wang-spiteri-33'` | 3 | 3 | — | Butcher (4) | Wang & Spiteri (2007) |
| `SCHEME_WANG_SPITERI_53` | `'wang-spiteri-53'` | 5 | 3 | — | Butcher (6) | Wang & Spiteri (2007) |
| `SCHEME_MERSON_43` | `'merson-43'` | 5 | 4(3) | — | Butcher (6) | Merson (1957) |
| `SCHEME_ZONNEVELD_43` | `'zonneveld-43'` | 5 | 4(3) | — | Butcher (6) | Zonneveld (1964) |
| `SCHEME_FEHLBERG_34` | `'fehlberg-34'` | 5 | 3(4) | — | Butcher (6) | Fehlberg (1969) |
| `SCHEME_HIGHAM_HALL_54` | `'higham-hall-54'` | 7 | 5(4) | — | Butcher (8) | Higham & Hall (1990) |
| `SCHEME_HIGHAM_HALL_54S` | `'higham-hall-54s'` | 7 | 5(4) | — | Butcher (8) | Higham & Hall (1990) |
| `SCHEME_SSPRK_32` | `'ssprk-32'` | 3 | 2 | 2 | Butcher (4), two-register (2) | Ketcheson (2008) |
| `SCHEME_SSPRK_42` | `'ssprk-42'` | 4 | 2 | 3 | Butcher (5), two-register (2) | Ketcheson (2008) |
| `SCHEME_SSPRK_52` | `'ssprk-52'` | 5 | 2 | 4 | Butcher (6), two-register (2) | Ketcheson (2008) |
| `SCHEME_SSPRK_62` | `'ssprk-62'` | 6 | 2 | 5 | Butcher (7), two-register (2) | Ketcheson (2008) |
| `SCHEME_SSPRK_72` | `'ssprk-72'` | 7 | 2 | 6 | Butcher (8), two-register (2) | Ketcheson (2008) |
| `SCHEME_SSPRK_82` | `'ssprk-82'` | 8 | 2 | 7 | Butcher (9), two-register (2) | Ketcheson (2008) |
| `SCHEME_SSPRK_92` | `'ssprk-92'` | 9 | 2 | 8 | Butcher (10), two-register (2) | Ketcheson (2008) |
| `SCHEME_SSPRK_102` | `'ssprk-102'` | 10 | 2 | 9 | Butcher (11), two-register (2) | Ketcheson (2008) |
| `SCHEME_SSPRK_112` | `'ssprk-112'` | 11 | 2 | 10 | Butcher (12), two-register (2) | Ketcheson (2008) |
| `SCHEME_SSPRK_122` | `'ssprk-122'` | 12 | 2 | 11 | Butcher (13), two-register (2) | Ketcheson (2008) |
| `SCHEME_SSPRK_132` | `'ssprk-132'` | 13 | 2 | 12 | Butcher (14), two-register (2) | Ketcheson (2008) |
| `SCHEME_SSPRK_142` | `'ssprk-142'` | 14 | 2 | 13 | Butcher (15), two-register (2) | Ketcheson (2008) |
| `SCHEME_SSPRK_152` | `'ssprk-152'` | 15 | 2 | 14 | Butcher (16), two-register (2) | Ketcheson (2008) |
| `SCHEME_SSPRK_162` | `'ssprk-162'` | 16 | 2 | 15 | Butcher (17), two-register (2) | Ketcheson (2008) |
| `SCHEME_SSPRK_93` | `'ssprk-93'` | 9 | 3 | 6 | Butcher (10), Ketcheson (2) | Ketcheson (2008) |
| `SCHEME_SSPRK_163` | `'ssprk-163'` | 16 | 3 | 12 | Butcher (17), Ketcheson (2) | Ketcheson (2008) |
| `SCHEME_SSP_63` | `'ssp-63'` | 6 | 3 | 3.518392309 | Butcher (7) | Ruuth (2006) |
| `SCHEME_KCL_32_2R` | `'kcl-32-2r'` | 4 | 3(2) | — | Butcher (5), KCL 2R+ (4) | Kennedy, Carpenter & Lewis (2000) |
| `SCHEME_KCL_43_2R` | `'kcl-43-2r'` | 5 | 4(3) | — | Butcher (6), KCL 2R+ (4) | Kennedy, Carpenter & Lewis (2000) |
| `SCHEME_KCL_54_2R` | `'kcl-54-2r'` | 9 | 5(4) | — | Butcher (10), KCL 2R+ (4) | Kennedy, Carpenter & Lewis (2000) |
| `SCHEME_KCL_43_3R` | `'kcl-43-3r'` | 5 | 4(3) | — | Butcher (6), KCL 3R+ (5) | Kennedy, Carpenter & Lewis (2000) |
| `SCHEME_KCL_54_3R` | `'kcl-54-3r'` | 8 | 5(4) | — | Butcher (9), KCL 3R+ (5) | Kennedy, Carpenter & Lewis (2000) |
| `SCHEME_KETCHESON_43_3S` | `'ketcheson-43-3s'` | 5 | 4(3) | — | Butcher (6), 3S* (4) | Ketcheson (2010) |
| `SCHEME_PKD_53_3S` | `'pkd-53-3s'` | 5 | 3 | — | Butcher (6), 3S* (3) | Parsani, Ketcheson & Deconinck (2013) |
| `SCHEME_PKD_94_3S` | `'pkd-94-3s'` | 9 | 4 | — | Butcher (10), 3S* (3) | Parsani, Ketcheson & Deconinck (2013) |
| `SCHEME_PKD_105_3S` | `'pkd-105-3s'` | 10 | 5 | — | Butcher (11), 3S* (3) | Parsani, Ketcheson & Deconinck (2013) |
| `SCHEME_RDPK_32_3S` | `'rdpk-32-3s'` | 5 | 3(2) | — | Butcher (6), 3S* (4) | Ranocha, Dalcin, Parsani & Ketcheson (2022) |
| `SCHEME_RDPK_43_3S` | `'rdpk-43-3s'` | 9 | 4(3) | — | Butcher (10), 3S* (4) | Ranocha, Dalcin, Parsani & Ketcheson (2022) |
| `SCHEME_RDPK_54_3S` | `'rdpk-54-3s'` | 10 | 5(4) | — | Butcher (11), 3S* (4) | Ranocha, Dalcin, Parsani & Ketcheson (2022) |
| `SCHEME_SSP_DOWNWIND_75` | `'ssp-downwind-75'` | 7 | 5 | — (with $\tilde F$: [Schemes](/reference/schemes#downwind-ssp)) | Butcher (8) | Ruuth & Spiteri (2004) |
| `SCHEME_SSP_DOWNWIND_85` | `'ssp-downwind-85'` | 8 | 5 | — (with $\tilde F$) | Butcher (9) | Ruuth & Spiteri (2004) |
| `SCHEME_SSP_DOWNWIND_95` | `'ssp-downwind-95'` | 9 | 5 | — (with $\tilde F$) | Butcher (10) | Ruuth & Spiteri (2004) |
| `SCHEME_EULER_EX_3` | `'euler-ex-3'` | 4 | 3(2) | — | Butcher (5) | Hairer, Nørsett & Wanner (1993) |
| `SCHEME_EULER_EX_4` | `'euler-ex-4'` | 7 | 4(3) | — | Butcher (8) | Hairer, Nørsett & Wanner (1993) |
| `SCHEME_EULER_EX_5` | `'euler-ex-5'` | 11 | 5(4) | — | Butcher (12) | Hairer, Nørsett & Wanner (1993) |
| `SCHEME_EULER_EX_6` | `'euler-ex-6'` | 16 | 6(5) | — | Butcher (17) | Hairer, Nørsett & Wanner (1993) |
| `SCHEME_MIDPOINT_EX_4` | `'midpoint-ex-4'` | 5 | 4(2) | — | Butcher (6) | Gragg (1965) |
| `SCHEME_MIDPOINT_EX_6` | `'midpoint-ex-6'` | 10 | 6(4) | — | Butcher (11) | Gragg (1965) |
| `SCHEME_MIDPOINT_EX_8` | `'midpoint-ex-8'` | 17 | 8(6) | — | Butcher (18) | Gragg (1965) |
| `SCHEME_IDC_3` | `'idc-3'` | 6 | 3 | — | Butcher (7) | Christlieb, Ong & Qiu (2010) |
| `SCHEME_IDC_4` | `'idc-4'` | 12 | 4 | — | Butcher (13) | Christlieb, Ong & Qiu (2010) |

| Splitting | Name | Flows | Order | Storage form | Source |
|---|---|---|---|---|---|
| `SCHEME_STRANG`          | `'strang'`          | 3  | 2 | splitting (1) | Strang (1968) |
| `SCHEME_YOSHIDA_4`       | `'yoshida-4'`       | 7  | 4 | splitting (1) | Yoshida (1990) |
| `SCHEME_BLANES_MOAN_S6`  | `'blanes-moan-s6'`  | 13 | 4 | splitting (1) | Blanes & Moan (2002), S6 |
| `SCHEME_BLANES_MOAN_S10` | `'blanes-moan-s10'` | 21 | 6 | splitting (1) | Blanes & Moan (2002), S10 |
| `SCHEME_LIE`             | `'lie'`          | 2  | 1 | additive splitting only (`additive_splitting`) | Trotter (1959) |

| Multistep | Name | Steps | Order | Storage form | Source |
|---|---|---|---|---|---|
| `SCHEME_LEAPFROG`     | `'leapfrog'`     | 2 | 2 | leapfrog (2) | — |
| `SCHEME_LEAPFROG_RAW` | `'leapfrog-raw'` | 2 | 2 (phase; amplitude 1) | leapfrog (2) | Williams (2009), the RAW filter |
| `SCHEME_LMM_SSP_32` | `'lmm-ssp-32'` | 3 | 2 | multistep (3) | Gottlieb, Shu & Tadmor (2001) |
| `SCHEME_LMM_SSP_43` | `'lmm-ssp-43'` | 4 | 3 | multistep (9) | Gottlieb, Shu & Tadmor (2001) |
| `SCHEME_LMM_SSP_53` | `'lmm-ssp-53'` | 5 | 3 | multistep (11) | Gottlieb, Shu & Tadmor (2001) |
| `SCHEME_LMM_SSP_VSS_22` | `'lmm-ssp-vss-22'` | 2 | 2 | multistep (2) | Hadjimichael et al. (2016), variable step |
| `SCHEME_LMM_SSP_VSS_32` | `'lmm-ssp-vss-32'` | 3 | 2 | multistep (3) | Hadjimichael et al. (2016), variable step |
| `SCHEME_LMM_SSP_VSS_33` | `'lmm-ssp-vss-33'` | 3 | 3 | multistep (7) | Hadjimichael et al. (2016), variable step |
| `SCHEME_LMM_SSP_VSS_43` | `'lmm-ssp-vss-43'` | 4 | 3 | multistep (9) | Hadjimichael et al. (2016), variable step |
| `SCHEME_LMM_SSP_VSS_53` | `'lmm-ssp-vss-53'` | 5 | 3 | multistep (11) | Hadjimichael et al. (2016), variable step |
| `SCHEME_MSRK_SSP_223` | `'msrk-ssp-223'` | 2 | 3 | multistep (5) | Bresten et al. (2017) |
| `SCHEME_MSRK_SSP_323` | `'msrk-ssp-323'` | 3 | 3 | multistep (7) | Bresten et al. (2017) |
| `SCHEME_MSRK_SSP_458` | `'msrk-ssp-458'` | 4 | 8 | multistep (24) | Bresten et al. (2017) |
| `SCHEME_SBDF_1` | `'sbdf-1'` | 1 | 1 | multistep (4), IMEX | Ascher, Ruuth & Wetton (1995) |
| `SCHEME_SBDF_2` | `'sbdf-2'` | 2 | 2 | multistep (12), IMEX | Ascher, Ruuth & Wetton (1995) |
| `SCHEME_SBDF_3` | `'sbdf-3'` | 3 | 3 | multistep (16), IMEX | Ascher, Ruuth & Wetton (1995) |
| `SCHEME_SBDF_4` | `'sbdf-4'` | 4 | 4 | multistep (20), IMEX | Ascher, Ruuth & Wetton (1995) |
| `SCHEME_CNAB` | `'cnab'` | 2 | 2 | multistep (13), IMEX | Ascher, Ruuth & Wetton (1995) |
| `SCHEME_MCNAB` | `'mcnab'` | 2 | 2 | multistep (13), IMEX | Ascher, Ruuth & Wetton (1995) |
| `SCHEME_CNLF` | `'cnlf'` | 2 | 2 | multistep (14), IMEX | Ascher, Ruuth & Wetton (1995) |

The Adams–Bashforth family, `ab-<k>` (`ab_name(k)`, up to `AB_MAX_STEPS` steps), runs in the multistep form too, and
so do the implicit Adams–Moulton `am-<k>`, Adams–Bashforth–Moulton `abm-<k>` and BDF `bdf-<k>` families, their step
solved by fixed-point stages or by yours.

The diagonally implicit Runge–Kutta schemes and the IMEX pairs have no constant: pass the name, as `DIRK_SCHEMES` and
`IMEX_SCHEMES` list them, to `stepper%initialize` in the Butcher form ($s + 2$ registers for a DIRK, $2s + 2$ for a
pair), or a pair of low-storage depth 2 or 3 in `FORM_IMEX_LOW_STORAGE` ($2r$). Their stages and every solver option:
[Stepper: implicit Runge–Kutta stages](/reference/stepper#implicit-runge–kutta-stages), [Schemes](/reference/schemes#diagonally-implicit-runge–kutta-schemes).

### Names of forms and lists

A scheme or a form is named by a character constant; an unknown name returns a form of 0 stages (0 flows).

| Constant | Value |
|---|---|
| `FORM_BUTCHER` | `'butcher'` |
| `FORM_SHU_OSHER_2R` | `'shu-osher-2r'` |
| `FORM_WILLIAMSON_2N` | `'williamson-2n'` |
| `FORM_KETCHESON_2R` | `'ketcheson-2r'` |
| `FORM_SPLITTING` | `'splitting'` |
| `FORM_LEAPFROG` | `'leapfrog'` |
| `FORM_LINEAR_SSP_2R` | `'linear-ssp-2r'` |
| `FORM_MULTISTEP` | `'multistep'` |
| `FORM_IMEX_LOW_STORAGE` | `'imex-low-storage'` |
| `RK_SCHEMES` | the 115 explicit Runge–Kutta names, `character(SCHEME_NAME_LEN)`, blank-padded: `trim` them |
| `DIRK_SCHEMES` | the 53 diagonally implicit Runge–Kutta names, blank-padded |
| `IMEX_SCHEMES` | the 27 IMEX pairs' names, blank-padded |
| `SPLITTING_SCHEMES` | the 4 splitting names, blank-padded |
| `LEAPFROG_SCHEMES` | the 2 leapfrog names, blank-padded; `leapfrog(name)` gives the filter's `nu`, `alpha` (`leapfrog_filter`) |

Which scheme in which form, and the SSP coefficients: [Schemes](/reference/schemes).

## L1: kernels

The stage operations, over the part of a block-structured field a [[box]] describes, or over a flat array.

| Module | What |
|--------|------|
| [[selah_box]] | the `box`, its layouts `LAYOUT_V_FIRST` and `LAYOUT_V_LAST`, `box_interior` (rank 5, or a field of rank 1 to 4), `box_range`, `box_components`, `box_dim` (a field of rank k as rank 5), `component_dim` |
| [[selah_kernels]] | the generic kernels `selah_copy`, `selah_axpy`, `selah_lincomb`, `selah_stage_state`, `selah_step_update`, `selah_step_error`, `selah_step_error_acc`, `selah_shu_osher_2r_stage`, `selah_shu_osher_2r_stage_err`, `selah_williamson_2n_stage`, `selah_stage_current`, `selah_leapfrog_step`, `selah_history`, `selah_history_stage` |
| [[selah_kernels_constraint]] | the box kernel of the inequality constraints on a step's result (`CONSTRAINT_NONNEGATIVE`, ...) |
| [[selah_newton]], [[selah_anderson]], [[selah_newton_krylov]] | the solvers of an implicit stage: Newton per cell, diagonal or block (`newton_solver`), Anderson acceleration of the fixed-point stages (`anderson_mixing`), matrix-free Newton–GMRES across the cells (`newton_krylov`) |
| [[selah_kernels_box]], [[selah_kernels_flat]] | their specific procedures: the box forms (rank-5 arrays, an optional mask) and the flat forms (rank 1) |
| [[selah_kernels_exp]] | the exponential box kernels, a Butcher stage state and step update with an exactly integrated linear decay: what the stepper's `decay=` calls (not re-exported by `use selah`) |
| [[selah_pushers]] | the two-level particle pushers `PUSHER_BORIS`, `PUSHER_BORIS_RELATIVISTIC`, `PUSHER_VAY`, `PUSHER_HIGUERA_CARY` and their kernel `selah_push` |

Every output is `intent(inout)`, must not alias an input, and on a device is contiguous device memory: the rules and
the shortcuts are in [Kernels](/reference/kernels).

## L2: stepper

| Module | What |
|--------|------|
| [[selah_stepper]] | the [[stepper]] type: one time step driven stage by stage, the caller filling the ghost cells and writing each residual; on fields of rank 1 to 5 (`stage_state_view`, `rhs_register_view` below rank 5) |
| [[selah_nordsieck]] | `nordsieck_stepper`: variable-step Adams and BDF methods in the Nordsieck form |
| [[selah_nystrom]] | `nystrom_stepper` and `stormer_stepper`: Runge–Kutta–Nyström, Störmer and Cowell schemes for $y'' = f(t, y)$ |
| [[selah_magnus]] | `magnus_stepper`: commutator-free Magnus schemes for $y' = A(t)\,y$ |
| [[selah_additive_splitting]] | the `additive_splitting` type: a step of the stepper composed with a flow the caller integrates (`OPERATOR_FIELD`, `OPERATOR_FLOW`), the schemes `ADDITIVE_SCHEMES` (`SCHEME_LIE` and the four splittings) |

The order of the calls and every precondition: [Stepper](/reference/stepper). The components of `type(stepper)` are
public but are not part of the API.
