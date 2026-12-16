---
title: Schemes
icon: tableaux
---

# Schemes

SELAH's L0 layer holds the coefficients: every scheme in the form its source publishes, the other forms derived from
it, and every value verified by a test. Nothing in this layer touches a field. The kernels (L1) and the stepper (L2)
read these coefficients.

<SelahCatalogue />

## Runge–Kutta schemes

| Name | Stages | Order | SSP coefficient | $A^{(p+1)}$ | Primary form | Other forms | Source |
|------|--------|-------|-----------------|-------------|--------------|-------------|--------|
| `euler`   | 1  | 1 | 1           | $5.00\cdot10^{-1}$ | Butcher       | Shu–Osher, two-register | forward Euler |
| `ssp-22`  | 2  | 2 | 1           | $1.86\cdot10^{-1}$ | Butcher       | Shu–Osher, two-register | Shu & Osher (1988) |
| `ssp-33`  | 3  | 3 | 1           | $7.22\cdot10^{-2}$ | Butcher       | Shu–Osher, two-register | Shu & Osher (1988) |
| `ssp-54`  | 5  | 4 | 1.508180049 | $6.44\cdot10^{-3}$ | Shu–Osher     | Butcher | Spiteri & Ruuth (2002); 15 digits of Isherwood, Grant & Gottlieb (2018) |
| `ssp-104` | 10 | 4 | 6           | $2.21\cdot10^{-3}$ | Shu–Osher     | Butcher | Ketcheson (2008) |
| `rk4`     | 4  | 4 | 0 | $1.45\cdot10^{-2}$ | Butcher       | — | Kutta (1901) |
| `lsrk-33` | 3  | 3 | 0 | $4.40\cdot10^{-2}$ | Williamson 2N | Butcher | Williamson (1980) |
| `lsrk-54` | 5  | 4 | 0 | $5.73\cdot10^{-3}$ | Williamson 2N | Butcher | Carpenter & Kennedy (1994), NASA TM-109112 |
| `lsrk-64` | 6  | 4 | 0 | $3.66\cdot10^{-3}$ | Williamson 2N | Butcher | Allampalli, Hixon, Nallasamy & Sawyer (2009), HALE-RK 6 |
| `lsrk-74` | 7  | 4 | 0 | $1.31\cdot10^{-3}$ | Williamson 2N | Butcher | Allampalli, Hixon, Nallasamy & Sawyer (2009), HALE-RK 7 |
| `lsrk-124` | 12 | 4 | 0 | $2.09\cdot10^{-3}$ | Williamson 2N | Butcher | Niegemann, Diehl & Busch (2012) |
| `lsrk-134` | 13 | 4 | 0 | $1.24\cdot10^{-3}$ | Williamson 2N | Butcher | Niegemann, Diehl & Busch (2012) |
| `lsrk-144` | 14 | 4 | 0 | $6.75\cdot10^{-4}$ | Williamson 2N | Butcher | Niegemann, Diehl & Busch (2012) |
| `heun-euler-21` | 2  | 2(1)  | 1 | $1.86\cdot10^{-1}$ | Butcher | — | Heun's method, forward Euler embedded |
| `cash-karp-54`  | 6  | 5(4)  | 0 | $9.48\cdot10^{-4}$ | Butcher | — | Cash & Karp (1990) |
| `dopri-54`      | 7  | 5(4)  | 0 | $3.99\cdot10^{-4}$ | Butcher | — | Dormand & Prince (1980) |
| `calvo-65`      | 9  | 6(5)  | 0 | $6.01\cdot10^{-5}$ | Butcher | — | Calvo, Montijano & Rández (1990) |
| `feagin-108`    | 17 | 10(8) | 0 | $2.19\cdot10^{-5}$ | Butcher | — | Feagin (2007) |
| `runge-2` | 2 | 2 | 0 | $1.72\cdot10^{-1}$ | Butcher | — | Runge (1895) |
| `heun-2` | 2 | 2 | 1 | $1.86\cdot10^{-1}$ | Butcher | — | Heun (1900) |
| `kutta-3` | 3 | 3 | 0 | $5.89\cdot10^{-2}$ | Butcher | — | Kutta (1901) |
| `ralston-4` | 4 | 4 | 0 | $1.37\cdot10^{-2}$ | Butcher | — | Ralston (1962) |
| `shanks-4` | 4 | 4 | 0 | $1.65\cdot10^{-2}$ | Butcher | — | Shanks (1966) |
| `butcher-6` | 7 | 6 | 0 | $1.50\cdot10^{-3}$ | Butcher | — | Butcher (1964) |
| `ssp-53` | 5 | 3 | 2.650629191 | $1.66\cdot10^{-2}$ | Shu–Osher | Butcher | Ruuth (2006) |
| `jiang-shu-4` | 4 | 4 | 0 | $1.45\cdot10^{-2}$ | Shu–Osher | Butcher | Jiang & Shu (1996) |
| `ssp-43` | 4 | 3(2) | 2 | $3.61\cdot10^{-2}$ | two-register | Butcher, Shu–Osher | Kraaijevanger (1991) |
| `shanks-7` | 9 | 7 | 0 | $4.10\cdot10^{-4}$ | Butcher | — | Shanks (1966) |
| `shanks-7b` | 10 | 7 | 0 | $7.98\cdot10^{-5}$ | Butcher | — | Shanks (1966) |
| `shanks-8` | 12 | 8 | 0 | $2.10\cdot10^{-5}$ | Butcher | — | Shanks (1966) |
| `cooper-verner-8` | 11 | 8 | 0 | $1.23\cdot10^{-4}$ | Butcher | — | Cooper & Verner (1972) |
| `tmy-7s` | 9 | 7 | 0 | $1.16\cdot10^{-4}$ | Butcher | — | Tanaka, Muramatsu & Yamashita (1992) |
| `stepanov-10` | 15 | 10 | 0 | $3.50\cdot10^{-6}$ | Butcher | — | Stepanov (2025) |
| `zhang-10` | 16 | 10 | 0 | $1.43\cdot10^{-6}$ | Butcher | — | Zhang (2019) |
| `bs-32` | 4 | 3(2) | 0 | $4.18\cdot10^{-2}$ | Butcher | — | Bogacki & Shampine (1989) |
| `fehlberg-45` | 6 | 4(5) | 0 | $1.84\cdot10^{-3}$ | Butcher | — | Fehlberg (1969) |
| `tsitouras-54` | 7 | 5(4) | 0 | $1.39\cdot10^{-4}$ | Butcher | — | Tsitouras (2011) |
| `stepanov-54` | 7 | 5(4) | 0 | $1.22\cdot10^{-4}$ | Butcher | — | Stepanov (2022) |
| `pp-54a` | 7 | 5(4) | 0 | $6.55\cdot10^{-5}$ | Butcher | — | Papakostas & Papageorgiou (1996) |
| `pp-54b` | 6 | 5(4) | 0 | $8.69\cdot10^{-4}$ | Butcher | — | Papakostas & Papageorgiou (1996) |
| `dopri-65` | 8 | 6(5) | 0 | $2.33\cdot10^{-4}$ | Butcher | — | Prince & Dormand (1981) |
| `tsit-pap-64` | 7 | 6(4) | 0 | $2.12\cdot10^{-4}$ | Butcher | — | Tsitouras & Papakostas (1999) |
| `verner-65a` | 8 | 6(5) | 0 | $2.07\cdot10^{-3}$ | Butcher | — | Verner (1978) |
| `verner-65r` | 9 | 6(5) | 0 | $1.01\cdot10^{-4}$ | Butcher | — | Verner (2010) |
| `tsit-pap-75` | 9 | 7(5) | 0 | $2.83\cdot10^{-5}$ | Butcher | — | Tsitouras & Papakostas (1999) |
| `verner-76e` | 10 | 7(6) | 0 | $1.68\cdot10^{-5}$ | Butcher | — | Verner (2010) |
| `verner-76r` | 10 | 7(6) | 0 | $2.70\cdot10^{-5}$ | Butcher | — | Verner (2010) |
| `sharp-smart-76` | 11 | 7(6) | 0 | $1.27\cdot10^{-5}$ | Butcher | — | Sharp & Smart (1993) |
| `fehlberg-78` | 13 | 7(8) | 0 | $1.10\cdot10^{-5}$ | Butcher | — | Fehlberg (1968) |
| `verner-78a` | 13 | 7(8) | 0 | $3.82\cdot10^{-5}$ | Butcher | — | Verner (1978) |
| `tsit-pap-86` | 12 | 8(6) | 0 | $7.35\cdot10^{-7}$ | Butcher | — | Tsitouras & Papakostas (1999) |
| `dopri-87` | 13 | 8(7) | 0 | $4.51\cdot10^{-6}$ | Butcher | — | Prince & Dormand (1981) |
| `verner-87e` | 13 | 8(7) | 0 | $2.83\cdot10^{-7}$ | Butcher | — | Verner (2010) |
| `verner-87r` | 13 | 8(7) | 0 | $7.55\cdot10^{-6}$ | Butcher | — | Verner (2010) |
| `enright-ver-87` | 13 | 8(7) | 0 | $1.30\cdot10^{-6}$ | Butcher | — | Enright (1993) |
| `fehlberg-89` | 17 | 8(9) | 0 | $1.42\cdot10^{-6}$ | Butcher | — | Fehlberg (1968) |
| `verner-89` | 16 | 8(9) | 0 | $1.16\cdot10^{-4}$ | Butcher | — | Verner (1978) |
| `tsitouras-98` | 16 | 9(8) | 0 | $3.62\cdot10^{-7}$ | Butcher | — | Tsitouras (2001) |
| `verner-98e` | 16 | 9(8) | 0 | $3.49\cdot10^{-7}$ | Butcher | — | Verner (2010) |
| `verner-98r` | 16 | 9(8) | 0 | $3.51\cdot10^{-7}$ | Butcher | — | Verner (2010) |
| `sharp-98` | 16 | 9(8) | 0 | $7.46\cdot10^{-7}$ | Butcher | — | Sharp (2000) |
| `dopri-853` | 12 | 8(5,3) | 0 | $6.26\cdot10^{-6}$ | Butcher | — | Hairer, Nørsett & Wanner (1993) |
| `bs-54` | 8 | 5(4,4) | 0 | $2.22\cdot10^{-5}$ | Butcher | — | Bogacki & Shampine (1996) |
| `heun-3` | 3 | 3 | 0 | $4.63\cdot10^{-2}$ | Butcher | — | Heun (1900) |
| `ralston-2` | 2 | 2 | 0.5 | $1.67\cdot10^{-1}$ | Butcher | — | Ralston (1962) |
| `wang-spiteri-21` | 2 | 1 | 0 | $2.50\cdot10^{-1}$ | Butcher | — | Wang & Spiteri (2007) |
| `wang-spiteri-32` | 3 | 2 | 0 | $8.33\cdot10^{-2}$ | Butcher | — | Wang & Spiteri (2007) |
| `wang-spiteri-33` | 3 | 3 | 0 | $9.02\cdot10^{-2}$ | Butcher | — | Wang & Spiteri (2007) |
| `wang-spiteri-53` | 5 | 3 | 0 | $2.27\cdot10^{-2}$ | Butcher | — | Wang & Spiteri (2007) |
| `merson-43` | 5 | 4(3) | 0 | $5.71\cdot10^{-3}$ | Butcher | — | Merson (1957) |
| `zonneveld-43` | 5 | 4(3) | 0 | $1.45\cdot10^{-2}$ | Butcher | — | Zonneveld (1964) |
| `fehlberg-34` | 5 | 3(4) | 0 | $6.90\cdot10^{-3}$ | Butcher | — | Fehlberg (1969) |
| `higham-hall-54` | 7 | 5(4) | 0 | $1.80\cdot10^{-3}$ | Butcher | — | Higham & Hall (1990) |
| `higham-hall-54s` | 7 | 5(4) | 0 | $2.49\cdot10^{-3}$ | Butcher | — | Higham & Hall (1990) |
| `ssprk-32` | 3 | 2 | 2 | $9.32\cdot10^{-2}$ | Shu–Osher | Butcher, two-register | Ketcheson (2008) |
| `ssprk-42` | 4 | 2 | 3 | $6.21\cdot10^{-2}$ | Shu–Osher | Butcher, two-register | Ketcheson (2008) |
| `ssprk-52` | 5 | 2 | 4 | $4.66\cdot10^{-2}$ | Shu–Osher | Butcher, two-register | Ketcheson (2008) |
| `ssprk-62` | 6 | 2 | 5 | $3.73\cdot10^{-2}$ | Shu–Osher | Butcher, two-register | Ketcheson (2008) |
| `ssprk-72` | 7 | 2 | 6 | $3.11\cdot10^{-2}$ | Shu–Osher | Butcher, two-register | Ketcheson (2008) |
| `ssprk-82` | 8 | 2 | 7 | $2.66\cdot10^{-2}$ | Shu–Osher | Butcher, two-register | Ketcheson (2008) |
| `ssprk-92` | 9 | 2 | 8 | $2.33\cdot10^{-2}$ | Shu–Osher | Butcher, two-register | Ketcheson (2008) |
| `ssprk-102` | 10 | 2 | 9 | $2.07\cdot10^{-2}$ | Shu–Osher | Butcher, two-register | Ketcheson (2008) |
| `ssprk-112` | 11 | 2 | 10 | $1.86\cdot10^{-2}$ | Shu–Osher | Butcher, two-register | Ketcheson (2008) |
| `ssprk-122` | 12 | 2 | 11 | $1.69\cdot10^{-2}$ | Shu–Osher | Butcher, two-register | Ketcheson (2008) |
| `ssprk-132` | 13 | 2 | 12 | $1.55\cdot10^{-2}$ | Shu–Osher | Butcher, two-register | Ketcheson (2008) |
| `ssprk-142` | 14 | 2 | 13 | $1.43\cdot10^{-2}$ | Shu–Osher | Butcher, two-register | Ketcheson (2008) |
| `ssprk-152` | 15 | 2 | 14 | $1.33\cdot10^{-2}$ | Shu–Osher | Butcher, two-register | Ketcheson (2008) |
| `ssprk-162` | 16 | 2 | 15 | $1.24\cdot10^{-2}$ | Shu–Osher | Butcher, two-register | Ketcheson (2008) |
| `ssprk-93` | 9 | 3 | 6 | $8.97\cdot10^{-3}$ | Shu–Osher | Butcher, Ketcheson | Ketcheson (2008) |
| `ssprk-163` | 16 | 3 | 12 | $4.31\cdot10^{-3}$ | Shu–Osher | Butcher, Ketcheson | Ketcheson (2008) |
| `ssp-63` | 6 | 3 | 3.518392309 | $1.20\cdot10^{-2}$ | Shu–Osher | Butcher | Ruuth (2006) |
| `kcl-32-2r` | 4 | 3(2) | 0 | $1.12\cdot10^{-2}$ | Butcher | KCL 2R+ | Kennedy, Carpenter & Lewis (2000) |
| `kcl-43-2r` | 5 | 4(3) | 0 | $5.12\cdot10^{-3}$ | Butcher | KCL 2R+ | Kennedy, Carpenter & Lewis (2000) |
| `kcl-54-2r` | 9 | 5(4) | 0 | $1.01\cdot10^{-3}$ | Butcher | KCL 2R+ | Kennedy, Carpenter & Lewis (2000) |
| `kcl-43-3r` | 5 | 4(3) | 0 | $3.86\cdot10^{-3}$ | Butcher | KCL 3R+ | Kennedy, Carpenter & Lewis (2000) |
| `kcl-54-3r` | 8 | 5(4) | 0 | $8.31\cdot10^{-4}$ | Butcher | KCL 3R+ | Kennedy, Carpenter & Lewis (2000) |
| `ssp-downwind-75` | 7 | 5 | 0 ([with $\tilde F$](#downwind-ssp)) | $2.71\cdot10^{-3}$ | Butcher | — | Ruuth & Spiteri (2004) |
| `ssp-downwind-85` | 8 | 5 | 0 ([with $\tilde F$](#downwind-ssp)) | $1.39\cdot10^{-3}$ | Butcher | — | Ruuth & Spiteri (2004) |
| `ssp-downwind-95` | 9 | 5 | 0 ([with $\tilde F$](#downwind-ssp)) | $3.33\cdot10^{-4}$ | Butcher | — | Ruuth & Spiteri (2004) |
| `euler-ex-3` | 4 | 3(2) | 0 | $4.61\cdot10^{-2}$ | Butcher | — | Hairer, Nørsett & Wanner (1993), Euler extrapolation |
| `euler-ex-4` | 7 | 4(3) | 0 | $1.01\cdot10^{-2}$ | Butcher | — | Hairer, Nørsett & Wanner (1993), Euler extrapolation |
| `euler-ex-5` | 11 | 5(4) | 0 | $1.85\cdot10^{-3}$ | Butcher | — | Hairer, Nørsett & Wanner (1993), Euler extrapolation |
| `euler-ex-6` | 16 | 6(5) | 0 | $2.92\cdot10^{-4}$ | Butcher | — | Hairer, Nørsett & Wanner (1993), Euler extrapolation |
| `midpoint-ex-4` | 5 | 4(2) | 0 | $1.16\cdot10^{-2}$ | Butcher | — | Gragg (1965), midpoint extrapolation |
| `midpoint-ex-6` | 10 | 6(4) | 0 | $6.22\cdot10^{-4}$ | Butcher | — | Gragg (1965), midpoint extrapolation |
| `midpoint-ex-8` | 17 | 8(6) | 0 | $3.03\cdot10^{-5}$ | Butcher | — | Gragg (1965), midpoint extrapolation |
| `idc-3` | 6 | 3 | 0 | $1.56\cdot10^{-2}$ | Butcher | — | Christlieb, Ong & Qiu (2010), IDC |
| `idc-4` | 12 | 4 | 0 | $1.58\cdot10^{-3}$ | Butcher | — | Christlieb, Ong & Qiu (2010), IDC |

<SelahIcon name="ssp" :size="40" label="strong stability preserving" float />

The SSP coefficient of the table is Kraaijevanger's radius of absolute monotonicity of the Butcher arrays
(`notes/analysis-check.txt`), the scheme's whatever its storage form: 0 when the scheme is not SSP. The library computes
its own from the stored Shu–Osher form (`ssp_coefficient`), never typed in: the minimum of $\alpha_{ik}/\beta_{ik}$ over
the coefficients SELAH stores, a lower bound, equal to the table's for every stored form of the catalogue (the optimal
ones, [P2](/verification/properties/ssp-coefficients)); for a tableau built by hand, its 0 means "not computed" as well
as "not SSP".

The names are the constants `SCHEME_EULER`, `SCHEME_SSP_22`, `SCHEME_SSP_33`, `SCHEME_SSP_54`, `SCHEME_SSP_104`,
`SCHEME_RK4`, `SCHEME_LSRK_33`, `SCHEME_LSRK_54`, `SCHEME_LSRK_64`, `SCHEME_LSRK_74`, `SCHEME_LSRK_124`,
`SCHEME_LSRK_134`, `SCHEME_LSRK_144`, and the embedded pairs `SCHEME_HEUN_EULER_21`, `SCHEME_CASH_KARP_54`,
`SCHEME_DOPRI_54`, `SCHEME_CALVO_65` and `SCHEME_FEAGIN_108`, and the tableaux of issue #11 (below): the classical
fixed-step `SCHEME_RUNGE_2`, `SCHEME_HEUN_2`, `SCHEME_KUTTA_3`, `SCHEME_RALSTON_4`, `SCHEME_SHANKS_4` and
`SCHEME_BUTCHER_6`, `SCHEME_SSP_53` and `SCHEME_JIANG_SHU_4`, the embedded SSP pair `SCHEME_SSP_43`, the high-order
fixed-step `SCHEME_SHANKS_7`, `SCHEME_SHANKS_7B`, `SCHEME_SHANKS_8`, `SCHEME_COOPER_VERNER_8`, `SCHEME_TMY_7S`,
`SCHEME_STEPANOV_10` and `SCHEME_ZHANG_10`, the embedded pairs `SCHEME_BS_32`, `SCHEME_FEHLBERG_45`,
`SCHEME_TSITOURAS_54`, `SCHEME_STEPANOV_54`, `SCHEME_PP_54A`, `SCHEME_PP_54B`, `SCHEME_DOPRI_65`, `SCHEME_TSIT_PAP_64`,
`SCHEME_VERNER_65A`, `SCHEME_VERNER_65R`, `SCHEME_TSIT_PAP_75`, `SCHEME_VERNER_76E`, `SCHEME_VERNER_76R`,
`SCHEME_SHARP_SMART_76`, `SCHEME_FEHLBERG_78`, `SCHEME_VERNER_78A`, `SCHEME_TSIT_PAP_86`, `SCHEME_DOPRI_87`,
`SCHEME_VERNER_87E`, `SCHEME_VERNER_87R`, `SCHEME_ENRIGHT_VER_87`, `SCHEME_FEHLBERG_89`, `SCHEME_VERNER_89`,
`SCHEME_TSITOURAS_98`, `SCHEME_VERNER_98E`, `SCHEME_VERNER_98R`, `SCHEME_SHARP_98`, and the pairs with two estimates
`SCHEME_DOPRI_853` and `SCHEME_BS_54`; and those of issue #14 ([below](#the-tableaux-of-issue-14)): `SCHEME_HEUN_3`,
`SCHEME_RALSTON_2`, `SCHEME_WANG_SPITERI_21`, `SCHEME_WANG_SPITERI_32`, `SCHEME_WANG_SPITERI_33`,
`SCHEME_WANG_SPITERI_53`, and the pairs `SCHEME_MERSON_43`, `SCHEME_ZONNEVELD_43`, `SCHEME_FEHLBERG_34`,
`SCHEME_HIGHAM_HALL_54` and `SCHEME_HIGHAM_HALL_54S`, and the SSP families `SCHEME_SSPRK_32` … `SCHEME_SSPRK_162`
(`SCHEME_SSPRK_42`, `SCHEME_SSPRK_52`, `SCHEME_SSPRK_62`, `SCHEME_SSPRK_72`, `SCHEME_SSPRK_82`, `SCHEME_SSPRK_92`,
`SCHEME_SSPRK_102`, `SCHEME_SSPRK_112`, `SCHEME_SSPRK_122`, `SCHEME_SSPRK_132`, `SCHEME_SSPRK_142`,
`SCHEME_SSPRK_152`), `SCHEME_SSPRK_93`, `SCHEME_SSPRK_163` and `SCHEME_SSP_63`
([below](#ssp-families)), and Kennedy, Carpenter & Lewis's low-storage pairs `SCHEME_KCL_32_2R`, `SCHEME_KCL_43_2R`,
`SCHEME_KCL_54_2R`, `SCHEME_KCL_43_3R`, `SCHEME_KCL_54_3R` ([below](#kcl-pairs)), and the 3S* schemes
`SCHEME_KETCHESON_43_3S`, `SCHEME_PKD_53_3S`, `SCHEME_PKD_94_3S`, `SCHEME_PKD_105_3S`, `SCHEME_RDPK_32_3S`,
`SCHEME_RDPK_43_3S`, `SCHEME_RDPK_54_3S` ([below](#ketcheson-3s)), and Ruuth & Spiteri's downwind-biased
`SCHEME_SSP_DOWNWIND_75`, `SCHEME_SSP_DOWNWIND_85`, `SCHEME_SSP_DOWNWIND_95` ([below](#downwind-ssp), #16), and
the extrapolation and deferred-correction schemes `SCHEME_EULER_EX_3`, `SCHEME_EULER_EX_4`, `SCHEME_EULER_EX_5`,
`SCHEME_EULER_EX_6`, `SCHEME_MIDPOINT_EX_4`, `SCHEME_MIDPOINT_EX_6`, `SCHEME_MIDPOINT_EX_8`, `SCHEME_IDC_3`,
`SCHEME_IDC_4` ([below](#extrapolation), #18);
`RK_SCHEMES` lists them all. The order of a pair is
that of its advancing weights, the embedded one in parentheses: `dopri-54` advances at order 5 (FOODIE names it
order 4). The entries of `RK_SCHEMES` are
fixed-length strings padded with blanks: `trim` them before passing them on. An unknown name gives a tableau of 0
stages.

Every list of names, of every family and in the tests, has the length `SCHEME_NAME_LEN` (16; `FORM_NAME_LEN` for the
lists of storage forms). An array constructor with a shorter type-spec truncates a longer name without a diagnostic,
and a lookup of the truncated name then fails: `[character(7) :: 'lsrk-124']` holds `lsrk-12`, so
`registers_needed` would return −1 and the golden test would skip the scheme. Each family module stops the build
when one of its names is not shorter than `SCHEME_NAME_LEN`, and `selah_test_storage` checks that every listed name is
found.

### The coefficient forms

For an autonomous system $u' = F(u)$, with $Y_i$ the stages:

- **Butcher**: $Y_i = u^n + \Delta t \sum_j a_{ij} F(Y_j)$, $u^{n+1} = u^n + \Delta t \sum_j b_j F(Y_j)$, $c = A\mathbf 1$.
  The form the order conditions and the reflux weights $b_j$ are stated in.
- **Shu–Osher**: $Y_1 = u^n$, $Y_i = \sum_{k<i} \left(\alpha_{ik} Y_k + \Delta t\, \beta_{ik} F(Y_k)\right)$,
  $u^{n+1} = Y_{s+1}$. With $\alpha_{ik}, \beta_{ik} \ge 0$ each stage is a convex combination of forward-Euler
  steps, and the SSP coefficient is $\min \alpha_{ik}/\beta_{ik}$.
- **Two-register Shu–Osher**: $Y_{i+1} = a_i Y_1 + b_i Y_i + c_i \Delta t F(Y_i)$: only $u^n$ and the current
  stage are kept. These are ADAM's `runge-kutta-1/2/3` (`ark`, `brk`, `crk`).
- **Williamson 2N**: $\Delta Q_i = A_i \Delta Q_{i-1} + \Delta t F(Y_i)$, $Y_{i+1} = Y_i + B_i \Delta Q_i$.

`runge-kutta-2` and `runge-kutta-3` of ADAM are `ssp-22` and `ssp-33` in two-register form: the same methods, with
less storage and no access to the per-stage residuals.

Each form is a type, returned by name for the schemes that have it (0 stages for the others) and converted to the
Butcher tableau by a pure function; `order` is optional and sets the tableau's declared order:

| Form | Type and coefficients | By name | To Butcher |
|---|---|---|---|
| Butcher | `butcher_tableau`: `a`, `b`, `c`, `stages`, `order`, `ssp_coefficient`; an embedded pair's `b_hat`, `embedded_order` (`b_hat2`, `embedded_order2` for a second estimate), a continuous extension's `b_dense`, `dense_order`; an IMEX pair's implicit tableau `a_im`, `b_im`, `c_im`, `b_hat_im` | `butcher(name)`: every Runge–Kutta scheme, the DIRKs and the IMEX pairs | — |
| Shu–Osher | `shu_osher_form`: `alpha`, `beta` of shape $(s+1, s)$ | `shu_osher(name)`: the SSP schemes | `butcher_from_shu_osher(so [, order])` |
| Two-register Shu–Osher | `shu_osher_2r_form`: `a`, `b`, `c` | `shu_osher_2r(name)`: `euler`, `ssp-22`, `ssp-33`, `ssp-43`, `ssprk-<s>2` | `butcher_from_shu_osher_2r(r [, order])`; `shu_osher_from_2r(r)` gives the Shu–Osher form |
| 3S* | `ketcheson_3s_form`: `g1`, `g2`, `g3`, `beta`, `delta` per stage | `ketcheson_3s(name)`: the seven `*-3s` schemes | the Butcher arrays are computed in 50 digits by the notes' generator, typed from their JSON |
| Runge–Kutta–Chebyshev | `rkc_form`: `mu`, `nu`, `mut`, `gamt` per stage, `kind`, `beta` | `rkc(name)`: `rkc1-<s>`, `rkc2-<s>` | `butcher(name)` builds the Butcher arrays from the recurrence |
| Williamson 2N | `williamson_2n_form`: `a` ($A_i$, $A_1 = 0$), `b` ($B_i$) | `williamson_2n(name)`: `lsrk-33` to `lsrk-144` | `butcher_from_williamson_2n(w [, order])` |

The queries on a form, all pure:

| Query | Returns |
|---|---|
| `is_explicit(bt)` | whether the tableau is strictly lower triangular and not an IMEX pair |
| `is_additive(bt)` | whether the tableau is an IMEX pair (its implicit tableau allocated) |
| `imex_low_storage_depth(bt)` | an IMEX pair's low-storage depth $r$: the pair runs in `FORM_IMEX_LOW_STORAGE`, $2r$ registers, when $r$ is 2 or 3 |
| `ssp_coefficient(so)` | $\min \alpha_{ik}/\beta_{ik}$ over $\beta_{ik} > 0$; 0 when the form is not a convex combination of forward-Euler steps |
| `euler_step_fractions(so)` | per stage $k$, $f_k = \max_i \beta_{ik}/\alpha_{ik}$: the forward-Euler step its residual takes, as a fraction of $\Delta t$ (the stepper's `stage_euler_fraction`, [Limiters](./stepper#limiters-and-forward-euler-steps)) |
| `stability_polynomial(bt)` | the coefficients $g_0, \dots, g_s$ of $R(z) = \sum_k g_k z^k$, $g_k = b^T A^{k-1}\mathbf 1$, of an explicit tableau |
| `imag_axis_bound(bt)`, `real_axis_bound(bt)` | the largest $\beta$ with $\lvert R\rvert \le 1$ on $[0, i\beta]$ and on $[-\beta, 0]$ |

### Storage

<SelahIcon name="low-storage" :size="40" label="low storage" float />

`registers_needed(scheme, form)` counts the field-sized buffers a step needs besides the solution, the residual
buffer included:

| Form | Buffers | Schemes |
|------|---------|---------|
| `FORM_BUTCHER`       | s + 1 (stage state + s residuals); s + 2 for a DIRK (+ $E_i$), 2s + 2 for an IMEX pair | every RK scheme |
| `FORM_SHU_OSHER_2R`  | 2 (3 for `ssp-43`, its error accumulator) | `euler`, `ssp-22`, `ssp-33`, `ssp-43`, `ssprk-32` to `ssprk-162` |
| `FORM_WILLIAMSON_2N` | 2 | `lsrk-33` to `lsrk-144` |
| `FORM_KETCHESON_2R`  | 2 | `ssp-104`, `ssprk-93`, `ssprk-163` |
| `FORM_KCL_2R`        | 4 (the next stage's state, the residual, the estimate, $u^n$) | `kcl-32-2r`, `kcl-43-2r`, `kcl-54-2r` (`KCL2R_SCHEMES`) |
| `FORM_KCL_3R`        | 5 (and the part of a residual the stage after the next reads) | `kcl-43-3r`, `kcl-54-3r` (`KCL3R_SCHEMES`) |
| `FORM_KETCHESON_3S`  | 3 ($S_2$, the residual, $S_3 = u^n$); 4 for a pair (its error accumulator) | `ketcheson-43-3s`, `pkd-53-3s`, `pkd-94-3s`, `pkd-105-3s`, `rdpk-32-3s`, `rdpk-43-3s`, `rdpk-54-3s` (`KETCHESON3S_SCHEMES`; the pairs `KETCHESON3S_PAIRS`) |
| `FORM_RKC`           | 5 ($Y_0 = u^n$, the residual, $F(Y_0)$, $Y_{j-1}$, $Y_{j-2}$) for every s | `rkc1-<s>`, `rkc2-<s>`, $2 \le s \le$ `RKC_MAX_STAGES` = 16 ([below](#rkc)) |
| `FORM_SPLITTING`     | 1 | every splitting scheme |
| `FORM_LEAPFROG`      | 2 (the history, kept across steps, and the residual) | `leapfrog`, `leapfrog-raw` |
| `FORM_LINEAR_SSP_2R` | 2 (the running combination and the residual) | `lssp-<s>`, `lssp-<s>-1` |
| `FORM_MULTISTEP`     | $m_r + 1 + m_s$ (the residual ring, $R^n$ and $m_r$ residual levels; the solution ring, $m_s$ levels; kept across steps) | `ab-<k>` ($k$: $m_r = k - 1$, $m_s = 0$) |
| `FORM_IMEX_LOW_STORAGE` | $2r$ (the stage state, $E_i$, and $K^{\mathrm E}$, $K^{\mathrm I}$ of the last $r - 1$ stages) | the IMEX pairs of depth $r = 2, 3$: 19 of the 27 ([IMEX schemes](#imex-schemes)) |

`ssp-104` is the reason the low-storage forms matter. In Butcher form it needs 11 buffers, but 2 in Ketcheson's. Its
effective SSP coefficient per stage is 0.6, against 0.30 for `ssp-54`.

### The Kennedy–Carpenter–Lewis pairs {#kcl-pairs}

Kennedy, Carpenter & Lewis (2000) built explicit pairs whose Butcher array has $a_{ij} = b_j$ below its first
(2R) or first two (3R) subdiagonals: each stage then needs the solution so far and the last one or two residuals
only. SELAH runs them in `FORM_KCL_2R` and `FORM_KCL_3R`, one fused pass per stage (`selah_kcl_stage`): the next
stage's state, the solution advanced, and the error estimate accumulated, with $u^n$ kept for `reject_step` and the
estimate's relative tolerance (the paper's "+" registers): 4 and 5 registers whatever the stages, against $s + 1$ in the
Butcher form (10 for `kcl-54-2r`). Their stages past the first are in a register of their own (`stage_state_is_q` is
false for them).

| Name | Stages | Order | Form | Registers | Paper |
|---|---|---|---|---|---|
| `kcl-32-2r` | 4 | 3(2) | `FORM_KCL_2R` | 4 | RK3(2)4[2R+]C |
| `kcl-43-2r` | 5 | 4(3) | `FORM_KCL_2R` | 4 | RK4(3)5[2R+]C |
| `kcl-54-2r` | 9 | 5(4) | `FORM_KCL_2R` | 4 | RK5(4)9[2R+]S |
| `kcl-43-3r` | 5 | 4(3) | `FORM_KCL_3R` | 5 | RK4(3)5[3R+]C |
| `kcl-54-3r` | 8 | 5(4) | `FORM_KCL_3R` | 5 | RK5(4)8[3R+]C |

The paper prints its coefficients as fractions of 9- to 15-digit integers that meet the order conditions to about
$10^{-26}$ (they round the designed values): `notes/methods/kcl-*.json` record them with 25 digits, and the Butcher
arrays follow from the forms' structure. Verified: each form gives its Butcher form's solution within 1.5e-15 over 40
steps and its estimate within its rounding, and a rejected step comes back bitwise
([C2](/verification/contracts/forms#kcl-forms)).

### The 3S* schemes {#ketcheson-3s}

Ketcheson's 3S* form (2010; Parsani, Ketcheson & Deconinck 2013, Algorithm 1) keeps three registers whatever the
stages: per stage, $S_2 \mathrel{+}= \delta_k S_1$ and
$S_1 = \gamma_{1,k} S_1 + \gamma_{2,k} S_2 + \gamma_{3,k} S_3 + \beta_k\Delta t\,F(S_1)$, from $S_1 = S_3 = u^n$,
$S_2 = 0$. In SELAH $S_1$ is `q` itself (every stage state is `q`), $S_3 = u^n$ serves `reject_step` and the estimate's
tolerance, and a pair accumulates $\Delta t(b_k - \hat b_k)R$ in a fourth register: `FORM_KETCHESON_3S`, one fused pass
per stage (`selah_ketcheson_3s_stage`).

| Name | Stages | Order | Registers | Source |
|---|---|---|---|---|
| `ketcheson-43-3s` | 5 | 4(3) | 4 | Ketcheson (2010), RK4(3)5[3S*], Table 6: the estimate of his $\delta_{m+1}$, $\delta_{m+2}$ |
| `pkd-53-3s`, `pkd-94-3s`, `pkd-105-3s` | 5, 9, 10 | 3, 4, 5 | 3 | Parsani, Ketcheson & Deconinck (2013), ERK(5,3), ERK(9,4), ERK(10,5) |
| `rdpk-32-3s`, `rdpk-43-3s`, `rdpk-54-3s` | 5, 9, 10 | 3(2), 4(3), 5(4) | 4 | Ranocha, Dalcin, Parsani & Ketcheson (2022), the non-FSAL RK3(2)5, RK4(3)9, RK5(4)10[3S*+]; $\beta$ from the authors' repository (the paper's $\beta$ column is $b$) |

The JSONs keep the printed coefficients (15 or 16 decimals); `notes/`'s generator computes each Butcher array from
them in 50 digits, and the order conditions hold to the printed digits. Each 3S* form gives its Butcher form's
solution within 0.4 to 3.3e-14 over 40 steps (the stored coefficients round the method differently), and a pair's
estimate within its rounding ([C2](/verification/contracts/forms#kcl-forms)).

### Runge–Kutta–Chebyshev {#rkc}

The stabilized explicit schemes of #14 (phase 3): an s-stage step whose real-axis stability limit $\beta(s)$ grows as
$s^2$, for diffusion-dominated problems a caller would otherwise step at $\Delta t \le 2/\rho$. With $T_j$ the
Chebyshev polynomials and $w_0 = 1 + \varepsilon/s^2$,

$$Y_1 = Y_0 + \tilde\mu_1\Delta t\,F(Y_0),\quad
Y_j = (1-\mu_j-\nu_j)Y_0 + \mu_jY_{j-1} + \nu_jY_{j-2} + \tilde\mu_j\Delta t\,F(Y_{j-1}) + \tilde\gamma_j\Delta t\,F(Y_0),$$

$Y_0 = u^n$, $u^{n+1} = Y_s$:

| Name | Order | Damping $\varepsilon$ | $\beta(s)$ | Source |
|---|---|---|---|---|
| `rkc1-<s>`, $2 \le s \le 16$ | 1 | 0.05 | $2w_0/w_1$: 7.81 ($s = 2$) to 495.7 ($s = 16$), $\to 1.936\,s^2$ | van der Houwen & Sommeijer (1980) |
| `rkc2-<s>`, $2 \le s \le 16$ | 2 | 2/13 | 2.0 ($s = 2$) to 166.7 ($s = 16$), about $0.65\,s^2$ | Verwer, Hundsdorfer & Sommeijer (1990); Sommeijer, Shampine & Verwer (1997) |

The names are parsed (`rkc_kind_of(name)`, `rkc_stages_of(name)`; `rkc_name(kind, s)` writes one), and
`rkc(name)` returns the coefficients (`rkc_form`; its `beta` is the closed form of the limit). They are typed constants,
computed once in 50 digits by `notes/rkc-check.py`, which checks the order (the recurrence's Butcher arrays against
every rooted-tree condition) and $\beta(s)$ (a bisection of $|P_s| = 1$ through the stage recurrence against the closed
forms, to $10^{-41}$): no recurrence runs on the device. `FORM_RKC` keeps five registers for every s, $Y_{j-1}$ and
$Y_{j-2}$ swapping roles by index, never by copy, one fused pass per stage (`selah_rkc_stage`); its stage states past
the first are registers whose masked cells hold $u^n$ (the Butcher form's `masked_q=.true.`). The stage count is the caller's to give
(decision D5 of #14): `rkc_stages(kind, rho_dt [, safety])` returns the fewest stages with
$\beta(s) \ge$ `safety` $\rho\Delta t$ (0 above $\beta(16)$), and `stepper%rkc_set_stages(s)` switches the coefficient
set between steps, the registers unchanged. RKC2 carries the estimate of Sommeijer, Shampine & Verwer (1997),
$\frac45(Y_0 - Y_s) + \frac25\Delta t\,(F(Y_0) + F(Y_s))$, with `fsal=.true.`: $F(Y_s)$ is evaluated as stage $s + 1$ and
reused as the next step's $F(Y_0)$, so the estimate costs no residual ([Diffusion with RKC](/cookbook/diffusion-rkc)).
Verified: each scheme in `FORM_RKC` equals its Butcher form within $2.9\times10^{-14}$ over 100 steps of the 1-D heat
equation at $0.9\,\beta(s)/\rho$, and grows past $1.1\,\beta(s)/\rho$; `rkc_stages` is exact against the typed
limits; the estimate equals a host reference and falls by 8 when $\Delta t$ halves (`selah_test_rkc`).

### The SSP families of issue #14 {#ssp-families}

Ketcheson (2008) gives two families of optimal SSP schemes, each in two registers whatever its stage count, and SELAH
types both from their formulas (`notes/methods/ssprk-*.json` holds the exact tableaux the checks read):

| Name | Stages | Order | $C$ | $C/s$ | Low-storage form |
|---|---|---|---|---|---|
| `ssprk-<s>2`, $3 \le s \le 16$ | $s$ | 2 | $s - 1$ | $1 - 1/s$ | `FORM_SHU_OSHER_2R`, 2 registers: $s - 1$ Euler steps of $\Delta t/(s-1)$ from $u^n$, then $u^{n+1} = (u^n + (s - 1)(q + \Delta t F(q)/(s-1)))/s$ ($u^n$ kept: 2N*) |
| `ssprk-93`, `ssprk-163` ($n = 3, 4$) | $n^2$ | 3 | $n^2 - n$ | $1 - 1/n$ | `FORM_KETCHESON_2R`, 2 registers: Euler steps of $\Delta t/r$, $r = n^2 - n$; the state after step $(n-1)(n-2)/2$ saved in $q_2$; at stage $n(n+1)/2$, $q = (n q_2 + (n - 1)(q + \Delta t F(q)/r))/(2n - 1)$ (2N: $u^n$ not kept) |
| `ssp-63` | 6 | 3 | 3.518392309 | 0.586 | none: Shu–Osher (Ruuth's Table 1, 15 digits), Butcher |

`ssprk-22` would be `ssp-22`, and $n = 2$ of the second family is `ssp-43`: neither is repeated. The SSP coefficient of
each is Kraaijevanger's radius of its Butcher arrays (`notes/analysis-check.txt`: $s - 1$ and $n^2 - n$ exactly,
`ssp-63` within $10^{-9}$ of Ruuth's), and the minimum $\alpha/\beta$ of the stored form is the same: these forms are
optimal. Verified: each form gives its Butcher solution to round-off (`ssprk-32`, `ssprk-162`, `ssprk-93`, `ssprk-163`
in [C2](/verification/contracts/forms): 1.8 to 3.7e-15 over 40 steps); total variation non-increasing on the upwind
advection up to $\nu = C$, and growing from $1.05\,C$ on the sweep's grid ([P1](/verification/properties/ssp-tvd)).
`ssprk-163` keeps 2 registers where its Butcher form needs 17.

<<< @/examples/snippets/cookbook_schemes-ssp-families.F90{fortran}

<<< @/examples/output/schemes-ssp-families.txt{text}

**Linear order.** On a linear constant-coefficient problem, $u' = Lu$, a tableau's accuracy is set by its stability
polynomial alone: its linear order, the largest $p$ with $b^TA^{j-1}\mathbf 1 = 1/j!$ for $j \le p$, can exceed its order.
Of the catalogue's tableaux `dopri-65` and `tsit-pap-64` (order 6) have linear order 7, and `shanks-7b` (order 7) has 8
([A5's table](/verification/accuracy/stability), column *Linear order*; `notes/analysis-check.txt` for every tableau).

### The linear-SSP family

FOODIE's linear strong-stability-preserving schemes (Gottlieb, Shu & Tadmor 2001), for every stage count
$2 \le s \le$ `LSSP_MAX_STAGES` (20):
- `lssp-<s>` chains s Euler steps of $\Delta t$ and combines the chain's states with FOODIE's weights $\alpha_k$: order
  s, SSP coefficient 1;
- `lssp-<s>-1` chains s Euler steps of $\Delta t/2$: order $s - 1$, SSP coefficient 2.

Their order holds on **linear autonomous** problems only (the conditions of the nonlinear trees fail beyond order 2):
`butcher_tableau%order` is that linear order. `lssp_name(s, order_s)` writes a name; `butcher` and `registers_needed`
read it. They run in the Butcher form or in `FORM_LINEAR_SSP_2R`, two registers whatever s: the chain in q, the
running combination $\sum \alpha_k u^{(k)}$ in the other register. Stage k is evaluated at $c_k = \theta (k - 1)$
($\theta$ = 1, or 1/2), the stage's true time; FOODIE evaluated it at $t + (s - 2)\Delta t$. FOODIE computed the
factorial in the weights as a default integer, which wraps at 13 stages and leaves the scheme inconsistent; SELAH
computes it in `R_P` (`selah_test_lssp` checks $R(z)$ against $e^z$ for every s).

### The tableaux of issue #11

Issue #11 re-implements explicit Runge–Kutta tableaux from their original papers (none above 17 stages: every stage
is a field register). Each is typed into `notes/methods/<name>.json` as its source prints it (exact rationals and
surds, or the paper's decimals with their digit count) and checked by `notes/methods-check.py` against every
rooted-tree condition up to its order in 100-digit arithmetic: within $10^{-60}$ for exact coefficients, within ten
units of the last published digit for decimals, and some condition of the next order missed by more than $10^{-6}$ of
its target $1/\gamma(t)$ (the order is exact). The same script writes `src/lib/selah_schemes_fixed.F90` (and the
pairs' module): rationals whose terms are exact in single precision as `p/q`, every other coefficient as 40 significant
digits rounded once by the compiler. A tableau that fails its conditions does not enter: the printed coefficients stay
in `notes/methods/rejected/` with the residuals that rule them out.

The classical fixed-step schemes:

| Name | Source | Notes |
|---|---|---|
| `runge-2` | Runge (1895) | the explicit midpoint rule |
| `heun-2` | Heun (1900) | the tableau of `ssp-22`, the classical name |
| `kutta-3` | Kutta (1901) | c = 0, 1/2, 1 |
| `ralston-4` | Ralston (1962) | minimum error bound; exact surds in √5 from his formula (5.1) at his optimum (he prints 8 places) |
| `shanks-4` | Shanks (1966) | formula (4-4) |
| `butcher-6` | Butcher (1964) | seven stages, order 6 (no six-stage order-6 scheme exists) |

The high-order fixed-step schemes. Above order 6 the observed order is beyond what double-precision coefficients show
on a few steps; their order is the conditions' (checked in quadruple precision by `selah_test_schemes` too):

| Name | Source | Notes |
|---|---|---|
| `shanks-7` | Shanks (1966) | formula (7-9), 9 stages |
| `shanks-7b` | Shanks (1966) | formula (8-10), 10 stages: published as order 8 "approximately"; every condition to order 7 holds exactly, 51 of the 115 of order 8 fail (the largest by $1.6\cdot10^{-5}$): order 7 |
| `shanks-8` | Shanks (1966) | formula (8-12), 12 stages |
| `cooper-verner-8` | Cooper & Verner (1972) | 11 stages, surds in $\sqrt{21}$; $c_8 = (7 - \sqrt{21})/14 = c_7$ (the reprint the digits were read from prints $+\sqrt{21}$, against its own row sum) |
| `tmy-7s` | Tanaka, Muramatsu & Yamashita (1992) | their "Area 97", nearly the largest absolute-stability region of the nine-stage seventh-order family, 20 digits |
| `stepanov-10` | Stepanov (2025) | 15 stages, the nodes 6 to 14 of a Lobatto rule, 90 digits |
| `zhang-10` | Zhang (2019) | 16 stages, found by numerical search, 67 digits; it misses order 11 by $6.6\cdot10^{-7}$ only |

Their siblings that SELAH leaves out: Tanaka et al.'s "Nolls 97" (the smallest error constant) has entries up to 460
that cancel in each row, and misses SELAH's 64-ε stage contracts in double precision, as Shanks's (5-5); Ōno's (2003)
and Hairer's (1978) order-10 schemes were not reachable (Ōno prints only the free parameters of his).

Two schemes are published in the Shu–Osher form, typed as printed in `shu_osher` and converted at run time, as `ssp-54`:

| Name | Source | Notes |
|---|---|---|
| `ssp-53` | Ruuth (2006) | the globally optimal SSP(5,3), 15 decimals, SSP coefficient 2.65062919143939 (computed: within $10^{-10}$); its rows use $u^n$, $Y_2$ and $Y_4$, so it runs in the Butcher form (6 registers). Spiteri and Ruuth's 2002 digits of SSP(5,3) meet the order conditions to $3\cdot10^{-10}$ only |
| `jiang-shu-4` | Jiang & Shu (1996) | the tableau of `rk4`, written with $\alpha_{51} = -1/3$: not SSP (coefficient 0); every stage is needed by the last, so no form saves a register |

The embedded pairs of orders 3(2) to 6(5), in the Butcher form (`fsal`: first same as last, $a_{s,:} = b$, $c_s = 1$):

| Name | Source | Notes |
|---|---|---|
| `bs-32` | Bogacki & Shampine (1989) | 4 stages, fsal; digits read from a later reprint of the 1989 table |
| `fehlberg-45` | Fehlberg (1969) | 6 stages, NASA TR R-315 Table III; **advances with its fourth-order weights** as published (#11 D4): `order` 4, `embedded_order` 5. Its estimate is the error of the fourth-order step, of order 5: give a controller `min(order, embedded_order)` |
| `tsitouras-54` | Tsitouras (2011) | 7 stages, fsal, 16 digits (the author's preprint; its column of $\hat b$ prints $b - \hat b$) |
| `stepanov-54` | Stepanov (2022) | 7 stages, fsal, exact rationals |
| `pp-54a` | Papakostas & Papageorgiou (1996) | NEW5(4)F, 7 stages, fsal: Table 2 prints $b_6 = a_{76} = -4389/430$, a misprint: $+4389/430$ is the only value that meets the quadrature conditions, and the paper's own algorithm gives it |
| `pp-54b` | Papakostas & Papageorgiou (1996) | NEW5(4), 6 stages, from the paper's algorithm and its Table 1 parameters (no tableau printed) |
| `dopri-65` | Prince & Dormand (1981) | RK6(5)8M, 8 stages (digits from a code that carries them, the paper being out of reach) |
| `tsit-pap-64` | Tsitouras & Papakostas (1999) | NEW6(4), 7 stages: the author's copy has four one-digit misprints ($b_3$, $a_{42}$, $a_{63}$, $a_{75}$), corrected because only the corrected digits meet the conditions exactly |
| `verner-65a` | Verner (1978) | 8 stages, the 1978 6(5) pair (the coefficients of the DVERK code built on it) |
| `verner-65r` | Verner (2010) | 9 stages, fsal, the "robust" pair of the author's coefficient file |

Verner's "efficient" 6(5) pair (2010) is not in: its entries reach 208 and cancel in each row ($b_7 = -176$,
$b_8 = 172$), so in double precision its conditions and stage contracts miss 64 ε. Not found: Sharp and Smart's 5(4)
(1993), a second 1978 Verner 6(5) set, a Tsitouras–Famelis 6(5) pair.

The embedded pairs of orders 7 to 9 (Butcher form). Their rows hold entries of both signs in the tens to hundreds
(the largest sum of $|a_{ij}|$ over a row: 371 for `tsitouras-98`, 2310 for `verner-89`): a stage state carries the
rounding of that sum, and the tests that compare two ways of summing a row allow 64 ε times it:

| Name | Source | Notes |
|---|---|---|
| `tsit-pap-75` | Tsitouras & Papakostas (1999) | 9 stages, 7(5), 20-digit rational approximations (the author's file) |
| `verner-76e`, `verner-76r` | Verner (2010) | 10 stages, the "efficient" and "robust" 7(6) pairs |
| `sharp-smart-76` | Sharp & Smart (1993) | 11 stages, one more evaluation than the minimum (digits from a code that carries them) |
| `fehlberg-78` | Fehlberg (1968) | 13 stages, NASA TR R-287, **advancing at order 7** as published (#11 D4). Its $b - \hat b$ sits on stages 1, 11, 12, 13 at abscissas 0, 1, 0, 1: when $F$ depends on $t$ only, the estimate is 0 (`selah_test_embedded` shows it) |
| `verner-78a` | Verner (1978) | 13 stages, a 7(8) pair advancing at order 7 (the 1978 attribution read from a code that cites no paper: provisional) |
| `tsit-pap-86` | Tsitouras & Papakostas (1999) | 12 stages, 8(6), 20 digits |
| `dopri-87` | Prince & Dormand (1981) | RK8(7)13M, 28 digits (the paper's rationals are approximations; the digits of a code written with the authors) |
| `verner-87e`, `verner-87r` | Verner (2010) | 13 stages, the efficient and robust 8(7) pairs |
| `enright-ver-87` | Enright (1993) | Verner's 13-stage 8(7) pair used there |
| `fehlberg-89` | Fehlberg (1968) | 17 stages, 32 digits, advancing at order 8 (#11 D4): Table XII prints $\beta_{10,6}$ (SELAH's $a_{11,7}$) with a wrong digit, corrected (0.110298…, not 0.110293…: $c = A\mathbf 1$ and four stage conditions of the row require it) |
| `verner-89` | Verner (1978) | 16 stages, an 8(9) pair advancing at order 8, surds in $\sqrt 6$ |
| `tsitouras-98` | Tsitouras (2001) | 16 stages, 9(8), 55 digits (the author's coefficient file) |
| `verner-98e`, `verner-98r` | Verner (2010) | 16 stages, the efficient and robust 9(8) pairs, surds in $\sqrt 6$ |
| `sharp-98` | Sharp (2000) | 16 stages, 9(8) for ephemerides (the paper prints only its free parameters; digits from a code) |

Not in: Kovalnogov et al.'s 8(7) (2022): entries up to $3.6\cdot10^4$, whose rounding defeats the polynomial
exactness, the particle drift and the forest's seams in double precision even with that scaled bound; a second 1978
Verner 7(8) set (not reached).

Two pairs carry a second set of embedded weights, `b_hat2` (`embedded_order2`): `step_error(..., second=.true.)` gives
the second estimate, and the caller combines the two ([An adaptive step](/cookbook/adaptive-step#two-estimates)):

| Name | Source | Notes |
|---|---|---|
| `dopri-853` | Hairer, Nørsett & Wanner (1993) | the Dormand–Prince 8(5,3) pair of their DOP853 code, 12 stages, 28 digits: $\hat b$ of order 5 (the code's $b - $ER), $\hat b_2$ of order 3 (BHH at stages 1, 9, 12); `dop853_error` combines them as the code does |
| `bs-54` | Bogacki & Shampine (1996) | 7 stages and the first-same-as-last eighth, both estimates of order 4: $\hat b$ needs 7 stages (it can reject a step before the eighth), $\hat b_2$ uses the eighth; a step passes both |

The embedded SSP pair runs in the two-register form, the only one so far whose error estimate is not the Butcher
form's:

| Name | Source | Notes |
|---|---|---|
| `ssp-43` | Kraaijevanger (1991); Conde, Fekete & Shadid (2018) | SSP(4,3), $C = 2$, stages at $c = 0, 1/2, 1, 1/2$, with the embedded second-order weights $\hat b = (1/4, 1/4, 1/4, 1/4)$ (SSP themselves); in the two-register form a third register accumulates $\Delta t \sum_k (b_k - \hat b_k) R_k$ during the stages: 3 registers instead of 5 ([An adaptive step](/cookbook/adaptive-step)) |

Shanks's five-stage formula (5-5) is not in: it has order 5 "only for certain values of h"; at order 4 its rows
cancel terms of $10^4$ ($a_{52} = 11500$ with $c_2 = 1/9000$), and its stages miss 64 ε in double precision.

### The tableaux of issue #14

Issue #14 (step 2.1) adds classical tableaux and pairs by the same routine: a JSON per tableau as its source prints it,
checked by `notes/methods-check.py` and generated into the same modules; each also carries the analysis of
[the whole catalogue](/verification/properties/ssp-coefficients) (`notes/analysis-check.txt`: SSP coefficient,
internal amplification, error constants, linear order, controller stability).

| Name | Source | Notes |
|---|---|---|
| `heun-3` | Heun (1900) | his formula VI): $c = 0, 1/3, 2/3$, $b = (1/4, 0, 3/4)$ |
| `ralston-2` | Ralston (1962) | the minimum-error-bound second-order scheme, $c_2 = 2/3$; SSP with $C = 1/2$ |
| `wang-spiteri-21`, `-32`, `-33`, `-53` | Wang & Spiteri (2007) | their NSSP(2,1), (3,2), (3,3), (5,3): designed for the linear stability of WENO5 with a zero weight, not SSP. NSSP(3,3) has a stage before the step, $c_2 = -4/9$; NSSP(5,3) chains four Euler-like stages (stability function $1 + z + z^2/2 + z^3/6 + z^4/32 + z^5/224$) |
| `merson-43` | Merson (1957) | read in the Encyclopedia of Mathematics (the 1957 proceedings are not online); $\hat b = (1/2, 0, -3/2, 2, 0)$, of order 3 |
| `zonneveld-43` | Zonneveld (1964) | the tract's $r = 4$: classical rk4 and a fifth stage at $c = 3/4$; $\hat b = y^* - \mathrm{th}^4\mathrm{dy}$, of order 3 |
| `fehlberg-34` | Fehlberg (1969) | RK3(4), formula 1 of NASA TR R-315: **advances with its third-order weights**, first-same-as-last on that solution, as the report does (#11's D4, as `fehlberg-45`): `order` 3, `embedded_order` 4 |
| `higham-hall-54`, `-54s` | Higham & Hall (1990) | RK5(4)7FEq1 and RK5(4)7FEq3: Dormand–Prince-type FSAL pairs designed for a stable step-size controller at the stability boundary; the paper's $\mu_\pi$ (0.925, 0.731) is the elementary controller's spectral radius that [P8](/verification/properties/controller-stability) computes (0.9253, 0.7309). Eq3 stays stable over the wider range of the dominant eigenvalue's argument. The paper's Eq2 is not in |

Not in, for want of a source to read: Sharp & Smart's 3(2) pair, Söderlind's 4(3) pair and a six-stage fifth-order
scheme of Butcher ([Sources](/guide/sources#the-classical-tableaux-and-pairs-of-issue-14)).

### Downwind-biased SSP schemes {#downwind-ssp}

No explicit Runge–Kutta scheme of order 5 is SSP with nonnegative coefficients (Ruuth & Spiteri 2002). With a downwind
residual $\tilde F$, the caller's derivative with the upwinding reversed (for which $u - \Delta t\,\tilde F(u)$ is
contractive up to $\Delta t_{FE}$), it is: Ruuth & Spiteri (2004) give SSP(7,5), SSP(8,5) and SSP(9,5), in which each
stage evaluates either $F$ or $\tilde F$, never both. The column of a $\tilde F$ stage is $\le 0$, its weight
$b_k < 0$; every other column is $\ge 0$ (issue #16).

| Name | Stages | Order | $C$ with $\tilde F$ | $C/s$ | $\tilde F$ stage | Source |
|---|---|---|---|---|---|---|
| `ssp-downwind-75` | 7 | 5 | 1.178508348 | 0.168 | 3 | Ruuth & Spiteri (2004), Table 1 |
| `ssp-downwind-85` | 8 | 5 | 1.875684962 | 0.234 | 5 | Ruuth & Spiteri (2004), Table 2 |
| `ssp-downwind-95` | 9 | 5 | 2.695788289 | 0.300 | 5 | Ruuth & Spiteri (2004), Table 3 |

Typed from the paper's 15 decimals (`notes/methods/ssp-downwind-*.json`) and checked by `notes/methods-check.py`: order
5 within $1.6\cdot10^{-15}$, an order-6 condition missed by 0.08 to 0.79. `notes/downwind-check.py` recomputes the
three $C$ to $10^{-13}$ and reaches the same methods by its own search (`notes/downwind.md`). They run in the Butcher
form ($s + 1$ registers): on the stages `stage_residual_is_downwind(k)` names, the caller writes $\tilde F$ into the
residual register ([Stepper: downwind stages](/reference/stepper#downwind-stages)). The stepper's `ssp_coefficient()`
is $C$ with $\tilde F$, computed from the tableau (`downwind_ssp_coefficient`; the main table's column, the radius
of the arrays themselves, is 0), and `requires_downwind()` is true; the [picker](/#pick-a-scheme) offers them only
to a caller who can write $\tilde F$. Below order 5 downwinding gains nothing (Ruuth & Spiteri 2004, Thms. 3.1, 3.4–3.6, 3.9).

### Extrapolation and deferred correction {#extrapolation}

Extrapolation and deferred correction compute every value as $u^n$ plus $\Delta t$ times a combination of the
residuals they evaluate, so they are explicit Runge–Kutta methods (Ketcheson & bin Waheed 2014) and run in the Butcher
form like any tableau ($s + 1$ registers). `notes/extrapolation-check.py` builds each one as the method it is, in exact
rationals: the chains of substeps, the extrapolation weights, the correction sweeps (issue #18, from the design of
#14 4.3, `notes/extrapolation.md`).

| Name | Stages | Order | Real-axis bound | per stage | Source |
|---|---|---|---|---|---|
| `euler-ex-3` | 4 | 3(2) | 2.513 | 0.628 | Euler extrapolation, chains of 1, 2, 3 steps (Hairer, Nørsett & Wanner I, II.9) |
| `euler-ex-4` | 7 | 4(3) | 2.785 | 0.398 | chains of 1 … 4 steps |
| `euler-ex-5` | 11 | 5(4) | 3.217 | 0.292 | chains of 1 … 5 steps |
| `euler-ex-6` | 16 | 6(5) | 3.553 | 0.222 | chains of 1 … 6 steps |
| `midpoint-ex-4` | 5 | 4(2) | 2.785 | 0.557 | Gragg's midpoint rule, chains of 2, 4 steps (Gragg 1965) |
| `midpoint-ex-6` | 10 | 6(4) | 3.553 | 0.355 | chains of 2, 4, 6 steps |
| `midpoint-ex-8` | 17 | 8(6) | 4.314 | 0.254 | chains of 2 … 8 steps |
| `idc-3` | 6 | 3 | 2.836 | 0.473 | integral deferred correction, 2 substeps, 2 corrections (Christlieb, Ong & Qiu 2010) |
| `idc-4` | 12 | 4 | 4.054 | 0.338 | 3 substeps, 3 corrections |

Each extrapolation carries the extrapolant of its first chains as `b_hat`, one order lower for Euler chains and two
for midpoint chains (whose error expands in even powers): they are pairs, and run under the step-size controllers.
The IDC schemes have no estimate. Every weight vector has negative entries, so none is SSP. Against the catalogue's
fixed tableaux they spend more residuals per order (order 6: 16 stages in Euler extrapolation, 10 in midpoint
extrapolation, 7 in `butcher-6`; order 8: 17 against `cooper-verner-8`'s 11). What they bring is the structure: an
estimate of every lower order and independent chains. Not in: `euler-ex-2` and `midpoint-ex-2`, which are both `runge-2` (the explicit midpoint rule)
again under new names, and `idc-5` (20 stages, above the cap); their tableaux stay in
`notes/methods/extrapolation/`. A form that runs the chains as chains (4 registers, about $3s$ accesses against the
Butcher form's $s^2/2$) waits on the work-precision benchmark of #18.

The nine, then each extrapolation pair under the PI controller and each IDC scheme at two fixed steps, on
$u' = t u^2$ (`docs/examples/src/extrapolation.F90`):

<<< @/examples/snippets/extrapolation-pairs.F90{fortran}

<<< @/examples/output/extrapolation.txt{text}

### Every tableau

Printed from the library itself (`docs/examples/src/tableaux.F90`, regenerated with the documentation):

<<< @/examples/output/tableaux.txt{text}

`butcher_tableau%b_dense` holds a continuous extension, $b_i(\theta) = \sum_j d_{ij}\theta^j$, of order
`dense_order` (`dopri-54`: order 4); `dense_weights(bt, theta)` evaluates it ([Dense output](/cookbook/dense-output)).

`butcher_tableau%b_hat` holds the embedded weights of a pair and `butcher_tableau%embedded_order` their order: the five
embedded pairs ported from FOODIE (#10) and those of issues #11 and #14 have them; every other scheme leaves `b_hat`
unallocated and `embedded_order` 0. A pair advances with b, its higher-order weights, but for Fehlberg's, which
advance with their lower-order ones as published (`embedded_order` above `order`); `b - b_hat` gives the error
estimate.

## Diagonally implicit Runge–Kutta schemes

A diagonally implicit (DIRK) scheme has a lower-triangular $A$: stage $i$ solves
$Y_i = E_i + \Delta t\,a_{ii}\,R(t^n + c_i\Delta t, Y_i)$, one stage after the other, each an implicit equation of the
size of the field. The stepper runs them in the Butcher form with $s + 2$ registers; each implicit stage is solved by
your solver (`iterations=0`, the stage's derivative recovered from the solve) or by fixed-point stages
([Stepper: implicit Runge–Kutta stages](./stepper#implicit-runge–kutta-stages)). `DIRK_SCHEMES` lists them; they are
not in `RK_SCHEMES`, whose every scheme is explicit (`is_explicit`).

| Name | Stages | Order | Stage order | Stiffly accurate | Stability | $R(-\infty)$ | SSP $C$ | Algebraically stable | Source |
|---|---|---|---|---|---|---|---|---|---|
| `backward-euler` | 1 | 1 | 1 | yes | L-stable | 0 | ∞ | yes | Euler (1768); Hairer & Wanner (1996), IV.3 |
| `gauss-1` | 1 | 2 | 1 | no | A-stable, symplectic | $-1$ | 2 | yes | the implicit midpoint rule, the one-stage Gauss method; Hairer & Wanner (1996), IV.3 |
| `trapezoid` | 2 | 2 | 2 | yes | A-stable | $-1$ | 2 | no | the trapezoidal rule (Crank–Nicolson) as an ESDIRK, an explicit first stage; Kennedy & Carpenter (2016) |
| `alexander-2` | 2 | 2 | 1 | yes | L-stable | 0 | $1+\sqrt2$ | no | Alexander (1977), $\gamma = 1 - 1/\sqrt2$; Kennedy & Carpenter (2016), §4.1.2 |
| `crouzeix-3` | 2 | 3 | 1 | no | A-stable | $1 - \sqrt3$ | 0 | yes | $\gamma = (3 + \sqrt3)/6$; Hairer, Nørsett & Wanner (1993), p. 207 |
| `alexander-3` | 3 | 3 | 1 | yes | L-stable | 0 | 0 | no | Alexander (1977), $\gamma$ the root of $6\gamma^3 - 18\gamma^2 + 9\gamma - 1 = 0$ near 0.4359 |
| `kc-sdirk-3` | 4 | 3 | 1 | yes | L-stable | 0 | 0 | no | Kennedy & Carpenter (2016), §6.1.3 (SDIRK3M), $\gamma = 9/40$ |
| `hw-sdirk-43` | 5 | 4(3) | 1 | yes | L-stable | 0 | 0 | no | Hairer & Wanner (1996), Table IV.6.5, $\gamma = 1/4$, with its embedded third-order weights |
| `kc-sdirk-43` | 5 | 4(3) | 1 | yes | L-stable | 0 | 0 | no | Kennedy & Carpenter (2016), §7.1.3 (SDIRK4M), $\gamma = 1/4$; $a_{42} = -201/2990$, the review prints $+201/2990$ (a misprint: [notes](#the-misprint-of-sdirk4m)) |
| `kc-sdirk-5` | 5 | 5 | 1 | no | L-stable | 0 | 0 | no | Kennedy & Carpenter (2016), Table 24 (SDIRK5()5L[1]), $\gamma \approx 0.278$ |
| `kc-esdirk-3` | 4 | 3(2) | 2 | yes | L-stable | 0 | 0 | no | the ESDIRK of Kennedy & Carpenter's ARK3(2)4L[2]SA (2003, App. D), alone; an explicit first stage |
| `kc-esdirk-4` | 6 | 4(3) | 2 | yes | L-stable | 0 | 0 | no | the ESDIRK of ARK4(3)6L[2]SA, $\gamma = 1/4$ |
| `kc-esdirk-5` | 8 | 5(4) | 2 | yes | L-stable | 0 | 0 | no | the ESDIRK of ARK5(4)8L[2]SA, $\gamma = 41/200$ |
| `wso-432` | 4 | 3 | 1, weak 2 | yes | L-stable | 0 | 0 | no | Ketcheson, Seibold, Shirokoff & Zhou (2020), §3; published to 10 digits, polished |
| `wso-433` | 4 | 3 | 1, weak 3 | yes | L-stable | 0 | 0 | no | Ketcheson et al. (2020), §3; published to 10 digits, polished |
| `wso-643` | 6 | 4 | 1, weak 3 | yes | L-stable | 0 | 0 | no | Ketcheson et al. (2020), §3 |
| `wso-744` | 7 | 4 | 1, weak 4 | yes | L-stable | 0 | 0 | no | Biswas, Ketcheson, Seibold & Shirokoff (2023), App. A, DIRK-(7,4,4) |
| `wso-1254` | 12 | 5 | 1, weak 4 | yes | L-stable | 0 | 0 | no | Biswas et al. (2023), DIRK-(12,5,4) |
| `wso-1255` | 12 | 5 | 1, weak 5 | yes | L-stable | 0 | 0 | no | Biswas et al. (2023), DIRK-(12,5,5) |
| `kc-esdirk-437` | 7 | 4(3) | 2 | yes | L-stable | 0 | 0 | no | the ESDIRK of Kennedy & Carpenter's ARK4(3)7L[2]SA1 (2019, Table 8), alone; $\gamma = 0.1235$, internally L-stable from stage 3 |
| `kc-esdirk-548` | 8 | 5(4) | 2 | yes | L-stable | 0 | 0 | no | the ESDIRK of ARK5(4)8L[2]SA2 (2019, Table 8), $\gamma = 2/9$ |
| `tr-bdf2` | 3 | 2(3) | 2 | yes | L-stable | 0 | $1+\sqrt2$ | no | Bank et al. (1985): the trapezoidal rule to $t + \gamma\Delta t$, then BDF2, $\gamma = 2 - \sqrt2$, an ESDIRK; with the third-order estimate of Hosea & Shampine (1996), **advancing with the second-order weights** (`embedded_order` 3 above `order`) |
| `norsett-sdirk-34` | 3 | 4 | 1 | no | A-stable | $-0.6304$ | 0 | yes | Nørsett (1974), Crouzeix (1975), $\gamma = 1/2 + \cos(\pi/18)/\sqrt3$ (the root of $24\gamma^3 - 36\gamma^2 + 12\gamma - 1$ near 1.069); read in Kennedy & Carpenter (2016), eq. (50); $c_3 = 1 - \gamma < 0$ |
| `sspirk-<m>2`, $2 \le m \le 16$ | $m$ | 2 | 1 | no | A-stable | $(-1)^m$ | $2m$ | yes | Ketcheson, Macdonald & Gottlieb (2009), eq. (17): $a_{ii} = 1/(2m)$, $a_{ij} = b_j = 1/m$; $R(z) = ((1 + z/2m)/(1 - z/2m))^m$; $m = 1$ is `gauss-1` |
| `sspirk-<m>3`, $2 \le m \le 16$ | $m$ | 3 | 1 | no | **not A-stable** | $> 1$ | $m - 1 + \sqrt{m^2 - 1}$ | no | Ketcheson, Macdonald & Gottlieb (2009), eq. (18): $a_{ii} = (1 - \sqrt{(m-1)/(m+1)})/2$, $a_{ij} = 1/\sqrt{m^2 - 1}$, $b_j = 1/m$ |

The two implicit SSP families by name: `sspirk-22`, `sspirk-32`, `sspirk-42`, `sspirk-52`, `sspirk-62`, `sspirk-72`, `sspirk-82`, `sspirk-92`, `sspirk-102`, `sspirk-112`, `sspirk-122`, `sspirk-132`, `sspirk-142`, `sspirk-152`, `sspirk-162`; `sspirk-23`, `sspirk-33`, `sspirk-43`, `sspirk-53`, `sspirk-63`, `sspirk-73`, `sspirk-83`, `sspirk-93`, `sspirk-103`, `sspirk-113`, `sspirk-123`, `sspirk-133`, `sspirk-143`, `sspirk-153`, `sspirk-163`.

Every coefficient comes from `notes/methods/dirk/<name>.json`, checked by `notes/dirk-imex-check.py` (order conditions,
stage order, stiff accuracy, $R(-\infty)$, A-stability, in 100 digits) before `selah_schemes_dirk.F90` is generated
from it. Their stability regions are the outside of bounded sets: `real_axis_bound()` and `imag_axis_bound()` give 100,
the scan's end, with your solver, and the bounds of the explicit step the iterations make with fixed-point stages. The
exception is the implicit SSP family of order 3, `sspirk-<m>3`: its $|R(-\infty)|$ exceeds 1 (2.73 for $m = 2$), and
$|R(iy)| - 1$ grows as $y^4$ from the origin, so no segment of the imaginary axis is stable and the real axis is lost
at 12.9, 37.1, 61.0 for $m = 2, 3, 4$ (beyond 100 from $m = 5$): an implicit scheme for the SSP step, not for a stiff
limit. The second-order family is A-stable, with $R(z) = ((1 + z/2m)/(1 - z/2m))^m$. The SSP coefficients are
Kraaijevanger's radii of the Butcher arrays (`notes/analysis-check.txt`), equal to the published $2m$ and
$m - 1 + \sqrt{m^2 - 1}$; `tr-bdf2` is SSP too, with $C = 1 + \sqrt2$.
With a stage order of 1 or 2, a DIRK's observed order falls on a stiff problem toward its stage order; the `wso-*`
schemes are built on weak stage order, $b^T A^j\tau^{(k)} = 0$, and keep the order $\min(p, q_{\mathrm w})$ there
([P7 Order reduction](/verification/properties/order-reduction)). `wso-432` and `wso-433` were published to 10 digits:
their coefficients are the published ones projected onto their order and weak-stage-order conditions by a
minimum-norm Gauss–Newton step (`notes/dirk-imex-check.py --polish`; the largest change $7\cdot10^{-11}$, within the
printed digits), so that they meet them in double precision. The pairs carry `b_hat` and `embedded_order`, and
`step_error` gives their estimate as for the explicit pairs ([An adaptive step](/cookbook/adaptive-step)).

![The stability regions of the DIRK schemes](/verification/stability-dirk.png)

*$|R(z)| = 1$ from the library's own coefficients: each scheme is unstable only inside its curve, in the right
half-plane; `gauss-1` and `trapezoid` on the imaginary axis itself ([A5](/verification/accuracy/stability#the-dirk-schemes)).*

### The misprint of SDIRK4M

Kennedy and Carpenter's review prints SDIRK4M's $a_{42} = +201/2990$. With it the method is not even of order 3: the
conditions $b^T c^2 = 1/3$ and $b^T A c = 1/6$ miss by 0.2. Solving the order conditions from the printed $\gamma$,
$c$ and the other printed entries gives every other printed value and $a_{42} = -201/2990$ (with, from the row sum,
$a_{41} = 12698/37375$), with which the method has order 4 exactly, its embedded weights order 3, and $\hat R(-\infty)
= -0.5$ as the review states. `notes/dirk-imex-check.py` found it; `kc-sdirk-43` is the corrected tableau, the printed
one is kept in `notes/methods/dirk/kc-sdirk-43-printed.json`, which the checker must reject.

## Fully implicit Runge–Kutta schemes

A fully implicit scheme has a full $A$: every stage depends on every other, and the $s$ stages
$Y_i = u^n + \Delta t\sum_j a_{ij}R(t^n + c_j\Delta t, Y_j)$ are one coupled system of $s$ times the field's size.
Gauss, Radau IIA and Lobatto IIIC are the collocation-type families of production stiff solvers: A-stable and
algebraically stable (hence B-stable), with orders $2s$, $2s - 1$ and $2s - 2$ and stage orders $s$, $s$ and $s - 1$.
`FIRK_SCHEMES` lists them (#17: up to three stages; #19: the four-stage members); `is_fully_implicit` tells them,
and they are neither in `RK_SCHEMES` nor in `DIRK_SCHEMES`. No stage follows from the ones before it, so they have no Butcher form
(`registers_needed` gives $-1$): the stepper runs them in a form of their own, an iteration window over the $s$ stages
(#17, 1.2).

| Name | Stages | Order | Stage order | Stiffly accurate | Stability | $R(-\infty)$ | Algebraically stable | Source |
|---|---|---|---|---|---|---|---|---|
| `gauss-2` | 2 | 4 | 2 | no | A-stable, symplectic | 1 | yes | Butcher (1964); Hairer & Wanner (1996), IV.5 |
| `gauss-3` | 3 | 6 | 3 | no | A-stable, symplectic | $-1$ | yes | Butcher (1964); Hairer & Wanner (1996), IV.5 |
| `radau-iia-2` | 2 | 3 | 2 | yes | L-stable | 0 | yes | Ehle (1969); Hairer & Wanner (1996), IV.5 |
| `radau-iia-3` | 3 | 5 | 3 | yes | L-stable | 0 | yes | Ehle (1969); Hairer & Wanner (1996), IV.5; the method of Hairer's `radau5` |
| `lobatto-iiic-2` | 2 | 2 | 1 | yes | L-stable | 0 | yes | Chipman (1971); Hairer & Wanner (1996), IV.5 |
| `lobatto-iiic-3` | 3 | 4 | 2 | yes | L-stable | 0 | yes | Chipman (1971); Hairer & Wanner (1996), IV.5 |
| `gauss-4` | 4 | 8 | 4 | no | A-stable, symplectic | 1 | yes | Butcher (1964), built from its nodes (#19) |
| `radau-iia-4` | 4 | 7 | 4 | yes | L-stable | 0 | yes | Ehle (1969), built from its nodes (#19) |
| `lobatto-iiic-4` | 4 | 6 | 3 | yes | L-stable | 0 | yes | Chipman (1971), built from its nodes (#19) |

Every coefficient of the schemes of up to three stages comes from `notes/methods/firk/<name>.json` in exact surds.
No source prints the four-stage tableaux (Hairer & Wanner stop at three stages, and the inner nodes of `radau-iia-4`,
the zeros of $35x^3 - 45x^2 + 15x - 1$, have no form in real surds): their JSON holds the nodes (surds, or `root()` of
that cubic) and the family's defining conditions, and `notes/dirk-imex-check.py` builds $A$ and $b$ from them in 100
digits: collocation, $B(s)$ and $C(s)$, for Gauss (the zeros of the shifted Legendre polynomial $P_4$) and Radau IIA
(the zeros of $\mathrm d^3/\mathrm dx^3\,x^3(x-1)^4$); $B(s)$, $a_{i1} = b_1$ and $C(s-1)$ for Lobatto IIIC (nodes
$0$, $(5 \mp \sqrt5)/10$, $1$). The construction is checked first on the six printed tableaux, each rebuilt from its
own nodes within $10^{-60}$. Every tableau is then checked by `notes/dirk-imex-check.py` in 100 digits (the order conditions to $10^{-60}$ and one of the next order missed, the stage order, stiff accuracy,
$R(-\infty)$, A-stability from the eigenvalues of $A$, and algebraic stability, $b \ge 0$ and
$\lambda_{\min}(BA + A^TB - bb^T) \ge 0$, each against what the source states) before `selah_schemes_firk.F90` is
generated from it; `selah_test_dirk` checks the stored coefficients' order conditions in quadruple precision. On the
Prothero–Robinson problem at $\lambda = -10^4$ the stiffly accurate schemes fall to about their stage order
(`radau-iia-3` 3.0, `lobatto-iiic-3` 2.1 to 2.4, `notes/dirk-imex-check.py --pr`), as the DIRKs do
([P7 Order reduction](/verification/properties/order-reduction)). Through the stepper, with the caller's Newton, every
scheme meets its order and `radau-iia-3` keeps order 5 on van der Pol's differential variable
([A14](/verification/accuracy/firk)).

**The transformations** (#17, 2.1; #19, 2.1). SELAH's own solve of the coupled stages splits them per cell through
the eigenvalues of $A^{-1}$ (Butcher 1976; Hairer & Wanner II, IV.8): $T^{-1}A^{-1}T = \Lambda$, block diagonal, with
one real eigenvalue $\gamma$ (three stages) and one complex pair $\alpha \pm i\beta$, or two pairs
$\alpha_k \pm i\beta_k$ and no real eigenvalue (four stages). A simplified Newton iteration is then one real
$m \times m$ system $(\gamma/\Delta t\,I - J)$ per real eigenvalue and one complex one $((\alpha_k - i\beta_k)/\Delta t\,I
- J)$ per pair, per cell, in place of one $sm \times sm$ system. `firk_transformation(name, t, ti, gam, alp, bet, ok)`
gives $T$, $T^{-1}$ and the eigenvalues (`t` and `ti` of `FIRK_MAX_STAGES` × `FIRK_MAX_STAGES`, the pairs `alp(k)` and
`bet(k)` of `FIRK_MAX_STAGES/2`, ordered by $\beta$ decreasing, the leading parts set; #19, 0.1), computed in 100
digits by `notes/fully-implicit-check.py` ($T^{-1}A^{-1}T - \Lambda$ below $10^{-30}$ there, every eigenvalue again
by QR within $10^{-30}$, and below $4\cdot10^{-16}$ relative with the values rounded to double precision) and typed
into `selah_schemes_firk_transform.F90`: nothing is decomposed at run time.

| Name | $\gamma$ | $\alpha_1$ | $\beta_1$ | $\alpha_2$ | $\beta_2$ |
|---|---|---|---|---|---|
| `gauss-2` | | 3 | $\sqrt3 \approx 1.732051$ | | |
| `gauss-3` | 4.644371 | 3.677815 | 3.508762 | | |
| `gauss-4` | | 4.207579 | 5.314836 | 5.792421 | 1.734468 |
| `radau-iia-2` | | 2 | $\sqrt2 \approx 1.414214$ | | |
| `radau-iia-3` | 3.637834 | 2.681083 | 3.050430 | | |
| `radau-iia-4` | | 3.212807 | 4.773087 | 4.787193 | 1.567476 |
| `lobatto-iiic-2` | | 1 | 1 | | |
| `lobatto-iiic-3` | 2.625817 | 1.687092 | 2.508732 | | |
| `lobatto-iiic-4` | | 2.220980 | 4.160391 | 3.779020 | 1.380177 |

## IMEX schemes

An implicit–explicit (IMEX, additive) pair integrates $y' = R^{\mathrm E} + R^{\mathrm I}$, a non-stiff term explicitly
and a stiff one implicitly, on the same stages: an explicit tableau $(A^{\mathrm E}, b^{\mathrm E}, c^{\mathrm E})$ on
$R^{\mathrm E}$ and a DIRK $(A^{\mathrm I}, b^{\mathrm I}, c^{\mathrm I})$ on $R^{\mathrm I}$. Stage $i$ solves
$Y_i = E_i + \Delta t\,a^{\mathrm I}_{ii}R^{\mathrm I}(Y_i)$, with $E_i$ summing both terms of the earlier stages, then
evaluates $R^{\mathrm E}(Y_i)$. The stepper runs them in the Butcher form with $2s + 2$ registers, the implicit part as
a DIRK's, by your solver or by fixed-point stages ([Stepper: IMEX stages](./stepper#imex-stages)). `IMEX_SCHEMES` lists
them; `butcher(name)` returns both tableaux in one `butcher_tableau` (the explicit one in `a`, `b`, `c`, the implicit one
in `a_im`, `b_im`, `c_im`; `is_additive` true, `is_explicit` false).

| Name | Stages | Order | Implicit tableau | Weights | $R(z^{\mathrm E}{=}{-1}, z^{\mathrm I}{\to}{-\infty})$ | Source |
|---|---|---|---|---|---|---|
| `ars-111` | 2 | 1 | backward Euler, L-stable | $b^{\mathrm E} \ne b^{\mathrm I}$ | 0 | Ascher, Ruuth & Spiteri (1997), (1,1,1): forward–backward Euler |
| `ars-121` | 2 | 1 | backward Euler, L-stable | shared | 1 | ARS (1,2,1) |
| `ars-122` | 2 | 2 | the implicit midpoint rule, A-stable | shared | 0 | ARS (1,2,2) |
| `ars-222` | 3 | 2 | `alexander-2`, L-stable, stiffly accurate | $b^{\mathrm E} \ne b^{\mathrm I}$ | 0 | ARS (2,2,2) |
| `ars-232` | 3 | 2 | `alexander-2` | shared | $-0.943$ | ARS (2,3,2) |
| `ars-233` | 3 | 3 | `crouzeix-3`'s, A-stable | shared | 0 | ARS (2,3,3) |
| `ars-343` | 4 | 3 | `alexander-3`, L-stable, stiffly accurate | shared | $-0.106$ | ARS (3,4,3) |
| `ars-443` | 5 | 3 | four stages of $\gamma = 1/2$, L-stable, stiffly accurate | $b^{\mathrm E} \ne b^{\mathrm I}$ | 0 | ARS (4,4,3) |
| `kc-ark-3` | 4 | 3(2) | `kc-esdirk-3`: ESDIRK, $\gamma \approx 0.4359$, stage order 2, L-stable, stiffly accurate | shared | 0 | Kennedy & Carpenter (2003), ARK3(2)4L[2]SA |
| `kc-ark-4` | 6 | 4(3) | `kc-esdirk-4`: $\gamma = 1/4$ | shared | 0 | Kennedy & Carpenter (2003), ARK4(3)6L[2]SA |
| `kc-ark-5` | 8 | 5(4) | `kc-esdirk-5`: $\gamma = 41/200$ | shared | 0 | Kennedy & Carpenter (2003), ARK5(4)8L[2]SA |
| `pr-ssp2-222` | 2 | 2 | SDIRK, $\gamma = 1 - 1/\sqrt2$, L-stable | shared | 0 | Pareschi & Russo (2005), IMEX-SSP2(2,2,2); explicit part SSP, $C = 1$ |
| `pr-ssp2-322` | 3 | 2 | $\gamma = 1/2$, L-stable, stiffly accurate | shared | 0 | IMEX-SSP2(3,2,2); $C = 1$ |
| `pr-ssp2-332` | 3 | 2 | L-stable, stiffly accurate | shared | 0 | IMEX-SSP2(3,3,2); $C = 2$ |
| `pr-ssp3-332` | 3 | 2 | SDIRK, $\gamma = 1 - 1/\sqrt2$, L-stable | shared | 0 | IMEX-SSP3(3,3,2); $C = 1$ |
| `pr-ssp3-433` | 4 | 3 | SDIRK, $\gamma \approx 0.2417$, L-stable | shared | 0 | IMEX-SSP3(4,3,3); $C = 1$ |
| `cb-2` | 3 | 2(1) | L-stable, stiffly accurate | shared | 0 | Cavaglieri & Bewley (2015), IMEXRKCB2, [2R] |
| `cb-3a` | 3 | 3 | A-stable, $R(-\infty) = -0.738$ | shared | 0 | IMEXRKCB3a, [2R] (its $a^{\mathrm I}_{32}$'s sign corrected, below) |
| `cb-3b` | 4 | 3 | A-stable, $R(-\infty) = -0.732$ | shared | $-0.366$ | IMEXRKCB3b, [2R] |
| `cb-3c` | 4 | 3(2) | L-stable, stiffly accurate | shared | 0 | IMEXRKCB3c, [2R] |
| `cb-3d` | 4 | 3(2) | L-stable, stiffly accurate | shared | 0 | IMEXRKCB3d, [2R] |
| `cb-3e` | 4 | 3 | L-stable, stiffly accurate | shared | 0 | IMEXRKCB3e, [2R] |
| `cb-3f` | 4 | 3(2) | ESDIRK, stage order 2, L-stable | shared | 0 | IMEXRKCB3f, [3R] |
| `cb-4` | 6 | 4(3) | ESDIRK, stage order 2, L-stable | shared | 0 | IMEXRKCB4, [3R] |
| `cn-rkw3` | 4 | 2 | Crank–Nicolson, A-stable, $R(-\infty) = -1$ | $b^{\mathrm E} \ne b^{\mathrm I}$ | $-1$ | Le & Moin (1991) with Wray's RKW3, as Cavaglieri & Bewley (2015) reprint it, [2R] |
| `kc-ark-437` | 7 | 4(3) | `kc-esdirk-437`: ESDIRK, $\gamma = 0.1235$, stage order 2, L-stable, stiffly accurate | shared | 0 | Kennedy & Carpenter (2019), ARK4(3)7L[2]SA1 |
| `kc-ark-548` | 8 | 5(4) | `kc-esdirk-548`: $\gamma = 2/9$ | shared | 0 | Kennedy & Carpenter (2019), ARK5(4)8L[2]SA2 |

The stage count of the `ars-*` pairs is the padded one Ascher, Ruuth and Spiteri print: the implicit tableau gains a
zero first row and column, so stage 1 is explicit in both tableaux, on $q^n$. Kennedy and Carpenter's pairs share
$c$, $b$ and $\hat b$, their implicit tableaux are the ESDIRKs `kc-esdirk-*`, and they carry embedded weights:
`step_error` gives their estimate ([An adaptive step](/cookbook/adaptive-step)). Pareschi and Russo's pairs
(IMEX-SSP$k$($s$,$\sigma$,$p$): $s$ implicit stages, $\sigma$ explicit, order $p$) have an implicit first stage, and
their abscissae differ ($c^{\mathrm E} \ne c^{\mathrm I}$: evaluate each term at its own `stage_time`); their explicit
part is SSP, $C$ its coefficient (computed by `notes/dirk-imex-check.py`, which they do not print; the stepper's
`ssp_coefficient()` is 0 for a pair, whose implicit part decides its strong stability too). `pr-ssp3-433` is printed to
13 digits: its three parameters $\alpha$, $\beta$, $\eta$ are the printed ones moved by at most $4.2\cdot10^{-15}$ onto
every order condition of the pair and $R_{\mathrm I}(-\infty) = 0$, by a Gauss–Newton step in 100 digits, so that they
meet them in double precision. Every abscissa of the `ars-*` and `kc-ark-*` pairs is shared. Kennedy and Carpenter's 2019 pairs, `kc-ark-437` and
`kc-ark-548`, are their successors: a seventh stage buys the fourth-order pair a diagonal of 0.1235 (half the 2003
pair's), the fifth-order one improves ARK5(4)8L[2]SA1 of 2003; both have ESDIRKs internally L-stable from stage 3.
Their coefficients were read from Table 8 of the paper and agree, value for value, with
SUNDIALS' transcription; one printed slip: for ARK5(4)8L[2]SA2 the explicit tableau's sums of eqs. (51)–(52) and its
stability limits in Table 7 are not those of the Table 8 coefficients (which meet every order condition and every
other value the paper prints), so the limits `imag_axis_bound()` and `real_axis_bound()` report are computed from the
coefficients. Cavaglieri and Bewley's pairs (and `cn-rkw3`, which they reprint) are built for
low storage: $a_{ij} = b_j$ below the first ([2R]) or second ([3R]) subdiagonal of both tableaux, so that
`FORM_IMEX_LOW_STORAGE` runs them in 4 or 6 registers whatever their stages ([Stepper: forms](./stepper#forms); every pair
of depth 2 or 3, `imex_low_storage_depth`, runs there, 19 of the 27). They were read from Cavaglieri's dissertation (UC
San Diego, 2016), whose chapter 2 is the authors' text of the 2015 paper, and agree with Guesmi, Grotteschi and
Stiller's reprint (arXiv:2112.04167). The checker found two misprints there: IMEXRKCB3a prints $a^{\mathrm I}_{32} =
a^{\mathrm I}_{33} - c_3$, which breaks $c = A\mathbf 1$ by 0.747 and the scheme's own conditions, where
$c_3 - a^{\mathrm I}_{33}$ meets them to $10^{-102}$; and IMEXRKCB3c labels its $a^{\mathrm E}_{43}$ as
$a^{\mathrm I}_{43}$ (Guesmi et al. report the same). `notes/methods/imex/cb-3a-misprint.json` and
`cb-3c-misprint.json` keep the printed readings, which the checker must reject.
Where the weights are shared, `stage_weight(k)` and `stage_weight_implicit(k)` are equal and a flux register needs one
weight per stage (D7 of #13). The last column is the step's factor on $y' = \lambda_{\mathrm E}y + \lambda_{\mathrm I}y$
at $\lambda_{\mathrm E}\Delta t = -1$ in the stiff limit of the implicit term. A 0 there is not enough: `ars-122`,
`ars-233` and `cb-3a` vanish at $\lambda_{\mathrm E}\Delta t = -1$ only, their factor being $c\,(1 + \lambda_{\mathrm E}\Delta t)$
($c = -1$, $-0.732$, $-0.738$: `notes/dirk-imex-check.txt` evaluates it at 0, $-1/2$ and $-1$). The pairs whose factor
vanishes at all three, damping the stiff mode whatever the explicit one does, are `ars-111`, `ars-222`, `ars-443`, the
`kc-ark-*`, the `pr-*`, `cb-2`, `cb-3c`, `cb-3d`, `cb-3e`, `cb-3f` and `cb-4`. Every coefficient comes from `notes/methods/imex/<name>.json`, checked by
`notes/dirk-imex-check.py` against the order conditions of the two-coloured trees (the coupling conditions between the
two tableaux included) in 100 digits, before `selah_schemes_imex.F90` is generated from it. The axis bounds
`real_axis_bound()` and `imag_axis_bound()` of a pair are its explicit tableau's, the ones the eigenvalues of
$R^{\mathrm E}$ must meet.

## Splitting schemes

<SelahIcon name="splitting" :size="40" label="splitting" float />

For $u' = F_1(u) + F_2(u)$, a step is the product of the sub-flows of the two partitions, each over a fraction of
$\Delta t$. Every scheme of the stepper's splitting form is a palindrome, stored as its half sequence, so its order is
even:

| Name | Constant | Flows | Order | Source |
|------|----------|-------|-------|--------|
| `strang`          | `SCHEME_STRANG`          | 3  | 2 | Strang (1968) |
| `yoshida-4`       | `SCHEME_YOSHIDA_4`       | 7  | 4 | Yoshida (1990), the triple jump |
| `blanes-moan-s6`  | `SCHEME_BLANES_MOAN_S6`  | 13 | 4 | Blanes & Moan (2002), S6 |
| `blanes-moan-s10` | `SCHEME_BLANES_MOAN_S10` | 21 | 6 | Blanes & Moan (2002), S10 |
| `lie`             | `SCHEME_LIE`             | 2  | 1 | Trotter (1959); additive splitting only ([Composition](./composition)) |

`SPLITTING_SCHEMES` lists the first four, the schemes of `FORM_SPLITTING`; `lie` is not a palindrome and only
`additive_splitting` takes it (`ADDITIVE_SCHEMES` lists the five). `splitting(name [, first])` returns a
`splitting_composition`: `flows`, `order`, and per flow its `partition` (1 or 2) and `coefficient` (its fraction of
the step); 0 flows for an unknown name. `palindrome(first, half, order)` builds a symmetric composition from its half
sequence, the middle flow last.

ADAM's `blanes-moan4` and `blanes-moan6` are `blanes-moan-s6` and `blanes-moan-s10`, with the same digits. ADAM's
loop over them ran only half of the composition and was not consistent ([A4](/verification/accuracy/splittings#adam-s-blanes–moan-loop)).

The flows apply left to right, flow 1 first, and `splitting(name, first=2)` starts with partition 2. Through the
stepper a flow is one forward-Euler step of its partition, $y_p \mathrel{+}= c_k\,\Delta t\,R_p$. That is the exact
flow of partition $p$ only when $R_p$ does not depend on partition $p$ itself, as with the positions and momenta of a
separable Hamiltonian. Otherwise the composition is first order, whatever its declared order
([A4](/verification/accuracy/splittings), [Tutorial 6](/tutorial/06-splittings)).

## Leapfrog

The leapfrog is a two-step method on three time levels, $U^{n+1} = U^{n-1} + 2\Delta t\,R(t^n, U^n)$: one residual
evaluation per step, second order, and a second, spurious root, the **computational mode**, an oscillation between even
and odd steps. The Robert–Asselin–Williams filter damps it (Williams 2009): with
$d = \tfrac{\nu}{2}(\bar U^{n-1} - 2U^n + U^{n+1})$, the filter moves $U^n$ by $\alpha d$ and $U^{n+1}$ by $(\alpha-1)d$.

| Name | Constant | $\nu$ | $\alpha$ | Amplitude drift order | Phase order | Imaginary-axis bound | Real-axis bound |
|------|----------|-------|----------|-----------------------|-------------|----------------------|-----------------|
| `leapfrog`     | `SCHEME_LEAPFROG`     | 0   | —    | exact | 2 | 1      | 0 |
| `leapfrog-raw` | `SCHEME_LEAPFROG_RAW` | 0.2 | 0.53 | 1, with a small constant | 2 | 0.4371 | 0.1988 |

`LEAPFROG_SCHEMES` lists the two. `leapfrog(name)` returns the filter, a `leapfrog_filter` with components `nu` and
`alpha` ($\nu < 0$ for an unknown name). On $y' = \mu y$ one filtered step is a $2\times2$ map:
`leapfrog_roots(f, z, a_phys, a_comp)` gives the roots of its characteristic polynomial at $z = \mu\Delta t$ (Williams's
eq. (11)), the physical mode and the computational one, and `leapfrog_imag_axis_bound(f)` and
`leapfrog_real_axis_bound(f)` the stability bounds of the table above, for any $\nu$ and $\alpha$.

`nu=` and `alpha=` of `initialize` override the scheme's values: $\alpha = 1$ is the Robert–Asselin filter (amplitude
drift first order, imaginary-axis bound 0.9045 at $\nu = 0.2$); $\alpha = 1/2$ conserves the three-level mean and makes
the amplitude drift third order, but is unconditionally unstable (bound 0). The defaults are Williams's. The derivation,
the bounds as a table in $\nu$ and $\alpha$, and the sources: `notes/integrators-adam-move.md` §2.

**What `q` holds with a filter.** After a filtered step, `q` is the singly filtered $U^{n+1}$: the leapfrog value moved
by $(\alpha-1)d$, and $d \approx \tfrac{\nu}{2}\Delta t^2\,U''$. The state is therefore offset from the solution by
$O(\nu(1-\alpha)\Delta t^2)$ at every step. The offset does not grow, so it leaves the drift orders above intact, but it
is part of the error at any given time: that error is second order for every $\alpha \ne 1$, including
$\alpha = 1/2$, whose third order is the drift's (Williams's measure: $\lvert A_+\rvert - 1$ per unit time), not the
stored value's ([A9](/verification/accuracy/leapfrog)). The phase error is second order for every filter anyway, so a
leapfrog run is second order at best. With $\alpha = 1$ (Robert–Asselin) the offset is on the history, not on `q`.

[Tutorial 15](/tutorial/15-leapfrog) runs both schemes through the stepper: the start-up, the computational mode with
and without the filter, a checkpoint, a change of step and the stability bound.

- **The form** is `FORM_LEAPFROG`, one stage at $t^n$. Its history register (the filtered $U^{n-1}$) survives
  `finish_step` and is part of the solution's state: see [the stepper](./stepper#leapfrog) for the start-up, a change
  of `dt`, checkpoints and regrids.
- **When to use it.** For an oscillatory, non-separable system that wants second order for one residual evaluation per
  step. A separable one (Maxwell's $B$ and $D$, positions and momenta) is better served by `strang` with those
  partitions: the staggered leapfrog (Yee), self-starting, with no computational mode and no filter.
- **Decay.** The unfiltered leapfrog is unstable for any decay (real-axis bound 0); the filter makes decays up to
  $\lambda\Delta t \approx \nu$ stable.
- **ADAM's leapfrog** (`[leapfrog] is_filtered, nu, alpha`, removed in szaghi/adam#134) filtered the wrong points:
  $\tfrac{\nu}{2}(U^n - U^{n+1})$ instead of the second difference, which a linear sequence exposes. It is not ported.

## Linear multistep schemes

A $k$-step linear multistep scheme advances $u' = R(t, u)$ from $k$ earlier levels:

$$u^{n+1} = \sum_{j=1}^{k} a_j\,u^{n+1-j} + \Delta t \sum_{j=0}^{k} b_j\,R^{n+1-j},\qquad R^m = R(t^m, u^m),$$

explicit when $b_0 = 0$. One residual per step, on the newest level; the earlier residuals are history. The
coefficients are an `lmm_coefficients` (module `selah_lmm`): `k`, `a(1:k)` and `b(0:k)`; `lmm(name)` returns them
(`k` = 0 for an unknown name). `lmm_history(c, ms, mr)` gives the levels a step reads besides $U^n$ and $R^n$: $m_s$
solution levels and $m_r$ residual levels; `multistep_registers(name)` the registers of the stepper's
[multistep form](./stepper#the-history), which runs them, `multistep_order(name)` the order of a scheme of that form,
and `multistep_starter(name)` its built-in start-up.

| Name | Steps | Order | Real-axis bound | Imaginary-axis bound | Source |
|------|-------|-------|-----------------|----------------------|--------|
| `ab-1` … `ab-16` | $k$ | $k$ | below | below | Adams–Bashforth; exact rationals |
| `leapfrog` (as a multistep scheme) | 2 | 2 | 0 | 1 | $a = (0, 1)$, $b = (0, 2, 0)$ |
| `nystrom-3` … `nystrom-16` | $k$ | $k$ | 0 (weakly stable) | `lmm_imag_axis_bound` | Nyström, explicit; exact rationals ([below](#nystrom-and-milne-simpson)) |
| `milne-simpson-2`, `milne-simpson-4` … `-15` | $k$ | $k + 1$ (4 for $k = 2$) | 0 (weakly stable) | the converged scheme's | Milne–Simpson, implicit; exact rationals |

The Adams–Bashforth weights are solved in rational arithmetic from the exactness conditions and typed with 40 digits;
`ab_name(k)` writes a name and `ab_steps(name)` parses one (0 for any other name; `AB_MAX_STEPS` = 16, FOODIE's
largest). Their bounds, from the root condition:

| $k$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| real | 2 | 1 | 0.5455 (6/11) | 0.3 | 0.1633 | 0.0877 | 0.0465 | 0.0244 |
| imaginary | 0 | 0 | 0.7236 | 0.4300 | 0 | 0 | 0.0581 | 0.0295 |

| $k$ | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 |
|---|---|---|---|---|---|---|---|---|
| real | 0.0127 | 0.0066 | 0.0034 | 0.0017 | 8.9e-4 | 4.5e-4 | 2.3e-4 | 1.2e-4 |
| imaginary | 0 | 0 | 0.0038 | 0.0019 | 0 | 0 | 2.5e-4 | 1.3e-4 |

Only the orders 3, 4, 7, 8, 11, 12, 15 and 16 contain a segment of the imaginary axis; past $k = 6$ the bounds shrink
by about half per step. The high orders are for smooth, non-stiff problems, or for a caller who wants the
polynomial exactness itself. Every `ab-<k>` runs in the stepper's [multistep form](./stepper#the-history): one residual
per step, the $k - 1$ earlier ones kept in a ring (FOODIE's Adams–Bashforth evaluated all $k$ at every step, its defect
F4), exact on $t^q$ for $q \le k$ from an exact history and of order $k$ on the Riccati equation for $k \le 6$
(`selah_test_nonautonomous`); `ab-1` to `ab-11` start themselves, past that the caller writes the history.

- **The order**, `lmm_order(c)`: the largest $p$ for which the scheme is exact on polynomials of degree $\le p$ with an
  exact history, each condition checked relative to the magnitude of its terms (the origin of time at the middle of
  the levels).
- **The stability bounds**, `lmm_real_axis_bound(c)` and `lmm_imag_axis_bound(c)`: on $u' = \mu u$ with
  $z = \mu\Delta t$, the scheme is stable when every root of $\rho(\zeta) - z\sigma(\zeta)$ has $\lvert\zeta\rvert \le 1$
  (`lmm_roots(c, z, roots)`). Near $z = 0$ the principal root leaves the unit circle by $O(z^{p+1})$, far below
  round-off for a high order. It is computed apart, from the Taylor series of $\rho(e^z) - z\sigma(e^z)$ with its
  order-condition terms dropped, so that AB6's $\lvert\zeta_1\rvert - 1 \sim y^8$ reads as the instability it is. In
  R8P in every build, as the Runge–Kutta bounds.
### Nyström and Milne–Simpson {#nystrom-and-milne-simpson}

Two-step schemes in the sense of their solution level: both advance from $u^{n-1}$,

$$u^{n+1} = u^{n-1} + \Delta t \sum_j b_j\,R^{n+1-j},$$

the explicit Nyström schemes over $R^n \dots R^{n+1-k}$ (`nystrom-<k>`, order $k$) and the implicit Milne–Simpson
schemes over $R^{n+1} \dots R^{n+1-k}$ (`milne-simpson-<k>`, order $k + 1$; $k = 2$ is Simpson's rule, of order 4)
(Hairer, Nørsett & Wanner I, III.1, eqs. 1.13–1.14). The weights are solved in rational arithmetic from the
exactness conditions and typed with 40 digits (`notes/multistep-check.py` prints and checks them).
`nystrom_name(k)`/`nystrom_steps(name)` cover $3 \le k \le 16$ (`NYSTROM_MAX_STEPS`: $k \le 2$ is the leapfrog,
$b = (2, 0)$), `milne_simpson_name(k)`/`milne_simpson_steps(name)` $k = 2$ and $4 \le k \le 15$
(`MILNE_SIMPSON_MAX_STEPS`: $k = 3$ repeats Simpson's rule with $b_3 = 0$, $k = 1$ is the leapfrog). Milne–Simpson
runs by fixed-point stages from $U^n$ with as many iterations as its order (`multistep_iterations`).

Both are **weakly stable**: $\rho(\zeta) = \zeta^{k-2}(\zeta^2 - 1)$ puts the root $-1$ on the unit circle, so on
$u' = \mu u$ with real $\mu < 0$ a parasitic root leaves it at once and its mode grows; the real-axis bound is 0. At
$z = -1/10$ the largest parasitic root is 1.17 (`nystrom-3`) to 4.03 (`nystrom-16`; the extraneous roots born at 0
outgrow the one near $-1$ from $k = 9$ on) and 1.034 (`milne-simpson-2`) to 1.90 (`milne-simpson-15`). They are for
oscillatory problems (the imaginary axis), as the leapfrog without its filter. Verified (`selah_test_lmm`,
`selah_test_nonautonomous`): exact on $t^q$ up to the order from an exact history and not beyond; the roots 1 and
$-1$ at $z = 0$; a perturbation of the history grows per step at the parasitic root's rate (within 5 %, the roots
against `notes/multistep-check.py`'s 60-digit ones within 1e-8); observed orders on $u' = \cos(t)\,u$ for
`nystrom-3` to `-6` and `milne-simpson-2`, `-4`, `-5`.

### The SSP linear multistep schemes

A $k$-step SSP scheme combines $U^n$ and $U^{n-k+1}$ and their residuals, each term an Euler step, so it keeps every
convex property of forward Euler for $\Delta t \le C\,\Delta t_{FE}$ with one residual per step. The published
variable-step formula (Hadjimichael, Ketcheson, Lóczi & Németh 2016) takes the step ratios
$\omega_j = \Delta t_{n-j}/\Delta t_n$ and their sum $\Omega = \sum_{j=1}^{k-1}\omega_j$ (`lmm_ssp_vss(k, p, omega)`):

$$p = 2:\quad U^{n+1} = \frac{\Omega^2 - 1}{\Omega^2}U^n + \frac{1}{\Omega^2}U^{n-k+1} + \Delta t_n\frac{\Omega+1}{\Omega}R^n$$

$$p = 3:\quad U^{n+1} = \frac{(\Omega+1)^2(\Omega-2)}{\Omega^3}U^n + \frac{3\Omega+2}{\Omega^3}U^{n-k+1}
+ \Delta t_n\frac{(\Omega+1)^2}{\Omega^2}R^n + \Delta t_n\frac{\Omega+1}{\Omega^2}R^{n-k+1}$$

| Name | Constant | Steps | Order | SSP coefficient | Registers (`FORM_MULTISTEP`) |
|------|----------|-------|-------|-----------------|------------------------------|
| `lmm-ssp-32` | `SCHEME_LMM_SSP_32` | 3 | 2 | 1/2 | 3 |
| `lmm-ssp-43` | `SCHEME_LMM_SSP_43` | 4 | 3 | 1/3 | 9 |
| `lmm-ssp-53` | `SCHEME_LMM_SSP_53` | 5 | 3 | 1/2 | 11 |
| `lmm-ssp-vss-22` | `SCHEME_LMM_SSP_VSS_22` | 2 | 2 | needs $\Omega > 1$ | 2 |
| `lmm-ssp-vss-32` | `SCHEME_LMM_SSP_VSS_32` | 3 | 2 | per step | 3 |
| `lmm-ssp-vss-33` | `SCHEME_LMM_SSP_VSS_33` | 3 | 3 | needs $\Omega > 2$ | 7 |
| `lmm-ssp-vss-43` | `SCHEME_LMM_SSP_VSS_43` | 4 | 3 | per step | 9 |
| `lmm-ssp-vss-53` | `SCHEME_LMM_SSP_VSS_53` | 5 | 3 | per step | 11 |

`LMM_SSP_SCHEMES` lists the eight; `lmm_ssp_family(name, k, p, vss)` parses a name.

- **One implementation.** At a constant step $\Omega = k - 1$ exactly, and the variable-step formula gives the
  fixed-step scheme's coefficients to one rounding each (3/4, 1/4, 3/2; 16/27, 11/27, 16/9, 4/9; 25/32, 7/32, 25/16,
  5/16): `lmm-ssp-32` is `lmm-ssp-vss-32` at a constant step, bitwise. The fixed-step names stop on a change of `dt`
  ([D7 of #10](./stepper#the-history)); the `-vss-` ones recompute their coefficients at every step.
- **The SSP coefficient**, `lmm_ssp_coefficient(c)`: $\min_j a_j/b_j$ when every weight is non-negative, else 0. At a
  varying step it follows $\Omega$: the stepper's `ssp_coefficient()` is the current step's, and
  `stage_euler_fraction(1)` is $b_1/a_1 = 1/C$, the Euler step $R^n$ enters. The 2-step scheme at a constant step is
  the leapfrog ($\Omega = 1$: $a_1 = 0$), the 3-step third-order one has $a_1 = 0$ at $\Omega = 2$: neither is SSP
  there, and both need a decreasing step to be.
- **FOODIE's defect F1 is not ported.** FOODIE advanced the variable-step schemes with the previous step's increment
  and ratios off by one index: observed orders 0.3 to 1.6 on a step cycling ×1, ×1.5, ×2/3, where SELAH's give 2.02,
  2.98 and 2.99 (`selah_test_lmm_ssp`).

### The multistep-multistage SSP schemes

A few stages on a few steps (Bresten, Gottlieb, Grant, Higgs, Ketcheson & Németh 2017): stage 1 is $U^n$, stage
$k$ combines the earlier levels, their residuals and this step's earlier stage residuals, and so does the update.
`msrk(name)` returns an `msrk_coefficients`: `steps`, `stages`, `order`, the weights `d`, `ah`, `a`, `q`, `bh`, `b`
(levels $j = 0$, $U^n$, to `steps - 1`), the abscissae `c`, and the SSP coefficient and axis bounds computed in 60
digits by `notes/foodie-port-check.py`; `msrk_history(m, ms, mr)` the levels a step reads.

| Name | Constant | Steps | Stages | Order | SSP coefficient | Real-axis bound | Imaginary-axis bound | Registers |
|------|----------|-------|--------|-------|-----------------|-----------------|----------------------|-----------|
| `msrk-ssp-223` | `SCHEME_MSRK_SSP_223` | 2 | 2 | 3 | $\sqrt3 - 1$ | 2.1962 | 1.1800 | 5 |
| `msrk-ssp-323` | `SCHEME_MSRK_SSP_323` | 3 | 2 | 3 | 1.1129 | 2.4906 | 0.9934 | 7 |
| `msrk-ssp-458` | `SCHEME_MSRK_SSP_458` | 4 | 5 | 8 | 0.2391 | 1.6056 | 1.4538 | 24 |

`MSRK_SSP_SCHEMES` lists the three.

- **The order is proven by the conditions**, not by a convergence run: with exact past values each level is a
  B-series, and so are the stages and the update; the scheme has order $p$ when the update's coefficient is
  $1/\gamma(t)$ for every rooted tree of at most $p$ nodes (205 conditions for `msrk-ssp-458`). `selah_test_msrk`
  evaluates them in quadruple precision from the working coefficients, each scaled by the sum of its terms (the
  past levels enter with powers up to $3^8$): at most 1e-14 to the order, more than 1e-8 beyond it.
- **The coefficients** (D5 of #10): `msrk-ssp-223` and `-323` refined onto their conditions in 60 digits, by at most
  3.7e-16, FOODIE's entries below 1e-18 taken as the zeros they are (its optimiser's residues, which would make the
  schemes non-SSP); `msrk-ssp-458` as FOODIE types it, since the nearest exact set is 9.5e-15 away, beyond the published
  digits, and its conditions hold to 2.5e-16 of their terms.
- **Each residual once** (FOODIE's defect F4): the past residuals are the first stage's of earlier steps, kept in the
  history's ring; FOODIE evaluated 14 residuals per step of `msrk-ssp-458`, SELAH 5. A stage's abscissa may be
  negative (`msrk-ssp-458`'s stage 2: −0.515): it is built from past levels.
- **The start-up**: `ssp-22` for the third-order schemes; `feagin-108` for `msrk-ssp-458`, whose 17 stage registers
  dominate its count (no SSP Runge–Kutta scheme exceeds order 4).

### IMEX multistep schemes {#imex-multistep}

The IMEX linear multistep schemes of Ascher, Ruuth & Wetton (1995, SIAM J. Numer. Anal. 32, 797) advance
$u' = R^{\mathrm E} + R^{\mathrm I}$ with one implicit stage per step:
$U^{n+1} = \sum_{j=1}^{k} a_j U^{n+1-j} + \Delta t \sum_{j=1}^{k} b_j R^{\mathrm E}_{n+1-j}
+ \Delta t \sum_{j=0}^{k} g_j R^{\mathrm I}_{n+1-j}$ (`imex_lmm(name)`, `imex_lmm_coefficients`; their (2.4)–(2.9)
divided by the weight of $U^{n+1}$, typed as rationals; the names `SCHEME_SBDF_1`, `SCHEME_SBDF_2`, `SCHEME_SBDF_3`, `SCHEME_SBDF_4`, `SCHEME_CNAB`,
`SCHEME_MCNAB`, `SCHEME_CNLF`, in `IMEX_LMM_SCHEMES`; `imex_lmm_history` gives the levels a scheme keeps, and
`imex_lmm_starter` its start-up pair):

| Name | Steps | Order | $R^{\mathrm I}$ | $R^{\mathrm E}$ | Start-up | Registers |
|---|---|---|---|---|---|---|
| `sbdf-1` | 1 | 1 | backward Euler | forward Euler | — | 4 |
| `sbdf-2`, `sbdf-3`, `sbdf-4` | 2, 3, 4 | 2, 3, 4 | BDF-$k$ | extrapolation of order $k$ | `ars-111`, `ars-222`, `ars-343` | 12, 16, 20 |
| `cnab` | 2 | 2 | trapezoidal | Adams–Bashforth 2 | `ars-111` | 13 |
| `mcnab` | 2 | 2 | $\frac{9}{16}, \frac38, \frac1{16}$ | Adams–Bashforth 2 | `ars-111` | 13 |
| `cnlf` | 2 | 2 | trapezoidal over $2\Delta t$ | leapfrog | `ars-111` | 14 |

In `FORM_MULTISTEP` stage 1 on $U^n$ takes $R^{\mathrm E}_n$ (`rhs_register`) and, for the schemes that read it,
$R^{\mathrm I}_n$ (`rhs_implicit_register`); the implicit stage $U = E + \gamma R^{\mathrm I}(U)$, $\gamma = \Delta t\, g_0$
(`stage_gamma`), is solved by the caller (`iterations=0`: stage 2's state holds $E$, `explicit_part()`, and takes $U$)
or by $m$ fixed-point iterations on $R^{\mathrm I}$ from $E$ (the default, $m$ the order; a non-stiff default). The
start-up steps (D8 of #10: a pair one order below the scheme) are an IMEX pair's, `imex_lmm_starter(name)`, driven
through the same stepper on a section of its registers (`registers_needed` counts them); the caller may write the
history instead (`history_levels()`: the solution levels, the explicit residuals, then the implicit ones of CNAB,
MCNAB and CNLF; `resume_history`). Verified (`selah_test_imex_lmm`): each scheme exact on $t^q$ up to its order from an
exact history, and not beyond; the observed orders from the built-in start-up in both modes (SBDF 0.99, 2.00, 2.97,
3.97; CNAB, MCNAB, CNLF 2.00); at $\lambda\Delta t = -10^6$ SBDF damps a stiff layer and CNAB keeps it
([A12](/verification/accuracy/imex#imex-multistep-schemes-14)); a checkpointed history resumes bitwise.

### The implicit multistep schemes

The Adams–Moulton schemes and the backward differentiation formulas (BDF) are implicit ($b_0 \ne 0$), and the
Adams–Bashforth–Moulton predictor-correctors run Adams–Moulton from an Adams–Bashforth prediction. `am-<k>` takes $R^{n+1}$ and the $k$ residuals
$R^n, \dots, R^{n-k+1}$, with order $k + 1$ (`am-0`, backward Euler; `am-1`, the trapezoid rule). `am_name(k)` writes a
name, `am_steps(name)` parses one (−1 for any other name; `AM_MAX_STEPS` = 15, FOODIE's largest). Their weights are
exact rationals typed with 40 digits; `lmm(name)` returns them, $b(0)$ the implicit one. The stepper runs them by
[fixed-point stages](./stepper#fixed-point-stages), $m$ iterations $U \leftarrow E + \gamma R(U)$ per step from
$U^n$; `multistep_iterations(name)` is the default $m$, the fewest that keep the order ($k + 1$), and
`multistep_predictor(name)` the explicit step that makes the first iterate (none here: `k` = 0, the iterations start
from $U^n$).

<<< @/examples/snippets/cookbook_implicit-implicit-table.F90{fortran}

<<< @/examples/output/schemes-implicit.txt{text}

- **Verified** (`selah_test_lmm`, `selah_test_nonautonomous`): every `am-<k>` is exact on $t^q$ for $q \le k + 1$ from
  an exact history, and not for $k + 2$; `am-0` to `am-5` reach their order $k + 1$ with the built-in start-up and
  the default iterations (5.96 for `am-5`, on $u' = \cos(t)\,u$); the converged real-axis bounds of `am-2` to `am-6`
  are Lambert's (6, 3, 1.8367, 1.1842, 0.7686), their weights the rationals to 4e-40, FOODIE's exactly
  (`notes/foodie-port-check.py`).
- **Each residual once** (FOODIE's defect F4): a step evaluates $m$ residuals, one per iteration, the first on $U^n$
  being $R^n$, which the history keeps; FOODIE's `adams_moulton_<k>` evaluated the $k$ history residuals again at
  every step, $k + m$ in all.
- **Adams–Bashforth–Moulton.** `abm-<k>` (k = 1..16, `ABM_MAX_STEPS`; `abm_name`, `abm_steps`) predicts with
  `ab-<k>` and corrects with `am-<k-1>`: `multistep_predictor(name)` is the `ab-<k>` step, the first iterate, and
  `lmm(name)` the corrector over the predictor's $k$ levels ($b_k = 0$), of order $k$. One correction by default
  (`multistep_iterations` = 1, the classic PEC: the predictor has the order), so `stages()` = 2: $R^n$, then the
  residual of the prediction. Verified: exact on $t^q$ for $q \le k$, not $k + 1$, two residuals per step
  (FOODIE's `adams_bashforth_moulton_<k>` evaluated the history again in its predictor and in its corrector, F4);
  `abm-1` to `abm-6` reach order $k$ on $u' = \cos(t)\,u$ with two corrections (5.94 for `abm-6`; with one,
  5.84 at the finest grid before round-off, still closing in by half at each halving); with 60 iterations every
  `abm-<k>` gives the step of `am-<k-1>` within 1e-13 (the same corrector, converged).
- **BDF.** `bdf-<k>` (k = 1..6, `BDF_MAX_STEPS`: past 6 the formula is not zero-stable; `bdf_name`, `bdf_steps`)
  takes the solution levels: $u^{n+1} = \sum_j a_j u^{n+1-j} + \Delta t\,\beta R^{n+1}$, the weights exact rationals
  (`lmm(name)`: `b(0)` $= \beta$, the other `b` zero), order $k$, $k$ iterations by default. Its history is $k - 1$
  solution levels and no residual, so stage 1's residual (on $U^n$) serves only as the first iteration's; $k$
  residuals per step (FOODIE's BDF had no F4 defect). Converged, `bdf-1` and `bdf-2` are A-stable, and every
  `bdf-<k>` is stable on the whole negative real axis (100, the scan's end); on the imaginary axis `bdf-3` and
  `bdf-4` leave the unit circle from the origin ($\lvert\zeta_1\rvert - 1 \approx y^4/4$ and $y^6/3$: bound 0),
  `bdf-5` and `bdf-6` hold to 0.7108 and 0.8431 (80 digits in `notes/foodie-port-check.py`, SELAH's within 1e-4).
  Their A($\alpha$) angles, the sector around the negative real axis inside the stability region, from the boundary
  locus of the coefficients SELAH types (`notes/analysis-check.txt`): 90° for `bdf-1` and `bdf-2`, 86.03°, 73.35°,
  51.84° and 17.84° for `bdf-3` to `bdf-6` (Hairer & Wanner II, V.2's values); the Nordsieck BDF of each order has
  its multistep twin's.
  BDF is the family for stiff problems, but only through a solve of your own: at $\lambda\Delta t = -100$ the
  fixed point grows by $100\beta$ per iteration, and a caller's Newton step through `stage_gamma` gives the
  closed-form step within 1.5e-14 (`selah_test_fixed_point`;
  [A step of your own](/cookbook/own-step#an-implicit-step-with-your-own-solver)). Verified: exact on $t^q$ for
  $q \le k$ from an exact history, not $k + 1$; `bdf-1` to `bdf-6` reach order $k$ on $u' = \cos(t)\,u$ (5.89 for
  `bdf-6` at 128 steps, past which its rounding, amplified by $\sum\lvert a_j\rvert = 10.3$, takes over).
- **Two sets of bounds.** `lmm_real_axis_bound(lmm(name))` and `lmm_imag_axis_bound` are the converged scheme's: what
  a caller with its own Newton solve gets (`am-0` and `am-1` are A-stable: 100, the scan's end). The stepper's are those
  of the step its $m$ iterations make, `fixed_point_real_axis_bound(c, cp, m)` and `fixed_point_imag_axis_bound`: on
  $u' = \mu u$, $g = z b_0$, the iterates give $U^{n+1} = S(g)E + g^m P$ with $S(g) = 1 + g + \dots + g^{m-1}$ and
  $P$ the first iterate, a characteristic polynomial of degree $m + 1$ in $z$, whose roots go through the same root
  condition. The iterations contract only for $\lvert g\rvert < 1$: `am-1` iterated twice is Heun's method (2, 0), three
  times the cubic $1 + z + z^2/2 + z^3/4$ (2, 2).
- **Stable to round-off.** A root counts as stable when $\lvert\zeta\rvert \le 1$ to 64 ε (the principal root: to the
  rounding of its own equation). The iterated steps of a scheme that is exactly on the unit circle (the trapezoid on
  the imaginary axis) leave it by a power of $z$ far beyond the order: `am-1` iterated 50 times grows by
  $(y/2)^{52}$ per step on the imaginary axis, which reads as stable up to $y \approx 1.09$.
- **Two real roots that meet** and leave the real axis as a complex pair (`am-3` at $z \approx -1.07$) are found by
  restarting the iterations from complex starting values: started from the previous real roots they stay real
  (Aberth's iterations on a real polynomial) and never converge. Until #10's step 4.1 this would have read 1.0795
  for `am-3`'s real-axis bound instead of 3 (Lambert's value); no explicit scheme of the catalogue met it.

- **The leapfrog** through the same routine has the bounds of `leapfrog_imag_axis_bound` and
  `leapfrog_real_axis_bound` without the filter: the filter makes the leapfrog a map of two levels that is not a linear
  multistep scheme, so `selah_leapfrog` keeps its own analysis.

### The Nordsieck form

`nordsieck_stepper` (`selah_nordsieck`) runs the Adams methods of orders 1 to 12 (`NORDSIECK_ADAMS`,
`NORDSIECK_ADAMS_MAX_ORDER`) and the BDF of orders 1 to 5 (`NORDSIECK_BDF`, `NORDSIECK_BDF_MAX_ORDER`) at a step
that changes between steps. It keeps the Nordsieck array of the solution, $z_j = h^j y^{(j)}/j!$, $j = 0 \dots q$
(Nordsieck 1962; Gear 1971): $z_0$ is `q`, the columns $z_1 \dots z_q$ registers. A step

- predicts by the Pascal matrix, $z_j \leftarrow \sum_{i \ge j} \binom{i}{j} z_i$, in place, in one kernel that also
  makes the first stage's state $y_p = \sum_i z_i$ and $E = y_p - l_0 z_1$;
- corrects, $z_j \leftarrow z_j + l_j \Delta$, $\Delta = h R(y) - z_1$, and $q = E + \gamma R(y)$, $\gamma = h l_0$:
  $y = E + \gamma R(y)$ is an implicit stage like the multistep form's, solved by the fixed-point stages or by a solver
  of yours in stage 2 (`stage_gamma`, `explicit_part`: [Stiff terms](/cookbook/stiff)).

The coefficients are fixed per order (Byrne & Hindmarsh 1975): $l$ holds the coefficients of
$\int_{-1}^{x} \prod_{i=1}^{q-1}(s + i)\,ds/(q-1)!$ for Adams, of $\prod_{i=1}^{q}(1 + x/i)$ divided by its $x$
coefficient for BDF ($l_1 = 1$ in both). `set_step(bx, h)` changes the step by rescaling the columns,
$z_j \leftarrow \eta^j z_j$: a pass over the registers, no reduction (D5 of #11); `set_order(bx, q)` adds or drops a
column. `notes/nordsieck-check.py` checks, in exact rationals, that every method reproduces polynomials of degree $q$
through any step sequence and, at a constant step, is `am-<q-1>` (Adams) or `bdf-<q>` (BDF); `selah_test_nordsieck`
checks the same in the build, and the BDF's implicit stage takes the solvers of [Stiff terms](/cookbook/stiff).

<<< @/examples/snippets/cookbook_nordsieck-orders.F90{fortran}

<<< @/examples/output/nordsieck-orders.txt{text}

**BDF's stability limit.** BDF of orders 3 to 5 are not stable on the whole left half-plane: a weakly damped
oscillation at a step its accuracy allows can fall where they amplify it (orders 3 and 4 have no interval on the
imaginary axis at all), and the error estimate, relative to a growing solution, does not stop it. With
`stability_detection` (default on), `select` watches the solution's derivative, the last stage's $\lVert R\rVert$
(the fifth sum of `error_sums`): when it grows at every one of $q + 2$ consecutive steps at an order of 3 or more,
the step is limited by stability, not accuracy, and the order drops by one and stays at most there
(`detections` counts it). A mode that decays, or oscillates under BDF's damping, never grows so; a solution that
grows physically also fires it, and costs a lower order only. It is a simplification of the principle of
Hindmarsh's detection, reading the amplification from the Nordsieck history, not his algorithm.
`selah_test_nordsieck`: on $y'' = -y - 2\cdot 10^{-5} y'$ over $10^4$ periods at a tolerance of $10^{-2}$, BDF
without the detection lets the energy reach $10^6$ times its start by $t = 1172$; with it, 2 detections, the energy
at most 1.63 times its start over the whole run; on a real-axis decay it never fires, at orders up to 5.

**Change the step rarely.** Fixed coefficients interpolate the array to the new step; changed at every step by
50 %, the Adams orders 7 to 12 lose 3 to 10 digits above (changed by 10 %, they keep them). A step and order
selection that changes the step only after several steps, by a margin, avoids it.

### The Nyström form

Runge–Kutta–Nyström schemes for second-order systems $y'' = f(t, y)$ (D6 of #11: no dependence on $y'$), run by
`nystrom_stepper`: `rkn-4` (Nyström 1925, 3 stages, order 4), `rkn-64` (Dormand, El-Mikkawy & Prince's RKN6(4)6FM,
1987, 6 stages, an embedded pair of order 4), `rkn-1210` (their RKN12(10)17M, 1987, 17 stages, embedded order 10).
`notes/nystrom-check.py` checks every order condition tree by tree in 60 digits (`notes/methods/rkn/`: the
coefficients, their secondary sources: the 1987 papers were not reachable, and `rkn-1210`'s rationals agree with the
30 digits Dormand and Prince supplied to TOMS Algorithm 670). [Second-order systems](/cookbook/second-order) shows
them against the first-order form.

**Störmer and Cowell.** The k-step schemes for $y'' = f(t, y)$ at a constant step, run by `stormer_stepper`:
`stormer-<k>`, $y_{n+1} - 2y_n + y_{n-1} = h^2\sum_{j=0}^{k-1} w_j f_{n-j}$ (explicit, order $k$; `stormer-1`,
Verlet's, has order 2 by symmetry), and `cowell-<k>`, $h^2\sum_{j=0}^{k} w_j f_{n+1-j}$ (implicit, order $k + 1$; `cowell-2` is Numerov's,
order 4 by symmetry), $k$ = 1 to 16 (`STORMER_MAX_STEPS`). `stormer_weights(name, w, order)` gives the weights,
exact rationals from `notes/stormer-check.py` (exactness on $t^m$; `stormer-2` and `cowell-3` repeat `stormer-1` and
`cowell-2` with a zero weight, the symmetric schemes having one order more). The history, $y_{n-1}$ and the forces
$f_{n-1} \dots f_{n-k+1}$, is yours (`history(level)`, then `resume`); a step evaluates $f_n$ at `q` (stage 1)
into its ring of forces; Cowell's implicit stage, $y = E + \gamma f(y)$, $\gamma = h^2 w_0$, is a fixed-point stage,
or a solver of yours in stage 2 (`stage_gamma`, `explicit_part`), as for the implicit multistep schemes.

## Commutator-free Magnus schemes

For a linear non-autonomous system $y' = A(t)\,y$, a step is a product of exponentials of combinations of $A$ at
the Gauss nodes, $y^{n+1} = e^{B_J} \cdots e^{B_1} y^n$, $B_j = h \sum_k a_{jk} A(t^n + c_k h)$, run by
`magnus_stepper` ([Stepper: exponential stages](./stepper#exponential-stages-the-magnus-form)). The coefficients come
from the papers and are checked in 80 digits, every word of the Dyson series up to the order on the Gauss-node form
(`notes/magnus-check.py`, `notes/methods/magnus/`, the theory in `notes/magnus.md`):

| Scheme | Order | Exponentials $J$ | Gauss nodes $K$ | Every exponential forward | Cost $J \max_j \lvert a_j\rvert$ | Source |
|---|---|---|---|---|---|---|
| `cf4-2` | 4 | 2 | 2 | yes | 1.0 | Blanes & Moan (2006), Thalhammer (2006) |
| `cf4-3opt` | 4 | 3 | 3 | yes | 1.35 | Alvermann & Fehske (2011), CF4:3Opt |
| `cf4-4` | 4 | 4 | 3 | yes | 1.155 | Blanes, Casas & Thalhammer (2017) |
| `cf6-5` | 6 | 5 | 3 | no | 1.938 | Alvermann & Fehske (2011), CF6:5 |
| `cf6-5b` | 6 | 5 | 3 | no | 1.741 | Blanes & Moan (2006), $\psi_5^{[6]}$ |
| `cf6-5opt` | 6 | 5 | 4 | no | 1.875 | Alvermann & Fehske (2011), CF6:5Opt |
| `cf8-11` | 8 | 11 | 4 | no | 5.164 | Alvermann & Fehske (2011), CF8:11 |

$a_j = \sum_k a_{jk}$ is the length of exponential $j$ as a fraction of the step. The schemes of order 6 and 8 have
an exponential with $a_j < 0$, a step backwards in time: harmless on a reversible problem (a skew-symmetric $A$, a
Hamiltonian system), ill-posed on a dissipative one, where the fourth-order schemes are the ones to use (Blanes, Casas
& Thalhammer 2017). The cost column is theirs: a Krylov action's work grows with $\lvert a_j\rvert$.

## Out of the catalogue

Every family of #14's phase 4 is in the catalogue now: the downwind-biased SSP schemes (D8, [above](#downwind-ssp),
#16), extrapolation and deferred correction as tableaux (D9, [above](#extrapolation), #18), and the fully implicit
Runge–Kutta schemes (D7 = B, [above](#fully-implicit-runge–kutta-schemes), #17), with the caller's solver or SELAH's
per-cell solve of the transformed system ([Stepper: fully implicit stages](./stepper#fully-implicit-stages)). Their
four-stage members (Gauss 8, Radau IIA 7, Lobatto IIIC 6) are in the catalogue with the caller's solve (#19, 1.1);
SELAH's per-cell solve of them, two complex blocks, follows in #19's phase 2.

Out of scope by design: schemes above about 17 stages (RKC above $s = 16$, extrapolation above order 6 with Euler
chains, IDC of order 5), ROCK2/ROCK4 (#14, D6), and anything that estimates a spectral radius on the device (#14, D2).

## Choose a scheme

Set what the problem needs; the schemes are filtered by the bounds SELAH computes from their coefficients (the
imaginary- and real-axis bounds of [A5](/verification/accuracy/stability), the SSP coefficients of
[P2](/verification/properties/ssp-coefficients)) and by the cheapest storage form of each. Each card also shows the
principal error $A^{(p+1)}$ ([A1](/verification/accuracy/order-conditions#error-constants-14)) and how much a register's
rounding is amplified in that form ([A5](/verification/accuracy/stability#internal-amplification)); at equal work the
smaller error comes first:

<SelahPicker />

## Verification

| What | Case |
|---|---|
| the order conditions, in quadruple precision | [A1](/verification/accuracy/order-conditions) |
| the observed orders, scalar problems, through the stepper, splittings | [A2](/verification/accuracy/scalar-orders), [A3](/verification/accuracy/stepper-orders), [A4](/verification/accuracy/splittings) |
| the stability regions | [A5](/verification/accuracy/stability) |
| the DIRKs: orders, embedded estimates, the order a stiff problem leaves | [A11](/verification/accuracy/dirk), [P7](/verification/properties/order-reduction) |
| the IMEX pairs: orders on split problems and PDEs, stiff limits, the low-storage form | [A12](/verification/accuracy/imex), [C2](/verification/contracts/forms#the-low-storage-imex-form-13) |
| the commutator-free Magnus schemes | [A10](/verification/accuracy/magnus) |
| the SSP coefficients and strong stability | [P2](/verification/properties/ssp-coefficients), [P1](/verification/properties/ssp-tvd) |
| `lie` and the splittings composed with your own flow: their orders | [A6](/verification/accuracy/additive-splitting) |
| the splittings as kick–drift on particles: orders and bounded energy on Kepler orbits | [A7](/verification/accuracy/particle-flows) |
| the leapfrog's orders, amplification factors and stability bounds, every filter | [A9](/verification/accuracy/leapfrog) |
| the filter's damping of the computational mode, the mean it conserves | [P6](/verification/properties/leapfrog) |
| the linear multistep schemes: order by polynomial exactness, the axis bounds (the leapfrog's among them) | `selah_test_lmm` |
| the SSP linear multistep schemes: fixed = variable step, orders with a varying step, SSP coefficients | `selah_test_lmm_ssp`, [P1](/verification/properties/ssp-tvd) |
| the multistep-multistage SSP schemes: the order conditions, the observed order, one residual per stage | `selah_test_msrk` |
| ADAM's coefficients, bitwise | [C1](/verification/contracts/adam-equivalence) |
