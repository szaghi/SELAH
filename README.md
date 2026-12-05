<div align="center">

<picture>
  <source media="(prefers-color-scheme: dark)"  srcset="docs/public/logo-dark.svg">
  <source media="(prefers-color-scheme: light)" srcset="docs/public/logo.svg">
  <img src="docs/public/logo.svg" alt="SELAH, one drop falling on still water and four rings spreading from it, on a brushed AMR ground" width="320">
</picture>

#### *time integrators as stage-wise operators, the pause between stages left to your solver, on every CPU and GPU*

### **S**tage-wise **E**volution **L**ibrary for **A**ccelerators and **H**PC

> Time-evolution operators for block-structured field solvers, in modern Fortran. Successor of FOODIE: verified scheme
> tableaux, bandwidth-bound kernels over the caller's arrays, and a stepper the caller drives one stage at a time, with
> no dynamic dispatch where the cells are swept.

[![Version](https://img.shields.io/github/v/release/szaghi/SELAH?label=version)](https://github.com/szaghi/SELAH/releases)
[![CI](https://github.com/szaghi/SELAH/actions/workflows/ci.yml/badge.svg)](https://github.com/szaghi/SELAH/actions/workflows/ci.yml)
[![Matrix](https://github.com/szaghi/SELAH/actions/workflows/matrix.yml/badge.svg)](https://github.com/szaghi/SELAH/actions/workflows/matrix.yml)
[![Fortran](https://img.shields.io/badge/Fortran-modern-734f96?logo=fortran&logoColor=white)](https://fortran-lang.org/)
[![License: GPL v3](https://img.shields.io/badge/license-GPL%20v3-blue)](LICENSE.gpl3.md)
[![License: BSD-2](https://img.shields.io/badge/license-BSD--2--Clause-blue)](LICENSE.bsd-2.md)
[![License: BSD-3](https://img.shields.io/badge/license-BSD--3--Clause-blue)](LICENSE.bsd-3.md)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue)](LICENSE.mit.md)

<div>
<table>
<tr>
<td><b>🧮 A verified catalogue</b><br><sub>Sixty-three Runge–Kutta schemes (euler, SSP(2,2), SSP(3,3), SSP(5,4), SSP(10,4), rk4, the low-storage LSRK(3,3), LSRK(5,4), LSRK(6,4), LSRK(7,4), LSRK(12,4), LSRK(13,4) and LSRK(14,4), the last five with optimised stability regions, and the embedded pairs of Heun and Euler, Cash and Karp, Dormand and Prince, Calvo et al. and Feagin; the optimised and the embedded ones ported from FOODIE; the classical fixed-step schemes of Runge, Heun, Kutta, Ralston, Shanks and Butcher, Ruuth's SSP(5,3), Jiang and Shu's fourth-order scheme, and Kraaijevanger's SSP(4,3) with the embedded estimate of Conde, Fekete and Shadid, in two registers plus one, the high-order fixed-step schemes of Shanks, Cooper and Verner, Tanaka et al., Stepanov and Zhang, and the embedded pairs of Bogacki and Shampine, Fehlberg, Tsitouras, Stepanov, Papakostas and Papageorgiou, Prince and Dormand, Tsitouras and Papakostas, Verner, Sharp and Smart, Enright, Tsitouras and Sharp, and the pairs with two error estimates of Dormand and Prince and of Bogacki and Shampine, from their papers) and four splittings (Strang, Yoshida, Blanes–Moan S6 and S10), two leapfrog schemes, with and without the Robert–Asselin–Williams filter, and Lie for the additive splitting of a field step with your own flow. Order conditions in quadruple precision, SSP coefficients computed, never typed in. <a href="https://szaghi.github.io/SELAH/reference/schemes">Schemes</a> · <a href="https://szaghi.github.io/SELAH/api/">API</a></sub></td>
<td><b>⚡ Kernels over your arrays</b><br><sub>Stage and update operations on block-structured fields with ghost cells, in two layouts, masked or not: they write the cells of the box and nothing else. One source for the host, OpenMP and OpenACC; on an A30 the stepper costs nothing over its kernels. <a href="https://szaghi.github.io/SELAH/reference/kernels">Kernels</a> · <a href="https://szaghi.github.io/SELAH/reference/performance">Performance</a></sub></td>
</tr>
<tr>
<td><b>🎛️ A stepper you drive</b><br><sub><code>begin_stage</code>, <code>end_stage</code>, <code>finish_step</code> around your own ghost fill and residual, on fields of rank 1 to 5, under a stage contract an AMR orchestrator can rely on; <code>stage_weight</code> for flux registers, the step residual fused in the update; companion states stepped with the field (particles, PML auxiliary fields, a stiff decay integrated exactly), the per-stage forward-Euler step a limiter needs, additive splitting with your own flow. <a href="https://szaghi.github.io/SELAH/reference/stepper">Stepper</a> · <a href="https://szaghi.github.io/SELAH/reference/composition">Composition</a> · <a href="https://szaghi.github.io/SELAH/reference/particles">Particles</a></sub></td>
<td><b>💾 Low storage, same answer</b><br><sub>Two-register, Williamson 2N and Ketcheson forms in 2 registers instead of s + 1 (3 with an error estimate), equal to the Butcher form to round-off. SSP(10,4) runs in two registers with half the residual evaluations of SSP(5,4) per unit time at the strong-stability limit. <a href="https://szaghi.github.io/SELAH/verification/contracts/forms">Storage forms</a></sub></td>
</tr>
<tr>
<td><b>🔬 Verification you can read</b><br><sub>Fifty-eight programs (51 tests and 7 expected failures), also the test suite: order conditions, observed orders in every storage form, stability regions, strong stability, long-time energy of the splittings, conservation, a golden file of 10880 values, positivity under a limiter, particle pushers against the literature, Gauss's law with stage currents; the mutation runs killed 129 of 129 mutants on the code of v0.5.0 (the FOODIE port included). Figures and animations on every case page. <a href="https://szaghi.github.io/SELAH/verification/">Verification</a> · <a href="https://szaghi.github.io/SELAH/verification/contracts/mutation">Mutation testing</a></sub></td>
<td><b>🧰 Three compilers, CPU and GPU</b><br><sub>gfortran, nvfortran and ifx, debug and optimised, double and single precision; built with FoBiS or fpm. One kernel source for the host, OpenMP and OpenACC through FUNDAL: the OpenACC build passes on an NVIDIA A30 and an RTX 4070. <a href="https://szaghi.github.io/SELAH/guide/installation#where-it-runs">Where it runs</a> · <a href="https://szaghi.github.io/SELAH/verification/contracts/device">Device</a></sub></td>
</tr>
</table>
</div>

**[Full documentation](https://szaghi.github.io/SELAH/)**: [guide](https://szaghi.github.io/SELAH/guide/) · [tutorial](https://szaghi.github.io/SELAH/tutorial/) · [cookbook](https://szaghi.github.io/SELAH/cookbook/) · [reference](https://szaghi.github.io/SELAH/reference/) · [verification](https://szaghi.github.io/SELAH/verification/) · [API reference](https://szaghi.github.io/SELAH/api/)

</div>

---

## Time integrators

Every scheme the public API exports: pass the constant to `stepper%initialize` with one of its storage forms
(registers in brackets). [Schemes](https://szaghi.github.io/SELAH/reference/schemes) has the tableaux and their derivations.

| Runge–Kutta | Name | Stages | Order | SSP coefficient | Storage forms | Source |
|---|---|---|---|---|---|---|
| `SCHEME_EULER`   | `euler`   | 1  | 1 | 1           | Butcher (2), two-register (2) | forward Euler |
| `SCHEME_SSP_22`  | `ssp-22`  | 2  | 2 | 1           | Butcher (3), two-register (2) | Shu & Osher (1988) |
| `SCHEME_SSP_33`  | `ssp-33`  | 3  | 3 | 1           | Butcher (4), two-register (2) | Shu & Osher (1988) |
| `SCHEME_SSP_54`  | `ssp-54`  | 5  | 4 | 1.508180049 | Butcher (6) | Spiteri & Ruuth (2002) |
| `SCHEME_SSP_104` | `ssp-104` | 10 | 4 | 6           | Butcher (11), Ketcheson (2) | Ketcheson (2008) |
| `SCHEME_RK4`     | `rk4`     | 4  | 4 | —           | Butcher (5) | Kutta (1901) |
| `SCHEME_LSRK_33` | `lsrk-33` | 3  | 3 | —           | Butcher (4), Williamson 2N (2) | Williamson (1980) |
| `SCHEME_LSRK_54` | `lsrk-54` | 5  | 4 | —           | Butcher (6), Williamson 2N (2) | Carpenter & Kennedy (1994) |
| `SCHEME_LSRK_64` | `lsrk-64` | 6  | 4 | —           | Butcher (7), Williamson 2N (2) | Allampalli et al. (2009), HALE-RK |
| `SCHEME_LSRK_74` | `lsrk-74` | 7  | 4 | —           | Butcher (8), Williamson 2N (2) | Allampalli et al. (2009), HALE-RK |
| `SCHEME_LSRK_124` | `lsrk-124` | 12 | 4 | —          | Butcher (13), Williamson 2N (2) | Niegemann, Diehl & Busch (2012) |
| `SCHEME_LSRK_134` | `lsrk-134` | 13 | 4 | —          | Butcher (14), Williamson 2N (2) | Niegemann, Diehl & Busch (2012) |
| `SCHEME_LSRK_144` | `lsrk-144` | 14 | 4 | —          | Butcher (15), Williamson 2N (2) | Niegemann, Diehl & Busch (2012) |
| `SCHEME_HEUN_EULER_21` | `heun-euler-21` | 2 | 2(1) | — | Butcher (3) | Heun, forward Euler embedded |
| `SCHEME_CASH_KARP_54` | `cash-karp-54` | 6 | 5(4) | — | Butcher (7) | Cash & Karp (1990) |
| `SCHEME_DOPRI_54` | `dopri-54` | 7 | 5(4) | — | Butcher (8) | Dormand & Prince (1980) |
| `SCHEME_CALVO_65` | `calvo-65` | 9 | 6(5) | — | Butcher (10) | Calvo, Montijano & Rández (1990) |
| `SCHEME_FEAGIN_108` | `feagin-108` | 17 | 10(8) | — | Butcher (18) | Feagin (2007) |
| `SCHEME_RUNGE_2` | `runge-2` | 2 | 2 | — | Butcher (3) | Runge (1895) |
| `SCHEME_HEUN_2` | `heun-2` | 2 | 2 | — | Butcher (3) | Heun (1900) |
| `SCHEME_KUTTA_3` | `kutta-3` | 3 | 3 | — | Butcher (4) | Kutta (1901) |
| `SCHEME_RALSTON_4` | `ralston-4` | 4 | 4 | — | Butcher (5) | Ralston (1962) |
| `SCHEME_SHANKS_4` | `shanks-4` | 4 | 4 | — | Butcher (5) | Shanks (1966) |
| `SCHEME_BUTCHER_6` | `butcher-6` | 7 | 6 | — | Butcher (8) | Butcher (1964) |
| `SCHEME_SSP_53` | `ssp-53` | 5 | 3 | 2.650629191 | Butcher (6) | Ruuth (2006) |
| `SCHEME_JIANG_SHU_4` | `jiang-shu-4` | 4 | 4 | — | Butcher (5) | Jiang & Shu (1996) |
| `SCHEME_SSP_43` | `ssp-43` | 4 | 3(2) | 2 | Butcher (5), two-register (3) | Kraaijevanger (1991) |
| `SCHEME_SHANKS_7` | `shanks-7` | 9 | 7 | — | Butcher (10) | Shanks (1966) |
| `SCHEME_SHANKS_7B` | `shanks-7b` | 10 | 7 | — | Butcher (11) | Shanks (1966) |
| `SCHEME_SHANKS_8` | `shanks-8` | 12 | 8 | — | Butcher (13) | Shanks (1966) |
| `SCHEME_COOPER_VERNER_8` | `cooper-verner-8` | 11 | 8 | — | Butcher (12) | Cooper & Verner (1972) |
| `SCHEME_TMY_7S` | `tmy-7s` | 9 | 7 | — | Butcher (10) | Tanaka, Muramatsu & Yamashita (1992) |
| `SCHEME_STEPANOV_10` | `stepanov-10` | 15 | 10 | — | Butcher (16) | Stepanov (2025) |
| `SCHEME_ZHANG_10` | `zhang-10` | 16 | 10 | — | Butcher (17) | Zhang (2019) |
| `SCHEME_BS_32` | `bs-32` | 4 | 3(2) | — | Butcher (5) | Bogacki & Shampine (1989) |
| `SCHEME_FEHLBERG_45` | `fehlberg-45` | 6 | 4(5) | — | Butcher (7) | Fehlberg (1969) |
| `SCHEME_TSITOURAS_54` | `tsitouras-54` | 7 | 5(4) | — | Butcher (8) | Tsitouras (2011) |
| `SCHEME_STEPANOV_54` | `stepanov-54` | 7 | 5(4) | — | Butcher (8) | Stepanov (2022) |
| `SCHEME_PP_54A` | `pp-54a` | 7 | 5(4) | — | Butcher (8) | Papakostas & Papageorgiou (1996) |
| `SCHEME_PP_54B` | `pp-54b` | 6 | 5(4) | — | Butcher (7) | Papakostas & Papageorgiou (1996) |
| `SCHEME_DOPRI_65` | `dopri-65` | 8 | 6(5) | — | Butcher (9) | Prince & Dormand (1981) |
| `SCHEME_TSIT_PAP_64` | `tsit-pap-64` | 7 | 6(4) | — | Butcher (8) | Tsitouras & Papakostas (1999) |
| `SCHEME_VERNER_65A` | `verner-65a` | 8 | 6(5) | — | Butcher (9) | Verner (1978) |
| `SCHEME_VERNER_65R` | `verner-65r` | 9 | 6(5) | — | Butcher (10) | Verner (2010) |
| `SCHEME_TSIT_PAP_75` | `tsit-pap-75` | 9 | 7(5) | — | Butcher (10) | Tsitouras & Papakostas (1999) |
| `SCHEME_VERNER_76E` | `verner-76e` | 10 | 7(6) | — | Butcher (11) | Verner (2010) |
| `SCHEME_VERNER_76R` | `verner-76r` | 10 | 7(6) | — | Butcher (11) | Verner (2010) |
| `SCHEME_SHARP_SMART_76` | `sharp-smart-76` | 11 | 7(6) | — | Butcher (12) | Sharp & Smart (1993) |
| `SCHEME_FEHLBERG_78` | `fehlberg-78` | 13 | 7(8) | — | Butcher (14) | Fehlberg (1968) |
| `SCHEME_VERNER_78A` | `verner-78a` | 13 | 7(8) | — | Butcher (14) | Verner (1978) |
| `SCHEME_TSIT_PAP_86` | `tsit-pap-86` | 12 | 8(6) | — | Butcher (13) | Tsitouras & Papakostas (1999) |
| `SCHEME_DOPRI_87` | `dopri-87` | 13 | 8(7) | — | Butcher (14) | Prince & Dormand (1981) |
| `SCHEME_VERNER_87E` | `verner-87e` | 13 | 8(7) | — | Butcher (14) | Verner (2010) |
| `SCHEME_VERNER_87R` | `verner-87r` | 13 | 8(7) | — | Butcher (14) | Verner (2010) |
| `SCHEME_ENRIGHT_VER_87` | `enright-ver-87` | 13 | 8(7) | — | Butcher (14) | Enright (1993) |
| `SCHEME_FEHLBERG_89` | `fehlberg-89` | 17 | 8(9) | — | Butcher (18) | Fehlberg (1968) |
| `SCHEME_VERNER_89` | `verner-89` | 16 | 8(9) | — | Butcher (17) | Verner (1978) |
| `SCHEME_TSITOURAS_98` | `tsitouras-98` | 16 | 9(8) | — | Butcher (17) | Tsitouras (2001) |
| `SCHEME_VERNER_98E` | `verner-98e` | 16 | 9(8) | — | Butcher (17) | Verner (2010) |
| `SCHEME_VERNER_98R` | `verner-98r` | 16 | 9(8) | — | Butcher (17) | Verner (2010) |
| `SCHEME_SHARP_98` | `sharp-98` | 16 | 9(8) | — | Butcher (17) | Sharp (2000) |
| `SCHEME_DOPRI_853` | `dopri-853` | 12 | 8(5,3) | — | Butcher (13) | Hairer, Nørsett & Wanner (1993) |
| `SCHEME_BS_54` | `bs-54` | 8 | 5(4,4) | — | Butcher (9) | Bogacki & Shampine (1996) |

| Splitting | Name | Flows | Order | Storage form | Source |
|---|---|---|---|---|---|
| `SCHEME_STRANG`          | `strang`          | 3  | 2 | splitting (1) | Strang (1968) |
| `SCHEME_YOSHIDA_4`       | `yoshida-4`       | 7  | 4 | splitting (1) | Yoshida (1990) |
| `SCHEME_BLANES_MOAN_S6`  | `blanes-moan-s6`  | 13 | 4 | splitting (1) | Blanes & Moan (2002), S6 |
| `SCHEME_BLANES_MOAN_S10` | `blanes-moan-s10` | 21 | 6 | splitting (1) | Blanes & Moan (2002), S10 |
| `SCHEME_LIE`             | `lie`            | 2  | 1 | additive splitting only (`additive_splitting`) | Trotter (1959) |

| Multistep | Name | Steps | Order | Storage form | Source |
|---|---|---|---|---|---|
| `SCHEME_LEAPFROG`     | `leapfrog`     | 2 | 2 | leapfrog (2) | — |
| `SCHEME_LEAPFROG_RAW` | `leapfrog-raw` | 2 | 2 (phase; amplitude 1) | leapfrog (2) | Williams (2009), the RAW filter |
| `SCHEME_LMM_SSP_32` | `lmm-ssp-32` | 3 | 2 | multistep (3) | Gottlieb, Shu & Tadmor (2001) |
| `SCHEME_LMM_SSP_43` | `lmm-ssp-43` | 4 | 3 | multistep (9) | Gottlieb, Shu & Tadmor (2001) |
| `SCHEME_LMM_SSP_53` | `lmm-ssp-53` | 5 | 3 | multistep (11) | Gottlieb, Shu & Tadmor (2001) |
| `SCHEME_LMM_SSP_VSS_22` | `lmm-ssp-vss-22` | 2 | 2 | multistep (2) | Hadjimichael et al. (2016), variable step |
| `SCHEME_LMM_SSP_VSS_32` | `lmm-ssp-vss-32` | 3 | 2 | multistep (3) | Hadjimichael et al. (2016), variable step |
| `SCHEME_LMM_SSP_VSS_33` | `lmm-ssp-vss-33` | 3 | 3 | multistep (7) | Hadjimichael et al. (2016), variable step |
| `SCHEME_LMM_SSP_VSS_43` | `lmm-ssp-vss-43` | 4 | 3 | multistep (9) | Hadjimichael et al. (2016), variable step |
| `SCHEME_LMM_SSP_VSS_53` | `lmm-ssp-vss-53` | 5 | 3 | multistep (11) | Hadjimichael et al. (2016), variable step |
| `SCHEME_MSRK_SSP_223` | `msrk-ssp-223` | 2 | 3 | multistep (5) | Bresten et al. (2017) |
| `SCHEME_MSRK_SSP_323` | `msrk-ssp-323` | 3 | 3 | multistep (7) | Bresten et al. (2017) |
| `SCHEME_MSRK_SSP_458` | `msrk-ssp-458` | 4 | 8 | multistep (24) | Bresten et al. (2017) |

The Adams–Bashforth family, `ab-<k>` (`ab_name(k)`, up to `AB_MAX_STEPS` steps), runs in the multistep form too.

## Quick start

```bash
git clone https://github.com/szaghi/SELAH && cd SELAH
fobis fetch                                                   # PENF, FUNDAL (and GIDEON, for the tests)
fobis build --mode static-gnu                                 # lib/gnu/static/libselah.a
fobis build --mode tests-gnu && bash scripts/run_tests.sh     # the verification programs
```

as a FoBiS dependency, in the `fobos` of your project (then `fobis fetch && fobis build`):

```ini
[dependencies]
deps_dir = src/third_party
PENF     = https://github.com/szaghi/PENF :: branch=master    # SELAH's own dependencies: fobis fetch is not transitive
FUNDAL   = https://github.com/szaghi/FUNDAL :: branch=main
SELAH    = https://github.com/szaghi/SELAH :: branch=main
```

or as an fpm dependency, in your `fpm.toml`:

```toml
[dependencies]
SELAH = { git = "https://github.com/szaghi/SELAH", branch = "main" }
```

One step, driven stage by stage: the stepper builds the stage states and the update, your code fills the ghost cells
and writes the residual:

```fortran
use selah
type(stepper) :: st

call st%initialize(SCHEME_SSP_54, FORM_BUTCHER, lb=lbound(q), ub=ubound(q))
call st%begin_step(bx, q)
do k=1, st%stages()
   call st%begin_stage(k, bx, dt, q)
   u => st%stage_state() ; r => st%rhs_register()
   call fill_ghosts(u)            ! yours
   call residual(u, r)            ! yours
   call st%end_stage(k, bx, dt, q)
enddo
call st%finish_step(bx, dt, q)
```

The [quick start](https://szaghi.github.io/SELAH/guide/quickstart) has the whole program and its output; the
[tutorial](https://szaghi.github.io/SELAH/tutorial/) goes from a step written by hand to a production loop on the GPU.

## The name

*Selah* is the mark that appears 71 times in the Psalms and 3 times in Habakkuk, usually read as a pause: the music
stops and the singer breathes. SELAH's stage boundaries are such pauses. The solver acts there (ghost exchange, AMR
seam fill, reflux) before the integrator goes on.

## Authors

**[Stefano Zaghi](https://github.com/szaghi)** · stefano.zaghi@gmail.com
> *Chief Yak Shaver & Keeper of the Time Step* — believes every problem is one more library away from being solved, and keeps proving it

**[Claude](https://claude.ai)** (Anthropic)
> *Tireless Rubber Duck & Professional Pedant* — AI pair programmer; checks the order conditions so humans don't have to, and has an opinion on every comma

## License

SELAH is available under your choice of license:

| License | SPDX | File |
|---|---|---|
| GNU General Public License v3 | `GPL-3.0-or-later` | [LICENSE.gpl3.md](LICENSE.gpl3.md) |
| BSD 2-Clause | `BSD-2-Clause` | [LICENSE.bsd-2.md](LICENSE.bsd-2.md) |
| BSD 3-Clause | `BSD-3-Clause` | [LICENSE.bsd-3.md](LICENSE.bsd-3.md) |
| MIT | `MIT` | [LICENSE.mit.md](LICENSE.mit.md) |

© [Stefano Zaghi](https://github.com/szaghi)
