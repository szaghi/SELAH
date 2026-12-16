<div align="center">

<picture>
  <source media="(prefers-color-scheme: dark)"  srcset="docs/public/logo-dark.svg">
  <source media="(prefers-color-scheme: light)" srcset="docs/public/logo.svg">
  <img src="docs/public/logo.svg" alt="SELAH, one drop falling on still water and four rings spreading from it, on a brushed AMR ground" width="320">
</picture>

#### *time integrators as stage-wise operators, the pause between stages left to your solver, on every CPU and GPU*

### **S**tage-wise **E**volution **L**ibrary for **A**ccelerators and **H**PC

> Time-evolution operators for block-structured field solvers, in modern Fortran: verified scheme tableaux,
> bandwidth-bound kernels over the caller's arrays, and a stepper the caller drives one stage at a time, with no dynamic
> dispatch where the cells are swept.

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
<td><b>🧮 A verified catalogue</b><br><sub>115 explicit Runge–Kutta schemes (euler, SSP(2,2), SSP(3,3), SSP(5,4), SSP(10,4), rk4, the low-storage LSRK(3,3), LSRK(5,4), LSRK(6,4), LSRK(7,4), LSRK(12,4), LSRK(13,4) and LSRK(14,4), the last five with optimised stability regions, and the embedded pairs of Heun and Euler, Cash and Karp, Dormand and Prince, Calvo et al. and Feagin; the classical fixed-step schemes of Runge, Heun, Kutta, Ralston, Shanks and Butcher and Wang and Spiteri's, Ruuth's SSP(5,3) and SSP(6,3), Ketcheson's second- and third-order SSP families in two registers, Jiang and Shu's fourth-order scheme, and Kraaijevanger's SSP(4,3) with the embedded estimate of Conde, Fekete and Shadid, in two registers plus one, the high-order fixed-step schemes of Shanks, Cooper and Verner, Tanaka et al., Stepanov and Zhang, and the embedded pairs of Merson, Zonneveld, Higham and Hall, the low-storage pairs of Kennedy, Carpenter and Lewis and the minimum-storage schemes of Ketcheson, Parsani, Deconinck, Ranocha and Dalcin, Bogacki and Shampine, Fehlberg, Tsitouras, Stepanov, Papakostas and Papageorgiou, Prince and Dormand, Tsitouras and Papakostas, Verner, Sharp and Smart, Enright, Tsitouras and Sharp, and the pairs with two error estimates of Dormand and Prince and of Bogacki and Shampine, and Ruuth and Spiteri's downwind-biased SSP schemes ssp-downwind-75, ssp-downwind-85 and ssp-downwind-95, from their papers, and Euler and midpoint extrapolation and integral deferred correction as tableaux) and four splittings (Strang, Yoshida, Blanes–Moan S6 and S10), two leapfrog schemes, with and without the Robert–Asselin–Williams filter, and Lie for the additive splitting of a field step with your own flow; for stiff terms, fifty-three diagonally implicit Runge–Kutta schemes and twenty-seven IMEX pairs. Order conditions in quadruple precision, SSP coefficients computed, never typed in. <a href="https://szaghi.github.io/SELAH/reference/schemes">Schemes</a> · <a href="https://szaghi.github.io/SELAH/api/">API</a></sub></td>
<td><b>⚡ Kernels over your arrays</b><br><sub>Stage and update operations on block-structured fields with ghost cells, in two layouts, masked or not: they write the cells of the box and nothing else. One source for the host, OpenMP and OpenACC; on an A30 the stepper costs nothing over its kernels. <a href="https://szaghi.github.io/SELAH/reference/kernels">Kernels</a> · <a href="https://szaghi.github.io/SELAH/reference/performance">Performance</a></sub></td>
</tr>
<tr>
<td><b>🎛️ A stepper you drive</b><br><sub><code>begin_stage</code>, <code>end_stage</code>, <code>finish_step</code> around your own ghost fill and residual, on fields of rank 1 to 5, under a stage contract an AMR orchestrator can rely on; <code>stage_weight</code> for flux registers, the step residual fused in the update; companion states stepped with the field (particles, PML auxiliary fields, a stiff decay integrated exactly), the per-stage forward-Euler step a limiter needs, additive splitting with your own flow. <a href="https://szaghi.github.io/SELAH/reference/stepper">Stepper</a> · <a href="https://szaghi.github.io/SELAH/reference/composition">Composition</a> · <a href="https://szaghi.github.io/SELAH/reference/particles">Particles</a></sub></td>
<td><b>💾 Low storage, same answer</b><br><sub>Two-register, Williamson 2N, Ketcheson, Kennedy–Carpenter–Lewis and minimum-storage forms in 2 registers instead of s + 1 (3 with an error estimate; 4 or 5 for the Kennedy–Carpenter–Lewis pairs and the minimum-storage pairs), equal to the Butcher form to round-off. SSP(10,4) runs in two registers with half the residual evaluations of SSP(5,4) per unit time at the strong-stability limit. <a href="https://szaghi.github.io/SELAH/verification/contracts/forms">Storage forms</a></sub></td>
</tr>
<tr>
<td><b>🔬 Verification you can read</b><br><sub>Seventy-four programs (64 tests and 10 expected failures), also the test suite: order conditions, observed orders in every storage form, stability regions, strong stability, long-time energy of the splittings, conservation, a golden file of 23200 values, positivity under a limiter, particle pushers against the literature, Gauss's law with stage currents; the mutation runs killed 215 of 215 mutants. Figures and animations on every case page. <a href="https://szaghi.github.io/SELAH/verification/">Verification</a> · <a href="https://szaghi.github.io/SELAH/verification/contracts/mutation">Mutation testing</a></sub></td>
<td><b>🧰 Three compilers, CPU and GPU</b><br><sub>gfortran, nvfortran and ifx, debug and optimised, double and single precision; built with FoBiS or fpm. One kernel source for the host, OpenMP, OpenACC and OpenMP offload through FUNDAL: the OpenACC and the OpenMP-offload builds pass on an NVIDIA A30 and an RTX 4070; the step's kernels can join your OpenACC queue, or stay on the host in a device build. <a href="https://szaghi.github.io/SELAH/guide/installation#where-it-runs">Where it runs</a> · <a href="https://szaghi.github.io/SELAH/verification/contracts/device">Device</a></sub></td>
</tr>
</table>
</div>

<table>
<tr>
<td width="33%"><a href="https://szaghi.github.io/SELAH/verification/accuracy/stepper-orders"><picture><source media="(prefers-color-scheme: dark)" srcset="docs/public/verification/stepper-orders-dark.png"><img src="docs/public/verification/stepper-orders.png" alt="Observed orders of every scheme in every storage form through the stepper"></picture></a><br><sub><b>Orders through the stepper</b>: every scheme, every storage form</sub></td>
<td width="33%"><a href="https://szaghi.github.io/SELAH/verification/accuracy/stability"><picture><source media="(prefers-color-scheme: dark)" srcset="docs/public/verification/stability-dark.png"><img src="docs/public/verification/stability.png" alt="The stability regions of the Runge–Kutta schemes, from the library's own tableaux"></picture></a><br><sub><b>Stability regions</b>: drawn from the library's own tableaux</sub></td>
<td width="33%"><a href="https://szaghi.github.io/SELAH/tutorial/13-particles"><picture><source media="(prefers-color-scheme: dark)" srcset="docs/public/tutorial/t13-particles-dark.png"><img src="docs/public/tutorial/t13-particles.png" alt="Gauss residual per step: the direct deposit against the stage currents"></picture></a><br><sub><b>Stage currents</b>: Gauss's law kept to round-off</sub></td>
</tr>
</table>

**[Full documentation](https://szaghi.github.io/SELAH/)**: [guide](https://szaghi.github.io/SELAH/guide/) · [tutorial](https://szaghi.github.io/SELAH/tutorial/) · [cookbook](https://szaghi.github.io/SELAH/cookbook/) · [reference](https://szaghi.github.io/SELAH/reference/) · [verification](https://szaghi.github.io/SELAH/verification/) · [gallery](https://szaghi.github.io/SELAH/guide/gallery) · [API reference](https://szaghi.github.io/SELAH/api/)

</div>

---

## Quick start

```bash
git clone https://github.com/szaghi/SELAH && cd SELAH
fobis fetch                                                   # PENF, FUNDAL (and GIDEON, for the tests)
fobis build --mode static-gnu                                 # lib/gnu/static/libselah.a
fobis build --mode tests-gnu && bash scripts/run_tests.sh     # the verification programs
```

or install the latest release (the library, its modules and a pkg-config file, into `~/.local`) with one line:

```bash
curl -fsSL https://github.com/szaghi/SELAH/releases/latest/download/install.sh | bash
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
type(stepper)          :: st
type(box)              :: bx
real(R_P), allocatable :: q(:,:,:,:,:)                  ! the solution: your array, ghost cells included
real(R_P), pointer     :: u(:,:,:,:,:), r(:,:,:,:,:)

allocate(q(1:1, 0:NI+1, 0:2, 0:2, 1:NB))                ! (v,i,j,k,b): 1 component, NI x 1 x 1 cells, 1 ghost
bx = box_interior(LAYOUT_V_FIRST, 1_I4P, NI, 1_I4P, 1_I4P, 1_I4P, NB)
call st%initialize(SCHEME_SSP_54, FORM_BUTCHER, lb=lbound(q), ub=ubound(q))
call st%begin_step(bx, q)
do k=1, st%stages()
   call st%begin_stage(k, bx, dt, q)                    ! the stepper builds the state of stage k
   u => st%stage_state()                                ! Butcher form: its own register
   r => st%rhs_register()                               ! where the residual of stage k goes
   call fill_ghosts(u)                                  ! yours: ghost cells of the stage state
   call residual(u, r, dx)                              ! yours: r = -du/dx
   call st%end_stage(k, bx, dt, q)
enddo
call st%finish_step(bx, dt, q)                          ! q^{n+1}
```

The [quick start](https://szaghi.github.io/SELAH/guide/quickstart) has the whole program and its output; the
[tutorial](https://szaghi.github.io/SELAH/tutorial/) goes from a step written by hand to a production loop on the GPU,
the [cookbook](https://szaghi.github.io/SELAH/cookbook/) has short recipes for specific tasks, and the
[reference](https://szaghi.github.io/SELAH/reference/) lists every type, procedure and constant, by feature.

## Time integrators

Nine families, every scheme by the name `stepper%initialize` takes (its `SCHEME_*` constant, where it has one).
[Schemes](https://szaghi.github.io/SELAH/reference/schemes) has the coefficients, their sources and the stability bounds;
[Pick a scheme](https://szaghi.github.io/SELAH/#pick-a-scheme) filters them by what your problem needs.

- **[Explicit Runge–Kutta](https://szaghi.github.io/SELAH/reference/schemes#runge–kutta-schemes)**: one step from the current state, through its
  stages; the Butcher form for every scheme, a low-storage form where one exists.
  - *Strong-stability preserving*: `euler`, `ssp-22`, `ssp-33`, `ssp-53`, `ssp-63`, `ssp-54`, `ssp-104` (two registers
    in Ketcheson's form), Ketcheson's families `ssprk-32`, `ssprk-42`, `ssprk-52`, `ssprk-62`, `ssprk-72`, `ssprk-82`,
    `ssprk-92`, `ssprk-102`, `ssprk-112`, `ssprk-122`, `ssprk-132`, `ssprk-142`, `ssprk-152`, `ssprk-162` and
    `ssprk-93`, `ssprk-163` (two registers whatever the stages), `ssp-43` with an embedded estimate, and the [linear-SSP
    family](https://szaghi.github.io/SELAH/reference/schemes#the-linear-ssp-family) `lssp-<s>`, `lssp-<s>-1` (their
    order holds on linear problems only): the stage is a convex combination of forward-Euler steps.
  - *Low storage*: `lsrk-33`, `lsrk-54`, `lsrk-64`, `lsrk-74`, `lsrk-124`, `lsrk-134`, `lsrk-144`, two registers
    whatever the stage count (Williamson 2N); the longer ones trade stages for a wider stability region. The pairs of
    Kennedy, Carpenter and Lewis, `kcl-32-2r`, `kcl-43-2r`, `kcl-54-2r` and `kcl-43-3r`, `kcl-54-3r`, adapt their
    step in four or five registers. Ketcheson's minimum-storage schemes, `ketcheson-43-3s`, `pkd-53-3s`, `pkd-94-3s`, `pkd-105-3s`
    and the pairs `rdpk-32-3s`, `rdpk-43-3s`, `rdpk-54-3s`, take three registers, four with an estimate.
  - *Classical, fixed step*: `rk4`, `runge-2`, `ralston-2`, `heun-2`, `heun-3`, `kutta-3`, `ralston-4`, `shanks-4`,
    `butcher-6`, `jiang-shu-4`, and Wang & Spiteri's `wang-spiteri-21`, `wang-spiteri-32`, `wang-spiteri-33`, `wang-spiteri-53` (built for WENO's
    linear stability).
  - *High order, fixed step*: `shanks-7`, `shanks-7b`, `shanks-8`, `cooper-verner-8`, `tmy-7s`, `stepanov-10`,
    `zhang-10`, from the original papers, their order conditions checked in extended precision.
  - *Embedded pairs, for an adaptive step*: `heun-euler-21`, `bs-32`, `fehlberg-34`, `merson-43`, `zonneveld-43`,
    `fehlberg-45`, `cash-karp-54`, `dopri-54`, `higham-hall-54`, `higham-hall-54s` (stable step-size control),
    `tsitouras-54`, `stepanov-54`, `pp-54a`, `pp-54b`, `calvo-65`, `dopri-65`, `tsit-pap-64`, `verner-65a`,
    `verner-65r`, `tsit-pap-75`, `verner-76e`, `verner-76r`, `sharp-smart-76`, `fehlberg-78`, `verner-78a`,
    `tsit-pap-86`, `dopri-87`, `verner-87e`, `verner-87r`, `enright-ver-87`, `fehlberg-89`, `verner-89`,
    `tsitouras-98`, `verner-98e`, `verner-98r`, `sharp-98`, `feagin-108`; `dopri-853` and `bs-54` carry a second
    error estimate.
  - *Downwind-biased SSP* (Ruuth & Spiteri): `ssp-downwind-75`, `ssp-downwind-85`, `ssp-downwind-95`, the
    stages of negative weight on your downwind residual.
  - *Extrapolation and deferred correction, as tableaux*: `euler-ex-3`, `euler-ex-4`, `euler-ex-5`, `euler-ex-6`,
    `midpoint-ex-4`, `midpoint-ex-6`, `midpoint-ex-8` (pairs, the estimate the lower chains' extrapolant), `idc-3`,
    `idc-4`.
- **[Splitting](https://szaghi.github.io/SELAH/reference/schemes#splitting-schemes)**: for an operator that splits in two parts, each sub-flow in
  turn.
  - *Palindromic compositions, through the stepper*: `strang`, `yoshida-4`, `blanes-moan-s6`, `blanes-moan-s10`.
  - *Additive splitting with a flow of your own*: `lie` and the four above ([Composition](https://szaghi.github.io/SELAH/reference/composition)).
- **[Leapfrog](https://szaghi.github.io/SELAH/reference/schemes#leapfrog)**: one residual per step on three time levels.
  - `leapfrog`, and `leapfrog-raw` with the Robert–Asselin–Williams filter that damps its computational mode.
- **[Explicit multistep](https://szaghi.github.io/SELAH/reference/schemes#linear-multistep-schemes)**: one residual per step, the earlier ones kept
  as history.
  - *Adams–Bashforth*: `ab-<k>`, from one step up to `AB_MAX_STEPS`.
  - *SSP linear multistep*: `lmm-ssp-32`, `lmm-ssp-43`, `lmm-ssp-53`, and the variable-step `lmm-ssp-vss-22`,
    `lmm-ssp-vss-32`, `lmm-ssp-vss-33`, `lmm-ssp-vss-43`, `lmm-ssp-vss-53`.
  - *SSP multistep-multistage*: `msrk-ssp-223`, `msrk-ssp-323`, `msrk-ssp-458`, a few stages on a few steps.
- **[Implicit multistep](https://szaghi.github.io/SELAH/reference/schemes#the-implicit-multistep-schemes)**: fixed-point stages, or a solver of
  your own through `stage_gamma` ([Stiff terms](https://szaghi.github.io/SELAH/cookbook/stiff)).
  - *Adams–Moulton*: `am-<k>` (`am-0` backward Euler, `am-1` the trapezoid rule); *Adams–Bashforth–Moulton*
    predictor-correctors `abm-<k>`.
  - *Backward differentiation*: `bdf-<k>`, for stiff problems.
  - *[IMEX multistep](https://szaghi.github.io/SELAH/reference/schemes#imex-multistep)* (Ascher, Ruuth & Wetton): `sbdf-1`, `sbdf-2`, `sbdf-3`, `sbdf-4`,
    `cnab`, `mcnab`, `cnlf`, a stiff term implicit and the rest explicit, on the levels of the history.
  - *[Nordsieck form](https://szaghi.github.io/SELAH/reference/schemes#the-nordsieck-form)*: `nordsieck_stepper` runs the Adams methods and the
    BDF at a step and an order that change between steps.
- **[Diagonally implicit Runge–Kutta](https://szaghi.github.io/SELAH/reference/schemes#diagonally-implicit-runge–kutta-schemes)**: each stage an
  implicit equation, solved by your solver or by fixed-point stages ([Stiff terms](https://szaghi.github.io/SELAH/cookbook/stiff#a-dirk-step)).
  - *L-stable, stiffly accurate*: `backward-euler`, `alexander-2`, `alexander-3`, `kc-sdirk-3`; `tr-bdf2` (the
    trapezoidal rule, then the two-step BDF, with an embedded estimate).
  - *With an embedded estimate*: `hw-sdirk-43`, `kc-sdirk-43`, `kc-esdirk-3`, `kc-esdirk-4`, `kc-esdirk-5`, `kc-esdirk-437`, `kc-esdirk-548`.
  - *Fifth order*: `kc-sdirk-5`.
  - *Weak stage order, no order reduction on stiff problems*: `wso-432`, `wso-433`, `wso-643`, `wso-744`, `wso-1254`, `wso-1255`.
  - *A-stable*: `gauss-1` (the implicit midpoint rule), `trapezoid` (Crank–Nicolson), `crouzeix-3`, `norsett-sdirk-34` (fourth order on three stages).
  - *SSP, implicit* (Ketcheson, Macdonald & Gottlieb): second order and A-stable, `sspirk-22`, `sspirk-32`, `sspirk-42`,
    `sspirk-52`, `sspirk-62`, `sspirk-72`, `sspirk-82`, `sspirk-92`, `sspirk-102`, `sspirk-112`, `sspirk-122`,
    `sspirk-132`, `sspirk-142`, `sspirk-152`, `sspirk-162`; third order, `sspirk-23`, `sspirk-33`, `sspirk-43`,
    `sspirk-53`, `sspirk-63`, `sspirk-73`, `sspirk-83`, `sspirk-93`, `sspirk-103`, `sspirk-113`, `sspirk-123`,
    `sspirk-133`, `sspirk-143`, `sspirk-153`, `sspirk-163` (not A-stable).
- **[Fully implicit Runge–Kutta](https://szaghi.github.io/SELAH/reference/schemes#fully-implicit-runge–kutta-schemes)**: the
  stages one coupled system, iterated in the stepper's iteration windows by your solver or by SELAH's per-cell solve
  of the transformed system, one real and one complex block per cell ([Stepper: fully implicit stages](https://szaghi.github.io/SELAH/reference/stepper#fully-implicit-stages)).
  - *Gauss*: `gauss-2`, `gauss-3`, `gauss-4`; *Radau IIA*: `radau-iia-2`, `radau-iia-3`, `radau-iia-4`; *Lobatto IIIC*:
    `lobatto-iiic-2`, `lobatto-iiic-3`, `lobatto-iiic-4` (the four-stage ones with your solver).
- **[IMEX pairs](https://szaghi.github.io/SELAH/reference/schemes#imex-schemes)**: a non-stiff term explicit and a stiff
  one implicit on the same stages, the stiff one solved by your solver or by fixed-point stages ([IMEX pairs](https://szaghi.github.io/SELAH/cookbook/imex)).
  - *Ascher, Ruuth and Spiteri*: `ars-111`, `ars-121`, `ars-122`, `ars-222`, `ars-232`, `ars-233`, `ars-343`, `ars-443`.
  - *Kennedy and Carpenter, with an embedded estimate*: `kc-ark-3`, `kc-ark-4`, `kc-ark-5`; their successors
    `kc-ark-437`, `kc-ark-548`.
  - *Pareschi and Russo, the explicit part SSP*: `pr-ssp2-222`, `pr-ssp2-322`, `pr-ssp2-332`, `pr-ssp3-332`, `pr-ssp3-433`.
  - *Cavaglieri and Bewley, built for the low-storage form*: `cb-2`, `cb-3a`, `cb-3b`, `cb-3c`, `cb-3d`, `cb-3e`, `cb-3f`,
    `cb-4`; `cn-rkw3`.
- **[Second-order systems](https://szaghi.github.io/SELAH/reference/schemes#the-nystrom-form)** $y'' = f(t, y)$ ([Second-order systems](https://szaghi.github.io/SELAH/cookbook/second-order)).
  - *Runge–Kutta–Nyström*: `rkn-4`, and the embedded pairs `rkn-64` and `rkn-1210`.
  - *Störmer and Cowell*: `stormer-<k>` (explicit; `stormer-1` is Verlet's) and `cowell-<k>` (implicit; `cowell-2` is Numerov's).
- **[Commutator-free Magnus](https://szaghi.github.io/SELAH/reference/schemes#commutator-free-magnus-schemes)** for $y' = A(t)\,y$, a product of
  exponentials ([Magnus schemes](https://szaghi.github.io/SELAH/cookbook/magnus)).
  - *Every exponential forward*: `cf4-2`, `cf4-3opt`, `cf4-4`, for any problem, dissipative ones included.
  - *Higher order, with an exponential that steps backwards*: `cf6-5`, `cf6-5b`, `cf6-5opt`, `cf8-11`, for reversible
    problems.

## The name

*Selah* is the mark that appears 71 times in the Psalms and 3 times in Habakkuk, usually read as a pause: the music
stops and the singer breathes. SELAH's stage boundaries are such pauses. The solver acts there (ghost exchange, AMR
seam fill, reflux) before the integrator goes on.

## Authors

**[Stefano Zaghi](https://github.com/szaghi)** · stefano.zaghi@gmail.com
> *Chief Yak Shaver & Serial Library Resurrector* — holds that the pause between two stages belongs to the solver, and wrote a whole library so the integrator would agree

**[Claude](https://claude.ai)** (Anthropic)
> *Omniscient Code Oracle & Tireless Rubber Duck* — AI pair programmer; checks the order conditions in quadruple precision so humans don't have to, and has an opinion on every comma

## License

SELAH is available under your choice of license:

| License | SPDX | File |
|---|---|---|
| GNU General Public License v3 | `GPL-3.0-or-later` | [LICENSE.gpl3.md](LICENSE.gpl3.md) |
| BSD 2-Clause | `BSD-2-Clause` | [LICENSE.bsd-2.md](LICENSE.bsd-2.md) |
| BSD 3-Clause | `BSD-3-Clause` | [LICENSE.bsd-3.md](LICENSE.bsd-3.md) |
| MIT | `MIT` | [LICENSE.mit.md](LICENSE.mit.md) |

© [Stefano Zaghi](https://github.com/szaghi)
