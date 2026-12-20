---
title: Executive Ledger
---

# Verification & Validation — Executive Ledger

<SelahLadder />

SELAH organizes its verification and validation evidence into **four orthogonal pillars**:

1. **Executive Ledger & Methodology** ([Executive Ledger](./), [Methodology & GCI](./methodology), [Test programs](./unit-tests)) — dual-regime Code-Verification ($\hat{p} \pm \sigma_p$, $R_{\text{asym}}$, $U_{\text{floor}}$) and 4-grid non-tautological Roache Solution-Verification ($\mathrm{GCI}_{21}$, $F_s = 1.25$) reporting standards;
2. **AMOS External Oracles** ([Overview](./amos/), [AM1](./amos/pde-stages), [AM2](./amos/pic-pushers)) — 3-D multi-block Maxwell–Whistler, 9-component GLM-MHD, 3-D viscous Burgers $\mathrm{GCI}_{21}$, and cold-plasma PIC pushers verified against [AMOS](https://github.com/szaghi/AMOS) with [GIDEON](https://github.com/szaghi/GIDEON) spatial operators;
3. **Internal Suite** ([Accuracy](./accuracy/) `A1`–`A14`, [Properties](./properties/) `P1`–`P8`) — rooted-tree order conditions in quadruple precision, stability regions, SSP/TVD bounds, conservation telescoping, order reduction, and controller stability;
4. **Contracts & Regression** ([Contracts](./contracts/) `C1`–`C9`, [Regression](./regression)) — ADAM bitwise equivalence, storage-form parity, stage contracts, 30528-value golden file, GPU device parity, and 223-mutant sensitivity.

Each verification case is a Fortran program in `src/tests/` that runs the library and asserts the result against
something that shares no code with it:
- an external 3-D analytical or manufactured oracle ([AMOS](https://github.com/szaghi/AMOS));
- an exact solution;
- a closed form;
- a theorem;
- a published coefficient;
- a golden file;
- ADAM's own code, copied byte for byte.

The same programs are the test suite. `bash scripts/run_tests.sh` runs all of them, with gfortran, nvfortran and ifx,
in double and single precision, and on an NVIDIA A30. With `SELAH_VV_DIR` set, the same programs also write the data
these pages are drawn from (`scripts/run_vv.sh`). The figures and tables are SELAH's real results, regenerated after
any change.

Every case page has the same sections: case and scope, setup, the program and how to run it, results, findings. A
card's tag says what kind of check it is:

- **physics**: an order of accuracy, a stability region, a strong-stability or conservation property, against a
  closed form or a theorem;
- **contract**: a bitwise identity, an equivalence (with ADAM, between storage forms), the stage contract, a pinned
  regression value, host–device agreement, or the suite's own power to detect defects.

<div class="selah-casts">
<figure class="selah-cast" style="--ar: 2">
<video class="light-only" autoplay loop muted playsinline poster="/verification/casts/ssp-tvd-light.png" aria-label="SSP(5,4) advecting a square wave at the SSP limit and above it"><source src="/verification/casts/ssp-tvd-light.webm" type="video/webm"><source src="/verification/casts/ssp-tvd-light.mp4" type="video/mp4"></video>
<video class="dark-only" autoplay loop muted playsinline poster="/verification/casts/ssp-tvd-dark.png" aria-label="SSP(5,4) advecting a square wave at the SSP limit and above it"><source src="/verification/casts/ssp-tvd-dark.webm" type="video/webm"><source src="/verification/casts/ssp-tvd-dark.mp4" type="video/mp4"></video>
<figcaption>SSP(5,4) with first-order upwind at ν = C: the total variation never grows. Above its threshold it does. <a href="./properties/ssp-tvd">Case P1</a>.</figcaption>
</figure>
<figure class="selah-cast" style="--ar: 2">
<video class="light-only" autoplay loop muted playsinline poster="/verification/casts/splitting-phase-light.png" aria-label="Phase portrait of the oscillator: Strang splitting against rk4"><source src="/verification/casts/splitting-phase-light.webm" type="video/webm"><source src="/verification/casts/splitting-phase-light.mp4" type="video/mp4"></video>
<video class="dark-only" autoplay loop muted playsinline poster="/verification/casts/splitting-phase-dark.png" aria-label="Phase portrait of the oscillator: Strang splitting against rk4"><source src="/verification/casts/splitting-phase-dark.webm" type="video/webm"><source src="/verification/casts/splitting-phase-dark.mp4" type="video/mp4"></video>
<figcaption>The oscillator at Δt = 0.6. The Strang splitting stays on a closed curve; rk4 spirals inwards. <a href="./properties/splitting-energy">Case P3</a>.</figcaption>
</figure>
</div>

## What a user of SELAH should know

The findings that change how SELAH should be used, each documented on its page:

- **The SSP coefficient is a sufficient bound.** Every SSP scheme keeps a forward-Euler TVD operator TVD up to
  $\nu = C\,\nu_{FE}$ ([P1](./properties/ssp-tvd)). On the linear upwind operator the actual threshold is higher
  (ssp-54: 1.25 C), but only $C$ is guaranteed for every TVD operator.
- **SSP(10,4) is the most economical SSP scheme of the catalogue.** Its effective coefficient $C/s$ is 0.6, against
  0.30 for ssp-54, and it runs in two registers ([P2](./properties/ssp-coefficients)).
- **`stage_weight(k)` is the only correct weight for a flux register.** Uniform weights violate conservation at the
  size of the time error for every scheme whose weights are not uniform ([P4](./properties/conservation)).
- **A splitting reaches its order only with exact sub-flows.** The stepper's sub-flow is forward Euler on one
  partition: exact when that partition's residual does not depend on itself (separable Hamiltonians), first order
  otherwise ([A4](./accuracy/splittings)).
- **A limiter inside an SSP step must use each stage's own forward-Euler step**, `stage_euler_fraction(k)` times
  $\Delta t$: less loses positivity, $\Delta t$ itself over-limits ssp-54 and ssp-104 ([P2](./properties/ssp-coefficients)).
- **Splitting a field step with your own flow: the cheap flow outside, Lie or Strang only** for irreversible flows;
  each operator integrates its own time ([A6](./accuracy/additive-splitting)).
- **A companion stepped with the field is the coupled Runge–Kutta step, bitwise** ([C8](./contracts/companion)); the
  stage currents keep Gauss's law at every stage ([C9](./contracts/stage-currents)).
- **A stiff decay integrated exactly (`decay=`) is stable at any step and second order**, whatever the explicit
  Runge–Kutta scheme ([P5](./properties/decay)).
- **A DIRK's order falls on a stiff problem to its stage order**, unless its weak stage order holds it
  ([P7](./properties/order-reduction)); **an IMEX pair's step is set by its explicit term alone**, and in a stiff
  limit its implicit tableau decides whether the stiff mode is damped ([A12](./accuracy/imex)).
- **In single precision some schemes lose their exact stability properties at round-off.** rk4, for instance, keeps
  its imaginary-axis interval only to within about 1e-8 of $|R| = 1$ ([A5](./accuracy/stability),
  [C7](./contracts/precision)).

## AMOS External-Oracle Ledger

![Observed convergence orders and 4-grid Roache GCI coverage across SELAH x AMOS oracles](/verification/amos-vv-ledger.png)

*Observed log-log OLS orders $\hat{p} \pm \sigma_p$, 4-grid Roache $\mathrm{GCI}_{21}$ discretization bounds ($F_s = 1.25$), and exact Whistler error coverage across the external-oracle `selah_vv_amos` suite.*

<!--@include: ./_tables/amos-executive-ledger.md-->

<div class="selah-gallery selah-catalog">

[![AM1 3-D PDE stages & GCI](/verification/amos-pde-stages.png)<strong>AM1 3-D PDE stages & GCI</strong><span>8-block 3-D oblique Maxwell–Whistler orders across 5 forms, 9-component GLM-MHD stage-time forcing up to p=5, 4-grid Roache GCI</span><em>physics</em>](./amos/pde-stages)

[![AM2 EM particle pushers](/verification/amos-pic-pushers.png)<strong>AM2 EM particle pushers</strong><span>Boris, relativistic Boris, Vay and Higuera–Cary on 3-D oblique Whistler orbits and gamma_0=12 relativistic ExB drift invariance</span><em>physics</em>](./amos/pic-pushers)

</div>

## Accuracy

<SelahIcon name="order-conditions" :size="40" label="accuracy" float />

Order conditions, observed orders on scalar problems, through the stepper and for the splittings, the linear
stability regions, the Magnus schemes, the diagonally implicit schemes and the IMEX pairs. [Group page](./accuracy/).

<div class="selah-gallery selah-catalog">

[![Order conditions](/verification/order-conditions.png)<strong>A1 Order conditions</strong><span>the eight conditions up to order 4, in quadruple precision, for every scheme</span><em>physics</em>](./accuracy/order-conditions)

[![Scalar orders](/verification/scalar-orders-2.png)<strong>A2 Orders on scalar ODEs</strong><span>every scheme on a linear and a nonlinear ODE, four halvings</span><em>physics</em>](./accuracy/scalar-orders)

[![Stepper orders](/verification/stepper-orders.png)<strong>A3 Orders through the stepper</strong><span>every explicit scheme in every storage form, on a multi-block advection with an exact semi-discrete solution</span><em>physics</em>](./accuracy/stepper-orders)

[![Splitting orders](/verification/splitting-orders.png)<strong>A4 Splittings</strong><span>the four compositions on the oscillator and the pendulum, both partition orders</span><em>physics</em>](./accuracy/splittings)

[![Stability](/verification/stability.png)<strong>A5 Linear stability</strong><span>the regions |R(z)| ≤ 1 from the library's tableaux, against closed forms</span><em>physics</em>](./accuracy/stability)

[![Additive splitting](/verification/additive-orders.png)<strong>A6 Additive splitting</strong><span>the field step and the caller's flow: orders with exact sub-flows, through the stepper, time-dependent, stiff</span><em>physics</em>](./accuracy/additive-splitting)

[![Particle sub-flows](/verification/particle-kepler.png)<strong>A7 Particle sub-flows</strong><span>KDK's discrete solution, Kepler orders and bounded energy, gas and sinks coupled</span><em>physics</em>](./accuracy/particle-flows)

[![Particle pushers](/verification/pushers.png)<strong>A8 Particle pushers</strong><span>Boris, relativistic Boris, Vay, Higuera–Cary against their defining equations and the literature's properties</span><em>physics</em>](./accuracy/pushers)

[![Leapfrog orders](/verification/leapfrog-orders.png)<strong>A9 Leapfrog</strong><span>the leapfrog and its RAW filters through the stepper: amplitude drift and phase orders, advection, amplification factors, the bound</span><em>physics</em>](./accuracy/leapfrog)

[![Magnus orders](/verification/magnus-orders.png)<strong>A10 Magnus schemes</strong><span>the commutator-free Magnus schemes on a turning rotation and a driven two-level system, against ADAM's CFM-4</span><em>physics</em>](./accuracy/magnus)

[![DIRK orders](/verification/dirk-orders.png)<strong>A11 DIRK schemes</strong><span>every diagonally implicit scheme's order, by Newton and by fixed-point stages; the embedded estimates</span><em>physics</em>](./accuracy/dirk)

[![IMEX orders](/verification/imex-orders.png)<strong>A12 IMEX pairs</strong><span>every pair's order on split problems, Kaps' and Van der Pol's stiff limits, advection–diffusion and a relaxation</span><em>physics</em>](./accuracy/imex)

[![RKC](/verification/rkc.png)<strong>A13 Runge–Kutta–Chebyshev</strong><span>orders 1 and 2 on the heat equation, the largest stable step against β(s) on the 3-D one, the cost against lsrk-144</span><em>physics</em>](./accuracy/rkc)

[![FIRK](/verification/firk.png)<strong>A14 Fully implicit Runge–Kutta</strong><span>Gauss, Radau IIA and Lobatto IIIC at their orders through the iteration window; Radau IIA on van der Pol and Robertson</span><em>physics</em>](./accuracy/firk)

</div>

## Properties

<SelahIcon name="ssp" :size="40" label="properties" float />

Strong stability, the SSP coefficients, long-time energy behaviour, conservation, the exact decay, the leapfrog's
filter and the order reduction of the DIRKs. [Group page](./properties/).

<div class="selah-gallery selah-catalog">

[![SSP TVD](/verification/ssp-tvd.png)<strong>P1 Strong stability (TVD)</strong><span>a CFL sweep of a TVD operator: no growth of the total variation up to C</span><em>physics</em>](./properties/ssp-tvd)

[<strong>P2 SSP coefficients</strong><span>computed from the Shu–Osher forms, against the published optimal values</span><em>physics</em>](./properties/ssp-coefficients)

[![Splitting energy](/verification/splitting-energy.png)<strong>P3 Splitting energy</strong><span>1000 periods of the oscillator: bounded energy error for splittings, drift for Runge–Kutta</span><em>physics</em>](./properties/splitting-energy)

[![Telescoping](/verification/telescoping.png)<strong>P4 Conservation</strong><span>the stage fluxes weighted by stage_weight telescope to the step's mass change</span><em>physics</em>](./properties/conservation)

[![Exact decay](/verification/decay.png)<strong>P5 Exact decay</strong><span>a stiff linear decay integrated exactly: frozen source exact at any step, the explicit step at zero rate, stable</span><em>physics</em>](./properties/decay)

[<strong>P6 Leapfrog filter</strong><span>the computational mode damped by the analytic factor, the three-level mean conserved, a linear sequence left alone</span><em>physics</em>](./properties/leapfrog)

[![Order reduction](/verification/order-reduction.png)<strong>P7 Order reduction</strong><span>the DIRKs on Prothero–Robinson at λ = −10⁴: each scheme's reduced order, the errors as computed in 100 digits</span><em>physics</em>](./properties/order-reduction)

[![Controller stability](/verification/controller-stability.png)<strong>P8 Controller stability</strong><span>every pair and controller at the stability boundary: the linearised map's spectral radius, the step settles where it is below 1</span><em>physics</em>](./properties/controller-stability)

</div>

## Contracts

<SelahIcon name="selah" :size="40" label="contracts" float />

Equivalences, the stage contract, pinned values, the device and the suite's own sensitivity. [Group page](./contracts/).

<div class="selah-gallery selah-catalog">

[<strong>C1 Equivalence with ADAM</strong><span>bitwise ADAM's FNL kernels and coefficients, on the host and on the A30</span><em>contract</em>](./contracts/adam-equivalence)

[![Forms](/verification/forms.png)<strong>C2 Storage forms</strong><span>the low-storage forms compute their Butcher form's solution to round-off</span><em>contract</em>](./contracts/forms)

[<strong>C3 Stage contract</strong><span>ghost cells, aliasing, stages on q, masks, caller registers, the error stops</span><em>contract</em>](./contracts/stage-contract)

[<strong>C4 Golden regression</strong><span>30528 values pinned in a file written once, compared on every compiler</span><em>contract</em>](./contracts/golden)

[<strong>C5 Device</strong><span>the kernels and the stepper on an NVIDIA A30, against the host and ADAM</span><em>contract</em>](./contracts/device)

[<strong>C6 Mutation testing</strong><span>223 deliberate defects: does the suite catch every one?</span><em>contract</em>](./contracts/mutation)

[<strong>C7 Precision</strong><span>what runs and what is asserted in single precision</span><em>contract</em>](./contracts/precision)

[![Companion states](/verification/companion-orders.png)<strong>C8 Companion states</strong><span>a companion and its field are the coupled step, bitwise; active extent, layouts, rebuild; particles pushed on it</span><em>contract</em>](./contracts/companion)

[![Stage currents](/verification/stage-currents.png)<strong>C9 Stage currents</strong><span>the weighted stage currents are the charge-conserving current of each stage: Gauss's law to round-off</span><em>contract</em>](./contracts/stage-currents)

</div>

## Running it

```bash
fobis fetch                                   # PENF, FUNDAL, GIDEON and AMOS
fobis build --mode tests-gnu && bash scripts/run_tests.sh
bash scripts/run_vv.sh                        # report mode: data, figures, tables, casts
python3 scripts/mutation_test.py              # C6: a rebuild and the suite per mutant, hours
```

The list of programs, with what each asserts, is on [Test programs](./unit-tests). What is pinned between releases,
and the rules for changing it, are on [Regression](./regression).
