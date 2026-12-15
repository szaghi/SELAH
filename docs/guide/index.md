---
title: About
icon: selah
---

<script setup>
import { withBase } from 'vitepress'
</script>

<div class="selah-about-hero">
  <img class="selah-about-mark light-only" :src="withBase('/logo.svg')" alt="" /><img class="selah-about-mark dark-only" :src="withBase('/logo-dark.svg')" alt="" />
  <div class="selah-about-name">SELAH</div>
  <p class="selah-about-tagline">Time integrators as stage-wise operators for block-structured field solvers, on CPUs
  and GPUs, in modern Fortran. Every claim verified.</p>
</div>

# About SELAH

SELAH (**S**tage-wise **E**volution **L**ibrary for **A**ccelerators and **H**PC) advances the fields of a
block-structured solver in time: explicit Runge–Kutta schemes, their low-storage forms, diagonally implicit
Runge–Kutta schemes, IMEX pairs, splittings, the leapfrog, linear multistep schemes, explicit and implicit, schemes for
second-order systems and commutator-free Magnus schemes.
A scheme comes in three layers you can use alone or together: its coefficients (L0), the kernels that do the stage
arithmetic over your arrays (L1), and a stepper (L2) that your solver drives one stage at a time, filling its ghost
cells and evaluating its residual between the calls. The same kernel source runs on the host and, through OpenACC, on
a GPU.

## Uses

<p class="selah-lead">SELAH is the time integrator of these codes:</p>

<div class="selah-uses">
  <div class="selah-use">
    <img class="light-only" :src="withBase('/icons/stepper.svg')" alt="" /><img class="dark-only" :src="withBase('/icons/stepper-dark.svg')" alt="" />
    <h3>ADAM</h3>
    <p>FLUME, PRISM and RIPPLE step their fields with SELAH's stepper, on the CPU and on the GPU; PRISM's particles
    and PML fields advance as companions of the field, FLUME's sinks by SELAH's Strang splitting.</p>
    <a href="https://github.com/szaghi/adam">szaghi/adam →</a>
  </div>
  <div class="selah-use">
    <img class="light-only" :src="withBase('/icons/ssp.svg')" alt="" /><img class="dark-only" :src="withBase('/icons/ssp-dark.svg')" alt="" />
    <h3>SETH</h3>
    <p>The WENO and TENO reconstructions: their verification programs and tutorial examples (Burgers, Euler, on the
    GPU) advance in time with SSP(3,3) in SELAH's two-register form.</p>
    <a href="https://github.com/szaghi/SETH">szaghi/SETH →</a>
  </div>
  <div class="selah-use">
    <img class="light-only" :src="withBase('/icons/tableaux.svg')" alt="" /><img class="dark-only" :src="withBase('/icons/tableaux-dark.svg')" alt="" />
    <h3>GIDEON</h3>
    <p>The finite-difference and finite-volume stencil operators: the advection verification steps with rk4, the
    dissipation recipe of the cookbook with SSP(3,3).</p>
    <a href="https://github.com/szaghi/GIDEON">szaghi/GIDEON →</a>
  </div>
</div>

SETH and GIDEON use SELAH in their tests and examples only; their libraries do not depend on it.

## What it has

- **115 explicit Runge–Kutta schemes**: euler, SSP(2,2), SSP(3,3), SSP(5,4), SSP(10,4), rk4, LSRK(3,3), LSRK(5,4),
  LSRK(6,4), LSRK(7,4), LSRK(12,4), LSRK(13,4), LSRK(14,4) with optimised stability regions, and the embedded pairs
  Heun–Euler 2(1), Cash–Karp 5(4), Dormand–Prince 5(4), Calvo 6(5) and Feagin 10(8) (these ten ported from FOODIE);
  from their papers (issue #11), the classical fixed-step schemes of Runge, Heun, Kutta, Ralston, Shanks and Butcher,
  Ruuth's SSP(5,3), Jiang and Shu's fourth-order scheme, Kraaijevanger's SSP(4,3) with the embedded estimate of Conde,
  Fekete and Shadid in three registers, fixed-step schemes of orders 7 to 10, embedded pairs from 3(2) to 9(8), and
  two pairs with two error estimates; from issue #14, Heun's third- and Ralston's second-order schemes, Wang and
  Spiteri's, Ketcheson's SSP families in two registers whatever the stages, Ruuth's SSP(6,3), the low-storage pairs of
  Kennedy, Carpenter and Lewis and the minimum-storage (3S*) schemes of Ketcheson, Parsani, Deconinck, Ranocha and
  Dalcin, and the Runge–Kutta–Chebyshev families for moderately stiff terms; Ruuth and Spiteri's downwind-biased
  SSP(7,5), SSP(8,5) and SSP(9,5), SSP of order 5 with a downwind residual (issue #16); Euler and midpoint
  extrapolation and integral deferred correction as tableaux, the extrapolations with the estimate of their lower
  chains (issue #18). Every tableau carries its
  analysis: SSP coefficient, internal amplification, error constants, linear order, controller stability. Each is in the coefficient form its source publishes, the other forms
  derived from it
  ([Schemes](/reference/schemes#runge–kutta-schemes)).
- **Fifty-three diagonally implicit Runge–Kutta schemes**: backward Euler, the implicit midpoint and the trapezoidal
  rules; the SDIRKs of Alexander, Crouzeix, Hairer and Wanner, Kennedy and Carpenter, and Nørsett's fourth-order one;
  Kennedy and Carpenter's ESDIRKs of 2003 and 2019; TR-BDF2; the schemes of high weak stage order of Ketcheson,
  Seibold, Shirokoff, Zhou and Biswas; the implicit SSP families of Ketcheson, Macdonald and Gottlieb.
  You solve each implicit stage from the explicit part and `stage_gamma` the stepper gives, or let fixed-point
  stages, `newton_solver` or `newton_krylov` solve it
  ([Schemes: diagonally implicit](/reference/schemes#diagonally-implicit-runge–kutta-schemes)).
- **Twenty-seven IMEX pairs**, a stiff term implicit beside a non-stiff one explicit: Ascher, Ruuth and Spiteri's,
  Kennedy and Carpenter's additive schemes of 2003 and 2019, Pareschi and Russo's with an SSP explicit part, and
  Cavaglieri and Bewley's low-storage pairs ([Schemes: IMEX](/reference/schemes#imex-schemes)).
- **Four splittings**: Strang, Yoshida and Blanes–Moan S6 and S10, over partitions of the components
  ([Schemes: splittings](/reference/schemes#splitting-schemes)).
- **Two leapfrog schemes**: the leapfrog, with and without the Robert–Asselin–Williams filter
  ([Schemes: leapfrog](/reference/schemes#leapfrog)).
- **Linear multistep schemes**: Adams–Bashforth 1–16, the eight SSP linear multistep schemes (five of them for a
  varying step), three multistep-multistage SSP schemes, and the implicit Adams–Moulton 0–15, Adams–Bashforth–Moulton
  1–16 and BDF 1–6, run by fixed-point stages with your residual, or by your own Newton solve through
  `stage_gamma` ([Schemes: linear multistep schemes](/reference/schemes#linear-multistep-schemes)); the IMEX multistep
  schemes `sbdf-1` to `sbdf-4`, `cnab`, `mcnab` and `cnlf` ([Schemes: IMEX multistep](/reference/schemes#imex-multistep)).
  With them SELAH has every one of FOODIE's 86 schemes ([Porting from FOODIE](/cookbook/foodie)).
- **Second-order systems** $y'' = f(t, y)$: the Runge–Kutta–Nyström schemes `rkn-4`, `rkn-64` and `rkn-1210` in
  `nystrom_stepper`, and the Störmer (explicit; Verlet's) and Cowell (implicit; Numerov's) multistep schemes in
  `stormer_stepper` ([Schemes: the Nyström form](/reference/schemes#the-nystrom-form)).
- **Commutator-free Magnus schemes** for $y' = A(t)\,y$: `cf4-2`, `cf4-3opt`, `cf4-4`, `cf6-5`, `cf6-5b`, `cf6-5opt`
  and `cf8-11` in `magnus_stepper`, the exponentials' action dense per cell, by Krylov, or your own
  ([Schemes: Magnus](/reference/schemes#commutator-free-magnus-schemes)).
- **Fourteen storage forms**: Butcher, two-register, Williamson 2N, Ketcheson, splitting, leapfrog, linear-SSP,
  multistep, low-storage IMEX, Kennedy–Carpenter–Lewis 2R+ and 3R+, 3S*, Runge–Kutta–Chebyshev, and the fully implicit
  form (the coupled stages of Gauss, Radau IIA and Lobatto IIIC in $3s$ registers); the low-storage ones in 2 registers
  instead of s + 1 (a KCL pair in 4 or 5, a 3S* scheme in 3 or 4, an RKC scheme in 5 for any s, an IMEX pair in 4 or 6 instead of 2s + 2), the multistep one with its history kept in rings ([Stepper: forms](/reference/stepper#forms)).
- **Kernels over a box**: the stage operations on block-structured fields with ghost cells, in two layouts, masked or
  not, writing the cells of the box and nothing else ([Kernels: operations](/reference/kernels#operations)).
- **A stepper you drive**: `begin_stage`, `end_stage`, `finish_step` around your ghost fill and residual, with the
  stage weights a flux register needs and the step residual from the update ([Stepper: a step](/reference/stepper#a-step)).
- **Companion states**: particles or auxiliary fields advanced in the field's stages, and a stiff linear decay
  integrated exactly ([Stepper: companion states](/reference/stepper#companion-states)).
- **Masks and limiters**: the cells of a solid left untouched, the forward-Euler step of each stage for a positivity
  limiter ([Stepper: limiters](/reference/stepper#limiters-and-forward-euler-steps)).
- **Additive splitting**: a stepper's step composed with a flow of your own
  ([Composition](/reference/composition#additive-splitting-the-field-step-and-your-flow)).
- **Particles**: Boris, relativistic Boris, Vay and Higuera–Cary pushers, and charge-conserving stage currents
  ([Particles](/reference/particles#two-level-pushers)).
- **Double or single precision**, chosen at build time ([Precision](/reference/precision)).
- **CPU and GPU**: one kernel source for the host, OpenACC and OpenMP offload (nvfortran), measured against ADAM's
  kernels on an A30 ([Performance](/reference/performance#results)); the step's kernels on your OpenACC queue
  (`queue=`), or a stepper on the host in a device build (`on_device=.false.`)
  ([Stepper: on the caller's queue](/reference/stepper#on-the-caller-s-queue)).

Every public name, by what you want to do: the [feature map](/reference/).

## Why

SELAH is the kernel-level successor of [FOODIE](https://github.com/szaghi/FOODIE), whose operator-overloaded
integrands are elegant but cost too much where the cells are swept. It takes the opposite path:

- **the caller drives the stages:** the time loop, the residual and the ghost cells are yours; the library never
  calls back, and the [stage contract](./concepts#the-stage-contract) says what each buffer holds between
  `begin_stage` and `end_stage`, so an AMR orchestrator can fill seams and reflux inside a step;
- **one kernel source, host and device:** plain contiguous arrays, no polymorphism, procedure pointers or callbacks
  in or around a kernel; FUNDAL's macros make the same loop a host loop (OpenMP or not) or an OpenACC one;
- **a verified catalogue:** order conditions in quadruple precision, SSP coefficients computed rather than typed in,
  every low-storage form equal to its Butcher form to round-off, and a fixed summation order in every kernel, so the
  golden tests can be bitwise ([Verification](/verification/)).

*Selah* is the mark that appears 71 times in the Psalms and 3 times in Habakkuk, usually read as a pause: the music
stops and the singer breathes. SELAH's stage boundaries are such pauses: the solver acts there (ghost exchange, AMR
seam fill, reflux) before the integrator goes on.

## Why trust it

Every claim of these pages points to a program that checks it, and the [Verification](/verification/) pages say what
each program proves and where the evidence stops:

<SelahLadder />

## What it is not

SELAH is deliberately scoped to the time operator:

- **Not a spatial discretisation.** It computes no residual, flux or reconstruction, and never writes a ghost cell:
  the space part is yours (SETH and GIDEON are such space operators).
- **No MPI.** The library makes no MPI call: exchanging ghost cells between ranks is your solver's job, inside the
  stage window.
- **Not an ODE framework.** There is no integrand type to extend and no time loop to hand your problem to: a scheme
  is a constant you pass, a step is a sequence of calls you make.

## Not yet

What SELAH does not have today; none of it is planned yet, each would need a plan of its own:

- **Fully implicit Runge–Kutta** (Gauss, Radau IIA): one coupled system of all the stages, not the sequence of stage
  solves a diagonally implicit scheme makes.
- **Rosenbrock and W-methods**: they put the Jacobian inside the scheme, and the stage contract leaves it to you.
- **Multirate schemes and IMEX multistep schemes** (SBDF).
- **Companion states on implicit stages**: a companion (particles, auxiliary fields) of a stepper with an implicit
  Runge–Kutta scheme stops with an error at its initialisation.
- **A time loop of SELAH's own**: by design. The embedded pairs give each step's error (`step_error`) and a
  [step controller](/reference/step-control) proposes the decision and the next step; accepting, rejecting and
  repeating the step stays your loop ([An adaptive step](/cookbook/adaptive-step)).

## Where to start

| If you want to | Read |
|---|---|
| build it and run one step | [Installation](./installation), then the [Quick start](./quickstart) |
| know the field, the box, the stage contract and the storage forms | [Concepts](./concepts) |
| learn to use it, from a step by hand to a production run on a GPU | the [Tutorial](/tutorial/), in order |
| solve one task (a scheme, the storage, AMR, any rank) | the [Cookbook](/cookbook/) |
| move an ADAM-style integrator onto SELAH | [Porting from ADAM](/cookbook/porting) |
| look up a scheme, a kernel, a stepper procedure | the [Reference](/reference/), and the [API](/api/) |
| know how far to trust it | [Verification](/verification/): every claim measured, every case a program |
| find the paper a scheme comes from | [Sources](./sources) |

Use SELAH from its `main` branch, as the [installation](./installation) snippets do: every push to `main` builds and
runs the test suite on the host with gfortran, nvfortran and ifx (the device runs are by hand, on the A30). The
releases and what each one changed are in the [changelog](./changelog).

## Authors

- Stefano Zaghi: [@szaghi](https://github.com/szaghi)
- Claude (Anthropic): AI pair programmer

Giacomo contributed the per-variant kernel procedures that make the box kernels and the pusher run correctly on AMD
GPUs under AMD's flang (commit `9e7df77`). Contributions are welcome: see the [Contributing](./contributing) page.

## License

SELAH is available under your choice of the GNU GPL v3 (`GPL-3.0-or-later`), BSD 2-Clause (`BSD-2-Clause`), BSD
3-Clause (`BSD-3-Clause`) or MIT (`MIT`) license. Its dependencies PENF and FUNDAL (and GIDEON, for the tests) are
offered under the same four. The license texts, and the licenses of the documentation's media and fonts:
[License](./license).

© [Stefano Zaghi](https://github.com/szaghi)

## How to cite

If SELAH contributes to work you publish, cite the software. The repository's
[CITATION.cff](https://github.com/szaghi/SELAH/blob/main/CITATION.cff) holds the same data, and GitHub's "Cite this
repository" button reads it. There is no DOI yet: one comes with an archived release.

```text
@software{zaghi2026selah,
  author  = {Zaghi, Stefano},
  title   = {{SELAH}: Stage-wise Evolution Library for Accelerators and {HPC}},
  version = {0.7.1},
  year    = {2026},
  month   = {12},
  url     = {https://github.com/szaghi/SELAH},
  license = {GPL-3.0-or-later OR BSD-2-Clause OR BSD-3-Clause OR MIT},
}
```
