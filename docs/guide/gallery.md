---
title: Gallery
aside: false
---

<!-- written by scripts/make_gallery.py from the pages and docs/public: do not edit; rerun the script -->

# Gallery

<p class="selah-lead">Every figure and animation these pages show, 50 figures and 2 animations, by category. Each card opens the page that explains it, at the section that shows it. Every figure follows the site's light and dark theme: the dark one is a silver-ink twin drawn by the same script, not an inverted copy.</p>

<ul class="selah-gallery-cats">
<li><a href="#amos-oracles">AMOS Oracles <span>3</span></a></li>
<li><a href="#accuracy">Accuracy <span>18</span></a></li>
<li><a href="#properties">Properties <span>9</span></a></li>
<li><a href="#contracts">Contracts <span>3</span></a></li>
<li><a href="#tutorial">Tutorial <span>8</span></a></li>
<li><a href="#cookbook">Cookbook <span>4</span></a></li>
<li><a href="#concepts">Concepts <span>4</span></a></li>
<li><a href="#performance">Performance <span>3</span></a></li>
</ul>

## Verification

The figures of the verification cases, by group: each drawn from the data its program writes (`scripts/run_vv.sh`), each card opening its case.

### AMOS Oracles

External-oracle 3-D PDE stage-time orders, 4-grid Roache GCI and cold-plasma particle-pusher verification against AMOS.

<div class="selah-gallery selah-gallery-wide">

[![Observed convergence orders and 4-grid Roache GCI coverage across SELAH x AMOS oracles](/verification/amos-vv-ledger.png)<strong>Methodology & GCI</strong><span>Observed convergence orders and 4-grid Roache GCI coverage across SELAH x AMOS oracles</span>](/verification/methodology#results)

[![Observed convergence orders on 3-D oblique Maxwell-Whistler and 3-D GLM-MHD non-autonomous stage-time forcing](/verification/amos-pde-stages.png)<strong>AM1 3-D PDE stages & GCI</strong><span>Observed convergence orders on 3-D oblique Maxwell-Whistler and 3-D GLM-MHD non-autonomous stage-time forcing</span>](/verification/amos/pde-stages#results)

[![Second-order 3-D oblique Whistler particle convergence and relativistic force-free ExB momentum drift](/verification/amos-pic-pushers.png)<strong>AM2 EM particle pushers</strong><span>Second-order 3-D oblique Whistler particle convergence and relativistic force-free ExB momentum drift</span>](/verification/amos/pic-pushers#results)

</div>

### Accuracy

Orders of accuracy, stability regions and amplification factors, each against its closed form.

<div class="selah-gallery selah-gallery-wide">

[![Order conditions](/verification/order-conditions.png)<strong>A1 Order conditions</strong><span>The largest residual of the conditions up to the declared order (coloured), and of the first conditions of the next order (grey).</span>](/verification/accuracy/order-conditions#results)

[![Scalar orders, nonlinear problem](/verification/scalar-orders-2.png)<strong>A2 Orders on scalar ODEs</strong><span>The error at $t = 1$ of every scheme on $y' = -y^2$.</span>](/verification/accuracy/scalar-orders#results)

[![Orders through the stepper](/verification/stepper-orders.png)<strong>A3 Orders through the stepper</strong><span>Error at $t = 0.25$ against the number of steps, Butcher form.</span>](/verification/accuracy/stepper-orders#results)

[![Splitting orders](/verification/splitting-orders.png)<strong>A4 Splittings</strong><span>The pendulum, partition 1 first.</span>](/verification/accuracy/splittings#results)

[![Stability regions](/verification/stability.png)<strong>A5 Linear stability</strong><span>The boundary $|R(z)| = 1$ of every scheme.</span>](/verification/accuracy/stability#results)

[![The stability regions of the DIRK schemes](/verification/stability-dirk.png)<strong>A5 Linear stability · The DIRK schemes</strong><span>The stability regions of the DIRK schemes</span>](/verification/accuracy/stability#the-dirk-schemes)

[![Internal amplification](/verification/internal-amplification.png)<strong>A5 Linear stability · Internal amplification</strong><span>The largest $|\theta_w|$ over the stability region, per scheme and form.</span>](/verification/accuracy/stability#internal-amplification)

[![Additive splitting orders](/verification/additive-orders.png)<strong>A6 Additive splitting</strong><span>Every composition with exact sub-flows; `lie` and `strang` with the stepper as the field step and with both terms time-dependent; and, on the stiff flow, the observed order of every halving against $k u_0 \Delta t$.</span>](/verification/accuracy/additive-splitting#results)

[![Kepler orders and energy](/verification/particle-kepler.png)<strong>A7 Particle sub-flows</strong><span>The Kepler orbit: each splitting's order after one orbit, and the largest energy error of each of 50 orbits, flat for every scheme.</span>](/verification/accuracy/particle-flows#results)

[![Pushers against their references](/verification/pushers.png)<strong>A8 Particle pushers</strong><span>Boris's turning angle against $2\arctan(\omega\Delta t/2)$, and the momentum error of the relativistic pushers over 32 steps of the force-free and $E\times B$ cases (zeros drawn on the dotted floor).</span>](/verification/accuracy/pushers#results)

[![Leapfrog orders](/verification/leapfrog-orders.png)<strong>A9 Leapfrog</strong><span>Leapfrog orders</span>](/verification/accuracy/leapfrog#results)

[![Amplification factors](/verification/leapfrog-modes.png)<strong>A9 Leapfrog</strong><span>The roots of Williams's eq. (11) against $\omega\Delta t$: the physical mode is the root nearer 1.</span>](/verification/accuracy/leapfrog#results)

[![The largest error of every Magnus scheme and of ADAM's CFM-4 against the steps, on both systems](/verification/magnus-orders.png)<strong>A10 Magnus schemes</strong><span>The largest error of every Magnus scheme and of ADAM's CFM-4 against the steps, on both systems</span>](/verification/accuracy/magnus#results)

[![The observed orders of the DIRK schemes](/verification/dirk-orders.png)<strong>A11 DIRK schemes</strong><span>The observed orders of the DIRK schemes</span>](/verification/accuracy/dirk#results)

[![The observed orders of the IMEX pairs](/verification/imex-orders.png)<strong>A12 IMEX pairs</strong><span>The observed orders of the IMEX pairs</span>](/verification/accuracy/imex#results)

[![The IMEX pairs on advection-diffusion and on a stiff relaxation](/verification/imex-pde.png)<strong>A12 IMEX pairs</strong><span>The IMEX pairs on advection-diffusion and on a stiff relaxation</span>](/verification/accuracy/imex#results)

[![The RKC schemes: orders on the heat equation and the largest stable step](/verification/rkc.png)<strong>A13 Runge–Kutta–Chebyshev</strong><span>The RKC schemes: orders on the heat equation and the largest stable step</span>](/verification/accuracy/rkc#results)

[![The fully implicit schemes: orders, and van der Pol's two variables](/verification/firk.png)<strong>A14 Fully implicit Runge–Kutta</strong><span>The fully implicit schemes: orders, and van der Pol's two variables</span>](/verification/accuracy/firk#results)

</div>

### Properties

Strong stability, energy, conservation and exact decay: what a scheme keeps over many steps.

<div class="selah-gallery selah-gallery-wide">

[![TVD sweep](/verification/ssp-tvd.png)<strong>P1 Strong stability (TVD)</strong><span>The largest one-step growth of the total variation over 60 steps, against the CFL.</span>](/verification/properties/ssp-tvd#results)

<figure class="selah-cast">
<video class="light-only" controls loop muted playsinline preload="none" poster="/verification/casts/ssp-tvd-light.png" aria-label="SSP(5,4) at the SSP limit and above its threshold"><source src="/verification/casts/ssp-tvd-light.webm" type="video/webm"><source src="/verification/casts/ssp-tvd-light.mp4" type="video/mp4"></video>
<video class="dark-only" controls loop muted playsinline preload="none" poster="/verification/casts/ssp-tvd-dark.png" aria-label="SSP(5,4) at the SSP limit and above its threshold"><source src="/verification/casts/ssp-tvd-dark.webm" type="video/webm"><source src="/verification/casts/ssp-tvd-dark.mp4" type="video/mp4"></video>
<figcaption><a href="../verification/properties/ssp-tvd#results"><strong>P1 Strong stability (TVD)</strong><span>SSP(5,4) at the SSP limit and above its threshold</span></a></figcaption>
</figure>

[![TV per step with downwinding](/verification/downwind-tv.png)<strong>P1 Strong stability (TVD) · With a downwind residual</strong><span>Each step's change of the total variation, relative to $TV_0$ (log steps, symmetric log values).</span>](/verification/properties/ssp-tvd#with-a-downwind-residual)

[![Energy error](/verification/splitting-energy.png)<strong>P3 Splitting energy</strong><span>The largest energy error in each of 400 windows of the run (every step counted).</span>](/verification/properties/splitting-energy#results)

<figure class="selah-cast">
<video class="light-only" controls loop muted playsinline preload="none" poster="/verification/casts/splitting-phase-light.png" aria-label="Phase portrait, Strang against rk4"><source src="/verification/casts/splitting-phase-light.webm" type="video/webm"><source src="/verification/casts/splitting-phase-light.mp4" type="video/mp4"></video>
<video class="dark-only" controls loop muted playsinline preload="none" poster="/verification/casts/splitting-phase-dark.png" aria-label="Phase portrait, Strang against rk4"><source src="/verification/casts/splitting-phase-dark.webm" type="video/webm"><source src="/verification/casts/splitting-phase-dark.mp4" type="video/mp4"></video>
<figcaption><a href="../verification/properties/splitting-energy#results"><strong>P3 Splitting energy</strong><span>Phase portrait, Strang against rk4</span></a></figcaption>
</figure>

[![Telescoping](/verification/telescoping.png)<strong>P4 Conservation</strong><span>The conservation defect with `stage_weight` (coloured) and with uniform weights (grey), largest over 4 steps.</span>](/verification/properties/conservation#results)

[![Exact decay: stability and order](/verification/decay.png)<strong>P5 Exact decay</strong><span>The coupled pair at $\lambda\Delta t = 50$, with `decay=` and with $-\lambda\psi$ in the residual, every scheme with $c_i \ge 0$; and its order at $\lambda = 2$.</span>](/verification/properties/decay#results)

[![Order reduction of the DIRK schemes on the Prothero–Robinson problem](/verification/order-reduction.png)<strong>P7 Order reduction</strong><span>Order reduction of the DIRK schemes on the Prothero–Robinson problem</span>](/verification/properties/order-reduction#results)

[![Controller stability](/verification/controller-stability.png)<strong>P8 Controller stability</strong><span>The spectral radius of the linearised controller–solution map at the real-axis stability boundary, per pair and controller: below 1 (blue) the step settles at the boundary, above 1 (red) it oscillates.</span>](/verification/properties/controller-stability#results)

</div>

### Contracts

Identities the library promises: storage forms, companion states, stage currents.

<div class="selah-gallery selah-gallery-wide">

[![Forms](/verification/forms.png)<strong>C2 Storage forms</strong><span>The relative difference between each low-storage form and the Butcher form of the same scheme, step by step.</span>](/verification/contracts/forms#results)

[![Companion against one state](/verification/companion-orders.png)<strong>C8 Companion states</strong><span>The coupled system's error, field and companion (lines) and the same steps as one state (markers): the two coincide at every step count, in every scheme and form.</span>](/verification/contracts/companion#results)

[![Gauss residual per stage](/verification/stage-currents.png)<strong>C9 Stage currents</strong><span>The Gauss residual in every stage state and after every step: with the stage currents, and with the direct deposit of each stage state's own current $\cos x\,v$ (report mode only, not a check).</span>](/verification/contracts/stage-currents#results)

</div>

## Tutorial

The chapters' figures: what the chapter's own program printed, or the verification case it builds on.

<div class="selah-gallery selah-gallery-wide">

[![Every scheme of the catalogue on y' = -y: error at t = 1 against the number of steps](/verification/scalar-orders-1.png)<strong>1. A step by hand</strong><span>Every scheme of the catalogue on y' = -y: error at t = 1 against the number of steps</span>](/tutorial/01-by-hand#running-it)

[![The stability regions of the classical fixed-step Runge–Kutta schemes, from their own polynomials](/verification/stability-rk-classical.png)<strong>2. The catalogue · The Runge–Kutta schemes</strong><span>The stability regions of the classical fixed-step Runge–Kutta schemes, from their own polynomials</span>](/tutorial/02-catalogue#the-runge–kutta-schemes)

[![The stability regions of the low-storage Runge–Kutta schemes, from their own polynomials](/verification/stability-rk-low.png)<strong>5. Low-storage forms · Which form, then?</strong><span>The stability regions of the low-storage Runge–Kutta schemes, from their own polynomials</span>](/tutorial/05-low-storage#which-form-then)

[![The lowest density of each step's stage states, limiter at f_k dt and at f_k dt / 2, ssp-54 at a Courant number of 1](/tutorial/t11-limiters.png)<strong>11. Limiters</strong><span>The lowest density of each step's stage states, limiter at f_k dt and at f_k dt / 2, ssp-54 at a Courant number of 1</span>](/tutorial/11-limiters#running-it)

[![Error of lie and strang against the step: slopes 1 and 2](/tutorial/t12-additive.png)<strong>12. Additive splitting</strong><span>Error of lie and strang against the step: slopes 1 and 2</span>](/tutorial/12-additive#running-it)

[![Gauss residual per step: the direct deposit grows from 1e-3 to 3e-2, the stage currents stay below 1e-12](/tutorial/t13-particles.png)<strong>13. Particles</strong><span>Gauss residual per step: the direct deposit grows from 1e-3 to 3e-2, the stage currents stay below 1e-12</span>](/tutorial/13-particles#running-it)

[![Energy against time: with decay= it stays at 1 and falls as the pulse enters the layer; explicit, it blows up within 6 steps](/tutorial/t14-decay.png)<strong>14. An absorbing layer</strong><span>Energy against time: with decay= it stays at 1 and falls as the pulse enters the layer; explicit, it blows up within 6 steps</span>](/tutorial/14-decay#running-it)

[![The computational mode per step: constant without the filter, falling by 1 - nu per step with it](/tutorial/t15-leapfrog.png)<strong>15. The leapfrog</strong><span>The computational mode per step: constant without the filter, falling by 1 - nu per step with it</span>](/tutorial/15-leapfrog#running-it)

</div>

## Cookbook

The recipes' figures.

<div class="selah-gallery selah-gallery-wide">

[![The stability regions of the strong-stability-preserving Runge–Kutta schemes, from their own polynomials](/verification/stability-rk-ssp.png)<strong>Schemes · The largest strong-stability-preserving time step</strong><span>The stability regions of the strong-stability-preserving Runge–Kutta schemes, from their own polynomials</span>](/cookbook/schemes#the-largest-strong-stability-preserving-time-step)

[![The stability regions of the embedded Runge–Kutta pairs, by order, from their own polynomials](/verification/stability-rk-embedded.png)<strong>Schemes · The embedded pairs</strong><span>The stability regions of the embedded Runge–Kutta pairs, by order, from their own polynomials</span>](/cookbook/schemes#the-embedded-pairs)

[![The stability regions of the high-order fixed-step Runge–Kutta schemes, from their own polynomials](/verification/stability-rk-high.png)<strong>Schemes · The fixed-step schemes of issue #11</strong><span>The stability regions of the high-order fixed-step Runge–Kutta schemes, from their own polynomials</span>](/cookbook/schemes#the-fixed-step-schemes-of-issue-11)

[![The error against the force evaluations: the Nyström schemes and the first-order form, Kepler and the wave equation](/tutorial/cb-second-order.png)<strong>Second-order systems · The wave equation</strong><span>The error against the force evaluations: the Nyström schemes and the first-order form, Kepler and the wave equation</span>](/cookbook/second-order#the-wave-equation)

</div>

## Concepts

The box, the layouts and the registers: the rules a kernel and a stepper follow.

<div class="selah-gallery selah-gallery-wide">

[![The two layouts](/guide/conv-layouts.png)<strong>Concepts · The field</strong><span>The two layouts</span>](/guide/concepts#the-field)

[![The box](/guide/conv-box.png)<strong>Concepts · The box</strong><span>The box</span>](/guide/concepts#the-box)

[![Register maps](/guide/conv-registers.png)<strong>Concepts · Storage forms</strong><span>Register maps</span>](/guide/concepts#storage-forms)

[![An implicit stage with the caller's solver](/guide/conv-implicit.png)<strong>Stepper · Implicit Runge–Kutta stages</strong><span>An implicit stage with the caller's solver</span>](/reference/stepper#implicit-runge–kutta-stages)

</div>

## Performance

Measured on the GPU: kernel by kernel and whole steps against ADAM, and the dense Magnus action through #12.

<div class="selah-gallery selah-gallery-wide">

[![SELAH against ADAM, kernel by kernel](/guide/perf-kernels.png)<strong>Performance</strong><span>SELAH against ADAM, kernel by kernel</span>](/reference/performance#results)

[![Whole steps on the A30](/guide/perf-steps.png)<strong>Performance · Whole steps through the stepper</strong><span>Time per step and field accesses per step, job 1368116 (pass 2).</span>](/reference/performance#whole-steps-through-the-stepper)

[![The dense Magnus action through the steps of #12, on the A30](/guide/perf-magnus.png)<strong>Performance · Magnus integrators</strong><span>The dense Magnus action through the steps of #12, on the A30</span>](/reference/performance#magnus-integrators)

</div>
