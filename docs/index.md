---
layout: home

hero:
  name: SELAH
  text: time integrators as stage-wise operators, the pause between stages left to your solver, on every CPU and GPU
  tagline: "Stage-wise Evolution Library for Accelerators and HPC: Time-evolution operators for block-structured field solvers, in modern Fortran: verified scheme tableaux, bandwidth-bound kernels over the caller's arrays, and a stepper the caller drives one stage at a time, with no dynamic dispatch where the cells are swept."
  image:
    light: /logo.svg
    dark: /logo-dark.svg
    alt: SELAH (Stage-wise Evolution Library for Accelerators and HPC), one drop falling on still water and four rings spreading from it
  actions:
    - theme: brand
      text: Quick start
      link: /guide/quickstart
    - theme: alt
      text: Tutorial
      link: /tutorial/
    - theme: alt
      text: Cookbook
      link: /cookbook/
    - theme: alt
      text: Reference
      link: /reference/
    - theme: alt
      text: API
      link: /api/
    - theme: alt
      text: Verification
      link: /verification/
    - theme: alt
      text: View on GitHub
      link: https://github.com/szaghi/SELAH

features:
  - icon:
      light: /icons/tableaux.svg
      dark: /icons/tableaux-dark.svg
      width: 44
      height: 44
    title: A verified catalogue
    details: Nine families. 103 explicit Runge–Kutta schemes (SSP, low storage, classical, high order, embedded pairs), four splittings and Lie, the leapfrog with and without the RAW filter, explicit and implicit multistep schemes with the Nordsieck form, diagonally implicit Runge–Kutta schemes and IMEX pairs, Runge–Kutta–Nyström, Störmer and Cowell for second-order systems, and commutator-free Magnus integrators. Order conditions in extended precision, SSP coefficients computed, never typed in.
    link: /guide/schemes
    linkText: The families
  - icon:
      light: /icons/kernels.svg
      dark: /icons/kernels-dark.svg
      width: 44
      height: 44
    title: Kernels over your arrays
    details: Stage operations on block-structured fields with ghost cells, in two layouts, masked or not. They write the cells of the box and nothing else.
    link: /reference/kernels
    linkText: Kernels
  - icon:
      light: /icons/stepper.svg
      dark: /icons/stepper-dark.svg
      width: 44
      height: 44
    title: A stepper you drive
    details: begin_stage, end_stage, finish_step, around your own ghost fill and residual, on fields of rank 1 to 5, under a stage contract an AMR orchestrator can rely on. Stage weights for a flux register, companion states, masks, limiters.
    link: /reference/stepper
    linkText: Stepper
  - icon:
      light: /icons/low-storage.svg
      dark: /icons/low-storage-dark.svg
      width: 44
      height: 44
    title: Low storage, same answer
    details: Two-register, Williamson 2N, Ketcheson, Kennedy–Carpenter–Lewis and minimum-storage forms in 2 registers instead of s + 1 (3 with an error estimate; 4 or 5 for the Kennedy–Carpenter–Lewis pairs and the minimum-storage pairs), equal to the Butcher form to round-off. SSP(10,4) runs in two registers with half the residual evaluations of SSP(5,4) per unit time at the strong-stability limit.
    link: /guide/concepts#storage-forms
    linkText: Storage forms
  - icon:
      light: /icons/order-conditions.svg
      dark: /icons/order-conditions-dark.svg
      width: 44
      height: 44
    title: Verification you can read
    details: 66 verification programs, also the test suite. Order conditions, observed orders, stability, strong stability, conservation, a golden file of 20256 values; the mutation runs killed 177 of 177 mutants. Every figure regenerated from the programs.
    link: /verification/
    linkText: Verification
  - icon:
      light: /icons/cpu-gpu.svg
      dark: /icons/cpu-gpu-dark.svg
      width: 44
      height: 44
    title: Three compilers, CPU and GPU
    details: gfortran, nvfortran and ifx, debug and optimised, double and single precision. One kernel source for the host, OpenMP and OpenACC through FUNDAL; the OpenACC build passes on an A30 and an RTX 4070, and on the A30 the stepper costs nothing over its kernels.
    link: /guide/installation#where-it-runs
    linkText: Where it runs
---

<script setup>
import { withBase } from 'vitepress'
import { VPTeamMembers } from 'vitepress/theme-without-fonts'

const authors = [
  {
    avatar: 'https://github.com/szaghi.png',
    name: 'Stefano Zaghi',
    title: 'Chief Yak Shaver & Serial Library Resurrector',
    desc: 'Holds that the pause between two stages belongs to the solver, and wrote a whole library so the integrator would agree.',
    links: [{ icon: 'github', link: 'https://github.com/szaghi' }],
  },
  {
    avatar: withBase('/avatars/claude.svg'),
    name: 'Claude',
    org: 'Anthropic',
    orgLink: 'https://claude.ai',
    title: 'Omniscient Code Oracle & Tireless Rubber Duck',
    desc: "AI pair programmer; checks the order conditions in quadruple precision so humans don't have to, and has an opinion on every comma.",
  },
]
</script>

<div class="selah-home">

## Pick a scheme

<p class="selah-lead">Say what your problem needs: the schemes that meet every need come first, the cheapest on top.
<a href="./reference/schemes">Schemes</a> has the tableaux and where each comes from.</p>

<SelahPicker />

## Quick start

<p class="selah-lead">Build the library, then the program of the <a href="./guide/quickstart">quick start</a>: the
stepper advects a sine wave with SSP(5,4), your code fills the ghost cells and writes the residual.</p>

::: code-group

```bash [Build]
git clone https://github.com/szaghi/SELAH && cd SELAH
fobis fetch                          # PENF, FUNDAL and GIDEON into src/third_party/
fobis build --mode static-gnu        # lib/gnu/static/libselah.a and its modules in lib/gnu/static/mod/
fobis build --mode static-gideon-gnu # lib/gnu/static-gideon/libgideon.a: the program's space operator
```

<<< @/examples/snippets/stepper-step.F90{fortran} [One step]

<<< @/examples/snippets/stepper.F90{fortran} [The program]

```bash [Compile and run]
gfortran -cpp -DFUNDAL_NO_MPI -I lib/gnu/static/mod -I lib/gnu/static-gideon/mod -I src/third_party/FUNDAL/src/lib \
         docs/examples/src/stepper.F90 lib/gnu/static/libselah.a lib/gnu/static-gideon/libgideon.a -o stepper
./stepper
```

<<< @/examples/output/stepper.txt{text} [Output]

```bash [Tests]
fobis build --mode tests-gnu && bash scripts/run_tests.sh     # the verification programs, also the test suite
```

:::

<p class="selah-lead">Or install the latest release (the library, its modules and a pkg-config file, into
<code>~/.local</code>) with one line; its options are on
<a href="./guide/installation#one-line-install">Installation</a>:</p>

```bash
curl -fsSL https://github.com/szaghi/SELAH/releases/latest/download/install.sh | bash
```

<p class="selah-lead">Or pull SELAH into your own project:</p>

::: code-group

```ini [FoBiS dependency]
# fobos of your project; then: fobis fetch && fobis build
[dependencies]
deps_dir = src/third_party
PENF     = https://github.com/szaghi/PENF :: branch=master    # SELAH's own dependencies: fobis fetch is not transitive
FUNDAL   = https://github.com/szaghi/FUNDAL :: branch=main
SELAH    = https://github.com/szaghi/SELAH :: branch=main
```

```toml [fpm dependency]
# fpm.toml of your project
[dependencies]
SELAH = { git = "https://github.com/szaghi/SELAH", branch = "main" }
```

:::

<p class="selah-lead">The <a href="./tutorial/">tutorial</a> goes from a step written by hand to a production loop on
the GPU, the <a href="./cookbook/">cookbook</a> has short recipes for specific tasks, and the
<a href="./reference/">reference</a> lists every type, procedure and constant, by feature.</p>

## Gallery

<p class="selah-lead">What the schemes do, each figure drawn from a run of SELAH's own programs: a few here, all of
them in the <a href="./guide/gallery">gallery</a>, each card opening the page that explains it.</p>

<div class="selah-gallery">

[![Orders through the stepper](/verification/stepper-orders.png)<strong>Orders through the stepper</strong><span>every scheme in every storage form, at its declared order</span>](/guide/gallery#accuracy)

[![Stability regions](/verification/stability.png)<strong>Stability regions</strong><span>the region of every scheme, from the library's own tableaux</span>](/guide/gallery#accuracy)

<figure class="selah-cast">
<video class="light-only" autoplay loop muted playsinline preload="none" poster="/verification/casts/splitting-phase-light.png" aria-label="Phase portrait of the oscillator: Strang splitting against Runge–Kutta"><source src="/verification/casts/splitting-phase-light.webm" type="video/webm"><source src="/verification/casts/splitting-phase-light.mp4" type="video/mp4"></video>
<video class="dark-only" autoplay loop muted playsinline preload="none" poster="/verification/casts/splitting-phase-dark.png" aria-label="Phase portrait of the oscillator: Strang splitting against Runge–Kutta"><source src="/verification/casts/splitting-phase-dark.webm" type="video/webm"><source src="/verification/casts/splitting-phase-dark.mp4" type="video/mp4"></video>
<figcaption><a href="./guide/gallery#properties"><strong>A splitting keeps the orbit</strong><span>Strang stays on a closed curve; Runge–Kutta spirals inwards</span></a></figcaption>
</figure>

[![Conservation defect with stage weights and with uniform weights](/verification/telescoping.png)<strong>Conservation</strong><span>the stage fluxes weighted by <code>stage_weight</code> telescope to the step's mass change</span>](/guide/gallery#properties)

[![Gauss residual per step: the direct deposit against the stage currents](/tutorial/t13-particles.png)<strong>Stage currents</strong><span>Gauss's law kept to round-off, where the direct deposit drifts</span>](/guide/gallery#tutorial)

[![The relative difference between each low-storage form and the Butcher form of the same scheme, step by step](/verification/forms.png)<strong>Storage forms</strong><span>each low-storage form equal to the Butcher form of the same scheme, to round-off</span>](/guide/gallery#contracts)

</div>

<p class="selah-lead selah-gallery-more"><a href="./guide/gallery">The whole gallery →</a></p>


## Authors

</div>

<VPTeamMembers size="medium" :members="authors" />

<div class="selah-home">

<p class="selah-lead">Issues and pull requests are welcome: <a href="./guide/contributing">Contributing</a> says how
to report a problem, which tests a change passes and the coding style.</p>

## License

<p class="selah-lead">SELAH is available under your choice of license.</p>

| License | SPDX | File |
|---|---|---|
| GNU General Public License v3 | `GPL-3.0-or-later` | [LICENSE.gpl3.md](https://github.com/szaghi/SELAH/blob/main/LICENSE.gpl3.md) |
| BSD 2-Clause | `BSD-2-Clause` | [LICENSE.bsd-2.md](https://github.com/szaghi/SELAH/blob/main/LICENSE.bsd-2.md) |
| BSD 3-Clause | `BSD-3-Clause` | [LICENSE.bsd-3.md](https://github.com/szaghi/SELAH/blob/main/LICENSE.bsd-3.md) |
| MIT | `MIT` | [LICENSE.mit.md](https://github.com/szaghi/SELAH/blob/main/LICENSE.mit.md) |

<p class="selah-lead">Its dependencies PENF and FUNDAL (and GIDEON, for the tests) are offered under the same licenses.
The licenses of the documentation's media and fonts: <a href="./guide/license">License</a>.<br>
© <a href="https://github.com/szaghi">Stefano Zaghi</a></p>

</div>
