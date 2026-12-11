---
title: Cookbook
---

# Cookbook

Short recipes for specific tasks. Each recipe page is one program in `docs/examples/src/`, `cookbook_<page>.F90` (a
hyphen of the page's name an underscore), with the recipe chosen on the command line where the page has several. The
code and output on each page are that program and what it printed when the documentation was built. The *Any rank*
page shows the tutorial's program (`ranks.F90`); the porting pages and the performance page are references, with code taken
from the tests and the benchmarks.

| Page | Recipes |
|---|---|
| [Schemes](./schemes) | choosing a scheme and its storage form; the largest strong-stability-preserving time step |
| [Storage](./storage) | registers from your own pool; the working precision of a build |
| [Any rank](./ranks) | a 1-D, 2-D or 3-D solver: the box and the stepper at the field's rank; a periodic field with no ghost cells |
| [AMR](./amr) | refluxing with `stage_weight`; where the ghost cells of a stage must come from |
| [Diagnostics](./diagnostics) | the step residual as a convergence monitor; contract checks; what happens on a request the stepper cannot honour |
| [A stable step](./stable-step) | the axis stability bounds of every scheme and of a leapfrog filter of your own; the largest stable step of a spectrum off the axes |
| [An adaptive step](./adaptive-step) | an embedded pair's error estimate, the caller's accept-or-reject loop, the reduction over boxes and ranks |
| [Dense output](./dense-output) | the solution at given times inside a step: a continuous extension, Hermite's cubic for any scheme, `ab-k`'s interpolant |
| [Events](./events) | the zeros of your event functions inside a step: impacts, thresholds, terminal events and restarts |
| [Second-order systems](./second-order) | $y'' = f(t, y)$ by Runge–Kutta–Nyström schemes: Kepler's orbit, the wave equation, against their first-order form |
| [Magnus schemes](./magnus) | $y' = A(t)\,y$ by products of exponentials: a driven two-level system per cell, its norm against `rk4`, an exponential of your own |
| [Stiff terms](./stiff) | the implicit stages of multistep schemes and DIRKs: Newton cell by cell, Anderson, Newton–Krylov; which DIRK for a stiff problem |
| [Diffusion with RKC](./diffusion-rkc) | the heat equation by Runge–Kutta–Chebyshev: the stage count from your spectral radius at every step, the step from its estimate |
| [IMEX pairs](./imex) | a non-stiff term explicit and a stiff one implicit on the same stages: a relaxation at $\Delta t/\varepsilon = 10^5$ |
| [A stage limited admissibly](./limiters) | the forward-Euler step of each stage; a positivity limiter at that step, in a low-storage form |
| [Coefficient forms](./forms) | a scheme of your own written in its published form, converted and checked; the catalogue's forms converted back |
| [A step of your own](./own-step) | a step written with the flat kernels: two-register, Williamson 2N, the leapfrog and its start-up |
| [Splittings](./splittings) | a composition of your own from its half sequence; the additive compositions that run backward in time |
| [Particles](./particles) | which schemes carry PIC particles in the field's stage loop; the choice of a two-level pusher |
| [An absorbing layer](./absorbing-layer) | a stiff auxiliary field as a companion with its decay integrated exactly |
| [A leapfrog checkpoint](./checkpoint) | a checkpoint file of a leapfrog run and a restart that continues it bitwise |
| [Porting from ADAM](./porting) | ADAM's RK calls and their SELAH equivalents, call by call; what FLUME and PRISM moved onto SELAH v0.3.0 |
| [Porting from FOODIE](./foodie) | every FOODIE scheme name and its SELAH scheme; `selah_scheme_name` for a program written against FOODIE |
| [Performance](./performance) | benchmark discipline on a GPU; the paths that save memory traffic |
