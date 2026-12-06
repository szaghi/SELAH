---
title: Tutorial
---

# Tutorial

Chapters 1 to 10 take a field solver from one Runge–Kutta step written by hand to a production loop on the GPU; the
chapters after them add one feature each, on the same blocks and residual. Each chapter is a complete program in
`docs/examples/src/`. The code on these pages is that program, and the output is what it printed when the
documentation was built (`bash scripts/docs_examples.sh` regenerates both, and CI fails when they drift).

The model problem is the linear advection $u_t + u_x = 0$ on the periodic unit interval, split into 4 blocks of 16
cells with one ghost cell each. The residual is the central difference
$R_i = -(u_{i+1} - u_{i-1})/(2\Delta x)$, computed by [GIDEON](https://szaghi.github.io/GIDEON/)'s
`gideon_fd_d1_c2`: SELAH is the source of the time operators, GIDEON of the space operators, and a solver built on
SELAH takes its residual from a space-operator library rather than writing the stencil itself. Its semi-discrete
solution is known exactly,
$u(x,t) = \sin(2\pi(x - ct))$ with $c = \sin(2\pi\Delta x)/(2\pi\Delta x)$, so every error printed below belongs to the
time integrator alone.

Every chapter has the same shape. A **Goal** line says what you can do at the end. The sections build the program,
each with the part of it they explain. **Running it** shows what the program printed and, where the documentation has one,
a figure of the same measurement or structure. **What you learned** sums it up in a few lines. **Try this**
changes the program (a scheme, a step, a mask) and says what you should see. **Pitfalls** are the mistakes the
chapter's API allows, each with its symptom and its fix. The whole program closes the chapter, before the link to the
next one.

| Chapter | You learn |
|---|---|
| [1. A step by hand](./01-by-hand) | what a Runge–Kutta step is in SELAH's terms: the flat kernels `selah_stage_state` and `selah_step_update` |
| [2. The catalogue](./02-catalogue) | the schemes, their coefficients, storage forms and register counts; the splittings |
| [3. A field and a box](./03-box) | the block-structured field, ghost cells, the two layouts, what a kernel touches and what it leaves alone |
| [4. The stepper](./04-stepper) | driving one step stage by stage: what the stepper does, and what the caller does |
| [5. Low-storage forms](./05-low-storage) | the same scheme with 2 registers instead of s + 1, and the same answer |
| [6. Splittings](./06-splittings) | partitions, flows and `stage_partition` on a Hamiltonian oscillator |
| [7. Masks](./07-masks) | solid cells the integrator must not touch |
| [8. The flux register](./08-flux-register) | `stage_weight`: the conservation identity behind AMR refluxing |
| [9. On the GPU](./09-gpu) | the same solver on device memory, with FUNDAL |
| [10. Production](./10-production) | your own register pool, stage 1 without a copy, the fused step residual |
| [11. Limiters](./11-limiters) | a positivity limiter at each stage's forward-Euler step: `stage_euler_fraction`, `ssp_coefficient`, `masked_q` |
| [12. Additive splitting](./12-additive) | the stepper's field step composed with your own flow: `additive_splitting`, `lie` and `strang`, orders 1 and 2 |
| [13. Particles](./13-particles) | particles as a companion of the field, Gauss's law at every stage with `lookahead` and `stage_current`, the Boris pusher |
| [14. An absorbing layer](./14-decay) | a stiff auxiliary field as a companion with `decay=`: its decay exact, stable far above `real_axis_bound()` |
| [15. The leapfrog](./15-leapfrog) | `leapfrog` and `leapfrog-raw`: the start-up, the computational mode and its filter, checkpoints with `history()`, `restart_history`, the bound |
| [16. An IMEX pair](./16-imex) | advection–diffusion with the transport explicit and the diffusion implicit, solved by your own linear solver, where an explicit scheme diverges; the pairs' orders |

```mermaid
%%{init: {"flowchart": {"nodeSpacing": 20}}}%%
flowchart TD
  A[1 by hand] --> B[2 catalogue] --> C[3 box] --> D[4 stepper]
  D --> E[5 low-storage]
  D --> F[6 splittings]
  D --> G[7 masks]
  D --> H[8 flux register]
  D --> I[9 GPU] --> J[10 production]
  G --> K[11 limiters]
  D --> L[12 additive]
  D --> M[13 particles]
  M --> N[14 absorbing layer]
  D --> O[15 leapfrog]
  D --> P[16 IMEX]
```

## Building the examples

Every program is compiled the way your own program would be: against the static library that FoBiS builds, which
carries PENF and FUNDAL, and against GIDEON's, which supplies the residuals.

```bash
fobis fetch                          # PENF, FUNDAL and GIDEON into src/third_party
fobis build --mode static-gnu        # lib/gnu/static/libselah.a and its modules
fobis build --mode static-gideon-gnu # lib/gnu/static-gideon/libgideon.a: the examples' space operators
gfortran -cpp -DFUNDAL_NO_MPI -I lib/gnu/static/mod -I lib/gnu/static-gideon/mod -I src/third_party/FUNDAL/src/lib \
         docs/examples/src/stepper.F90 lib/gnu/static/libselah.a lib/gnu/static-gideon/libgideon.a -o stepper
./stepper
```

`bash scripts/docs_examples.sh` does this for every example, and rewrites the snippets and outputs these pages include.
