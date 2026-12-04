# Changelog

All notable changes to this project are documented here.
Versions follow [Semantic Versioning](https://semver.org/).
Format follows [Keep a Changelog](https://keepachangelog.com/).

## [Unreleased]
### Added
- **stepper**: Dense output: `dense_output(theta, ...)` after `finish_step`, `butcher_tableau%b_dense` and
  `dense_order`, `dense_weights`; `dopri-54`'s continuous extension of order 4 (#11, 3.1)

- **stepper**: Hermite and multistep dense output: `hermite_output` for any scheme of the Butcher form, and
  `dense_output` of `ab-k` from its residual history (#11, 3.2)

- **events**: Event location: `event_locator` (directions, terminal events, several zeros in one step), on the step's
  dense output (#11, 3.3)

- **stepper**: `dense_output` and `hermite_output` take a theta within 64 eps past 0 or 1 as that end: an output time
  `(t_out - t)/dt` rounds past 1 with nvfortran (G3's adaptive run with 100 output times, its steps unchanged) (#11, G3)

- **newton**: Block-diagonal Newton for pointwise stiff terms: `newton_solver` in the implicit stage, the caller's
  ncomp x ncomp block per cell (an LU per cell on the device) or a diagonal by difference quotient (#11, 4.1)

- **anderson**: Anderson acceleration of the implicit stage's fixed-point iteration: `anderson_mixing`, depth up to
  16, one reduction per iteration, the least-squares solve on the host (#11, 4.2)

- **newton**: Matrix-free Newton–GMRES: `newton_krylov`, restarted GMRES (m up to 16) on difference-quotient
  products, one fused reduction per Krylov iteration, a right preconditioner of the caller's (#11, 4.3)

- **stepper**: Inequality constraints on a step's result: `step_constraint` and `CONSTRAINT_*` (non-negative,
  positive, non-positive, negative per component), the smallest admissible step ratio for the caller to redo the step
  with (#11, 4.4)

- **nordsieck**: The Nordsieck form: `nordsieck_stepper`, variable-step Adams of orders 1 to 12 (the Pascal
  predictor in one kernel, the step change a rescaling of the columns), the stepper's stage contract (#11, 5.1)

- **nordsieck**: Variable-step BDF of orders 1 to 5 in the Nordsieck form, its implicit stage taken by the solvers of
  phase 4 (#11, 5.2)

- **nordsieck**: Order and step selection: `error_sums` (the estimates at q - 1, q, q + 1, one reduction), `select`,
  and a stability cap from the caller's spectral radius (`set_spectral_radius`, `stability_bound`) (#11, 5.3)

- **nordsieck**: BDF stability-limit detection at orders 3 to 5 and the order reduction it triggers
  (`stability_detection`, `detections`); `error_sums` gives a fifth sum (#11, 5.4)

- **nystrom**: Störmer and Cowell schemes: `stormer_stepper`, `stormer-<k>` (explicit, order k; 2 for Verlet's k = 1)
  and `cowell-<k>` (implicit, order k + 1; 4 for Numerov's k = 2), k = 1 to 16, the weights in exact rationals (#11, 6.2)

- **nystrom**: The Nyström form: `nystrom_stepper` and the Runge–Kutta–Nyström schemes `rkn-4`, `rkn-64`
  (Dormand, El-Mikkawy & Prince 6(4)6FM) and `rkn-1210` (their 12(10)17M), every order condition checked in 60
  digits (#11, 6.1)

- **test**: Golden v9: v8's 293 cases unchanged and first, then the Runge–Kutta–Nyström schemes (q and p) and the
  Störmer and Cowell schemes, k = 1 to 16 (10592 values) (#11, 6.3)

- **test**: Golden v8: v7's 276 cases unchanged and first, then the Nordsieck form's Adams 1 to 12 and BDF 1 to 5
  on a scripted step sequence (9376 values) (#11, 5.5)

- **verification**: #11's G6: every build of the matrix and the A30, the A30 benchmark of the second-order
  steppers (the existing steps within 0.87 % of the base), 10 new mutants killed (129 of 129); golden v9 on every
  host build; the wave equation in the Nyström form at fewer evaluations than its first-order form (#11, G6)

- **verification**: #11's G5: every build of the matrix and the A30, the A30 benchmark of the Nordsieck kernels
  (the existing steps within 0.43 % of the base), 10 new mutants killed (119 of 119); golden v8 on every build (#11, G5)

- **verification**: #11's G4: every build of the matrix and the A30 (the heat equation by Newton–GMRES at 100 times
  the explicit bound), the A30 benchmark of the new kernels (the existing steps within 0.43 % of the base), 13 new
  mutants killed (109 of 109) (#11, G4)

- **control**: Step-size controllers: the elementary, PI (Gustafsson, Lundh & Söderlind), H211b and PI.4.2 (Söderlind)
  filters and a custom one, with their limits; `step_controller` (#11, 1.1)

- **stepper**: Per-component tolerances of the error estimate: `step_error` takes `atol` and `rtol` arrays (#11, 1.2)

- **stepper**: Stage residuals reused across a rejection and first-same-as-last: `stage_needs_residual`, `fsal=`,
  `first_same_as_last`, `invalidate_residuals` (#11, 1.3)

- **control**: The initial step size: `initial_step_norms`, `initial_step_probe`, `initial_step_difference` and the
  controller's `initial_probe`, `initial_step` (#11, 1.4)

- **schemes**: Classical fixed-step schemes from their papers: `runge-2`, `heun-2`, `kutta-3`, `ralston-4`, `shanks-4`,
  `butcher-6`; `notes/methods-check.py` checks every tableau in 100-digit arithmetic and generates
  `selah_schemes_fixed` (#11, 2.1)

- **schemes**: SSP(5,3), Ruuth's globally optimal set, and the Jiang–Shu fourth-order scheme, both in their published
  Shu–Osher form (#11, 2.2)

- **stepper**: An embedded SSP pair in low storage: `ssp-43` (Kraaijevanger's SSP(4,3), Conde–Fekete–Shadid's 3(2)
  estimate) in the two-register form plus an error accumulator; `step_error` in that form, `reject_step`; kernels
  `selah_shu_osher_2r_stage_err`, `selah_step_error_acc` (#11, 2.3)

- **schemes**: High-order fixed-step schemes: `shanks-7`, `shanks-7b`, `shanks-8`, `cooper-verner-8`, `tmy-7s`,
  `stepanov-10`, `zhang-10` (#11, 2.4)

- **schemes**: Embedded pairs of orders 3(2) to 6(5): `bs-32`, `fehlberg-45` (advancing at order 4, #11 D4),
  `tsitouras-54`, `stepanov-54`, `pp-54a`, `pp-54b`, `dopri-65`, `tsit-pap-64`, `verner-65a`, `verner-65r`;
  `selah_schemes_pairs` (#11, 2.5)

- **schemes**: Embedded pairs of orders 7 to 9: `tsit-pap-75`, `verner-76e`, `verner-76r`, `sharp-smart-76`,
  `fehlberg-78`, `verner-78a`, `tsit-pap-86`, `dopri-87`, `verner-87e`, `verner-87r`, `enright-ver-87`, `fehlberg-89`,
  `verner-89`, `tsitouras-98`, `verner-98e`, `verner-98r`, `sharp-98` (#11, 2.6)

- **stepper**: Pairs with two error estimates: `dopri-853` (Dormand–Prince 8(5,3)) and `bs-54` (Bogacki–Shampine 5(4));
  `butcher_tableau%b_hat2`, `embedded_order2`; `step_error(..., second=.true.)`; `dop853_error` (#11, 2.7)

- **test**: Golden v7: v6's 230 cases unchanged and first, then the 46 cases of the tableaux of #11 (8832 values)
  (#11, 2.8)

- **tableaux**: `imag_axis_bound` no longer lets rounding decide the sign of a coefficient of |R(iy)|^2 - 1 that is 0
  beyond the order (`shanks-7b` had no interval with nvfortran) (#11, G2)


## [0.4.2] — 2026-12-03
### Documentation
- **facts**: The release facts of v0.4.1


## [0.4.1] — 2026-12-03
### Documentation
- **facts**: The release facts of v0.4.0


### Fixed
- **tests**: The observed order at the finest pair above the R8P floor


## [0.4.0] — 2026-12-03
### Added
- **scripts**: The FOODIE parity checker, and FOODIE's names in SELAH

- **schemes**: The HALE-RK and Niegemann-Diehl-Busch 2N schemes

- **schemes**: The embedded pairs, from Heun-Euler to Feagin

- **stepper**: The error estimate of an embedded pair, and the step-size rule

- **schemes**: The linear-SSP Runge-Kutta family, any stage count

- **lmm**: Linear multistep coefficients, their order and their stability bounds

- **stepper**: The start-up of a multistep scheme

- **lmm**: The SSP linear multistep schemes, with variable step

- **lmm**: The Adams-Bashforth schemes

- **lmm**: The multistep-multistage SSP Runge-Kutta schemes

- **stepper**: The fixed-point stage of an implicit multistep step

- **lmm**: The Adams-Moulton schemes

- **lmm**: The Adams-Bashforth-Moulton predictor-correctors

- **lmm**: The BDF schemes


### Changed
- **schemes**: One name length for every scheme list

- **stepper**: The k-level history form, the leapfrog on it


### Documentation
- **notes**: PLAN.md's status line after v0.3.0

- The stale counts, catalogue, exports and wiring after v0.3.0

- **verification**: The A30 record of v0.3.0, every GPU claim backed by a job

- The build without warnings

- One reading order (Start here, Tutorial, Cookbook, Reference, Verification, Project)

- **tutorial**: Chapters 1-10 on one template (Goal, Running it, Try this, Pitfalls)

- **theme**: About, uses, infographic and gallery styles in SELAH's tokens

- The About page (what SELAH is and is not, where to start, how to cite)

- The License page

- **theme**: Code and inline code legible in both themes (WCAG AA on every page)

- Installation (every build route, check the install, run the tests) and Quick start

- The infographics, their facts checked against the source

- **verification**: The host OpenMP record as it is; CI fetches the tags check_docs reads

- The landing page after SETH

- **tutorial**: 11, limiters and the per-stage Euler step

- **verification**: The RTX 4070 run of the v0.3.0 code in double precision

- **tutorial**: 12, additive splitting and the caller's flow

- **tutorial**: 13, particles as companions, pushers, stage currents

- **tutorial**: 14, an absorbing layer with the exact decay

- **tutorial**: 15, the leapfrog and its filter

- **cookbook**: The v0.3.0 recipes and the completed porting map

- **verification**: Figures for A6-A8, C8, C9, P5; every figure from a script

- The Gallery, generated from the pages and checked

- **examples**: The recipes take their space operator from GIDEON

- Implicit stages and adaptive steps are planned, not out of scope

- ADAM integrates nothing itself since adam#134

- **notes**: The coefficients of the FOODIE port, refined and checked

- The CI documentation checks after the FOODIE name map

- **verification**: The runs of #10's G1, and the A30 benchmark

- **verification**: #10's G2, the history machinery on every toolchain and the A30

- **verification**: The runs of #10's G3, and the A30 benchmark of phase 3

- **verification**: The runs of #10's G4, the mutants of phase 4, the A30 benchmark


### Fixed
- **tests**: The companion test's sums in a fixed order, bitwise under host OpenMP

- **tests**: What G1's nvfortran runs found in steps 1.3 and 1.1

- **tests**: The error estimate's reference on a GPU and with nvfortran; a name ifx rejects

- **tests**: The multistep tests' state in device memory


## [0.3.0] — 2026-11-30
### Added
- **stepper,box**: The stepper on fields of rank 1 to 4, one rank-5 implementation

- **stepper**: Stage_time for splittings, and time-dependent residuals tested

- **stepper**: The forward-Euler step of each stage and the SSP coefficient, for limiters

- **stepper**: The mask policy, the masked cells of every stage state hold q^n

- **splitting**: Additive splitting of the field step and the caller's flow; particle sub-flows verified

- **stepper**: Companion states, and the axis stability bounds of a scheme

- **pushers**: Boris, relativistic Boris, Vay and Higuera-Cary as particle kernels

- **stepper**: The look-ahead state and charge-conserving stage currents

- **stepper**: A linear decay integrated exactly, for the auxiliary fields of a PML

- **stepper**: The leapfrog form with the Robert–Asselin–Williams filter


### Documentation
- **guide**: The identity's icons on the guide pages

- **verification**: The identity's icons on the verification pages

- List the exported time integrators on the landing pages

- **theme**: The Mermaid diagrams in the identity, legible at any width

- Drop the formal 0.2.16 bridge, formal 0.2.17 writes the new call graphs

- **api**: One API reference, the generated one, with a sidebar and an overview

- **kernels**: A doc comment on each generic kernel interface

- **plan**: The design record's status, M0-M6 done, and the decisions taken

- SELAH from main in the dependency snippets, no version pinned

- The integrator tables on the API overview, with their sources on every landing page

- **notes**: The FOODIE audit, the integrators and tests SELAH lacks, every coefficient checked

- **notes**: The plan separating time operators (SELAH) from space operators (GIDEON, SETH)

- A field of any rank, in the tutorial, the cookbook and the landing pages

- **notes**: D1 and D2 of the space-time separation decided

- **examples**: The examples' residuals are GIDEON's operators

- **notes**: The space-time separation done, the final state of each repository

- **notes**: The separation record follows the docs examples' migration

- **notes**: The separation record, GIDEON's cookbook example migrated

- **notes**: The separation record, the GPU chapter migrated

- **notes**: The theory of limiters, additive splitting, particle sub-flows and masks (#5 Step 1)

- **notes**: The theory of companion states, pushers, conserving stage currents and the PML (#4 Step 1)

- The sources, the findings and the landing page of #4 and #5

- **notes**: The Blanes–Moan digits checked by their order conditions

- **schemes**: ADAM's blanes-moan4/6 are blanes-moan-s6/s10

- **notes**: The leapfrog and the RAW filter, from the literature

- **leapfrog**: The amplitude orders are the drift's; what q holds with a filter

- **splittings**: The Blanes–Moan digits equal the paper's Table 2


### Fixed
- **stepper**: Rhs_register() and stage_state() null outside a stage window

- **mutation**: The mutation run copies GIDEON with the other dependencies

- **stepper**: A^T reaches the device through a contiguous array, not transpose(A) (gfortran 14)

- **kernels**: The exponential kernels never divide 0 by 0 at a subnormal decay

- **tests**: The nvfortran R4P mode passes (summation order, overflow caps, root conditioning)

- **kernels**: One procedure per kernel variant, AMD flang mispairs target regions that share an included line


## [0.2.0] — 2026-11-17
### Added
- **stepper**: Stages on q, an opt-in that spares the Butcher form its stage-1 copy


### Documentation
- **guide**: Stages on q, the option, the query and their measurement

- The theme, figure tooling and navigation of the documentation refactor

- **tutorial**: Ten chapters, each a real program whose code and output the pages include

- **cookbook**: Recipes with real code and output, porting and performance references

- **figures**: The verification figures, tables and casts, drawn from the report data

- **verification**: The verification section, case by case, with its catalogue and regression page

- **guide**: The guide rewritten from the audit: concepts, every procedure's preconditions, the home page

- **verification**: The final A30 run of the documented tree

- README in SETH's layout, ADAM out of the landing pages

- New identity, Hamon in Tsuyukusa (Sumi family)


### Fixed
- **stepper,kernels**: The defects of the documentation audit, and the tests it found missing


## [0.1.0] — 2026-11-17
### Added
- **tableaux**: The coefficient forms of a Runge-Kutta scheme and their conversion to Butcher

- **schemes**: The Runge-Kutta catalogue, verified scheme by scheme

- **splittings**: Symmetric composition schemes, Strang to Blanes-Moan S10

- **storage**: The buffers each storage form needs; use selah exports the whole of L0

- **kernels**: L1, the stage operations over a box or a flat array

- **stepper**: L2, a time step the caller drives one stage at a time


### Documentation
- **readme**: Authors, without Giacomo, in an ironic tone

- **guide**: The schemes and the L0 API, with every verification number of the night

- **guide**: The kernels, the L1 API, and status M2

- **guide**: Performance on the A30, the kernels on the device, status M3

- **guide**: The stepper, its contract and its verification; status M4

- **guide**: Whole steps through the stepper on the A30; status M5


### Fixed
- **ci**: Fetch the dependencies before the matrix build

- **tableaux**: Allocate the tableau before assigning it, for nvfortran

- **schemes**: No internal procedure defines a pure function's result

- **test**: Copy the coefficients into a variable before sending them to the device


### Performance
- **bench**: SELAH's kernels against ADAM's on the A30: parity per kernel, a 20% faster SSP(5,4) step

- **bench**: Whole steps through the stepper against ADAM's FNL step on the A30

- **kernels**: The stage state with no register to sum is a copy



