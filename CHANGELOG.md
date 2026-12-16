# Changelog

All notable changes to this project are documented here.
Versions follow [Semantic Versioning](https://semver.org/).
Format follows [Keep a Changelog](https://keepachangelog.com/).

## [0.8.0] — 2026-12-16
### Added
- **schemes**: Gauss, Radau IIA and Lobatto IIIC tableaux

- **stepper**: Iteration window for fully implicit schemes

- **schemes**: Typed transformations of the fully implicit schemes

- **newton**: Transformed per-cell solve for fully implicit stages

- **schemes**: Four-stage Gauss, Radau IIA and Lobatto IIIC

- **schemes**: Typed transformations of the four-stage fully implicit schemes

- **newton**: Four-stage transformed per-cell solve


### Changed
- **schemes**: Fully implicit interface sized by FIRK_MAX_STAGES


### Documentation
- **performance**: The dense Magnus action through #12's steps, a figure

- The downwind and extrapolation constants on the catalogue pages


### Fixed
- **docs**: The golden and mutation counts on the verification cards

- **stepper**: No reference past an array's end in an operand Fortran need not skip

- **docs**: Check_api_doc finds each scheme list where it is defined


### Performance
- **bench**: Fully implicit schemes against DIRKs

- **bench**: Four-stage fully implicit schemes


## [0.7.1] — 2026-12-15
### Added
- **schemes**: Extrapolation and deferred-correction tableaux

- **stepper**: Forward-Euler fractions of the downwind SSP schemes

- **analysis**: Extrapolation and IDC tableaux analysed


### Documentation
- **notes**: Padé degree selection for the Magnus exponentials


### Fixed
- **docs**: The Magnus outputs after the Padé degree selection


### Performance
- **bench**: The dense Magnus action measured, and a large-norm operation

- **bench**: Extrapolation against butcher-6 and cooper-verner-8

- **magnus**: The Padé degree from the block's norm

- **magnus**: The dense action's work sized to the block

- **magnus**: The dense action's kernels for exact block sizes (OpenACC)


## [0.7.0] — 2026-12-14
### Added
- **notes**: SSP coefficient of every tableau from its Butcher arrays

- **notes**: Internal amplification of every explicit scheme, per storage form

- **notes**: Error constants of every tableau and the pairs' B, C, E

- **notes**: Algebraic stability of the implicit schemes

- **notes**: A(alpha) angles of the BDF schemes

- **notes**: Linear order of every tableau

- **step-control**: Controller stability of every pair, predicted and observed

- **lmm**: Milne-Simpson and Nystrom multistep schemes

- **schemes**: Classical explicit tableaux and pairs

- **schemes**: SSP families of order 2 and 3 in low storage

- **schemes**: TR-BDF2, SDIRK(3,4) and implicit SSP DIRKs

- **stepper**: Kennedy-Carpenter-Lewis low-storage pairs

- **stepper**: Ketcheson 3S* schemes up to order 5

- **notes**: Runge-Kutta-Chebyshev coefficients and analysis

- **stepper**: Runge-Kutta-Chebyshev five-register form

- **stepper**: RKC stage count from the caller's spectral radius

- **lmm**: IMEX multistep schemes

- **stepper**: Stage currents in place

- **device**: Kernels on the caller's queue

- **stepper**: A host-executed stepper in a device build

- **schemes**: Ruuth-Spiteri downwind SSP schemes of order 5

- **stepper**: Per-stage downwind residual flag

- **analysis**: SSP coefficient with a downwind residual


### Documentation
- **fonts**: The family's fonts, IBM Plex Sans and IBM Plex Mono, self-hosted

- **og**: The Open Graph card in the family's fonts

- **landing**: The family's common landing elements

- **notes**: Extrapolation and deferred correction design

- **notes**: Fully implicit Runge-Kutta design

- **notes**: Downwind SSP design

- **notes**: Downwind SSP with one evaluation per stage

- **schemes**: Out of the catalogue, the decisions of #14's phase 4

- **performance**: The device layout of particles and per-cell blocks, measured

- **sources**: The IMEX multistep schemes' source

- **api**: The 3S* and IMEX multistep constants on the API landing

- **schemes**: #14's schemes in the catalogues, v16's golden counts

- **notes**: The owner's decisions on 2.4, 3.1 and 3.3 of the audit

- **notes**: The tests-nvf-omp mode, held until its blockers land

- The audit before v0.7.0


### Fixed
- **check_docs**: Self-test fixtures for the Linear-order column and the unscoped landing

- **schemes**: SSPRK(s,2)'s two-register form filled element by element

- **schemes**: SSPRK(s,2)'s two-register form built from local arrays

- **device**: Contiguous solver registers, a stop on a strided front

- **stepper**: The look-ahead state through the stage's term list

- **stepper**: No stage currents for an implicit scheme

- **stepper**: Nest the IMEX start-up guard, .and. need not short-circuit


### Performance
- **bench**: Audit base, the operations the plan measures

- **stepper**: Linear-SSP start and DIRK recovery in one pass

- **kernels**: Butcher sums skip zero coefficients

- **stepper**: FSAL reuse by re-indexing, no copy

- **stepper**: Adams-Bashforth dense output in one pass

- **stepper**: Two-register start fused into the first stage

- **newton**: Block kernels of the block's width

- **nordsieck**: Pascal columns in registers

- **device**: No per-iteration coefficient uploads

- **bench**: Host vectorisation of the box kernels measured

- **kernels**: Host loops vectorise the contiguous index


## [0.6.0] — 2026-12-06
### Added
- **stepper**: Diagonally implicit Runge–Kutta stages

- **schemes**: The DIRK, SDIRK and ESDIRK catalogue

- **schemes**: DIRK schemes of high weak stage order, order reduction measured

- **stepper**: IMEX additive Runge–Kutta stages

- **schemes**: The Kennedy–Carpenter and the SSP IMEX pairs

- **examples**: IMEX on advection–diffusion and a stiff relaxation

- **stepper**: Low-storage IMEX forms

- **schemes**: Kennedy & Carpenter's 2019 IMEX pairs and their ESDIRKs


### Documentation
- **guide**: The About page names every family, its scheme list repaired

- **notes**: The DIRK and IMEX Runge–Kutta schemes, from the literature

- **stepper**: The stage contract of implicit and IMEX Runge–Kutta stages

- **infographics**: The catalogue with the diagonally implicit schemes and the IMEX pairs

- The audit before v0.6.0

- **og**: Add the Open Graph card and meta tags of the documentation site


### Fixed
- **docs**: The landing's mutant scope and the catalogue's output, CI green again

- **docs**: The Open Graph card is a head asset, not a figure


### Performance
- **bench**: The implicit and IMEX stages on the A30


## [0.5.1] — 2026-12-05
### Added
- **magnus**: The commutator-free Magnus integrator CF4:2

- **magnus**: CF6 and CF8

- **magnus**: The Krylov action for coupled operators


### Documentation
- **notes**: The commutator-free Magnus methods, from the literature

- **stepper**: The stage contract of an exponential stage

- **readme**: The time integrators as families, and a gallery

- **guide**: The families of the schemes, in the Start section

- **index**: The scheme picker by families

- Stability regions and examples on the pages that teach the schemes

- Every scheme named with its source and its verification


## [0.5.0] — 2026-12-04
### Added
- **control**: Step-size controllers

- **stepper**: Per-component tolerances of the error estimate

- **stepper**: Stage residuals reused across a rejection and first-same-as-last

- **control**: The initial step size

- **schemes**: Classical fixed-step schemes of orders 2 to 6

- **schemes**: SSP(5,3) and the Jiang–Shu fourth-order scheme

- **stepper**: An embedded SSP pair in low storage

- **schemes**: High-order fixed-step schemes

- **schemes**: Embedded pairs of orders 3 to 6

- **schemes**: Embedded pairs of orders 7 to 9

- **stepper**: Pairs with two error estimates

- **stepper**: Continuous extensions

- **stepper**: Hermite and multistep dense output

- **events**: Event location

- **newton**: Block-diagonal Newton

- **anderson**: Anderson acceleration of the fixed-point stages

- **newton**: Matrix-free Newton–GMRES

- **stepper**: Inequality constraints

- **nordsieck**: The Nordsieck form and variable-step Adams

- **nordsieck**: Variable-step BDF

- **nordsieck**: Order and step selection

- **nordsieck**: BDF stability-limit detection

- **nystrom**: The Nyström form and its Runge–Kutta–Nyström schemes

- **nystrom**: Störmer and Cowell schemes, k = 1 to 16


### Documentation
- **facts**: The run records of #11's phases 1 and 2


### Fixed
- **tableaux**: Imag_axis_bound decided by rounding when R agrees with e^z beyond the order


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



