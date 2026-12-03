# Changelog

All notable changes to this project are documented here.
Versions follow [Semantic Versioning](https://semver.org/).
Format follows [Keep a Changelog](https://keepachangelog.com/).

## [Unreleased]
### Added
- **lmm,stepper**: FOODIE's whole catalogue (#10): the embedded pairs with `step_error` and `embedded_step_size`, the
  optimised low-storage schemes, the linear-SSP family, the multistep form with its history rings and built-in
  start-up, Adams–Bashforth 1–16, the SSP linear multistep schemes (fixed and variable step), the
  multistep-multistage SSP schemes, and the implicit Adams–Moulton 0–15, Adams–Bashforth–Moulton 1–16 and BDF 1–6 by
  fixed-point stages (`stage_gamma`, `explicit_part` for a caller's Newton solve); `selah_scheme_name` maps FOODIE's
  86 names

### Fixed
- **lmm**: the root condition restarts Aberth's iterations from complex values when two real roots meet (`am-3`'s
  real-axis bound read 1.0795 instead of 3; no explicit scheme's bound moved)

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



