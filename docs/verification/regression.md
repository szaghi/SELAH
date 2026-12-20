---
title: Regression
---

# Regression

What is pinned between versions of SELAH, how it is checked, and the rules for changing it.

| What | Where | Checked by | Rule |
|---|---|---|---|
| the values of every Runge–Kutta scheme in every form, every splitting, every kernel; the leapfrog form, `decay=`, the stage currents and each pusher (v3); the FOODIE port (v4), the multistep schemes (v5, v6), #11's tableaux (v7), the Nordsieck form (v8), the second-order systems (v9), the Magnus schemes (v10), the DIRKs (v11), the IMEX pairs (v12), the low-storage IMEX form (v13), #14's phase 2 schemes and the KCL and 3S* forms (v14), the Runge–Kutta–Chebyshev schemes (v15), the IMEX multistep schemes (v16), the downwind SSP schemes (v17), the extrapolation and deferred-correction schemes (v18), the fully implicit schemes with SELAH's solve (v19, v20) and the per-cell Newton kernels at every block width (v21) | `src/tests/golden/selah_golden_v21.txt`, `selah_golden_r4_v21.txt` (v2 to v20's files kept, unread) | `selah_test_golden`, every build | never edited; a deliberate change of results, or new cases, get a new file (v22 next) and a new default path ([C4](./contracts/golden)) |
| ADAM's kernels, the oracle of equivalence | `src/tests/adam_fnl_rk_kernels.F90` (byte-exact, sha256 `a693ca35…`), `src/bench/adam_flume_rk_residual.F90` (verbatim, sha256 of its ADAM source `974e532a…`) | `selah_test_kernels_adam`, `selah_test_device_adam` | replaced only by a new verbatim copy of a later ADAM, with the version in the header ([C1](./contracts/adam-equivalence)) |
| the documentation's examples and their outputs | `docs/examples/snippets/`, `docs/examples/output/` | `scripts/docs_examples.sh`; the Docs examples workflow fails when the regenerated files differ | regenerated, never edited |
| the verification tables and figures | `docs/verification/_tables/`, `docs/public/verification/`, `docs/public/guide/` | `scripts/run_vv.sh` regenerates them from the programs | regenerated, never edited; the tables of a report run are byte-identical to the committed ones |
| the suite's power to see defects | `scripts/mutation_test.py` | 223 of 223 mutants killed (the last full run on 2026-12-14/15, #12's G2, every mutant then in the tool; since then by `--only` #17's seven on 2026-12-15, #19's five on 2026-12-16, the two Newton mutants retargeted to the shared elimination on 2026-12-17, and the five of the exact-width kernels' own code on 2026-12-20), 5 on the exact-width Newton kernels' unrolled section and width dispatch, 3 on SELAH's solve of the fully implicit stages, 3 on its four-stage solve, 2 on the four-stage tableaux, 4 on the fully implicit schemes' window and update, 4 on the extrapolation and deferred-correction schemes, 2 on #12's Padé degree, 5 on the downwind SSP schemes, 1 on the stage-current query of an implicit scheme, 5 of them on #15's fused stepper passes, 2 on its solver kernels, 4 on the IMEX multistep schemes, 6 on the RKC form, its stage count and estimate, 16 on #14's phase-2 schemes, forms and kernels, 13 on #14's analyses and measuring programs, 22 on the code v0.3.0 added, 21 on the FOODIE port, 13 on #11's step control, 11 on its tableaux and estimates, 13 on its dense output, events, implicit-stage solvers and constraints, 10 on the Nordsieck form, 10 on the Nyström form and the Störmer and Cowell schemes, 12 on the Magnus integrators, 4 on the DIRK schemes, 3 on the IMEX pairs ([C6](./contracts/mutation)) | a new feature gets its mutants |
| the A30 measurements | `notes/m3-bench.md`, `notes/m5-bench.md`, `notes/m5-bench-data/`, `notes/foodie-port-bench.md` and its data, `notes/methods-bench-phase34/`, `notes/methods-bench-phase56/`, `notes/magnus-bench/`, `notes/dirk-bench/`, `notes/imex-bench/` | the benchmarks, by hand | new measurements get new files and job numbers |

## Continuous integration

On every push the workflows run:
- the test suite in the fortran-toolchains images: gfortran, nvfortran and oneAPI (`matrix.yml`);
- the fpm build and tests (`fpm.yml`);
- the installation check (`install.yml`);
- the documentation's examples (`docs-examples.yml`).

The documentation is built and published from the CI's coverage data (`docs.yml`). The GPU runs are not in CI. They
are made on medooza with `scripts/medooza/selah-tests.slurm`, and their job numbers are recorded on the pages that use
them.
