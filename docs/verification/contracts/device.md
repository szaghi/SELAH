---
title: C5 Device
icon: selah
---

# C5 Device

| ID | Group | Type | Backends | Figure | Program |
|---|---|---|---|---|---|
| C5 | Contracts | C | GPU (NVIDIA A30, nvfortran 26.9 OpenACC, `tests-nvf-oac --varset iac`; NVIDIA GeForce RTX 4070, `--varset wsl`) | no | `selah_test_device_kernels`, `selah_test_device_adam`, `selah_test_stepper`, `selah_test_stepper_options`, `selah_test_stepper_ranks`, `selah_vv_stability`; since v0.3.0 also `selah_test_additive_splitting`, `selah_test_companion`, `selah_test_decay`, `selah_test_leapfrog`, `selah_test_particle_flows`, `selah_test_pushers`, `selah_test_rk_particles`, `selah_test_stage_current`, `selah_test_stage_euler`, `selah_test_nonautonomous`; since v0.6.0 `selah_test_dirk`, `selah_vv_dirk`, `selah_test_imex`, `selah_vv_imex`; since 2026-12-19 `selah_test_golden_device`; every program of the device build (65) in the records below |

## Case and scope

On a GPU the kernels run as device loops on FUNDAL device memory, and the stepper's registers live there too. The
case runs the device-capable programs on an NVIDIA A30 (CNR-IAC medooza, one GPU of a `dev-gn` node). In a device
build `dev_init(require_device=.true.)` forbids a silent fallback to the host.

## Setup

| Program | On the device |
|---|---|
| `selah_test_device_kernels` (59 checks) | every box kernel, both layouts, masked and unmasked, the stage state with no register, the step update without dq, the 2N stage with $A = 0$, a component range, an explicit mask component, every flat kernel: each cell of the box within 16 ε of the host reference (the device may contract to FMA), every other cell bitwise untouched |
| `selah_test_device_adam` (18 checks) | SELAH's kernels against ADAM's FNL kernels, both on the device: bitwise |
| `selah_test_stepper` (1935 checks) | the whole stepper with the caller's ghost fill and residual as device loops: orders, contract, stage coefficients, telescoping, stages on q |
| `selah_test_stepper_options` (214 checks) | `stage_time`, NaN-filled caller registers (device memory), `dq`, masks |
| `selah_test_stepper_ranks` (4955 checks) | fields of rank 1 to 4 over device storage, through the rank-k fronts: bitwise rank 5, orders, contract, stage coefficients, masks, splittings |
| `selah_test_additive_splitting`, `selah_test_particle_flows`, `selah_test_pushers`, `selah_test_decay`, `selah_test_leapfrog`, `selah_test_companion`, `selah_test_rk_particles`, `selah_test_stage_current`, `selah_test_stage_euler`, `selah_test_nonautonomous` (v0.3.0) | the stepper's fields and the companions in device memory: the additive splitting, the particle sub-flows and pushers, `decay=`, the leapfrog form and its filter, the companion states, the stage currents, the forward-Euler fractions, the stage times ([A6](../accuracy/additive-splitting), [A7](../accuracy/particle-flows), [A8](../accuracy/pushers), [P5](../properties/decay), [A9](../accuracy/leapfrog), [P6](../properties/leapfrog), [C8](./companion), [C9](./stage-currents)) |
| `selah_test_dirk`, `selah_vv_dirk`, `selah_test_imex`, `selah_vv_imex` | the implicit and IMEX stages on device memory: the caller's solve and the fixed-point stages, the low-storage IMEX form against the Butcher form, the observed orders, order reduction, Kaps' and Van der Pol's problems, advection–diffusion by `newton_krylov` and the stiff relaxation (the PDE residuals in private window copies: [B3 of the compiler-bug tracker](https://github.com/szaghi/SELAH/issues/1)) |
| `selah_test_host_instance` (#15 5.1) | a stepper with `on_device=.false.` beside a device stepper: every Runge–Kutta scheme in the Butcher form and five two-register schemes, 3 steps; the host instance within 1000 ε of the device instance (the bitwise count printed); the device instance bitwise the one run alone; `host N`: N steps of the host instance alone, for a profiler |
| `selah_test_golden_device` (2026-12-19) | the golden file ([C4](./golden)) on the device: its 507 lines that run through the device kernels (every `rk <scheme> <form>`, `dirk <scheme> fixed-point`, `firk <scheme> solve`, and v21's 226 `newton` lines), computed with every field in device memory and compared with the same file, by label, to its tolerance (1000 ε relative). The caller's residual is computed on the host from the stage state copied out, so the device runs the stepper's and the Newton kernels and the host program's arithmetic does the rest; in a host build the values are `selah_test_golden`'s, bit for bit |
| `selah_vv_amos` (2026-12-20, RTX 4070 standalone `-DDEV_OAC`) | the 8-block ($32^3$) 3-D oblique Maxwell–Whistler, 9-component GLM-MHD, 3-D viscous Burgers, and 3-D Whistler particle-pusher verification ([AM1](../amos/pde-stages), [AM2](../amos/pic-pushers)) with `FUNDAL` `dev_alloc` fields and `OMPLOOP`/`DEVICEVAR` device loops calling `GIDEON` and `AMOS` `!$acc routine seq` kernels; excluded from `tests-nvf-oac`'s default batch until recorded on the A30 |
| `selah_test_xfail_*` | the expected failures: each stops with its error on the device build too |
| `selah_vv_stability`, the L0 programs | the coefficient checks, built by nvfortran with OpenACC |

The programs that pass host arrays to the kernels or the stepper are excluded from the device build. Their device
twins are listed above.

## Program

```bash
fobis build --mode tests-nvf-oac --varset iac && bash scripts/run_tests.sh   # on a GPU node
# medooza: nothing runs on the login node; the job unpacks a tarball made on WSL
scripts/medooza/make-tarball.sh HEAD selah.tar.gz
scp selah.tar.gz medooza:/ifs/hpc/home/szaghi/selah-tests/
ssh medooza 'sbatch --export=ALL,SELAH_TARBALL=/ifs/hpc/home/szaghi/selah-tests/selah.tar.gz' < scripts/medooza/selah-tests.slurm
```

## Results

| Job (2026-11-17) | Tree | Outcome |
|---|---|---|
| 1368142 | the audit fixes | 14/14 |
| 1368177 | the verification programs | 15/15 |
| 1368190 | the documented tree (the night's last snapshot) | 15/15 |
| 1368457 (2026-11-18) | the stepper on fields of rank 1 to 4 (issue #2, phase 1) | 16/16 |
| 1370967 (2026-11-30) | e57c664, v0.3.0 (issues #3, #4, #5) | 29/29: 23 passed, 6 expected failures |
| 1370970 (2026-11-30) | e57c664, single precision (`tests-nvf-oac-r4`, [C7](./precision)) | 27/27: 21 passed, 6 expected failures |
| 1371406 (2026-12-03) | 919bff3, the FOODIE port's phase 1 (#10, G1) | 34/34: 27 passed, 7 expected failures |
| 1371407 (2026-12-03) | 919bff3, single precision (`tests-nvf-oac-r4`) | 32/32: 25 passed, 7 expected failures |
| 1371415 (2026-12-03) | tree 846144fb1db7, the multistep machinery (#10, G2: the history form, the start-up) | 36/36: 29 passed, 7 expected failures |
| 1371416 (2026-12-03) | tree 846144fb1db7, single precision (`tests-nvf-oac-r4`) | 34/34: 27 passed, 7 expected failures |
| 1371423 (2026-12-03) | d865e0647b84, the explicit multistep schemes (#10, G3) | 38/38: 31 passed, 7 expected failures |
| 1371424 (2026-12-03) | d865e0647b84, single precision (`tests-nvf-oac-r4`) | 36/36: 29 passed, 7 expected failures |
| 1371454 (2026-12-03) | 3de0e6bf2100, the implicit multistep schemes (#10, G4) | 39/39: 32 passed, 7 expected failures |
| 1371455 (2026-12-03) | 3de0e6bf2100, single precision (`tests-nvf-oac-r4`) | 37/37: 30 passed, 7 expected failures |
| 1371466 (2026-12-04) | #11's phase 1 (G1) | 41/41: 34 passed, 7 expected failures |
| 1371467 (2026-12-04) | #11's phase 1, single precision | 39/39: 32 passed, 7 expected failures |
| 1371497 (2026-12-04) | ad274c3b976b, the tableaux of #11's phase 2 (G2) | 41/41: 34 passed, 7 expected failures |
| 1371498 (2026-12-04) | ad274c3b976b, single precision (`tests-nvf-oac-r4`) | 39/39: 32 passed, 7 expected failures |
| 1371509 (2026-12-04) | 54e1f9ed7906, dense output and events (#11, G3) | 43/43: 36 passed, 7 expected failures |
| 1371510 (2026-12-04) | 54e1f9ed7906, single precision (`tests-nvf-oac-r4`) | 41/41: 34 passed, 7 expected failures |
| 1371512 (2026-12-04) | 5b108d37064b, the implicit-stage solvers and the constraints (#11, G4) | 46/46: 39 passed, 7 expected failures |
| 1371513 (2026-12-04) | 5b108d37064b, single precision (`tests-nvf-oac-r4`) | 44/44: 37 passed, 7 expected failures |
| 1371518 (2026-12-04) | 61bbc27aef77, the Nordsieck form (#11, G5) | 47/47: 40 passed, 7 expected failures |
| 1371519 (2026-12-04) | 61bbc27aef77, single precision (`tests-nvf-oac-r4`) | 45/45: 38 passed, 7 expected failures |
| 1371558 (2026-12-04) | 9f4daf5127e7, second-order systems (#11, G6) | 48/48: 41 passed, 7 expected failures |
| 1371559 (2026-12-04) | 9f4daf5127e7, single precision (`tests-nvf-oac-r4`) | 46/46: 39 passed, 7 expected failures |
| 1371594 (2026-12-04) | ff900e92ee3f, the Magnus integrators (#6, G2) | 50/50: 43 passed, 7 expected failures |
| 1371595 (2026-12-04) | ff900e92ee3f, single precision (`tests-nvf-oac-r4`) | 48/48: 41 passed, 7 expected failures |
| 1371794 (2026-12-05) | 1cba78bf5183, the DIRK schemes (#13, G2) | 52/52: 45 passed, 7 expected failures |
| 1371795 (2026-12-05) | 1cba78bf5183, single precision (`tests-nvf-oac-r4`) | 50/50: 43 passed, 7 expected failures |
| 1371887 (2026-12-06) | e75c24ac939d, the IMEX pairs (#13, G3) | 54/54: 47 passed, 7 expected failures |
| 1371888 (2026-12-06) | e75c24ac939d, single precision (`tests-nvf-oac-r4`) | 52/52: 45 passed, 7 expected failures |
| 1371938 (2026-12-06) | e74c2572f125, the low-storage IMEX form and Kennedy and Carpenter's 2019 schemes (before v0.6.0) | 54/54: 47 passed, 7 expected failures |
| 1371939 (2026-12-06) | e74c2572f125, single precision (`tests-nvf-oac-r4`) | 52/52: 45 passed, 7 expected failures |
| 1372717 (2026-12-11) | the Runge–Kutta–Chebyshev form (#14 3.2, its night's step 02): `selah_test_rkc`'s FORM_RKC within $6.0\times10^{-15}$ of the Butcher form | 55/55: 48 passed, 7 expected failures |
| 1372718 (2026-12-11) | the same, single precision (`tests-nvf-oac-r4`): FORM_RKC within $8.9\times10^{-6}$ (500 ε) | 53/53: 46 passed, 7 expected failures |
| 1372734 (2026-12-11) | the RKC verification (#14 3.4, its night's step 04): `selah_vv_rkc`'s orders and stability limits; `selah_test_rkc`'s checksums the host's within $2.8\times10^{-14}$ | 56/56: 49 passed, 7 expected failures |
| 1372735 (2026-12-11) | the same, single precision (`tests-nvf-oac-r4`) | 54/54: 47 passed, 7 expected failures |
| 1372750 (2026-12-11) | the IMEX multistep schemes (#14 2.6, its night's step 06): `selah_test_imex_lmm` on the device | 57/57: 50 passed, 7 expected failures |
| 1372751 (2026-12-11) | the same, single precision (`tests-nvf-oac-r4`) | 55/55: 48 passed, 7 expected failures |
| 1373090 (2026-12-13) | the GPU/HPC audit (#15, its night's step 25): kernels on the caller's queue, `selah_test_host_instance` | 58/58: 51 passed, 7 expected failures |
| 1373091 (2026-12-13) | the same, single precision (`tests-nvf-oac-r4`) | 56/56: 49 passed, 7 expected failures |
| 1373130 (2026-12-13) | OpenMP offload (`tests-nvf-omp`, #15 1.3): every device program through FUNDAL's `DEV_OMP` macros, with FUNDAL#13 and GIDEON#3 fetched | 58/58: 51 passed, 7 expected failures |
| 1373131, 1373132 (2026-12-13) | OpenACC in double and single precision with the same FUNDAL, GIDEON and PENF | 58/58 and 56/56 |
| 1373514 (2026-12-13) | the downwind stage flag (#16 1.2, its night's step 03): `selah_test_downwind` | 59/59: 52 passed, 7 expected failures |
| 1373515 (2026-12-13) | the same, single precision (`tests-nvf-oac-r4`) | 57/57: 50 passed, 7 expected failures |
| 1373516 (2026-12-13) | the same, OpenMP offload (`tests-nvf-omp`); job 1373509 before it failed `selah_test_downwind`, which did not start the device (`dev_init`) | 59/59: 52 passed, 7 expected failures |
| 1373529, 1373531 (2026-12-14) | the downwind verification (#16 1.4, its night's step 05): `selah_test_downwind`'s advection and logistic runs on the device, OpenACC and OpenMP offload; the checksums the host's within $2.2\cdot10^{-14}$ (the two builds bitwise alike) | 59/59 each |
| 1373532 (2026-12-14) | the same, single precision (`tests-nvf-oac-r4`); 1373530 before it failed the order check, which R4P cannot observe (the errors at the rounding) and now skips | 57/57: 50 passed, 7 expected failures |
| 1373757, 1373759 (2026-12-15) | the iteration window of the fully implicit schemes (#17 1.2): `selah_test_firk_window` (the windows, the update against each family's Padé approximant) and its two expected failures, OpenACC and OpenMP offload | 62/62 each: 53 passed, 9 expected failures |
| 1373758 (2026-12-15) | the same, single precision (`tests-nvf-oac-r4`) | 60/60: 51 passed, 9 expected failures |
| 1373763, 1373765 (2026-12-15) | the fully implicit schemes' verification (#17 1.3): `selah_vv_firk`, the caller's Newton through the window on the device's registers; its 14 checksums (each case's final state, 17 digits) nvfortran's host build bit for bit and gfortran's and ifx's within $4.3\cdot10^{-16}$ relative, the OpenMP-offload build and the RTX 4070 the OpenACC one bit for bit | 63/63 each: 54 passed, 9 expected failures |
| 1373764 (2026-12-15) | the same, single precision (`tests-nvf-oac-r4`) | 61/61: 52 passed, 9 expected failures |
| 1373796, 1373798 (2026-12-15) | SELAH's solve of the fully implicit stages (#17 2.2): `newton_firk_update` for every scheme, width and layout against the coupled $sm \times sm$ system (`selah_test_newton`), and `selah_test_xfail_firk_solve`, OpenACC (built with the device compiler's report: the kernels' footprints, [Performance](/reference/performance#the-fully-implicit-solve)) and OpenMP offload | 64/64 each: 54 passed, 10 expected failures |
| 1373797 (2026-12-15) | the same, single precision (`tests-nvf-oac-r4`) | 62/62: 52 passed, 10 expected failures |
| 1373825, 1373827 (2026-12-15) | SELAH's solve verified (#17 2.3): `selah_vv_firk`'s cases with `solve_iteration` on the device's registers and the two solves in lockstep; its 28 checksums within $1.9\cdot10^{-16}$ of nvfortran's host build and $4.3\cdot10^{-16}$ of gfortran's and ifx's, the OpenMP-offload build the OpenACC one bit for bit | 64/64 each: 54 passed, 10 expected failures |
| 1373826 (2026-12-15) | the same, single precision (`tests-nvf-oac-r4`) | 62/62: 52 passed, 10 expected failures |
| 1373855, 1373866 (2026-12-15) | #17's G2 tree (golden v19, the stale-dt test of `selah_vv_firk`), OpenACC and OpenMP offload; the OpenMP-offload job 1373857 before it ran past its time limit on gnode02 (36 of 64 passed, none failed), the rerun passed on gnode01 | 64/64 each: 54 passed, 10 expected failures |
| 1373856 (2026-12-15) | the same, single precision (`tests-nvf-oac-r4`) | 62/62: 52 passed, 10 expected failures |
| 1373934, 1373936 (2026-12-16) | the fully implicit interface sized by `FIRK_MAX_STAGES` (#19 0.1), OpenACC (with the device compiler's report: the 28 kernels' registers and frames the base's) and OpenMP offload; `selah_vv_firk`'s checksums the base's (1373855, 1373866) bit for bit | 64/64 each: 54 passed, 10 expected failures |
| 1373935 (2026-12-16) | the same, single precision (`tests-nvf-oac-r4`), its checksums job 1373856's bit for bit | 62/62: 52 passed, 10 expected failures |
| 1373939, 1373941 (2026-12-16) | the four-stage `gauss-4`, `radau-iia-4` and `lobatto-iiic-4` with the caller's solve (#19 1.1, 1.2): `selah_vv_firk`'s eight new checksums within $1.9\cdot10^{-16}$ of gfortran's host build, the others the base's bit for bit, OpenMP offload OpenACC's bit for bit | 64/64 each: 54 passed, 10 expected failures |
| 1373940 (2026-12-16) | the same, single precision (`tests-nvf-oac-r4`) | 62/62: 52 passed, 10 expected failures |
| 1373960, 1373962 (2026-12-16) | SELAH's four-stage solve (#19 2.2): `newton_firk_update` with two complex blocks for every four-stage scheme, width and layout against the coupled $4m \times 4m$ system (`selah_test_newton`), OpenACC (with the device compiler's report: no frame at widths 1 to 5, [Performance](/reference/performance#the-fully-implicit-solve)) and OpenMP offload | 64/64 each: 54 passed, 10 expected failures |
| 1373961 (2026-12-16) | the same, single precision (`tests-nvf-oac-r4`) | 62/62: 52 passed, 10 expected failures |
| 1373964 (gnode01), 1373975 (gnode11) (2026-12-16) | SELAH's four-stage solve verified (#19 2.3): `selah_vv_firk`'s four-stage cases with `solve_iteration` and the lockstep of `radau-iia-4` (3.9e-15, 5.6e-17); its 44 checksums within $4.3\cdot10^{-16}$ of gfortran's host build, OpenMP offload OpenACC's bit for bit | 64/64 each: 54 passed, 10 expected failures |
| 1373974 (gnode16, 2026-12-16) | the same, single precision (`tests-nvf-oac-r4`) | 62/62: 52 passed, 10 expected failures |
| 1374072 (gnode21, 2026-12-17) | the real Newton block through the unrolled elimination (`selah_kernel_newton_lu.INC`), OpenACC with the device compiler's report: no frame at widths 1 to 5 ([Performance](/reference/performance#the-newton-block-unrolled)); every `selah_vv_*` log job 1374000's bit for bit | 64/64: 54 passed, 10 expected failures |
| 1374073 (gnode21, 2026-12-17) | the same, single precision (`tests-nvf-oac-r4`) | 62/62: 52 passed, 10 expected failures |
| 1374087 (gnode23, 2026-12-17) | exact Newton blocks of widths 6, 7 and 8 (`selah_test_newton` with width 7), OpenACC with the device compiler's report: no frame up to width 8, at most 226 registers; every `selah_vv_*` log job 1374072's bit for bit | 64/64: 54 passed, 10 expected failures |
| 1374092 (gnode23, 2026-12-17) | the same, single precision (`tests-nvf-oac-r4`) | 62/62: 52 passed, 10 expected failures |
| 1374103 (gnode23, 2026-12-17) | exact Newton blocks of widths 9 to 14 (`selah_test_newton` at every width 1 to 16), OpenACC with the device compiler's report: no frame at width 9, 56 to 1,648 B at 10 to 14; every `selah_vv_*` log job 1374087's bit for bit | 64/64: 54 passed, 10 expected failures |
| 1374104 (gnode23, 2026-12-17) | the same, single precision (`tests-nvf-oac-r4`) | 62/62: 52 passed, 10 expected failures |
| 1375357, 1375359 (gnode01, 2026-12-19) | the golden file on the device: `selah_test_golden_device`'s 507 lines of golden v21 (every `rk` and `dirk ... fixed-point` line, the `firk` solves, the 226 `newton` lines) computed with device fields, OpenACC and OpenMP offload: 10374 of 16224 values bitwise, the worst $2.2\cdot10^{-14}$ relative (nvfortran's host build: $2.2\cdot10^{-14}$ on the whole file), the two builds alike | 65/65 each: 55 passed, 10 expected failures |
| 1375358 (gnode01, 2026-12-19) | the same, single precision (`tests-nvf-oac-r4`): 10332 of 16224 values bitwise, the worst $8.9\cdot10^{-6}$ | 63/63: 53 passed, 10 expected failures |

The Runge–Kutta–Chebyshev form (#14 3.2) first ran on the device in jobs 1372717 and 1372718 on gnode01 (NVIDIA A30,
driver 575.51.03) on 2026-12-11: 55/55 and, in single precision, 53/53; the RTX 4070 passed 55/55 and 53/53 on the
same code the same day. Its verification (#14 3.4) ran in jobs 1372734 and 1372735 (NVIDIA A30,
driver 575.51.03) on 2026-12-11: 56/56 and, in single precision, 54/54. The IMEX multistep schemes (#14 2.6) ran in
jobs 1372750 and 1372751 (NVIDIA A30,
driver 575.51.03) on 2026-12-11: 57/57 and, in single precision, 55/55. The audit of #15 (the caller's queue, the host
stepper) ran in jobs 1373090 and 1373091 (NVIDIA A30, driver 545.23.08) on 2026-12-13: 58/58 and, in single
precision, 56/56. The OpenMP-offload build (`tests-nvf-omp`, nvfortran `-mp=gpu -DDEV_OMP`) first ran in job 1373130
on 2026-12-13: 58/58, as on the RTX 4070 with `OMP_TARGET_OFFLOAD=MANDATORY`. With `selah_test_downwind` (#16 1.2)
the three builds ran in jobs 1373514, 1373515 and 1373516 (NVIDIA A30, driver 575.51.03) on 2026-12-13: 59/59,
57/57 and 59/59. Its verification (#16 1.4, the advection and logistic runs through dev_alloc'd fields and device
kernels) ran on the NVIDIA A30 in jobs 1373529 (OpenACC) and 1373531 (OpenMP offload) on 2026-12-14: 59/59 each, the checksums after
400 steps at $C$ and the logistic errors within $2.2\cdot10^{-14}$ of the host's, the two device builds bitwise
alike; in single precision job 1373532 (NVIDIA A30) passed 57/57. A section passed to GIDEON's `acc routine seq` inside the device loop failed in single precision
(misaligned address, job 1373525): the kernel fills a private window element by element (B3 of the
[compiler-bug tracker](https://github.com/szaghi/SELAH/issues/1)). The iteration window of the fully implicit
schemes (#17 1.2) ran on the NVIDIA A30 (driver 545.23.08) in jobs 1373757 (OpenACC) and 1373759 (OpenMP offload) on
2026-12-15: 62/62 each; in single precision job 1373758 (NVIDIA A30) passed 60/60. Their verification (#17 1.3,
`selah_vv_firk`) ran on the NVIDIA A30 in jobs 1373763 (OpenACC) and 1373765 (OpenMP offload) on 2026-12-15: 63/63
each, the checksums the host's within $4.3\cdot10^{-16}$ (G1 asks $10^{-13}$); in single precision job 1373764
(NVIDIA A30) passed 61/61. SELAH's solve of the coupled stages (#17 2.2, `newton_firk_update`) ran on the NVIDIA A30
(driver 575.51.03) in jobs 1373796 (OpenACC) and 1373798 (OpenMP offload) on 2026-12-15: 64/64 each; in single
precision job 1373797 (NVIDIA A30) passed 62/62. The golden file on the device (`selah_test_golden_device`) ran on the
NVIDIA A30 (driver 575.51.03) in jobs 1375357 (OpenACC) and 1375359 (OpenMP offload) on 2026-12-19: 65/65 each; in
single precision job 1375358 (NVIDIA A30) passed 63/63. The RTX 4070 (`--varset wsl`, driver 610.88) passed 65/65 and
63/63 on the same code the same day, `selah_test_golden_device`'s counts the A30's.

The checks added on 2026-11-18 (the stage window and the stage coefficients, `selah_test_stepper` 248 → 314; the
fields of rank 1 to 4, `selah_test_stepper_ranks`, 848) ran on an NVIDIA GeForce RTX 4070 (WSL,
`tests-nvf-oac --varset wsl`, cc89) and on the A30 in job 1368457: 16/16. The v0.3.0 programs ran on the RTX 4070
first (2026-11-29, the tree of issue #3: 29/29), then on the A30 in job 1370967.

Job 1370967 ran on gnode01 (NVIDIA A30, driver 575.51.03), every program of the device build:

`selah_test_adam_parity`, `selah_test_additive_splitting`, `selah_test_companion`, `selah_test_decay`,
`selah_test_device_adam`, `selah_test_device_kernels`, `selah_test_fundal`, `selah_test_kinds`, `selah_test_leapfrog`,
`selah_test_nonautonomous`, `selah_test_particle_flows`, `selah_test_pushers`, `selah_test_rk_particles`,
`selah_test_schemes`, `selah_test_splittings`, `selah_test_stage_current`, `selah_test_stage_euler`,
`selah_test_stepper`, `selah_test_stepper_options`, `selah_test_stepper_ranks`, `selah_test_storage`,
`selah_test_tableau_forms`, `selah_vv_stability`, and the expected failures `selah_test_xfail_additive_backward`,
`selah_test_xfail_dq_form`, `selah_test_xfail_form`, `selah_test_xfail_leapfrog_decay`, `selah_test_xfail_leapfrog_dt`,
`selah_test_xfail_registers`. Job 1370970 ran the single-precision build (`tests-nvf-oac-r4`), which leaves out
ADAM's reference programs (`selah_test_adam_parity`, `selah_test_device_adam`): the other 27. The same 27 passed on the RTX 4070
(`tests-nvf-oac-r4 --varset wsl`, driver 610.88) the same day. The double-precision build of the v0.3.0 code
(`tests-nvf-oac --varset wsl`) passed there 29/29, the same 29 programs as job 1370967.

The FOODIE port's phase 1 (#10) added `selah_test_embedded`, `selah_vv_embedded`, `selah_test_lssp`,
`selah_test_foodie_names` and the expected failure `selah_test_xfail_step_error` to the device build. Jobs 1371406
and 1371407 ran it on gnode01 (NVIDIA A30, driver 575.51.03) on 2026-12-03: 34/34 and, in single precision, 32/32.
The same day the RTX 4070 (`--varset wsl`, driver 610.88) passed 34/34 and 32/32. The first runs of that tree had
found what the host builds of gfortran had not: `selah_test_embedded` crashed every nvfortran build (an absent
optional pointer passed on, which nvfortran's copy-in dereferences), and compared the error estimate with its host
reference bitwise, which the GPU's rounding of a sum that cancels does not give; both are fixed in the test.

The FOODIE port's phases 2 and 3 (#10) added `selah_test_lmm`, `selah_test_history`, `selah_test_lmm_ssp` and
`selah_test_msrk`: the multistep form's rings, its start-up and its stages on the device. Jobs 1371423 and 1371424 ran
it on gnode01 (NVIDIA A30, driver 575.51.03) on 2026-12-03: 38/38 and, in single precision, 36/36; the RTX 4070 passed
38/38 and 36/36 the same day. The first runs of that tree (jobs 1371419 and 1371420) had stopped `selah_test_lmm_ssp`
and `selah_test_msrk` with a segmentation fault: their one-cell state was a host array, which a device build's kernels
cannot take; it is device memory now, as in the other device tests.

The phase 4 (#10) added `selah_test_fixed_point`: the fixed-point stages (the explicit part, the in-place iterations,
a caller's Newton step through `stage_gamma`) on the device, its state in device memory from the start. Jobs 1371454
and 1371455 ran it on gnode01 (NVIDIA A30, driver 575.51.03) on 2026-12-03: 39/39 and, in single precision, 37/37;
the RTX 4070 passed 39/39 and 37/37 the same day.

#11's phase 1 added `selah_test_step_control` and `selah_test_fsal`, and the per-component tolerances of
`selah_test_embedded` and `selah_test_stepper_ranks`: the controllers, the starting step's probe through the stepper,
the residuals reused across steps and the error estimate's second kernel on the device. Jobs 1371466 and 1371467 ran
them on gnode01 (NVIDIA A30, driver 575.51.03) on 2026-12-04: 41/41 and, in single precision, 39/39; the RTX 4070
passed 41/41 and 39/39 the same day. The first-same-as-last run is bitwise the run evaluating every stage on the device
too. The host matrix of that night found what the device had not: nvfortran passes the hidden length of a character
argument wrong when an optional dummy procedure is absent (the test's integrator no longer has one), and the two
kernels of the error estimate round its cancelling sum each its own way with nvfortran and under OpenMP (the tests
compare them to that rounding).

#11's phase 2 added 45 tableaux to every test that loops over the catalogue, the low-storage error estimate of
`ssp-43` (its fused stage kernel and its reduction) and the second estimate of `dopri-853` and `bs-54`. Jobs 1371497
and 1371498 ran the night's last tree on gnode01 (NVIDIA A30, driver 575.51.03) on 2026-12-04: 41/41 and, in single
precision, 39/39; the RTX 4070 passed 41/41 and 39/39 the same day. The low-storage estimate equals the Butcher form's
on the device to the rounding of its cancelling sum, and `reject_step` restores $q^n$ bitwise. The run of an earlier
tree (job 1371489) failed `selah_test_rk_particles` on `shanks-7b`. With nvfortran its imaginary-axis bound came out
0: its $R(z)$ agrees with $e^z$ to $z^8$, one order beyond its own, so a coefficient of $\lvert R(iy)\rvert^2 - 1$ is
0 and its computed sign was the compiler's. `imag_axis_bound` now treats such a coefficient as 0.

#11's phase 3 added `selah_test_dense` and `selah_test_events`: the continuous extension and Hermite's cubic through
the stage-state kernel, `ab-k`'s interpolant through the residual ring, an adaptive run whose steps are bitwise the
same with 100 output times, and the event locator's trial points on the device's dense output. Jobs 1371509 and 1371510 ran
the night's G3 tree on gnode01 (NVIDIA A30, driver 575.51.03) on 2026-12-04: 43/43 and, in single precision,
41/41; the RTX 4070 passed 43/43 and 41/41 the same day. The host matrix of that night found what the
device had not: with nvfortran an output time's fraction of the step, `(t_out - t)/dt`, rounded past 1, which
`dense_output` refused; a fraction within 64 ε past 0 or 1 is now that end.

#11's phase 4 added `selah_test_newton`, `selah_test_newton_krylov` and `selah_test_constraints`, and Anderson's
acceleration to `selah_test_fixed_point`: the per-cell LU of the block Newton in one device kernel, Anderson's and
GMRES's sums as device reductions with the least-squares and Hessenberg work on the host, the 2-D heat equation at 100
times the explicit bound by Newton–GMRES (6.1e-13 from the dense direct solve, as on the host), and the constraint's
min reduction. Jobs 1371512 and 1371513 ran the night's G4 tree on gnode01 (NVIDIA A30, driver 575.51.03) on
2026-12-04: 46/46 and, in single precision, 44/44; the RTX 4070 passed 46/46 and 44/44 the same day.

#11's phase 5 added `selah_test_nordsieck`, and the Nordsieck form's BDF to `selah_test_newton_krylov`: the Pascal
prediction and the correction with every column in a cell's private storage, the rescaling, the error sums and the
order selection's runs, the stability cap on an advection and the stability-limit detection on a damped
oscillator, all on the device. Jobs 1371518 and 1371519 ran the night's G5 tree on gnode01 (NVIDIA A30, driver
575.51.03) on 2026-12-04: 47/47 and, in single precision, 45/45; the RTX 4070 passed 47/47 and 45/45 the same day.
The polynomials of degree 11 and 12 come out within 24 and 102 eps on the RTX (2.4 on the host with gfortran): the
13-term Pascal sums round the device's way through 30 rescalings.

#11's phase 6 added `selah_test_nystrom`: the Runge–Kutta–Nyström stages and update, the embedded estimate, the
Störmer and Cowell two-step sums over their ring of forces, all on the device. Jobs 1371558 and 1371559 ran the
night's G6 tree on gnode01 (NVIDIA A30, driver 575.51.03) on 2026-12-04: 48/48 and, in single precision, 46/46;
the RTX 4070 passed 48/48 and 46/46 the same day. The A30's tree, 9f4daf5127e7, differs from the snapshot
496847c8d3a3 the RTX ran in comments only.

#6 added `selah_test_magnus` and `selah_vv_magnus`: the dense per-cell action (the Padé approximant of each cell's
block in one kernel, its $16 \times 16$ work arrays private to the thread), the Krylov action's basis, sums and
combinations, the orders of the seven schemes and the norm, all on the device. Jobs 1371594 and 1371595 ran the
night's last tree on gnode02 (NVIDIA A30, driver 560.28.03) on 2026-12-04, the tree ff900e92ee3f: 50/50 and, in single
precision, 48/48; the RTX 4070 passed 50/50 and 48/48 on the same tree the same day. The Krylov case agrees with the host to
$10^{-16}$ (the device's sums in another order).

#12 (2.1, 2.2) changed the dense action's kernel: the Padé degree from the block's norm, and the work arrays sized to
the block's class, a kernel each for blocks of at most 4, 8 and 16 in each layout. `selah_test_magnus` checks every
degree near its threshold and a block at each class's bounds (4, 5, 8, 9, 16). The RTX 4070 passed it, with
`selah_vv_magnus`, on the tree of 2.2, and the A30 ran the whole device suite of that tree on gnode01 on 2026-12-14:
jobs 1373579 (59/59) and 1373580 (single precision, 57/57).

#12 2.4 added, for the OpenACC device only, a kernel per exact block size 2 to 5 (the cell's matrices in registers).
`selah_test_magnus` checks a general and a skew block of every size 2 to 9 and 16, so each kernel runs on the device.
The RTX 4070 passed it, with `selah_vv_magnus`, and the A30 ran the whole device suite of 2.4's tree on 2026-12-14:
jobs 1373660 (59/59) and 1373661 (single precision, 57/57); a first version with sizes up to 8 passed too (1373655,
59/59; 1373656, 57/57).

#13 added `selah_test_dirk` and `selah_vv_dirk`: the diagonally implicit stages (the stage state $E_i$, its copy, the
recovered derivative, the fixed-point iterations' axpy), `newton_solver` in each implicit stage, the embedded
estimates and the Prothero–Robinson errors, all on the device. Jobs 1371794 and 1371795 ran the night's tree
1cba78bf5183 on gnode02 (NVIDIA A30, driver 560.28.03) on 2026-12-05: 52/52 and, in single precision, 50/50; the RTX 4070
(driver 610.88) passed 52/52 and 50/50 on the same tree the same day.

#13's phase 3 added `selah_test_imex` and `selah_vv_imex`: the IMEX stages (the interleaved stage state over both
tableaux' derivatives, the two residual registers, the recovered $K^{\mathrm I}$), the conservation of a flux form with
each part's own weight, the pairs' orders, Kaps' problem, Van der Pol, advection–diffusion through a preconditioned
`newton_krylov` and a stiff relaxation through `newton_solver`, all on the device. The PDE cases first failed there:
nvfortran 26.9's OpenACC build, given a section of a `deviceptr` array as the actual argument of an `acc routine`
(GIDEON's operators, `y(1,ic-1:ic+1,2,2,1)`), lost the routine's write to the `private` scalar it returns, so each
residual stayed zero; the test passes the window through a private copy ([B3 of the compiler-bug
tracker](https://github.com/szaghi/SELAH/issues/1), with a reproducer free of SELAH). Jobs 1371887 and 1371888 ran the night's tree e75c24ac939d on gnode01
(NVIDIA A30, driver 575.51.03) on 2026-12-06: 54/54 and, in single precision, 52/52; the RTX 4070 (driver 610.88)
passed 54/54 and 52/52 on the same tree the same day.
The low-storage IMEX form (#13's 4.1) and Kennedy and Carpenter's 2019 pairs and ESDIRKs first ran on the device in
jobs 1371938 and 1371939, the tree e74c2572f125 on gnode01 (NVIDIA A30, driver 575.51.03) on 2026-12-06: 54/54 and,
in single precision, 52/52; the RTX 4070 passed 54/54 and 52/52 on the same code the same day.
#13's 4.2 timed an SDIRK3 and an ARK3 step on the A30, each implicit stage solved by two `newton_solver` 5 × 5
updates: through the stepper and by hand within 0.1 %, the stepper's own kernels at 465 and 539 GB/s
([Performance](/reference/performance#the-implicit-and-imex-stages), jobs 1371903 and 1371904).

## Findings

- Every device check passes. The kernels agree with ADAM's FNL kernels bitwise on the device too.
- The documentation's examples run on the host ([Tutorial 9](/tutorial/09-gpu)). The device behaviour is verified
  here.
