---
title: 9. On the GPU
---

# 9. On the GPU

**Goal:** run chapter 4's solver on device memory: the field allocated through FUNDAL, the caller's loops written with
FUNDAL's portable directives, the stepper calls unchanged.

SELAH runs on the GPU through [FUNDAL](https://github.com/szaghi/FUNDAL):
- every kernel is written once, with FUNDAL's portable directives;
- the stepper allocates its registers with `dev_alloc`.

In an OpenACC build both live in device memory. The caller does the same with its own field, and nothing crosses the
bus during a step.

## The field on the device

<<< @/examples/snippets/gpu-field.F90{fortran}

## The caller's loops

The caller's ghost fill and residual become device loops, written with the same macros SELAH uses
(`fundal.H`: `DEVICEVAR` for OpenACC, `DEVICEPTR`/`OMPLOOP` for OpenMP; on the host they become plain loops). The
residual's stencil is GIDEON's `gideon_fd_d1_c2`, callable inside the device loop (`!$acc routine seq`) on a private
three-cell window:

<<< @/examples/snippets/gpu-kernels.F90{fortran}

The step itself is chapter 4's, unchanged, called with the device array `q_d`.

## Building it for the GPU

No fobos mode builds SELAH as an OpenACC library today. `static-nvf` is a host build (nvfortran without `-acc` or
`DEV_OAC`): its kernels are host loops, and a device program linked against it would hand them device addresses. The
OpenACC builds are the test modes (`tests-nvf-oac`, and `tests-nvf-oac-r4` in single precision), which compile SELAH's
sources and the test programs together with `-acc -gpu=<cc> -DDEV_OAC -DCOMPILER_NVF -DFUNDAL_NO_MPI`; the
`--varset` sets the compute capability:

```bash
fobis build --mode tests-nvf-oac --varset cc80    # cc80, cc89, cc90, or iac (medooza's A30, CUDA 12.9)
bash scripts/run_tests.sh                         # on a node with the GPU
```

A program of your own does the same: it compiles SELAH's `src/lib` with its own sources and those flags. An OpenACC
library mode is a planned follow-up of issue #7 (decision D4).

## Running it

The documentation is built on the host, so this is the host build's output; the device build prints the same error.
The device runs are verified separately on an NVIDIA A30 ([C5](/verification/contracts/device)).

<<< @/examples/output/gpu.txt{text}

## What you learned

- The field is a FUNDAL array (`dev_alloc`, `dev_memcpy_to_device`): device memory in an OpenACC build, host memory
  otherwise.
- The stepper's registers and kernels live on the device with it; the step loop is chapter 4's.
- The caller's loops are device loops, written with `fundal.H`'s macros; GIDEON's stencil runs inside them.
- One copy back to the host, at the end.

Reference: [Installation: backends](/guide/installation#backends), [Cookbook: performance](/cookbook/performance).

## Try this

These run in the host build, as the documentation does.

- **Chapter 4's numbers.** Set `NSTEPS=8`, then `NSTEPS=32`: the errors are 8.933E-06 and 3.488E-08, chapter 4's at
  the same step counts (16 steps gives its 5.581E-07 already).
- **Two registers on the device.** Initialise with `SCHEME_SSP_104, FORM_KETCHESON_2R` and take `u_d => q_d` when
  `stage_state_is_q(k)` (chapter 5). The error is 6.702E-08, the digits of ssp-104 in its Butcher form, with 2
  registers instead of 11.
- **Host threads.** Add `-fopenmp` to the compile line of the [tutorial's index](/tutorial/#building-the-examples). On the host,
  `fundal.H` turns the two caller loops into `!$omp parallel do`; with `OMP_NUM_THREADS=4` the program prints the same
  5.581E-07.

## Pitfalls

- **Device pointers read from the host.** On a GPU, `q_d`, `stage_state()` and `rhs_register()` are device addresses.
  Read and write them only inside device loops or through FUNDAL's copies (`dev_memcpy_to_device`,
  `dev_memcpy_from_device`), never element by element from the host. Fix: copy back once, as the program does after
  the time loop.
- **A device program linked against a host library.** `static-nvf` is a host build: its kernels are host loops, and a
  device program linked against it hands them device addresses. Fix: compile SELAH's `src/lib` with your sources and
  the OpenACC flags, as the test modes do.
- **Strided or host coefficients.** Coefficient arrays passed to the kernels must be device arrays too, and
  contiguous: a device kernel receives its arrays by address (`deviceptr`). Fix: drive the kernels through the
  stepper, which keeps its coefficients on the device, or pass contiguous device copies (chapter 1).

<details><summary>The whole program</summary>

<<< @/examples/snippets/gpu.F90{fortran}

</details>

Next: [10. Production](./10-production).
