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

`static-nvf-oac` builds SELAH as an OpenACC library: nvfortran with `-acc -gpu=$GPU_CC -DDEV_OAC -DCOMPILER_NVF
-DFUNDAL_NO_MPI`, into `lib/nvf/static-oac/`. Its kernels are device loops and the stepper's registers device memory.
The residual calls GIDEON's stencil inside a device loop, so GIDEON needs a device build too:
`static-gideon-nvf-oac` compiles GIDEON alone into `lib/nvf/static-gideon-oac/`, with PENF taken from
`static-nvf-oac`'s modules. Build it second, with the same varset:

```bash
fobis fetch                                            # PENF, FUNDAL and GIDEON into src/third_party
fobis build --mode static-nvf-oac --varset cc89        # lib/nvf/static-oac/libselah.a and its modules
fobis build --mode static-gideon-nvf-oac --varset cc89 # lib/nvf/static-gideon-oac/libgideon.a: GIDEON only
nvfortran -acc -gpu=cc89 -DDEV_OAC -DCOMPILER_NVF -DFUNDAL_NO_MPI \
          -I lib/nvf/static-oac/mod -I lib/nvf/static-gideon-oac/mod -I src/third_party/FUNDAL/src/lib \
          docs/examples/src/gpu.F90 lib/nvf/static-gideon-oac/libgideon.a lib/nvf/static-oac/libselah.a -o gpu
./gpu                                                  # on the machine with the GPU
```

- **`-acc -gpu=cc89`** compiles the program's two loops for the device and links the OpenACC runtime. The compute
  capability is the library's: the varset's `$GPU_CC` ([Installation](/guide/installation#build-modes)), `cc80` for
  an A100 or an A30; on medooza, `--varset iac` and `-gpu=cc80,cuda12.9`.
- **`-DDEV_OAC -DCOMPILER_NVF`** turn `fundal.H`'s macros in those loops into OpenACC directives, the library's
  backend, and compile the call to `dev_init`; `-DFUNDAL_NO_MPI` as in the library.
- **`libgideon.a` before `libselah.a`:** GIDEON's objects use PENF's, which `libselah.a` carries.
- **Relocatable device code** (`-gpu=rdc`) is nvfortran's default, and this program needs it: its device loop calls
  `gideon_fd_d1_c2`, compiled in another archive. Do not add `-gpu=nordc`.

The one-line installer builds the same library with `--acc cc89`, and its pkg-config file carries `-acc -gpu=cc89`
([Installation: OpenACC](/guide/installation#the-openacc-library)).

## Running it

The documentation is built on the host, so this is the host build's output (`scripts/docs_examples.sh`, gfortran):

<<< @/examples/output/gpu.txt{text}

The device build prints the same line. On the development machine's GeForce RTX 4070 (nvfortran 26.9, driver 610.88,
`--varset wsl`, that is `cc89`), on 2026-12-01, the commands above printed:

```text
$ ./gpu
error at t = 0.25:  5.581E-07
```

With `NV_ACC_NOTIFY=1` the same run lists its kernel launches: SELAH's kernels (`selah_kernel_*.INC`), FUNDAL's
device allocation, and the program's `fill_ghosts` and `residual`. On medooza's A30,
`scripts/medooza/selah-lib.slurm` builds the library and the program the same way and checks the same line.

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

- **The caller's queue.** Initialise the stepper with `queue=1_I4P` and put `async(1)` on the two caller loops. The step's launches stop waiting for each other: on a small field, where a step is launch-bound, it runs
  faster, and the error is the same 5.581E-07 ([Kernels](/reference/kernels#where-the-kernels-run-on-which-queue)).
  Add `!$acc wait(1)` before the final copy back.

## Pitfalls

- **Device pointers read from the host.** On a GPU, `q_d`, `stage_state()` and `rhs_register()` are device addresses.
  Read and write them only inside device loops or through FUNDAL's copies (`dev_memcpy_to_device`,
  `dev_memcpy_from_device`), never element by element from the host. Fix: copy back once, as the program does after
  the time loop.
- **A device program linked against a host library.** `static-nvf` is a host build: its kernels are host loops, and a
  device program linked against it hands them device addresses. Fix: link `static-nvf-oac`'s library, built with the
  `-gpu=` of your program.
- **Two copies of PENF in the device link.** `nvlink error : Multiple definition of
  '_penf_global_parameters_variables_21'`: a second archive carries its own PENF, as a GIDEON library built with its
  PENF does. The host linker takes the first copy and ignores the other; the device linker refuses the duplicate.
  Fix: `libselah.a` carries PENF (and FUNDAL), so link no other copy of it: `static-gideon-nvf-oac` leaves PENF out for
  this reason.
- **Strided or host coefficients.** Coefficient arrays passed to the kernels must be device arrays too, and
  contiguous: a device kernel receives its arrays by address (`deviceptr`). Fix: drive the kernels through the
  stepper, which keeps its coefficients on the device, or pass contiguous device copies (chapter 1).

<details><summary>The whole program</summary>

<<< @/examples/snippets/gpu.F90{fortran}

</details>

Next: [10. Production](./10-production).
