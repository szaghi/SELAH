---
title: Installation
icon: cpu-gpu
---

# Installation

SELAH is a Fortran library (`libselah.a` or `libselah.so`, `use selah`). There are three ways to get it:

1. the one-line installer, which builds a release into `~/.local` and writes a pkg-config file;
2. a build with FoBiS, from the sources or as a dependency of your project;
3. fpm, as a dependency of your project.

Then [check the install](#check-the-install), [run the tests](#run-the-tests), and go on to the
[Quick start](./quickstart).

## Requirements

| | Needed | Notes |
|---|---|---|
| **Fortran compiler** | Fortran 2018: gfortran 16.2.0, nvfortran 26.9 (NVIDIA HPC SDK) or Intel ifx (oneAPI 2026.2) | The versions of the CI's toolchain images (`gnu-16.2`, `nvhpc-26.9`, `oneapi-2026.2`), which build and run the tests on every push ([Where it runs](#where-it-runs)). gfortran 16.2.0 and nvfortran 26.9 are also the development toolchains. Older versions are not tested. |
| **Operating system** | Linux | The CI runs in Linux images; development is on Linux (WSL 2) and on a Linux cluster. macOS and Windows are not tested. |
| **Build system** | [FoBiS](https://github.com/szaghi/FoBiS) 3.8+ (`fobis`) or [fpm](https://fpm.fortran-lang.org) | On the development machine: FoBiS 3.19.2 and fpm 0.13.0; the release check of v0.3.0 installed with FoBiS 3.16.9 and fpm 0.13.0. The one-line installer installs FoBiS itself when it is missing (a private virtual environment, Python 3.11+). No CMake or make build is shipped: the repository and the release tarball carry `fobos` and `fpm.toml` only. |
| **Dependencies** | none to install | [PENF](https://github.com/szaghi/PENF) (the kinds) and [FUNDAL](https://github.com/szaghi/FUNDAL) (device memory, the portable loop directives) are compiled into SELAH's library. [GIDEON](https://github.com/szaghi/GIDEON) (the space operators) and [AMOS](https://github.com/szaghi/AMOS) (the external 3-D analytical and manufactured V&V oracles) serve the tests and the documentation examples only; SELAH's library never compiles them (`static-gideon-gnu` and `static-gideon-nvf-oac` build GIDEON for the examples). `fobis fetch` clones all four into `src/third_party/`, fpm fetches them itself, and the release tarball carries them. |
| **GPU** (optional) | an NVIDIA GPU and nvfortran 26.9 with OpenACC | The OpenACC library `static-nvf-oac` ([The OpenACC library](#the-openacc-library)), and the OpenACC test and benchmark modes ([Build modes](#build-modes)). |

## Where it runs

The last recorded run of the test suite on each toolchain and backend. A cell gives the programs that passed out of
those the build has: the expected failures count as passed when they stop with their error.

<SelahRuns />

The records behind the cells:

1. **gfortran, host R8P and R4P:** 2026-12-20, on the development machine: the night gate of the AMOS external-oracle
   V&V suite (`selah_vv_amos`), `76/76 passed` and `72/72 passed`.
2. **nvfortran and ifx, host R8P and R4P:** 2026-12-20, on the development machine, the same tree:
   `tests-nvf` and `tests-intel` printed `76/76 passed`, `tests-nvf-r4` and `tests-intel-r4` `72/72 passed`. CI's
   `Matrix` workflow runs the three compilers in both precisions on every push; it passed on e74c257 (run
   47635097269).
3. **A30, R8P:** 2026-12-19, medooza job 1375357 (the code of the device golden test): 55 passed, 10 expected failures ([C5 Device](/verification/contracts/device)).
4. **A30, R4P:** 2026-12-19, medooza job 1375358 (the same code): 53 passed, 10 expected failures
   ([C7 Precision](/verification/contracts/precision)).
5. **RTX 4070:** 2026-12-20, the development machine (`--varset wsl`, driver 610.88), the night gate of the AMOS external-oracle V&V suite:
   R8P 65/65 and R4P 63/63 (plus standalone OpenACC `-DDEV_OAC` `selah_vv_amos` verified on device, [C5 Device](/verification/contracts/device)).
6. **gfortran, host OpenMP:** 2026-12-20, on the development machine: 76/76 with 4 threads. Up to v0.3.0
   `selah_test_companion` failed some of its bitwise checks from 3 threads on: its own sums over the particles were
   OpenMP reductions, whose partial sums combine in an order that depends on the threads. They are now sequential
   ([issue #9](https://github.com/szaghi/SELAH/issues/9)), and CI's matrix runs this mode with 4 threads. With as many
   threads as the machine has hardware threads, gfortran's waiting threads spin: on this 8-core, 16-thread machine the
   program takes 583 s at 16 threads, 2.2 s at 8, and 12.5 s at 16 with `OMP_WAIT_POLICY=passive`.
7. **LFortran:** 2026-12-20, on the development machine, `tests-lfortran` in the `lfortran-0.71` image of
   fortran-toolchains (LFortran 0.71.0-165-g5bce0e36a): `76/76 passed`, in double precision only (no single-precision
   mode), `selah_test_golden` and `selah_vv_amos` included. LFortran still fails LLVM verification when UBOUND or LBOUND of an array is
   passed to an explicit-shape dummy ([lfortran#18495](https://github.com/lfortran/lfortran/issues/18495), open), so the
   golden test's five calls of that kind pass named arrays; until 2026-12-19 it was left out of the mode. CI's `Matrix`
   workflow runs this job on every push, beside the three compilers.

## Backends

The kernels' loops carry FUNDAL's portable directives (`fundal.H`); the build's macros choose the backend.

| Backend | How | Status |
|---|---|---|
| host, serial | every mode without `-fopenmp` or `-acc` | [Where it runs](#where-it-runs) |
| host, OpenMP | `tests-gnu-omp` (`-fopenmp`): the kernels' loops become `!$omp parallel do` | all 76 with 4 threads, on the development machine and in CI's matrix ([6](#where-it-runs)) |
| GPU, OpenACC | the library `static-nvf-oac`; the tests `tests-nvf-oac`, `tests-nvf-oac-r4` (`-acc -DDEV_OAC -DCOMPILER_NVF`) | the tests: NVIDIA A30 and GeForce RTX 4070 ([C5 Device](/verification/contracts/device)); the library: [Tutorial 9](/tutorial/09-gpu#running-it)'s program on the RTX 4070 |
| GPU, OpenMP offload | the tests `tests-nvf-omp` (`-mp=gpu -DDEV_OMP -DCOMPILER_NVF`; FUNDAL's `DEV_OMP` macros) | NVIDIA A30, 65/65 (job 1375359, 2026-12-19), and GeForce RTX 4070, 59/59 with `OMP_TARGET_OFFLOAD=MANDATORY` (2026-12-14) ([C5 Device](/verification/contracts/device)); since FUNDAL#13 and GIDEON#3 |

In a device build every array a kernel receives must be device memory, the coefficient arrays included, and
contiguous. The stepper allocates its registers through FUNDAL, so they are device memory.

## One-line install

```bash
curl -fsSL https://github.com/szaghi/SELAH/releases/latest/download/install.sh | bash
```

This downloads the latest release's tarball, builds the library and installs it into `~/.local`:

- **Build system:** `--build fobis` or `--build fpm`, the two the release carries (`--build cmake` and `--build make`
  stop with `SELAH ships fobis fpm only`). Without `--build`, a menu asks on the terminal; with no terminal, FoBiS.
- **Compiler:** `--fc NAME`, or `--gnu`, `--intel`, `--nvidia` (gfortran, ifx, nvfortran); `$FC`, else gfortran, by
  default. The FoBiS build uses the library mode of the compiler's family: `static-gnu`, `static-intel` or
  `static-nvf`. Each is a host build; `--acc VARSET` builds the OpenACC library instead
  ([The OpenACC library](#the-openacc-library)).
- **One install per compiler:** the library in `lib/selah/<family>-<version>/`, the module files in
  `include/selah/<family>-<version>/` (`gnu-16.2.0` for gfortran 16.2.0), so installs by several compilers coexist.
- **pkg-config:** `lib/pkgconfig/selah-<family>-<version>.pc`, and `selah.pc` for the last install.
- `--prefix DIR` installs elsewhere, `--tag vX.Y.Z` installs another release, `--source DIR` builds a local tree
  instead of a release, `--dry-run` shows what would be done, `--uninstall` removes what the script installed.

Pass the options after `bash -s --`:

```bash
curl -fsSL https://github.com/szaghi/SELAH/releases/latest/download/install.sh | bash -s -- --build fpm --gnu --prefix /opt/selah
```

`--help` prints:

```text
install.sh 2: download a release of SELAH and install it, with the build system of your choice.

  curl -fsSL https://github.com/szaghi/SELAH/releases/latest/download/install.sh | bash -s -- [options]

  --build B     fobis, fpm, cmake or make, among those the release ships (default: the only one; else a menu on the
                terminal; else the first of fobis, fpm, cmake, make)
  --fc FC       the Fortran compiler (default: $FC, else gfortran); --gnu, --intel, --nvidia: gfortran, ifx, nvfortran
  --acc VARSET  the OpenACC library: nvfortran and fobis, mode static-nvf-oac, for the GPU of the fobos varset
                VARSET (cc80, cc89, cc90; iac and wsl are the developer's machines)
  --prefix DIR  where to install (default: ~/.local), per compiler: lib/<name>/<compiler-version>/, include/...
  --tag TAG     the release (default: the latest)
  --source DIR  build a local tree instead of downloading a release
  --deps        install the system packages the project needs (shown first)
  --dry-run     detect and check, print what would be done, build nothing
  --uninstall   remove what this script installed (one compiler's with --fc/--gnu/...; all otherwise)
  --keep        keep the build directory        --verbose  show the build output
  --version     the installer's interface version
```

and a dry run with gfortran 16.2.0 (`bash -s -- --dry-run --gnu --build fobis`, for a user whose home is
`/home/user`):

```text
[install] downloading szaghi/SELAH v0.3.0 (SELAH-v0.3.0.tar.gz)
[install] build system: fobis (available: fobis fpm)
[install] compiler: gfortran (gnu-16.2.0); prefix: /home/user/.local
[install] dry run: would build SELAH v0.3.0 with fobis (mode static-gnu) and install it in /home/user/.local/{lib/selah/gnu-16.2.0,include/selah/gnu-16.2.0}
```

The script is `scripts/install.sh` of the repository, attached to every release; `fobis scaffold` renders it from
the `fobos`, all but `--acc`, which is SELAH's own addition. Every release is
installed by both build systems on a fresh runner right after it is published (the `Install` workflow; for v0.3.0:
`38 files` each, resolved by pkg-config, then uninstalled).

Compile your program through pkg-config:

```bash
export PKG_CONFIG_PATH=$HOME/.local/lib/pkgconfig:$PKG_CONFIG_PATH
gfortran $(pkg-config --cflags selah) my_program.F90 $(pkg-config --libs selah) -o my_program
```

The install holds the library and the module files (SELAH's, PENF's and FUNDAL's), not FUNDAL's `fundal.H`: a program
that writes its own device loops with FUNDAL's directives, as [Tutorial 9](/tutorial/09-gpu) does, takes it from the
sources (`-I src/third_party/FUNDAL/src/lib`).

## With FoBiS

### Build from the sources

```bash
git clone https://github.com/szaghi/SELAH && cd SELAH
fobis fetch                      # PENF, FUNDAL, GIDEON and AMOS into src/third_party/
fobis build                      # the first mode, static-gnu: lib/gnu/static/libselah.a, modules in lib/gnu/static/mod/
```

Then compile your program against the modules and the library:

```bash
gfortran -I SELAH/lib/gnu/static/mod my_program.F90 SELAH/lib/gnu/static/libselah.a -o my_program
```

The library carries PENF and FUNDAL, compiled by the same compiler. Every mode compiles FUNDAL's MPI handler empty
(`-DFUNDAL_NO_MPI`): SELAH works per rank, and MPI is the caller's.

### Build modes

`fobis build --mode <mode>` builds one mode; `fobis build --lmodes` lists them all. Its list, every mode with its help
text:

| Mode | Help (`fobis build --lmodes`) |
|---|---|
| `static-gnu` | Static library, gfortran, optimised |
| `shared-gnu` | Shared library, gfortran, optimised |
| `static-gideon-gnu` | GIDEON's static library from src/third_party/GIDEON, gfortran, optimised (the docs examples' space operators) |
| `static-nvf` | Static library, nvfortran, optimised |
| `shared-nvf` | Shared library, nvfortran, optimised |
| `static-nvf-oac` | Static library, nvfortran, optimised, OpenACC on the GPU (`$GPU_CC`; medooza: --varset iac) |
| `static-gideon-nvf-oac` | GIDEON's static library from src/third_party/GIDEON, nvfortran, OpenACC, without PENF: after static-nvf-oac (Tutorial 9) |
| `static-intel` | Static library, ifx, optimised |
| `shared-intel` | Shared library, ifx, optimised |
| `static-lfortran` | Static library, LFortran |
| `tests-gnu` | Tests, gfortran, optimised (fortran-toolchains matrix: family gnu) |
| `tests-gnu-debug` | Tests, gfortran, all checks on |
| `tests-gnu-coverage` | Tests, gfortran, coverage instrumentation (rule makecoverage) |
| `tests-gnu-omp` | Tests, gfortran, optimised, host OpenMP: the kernels' parallel loops (run with OMP_NUM_THREADS > 1) |
| `tests-nvf` | Tests, nvfortran, optimised, CPU (fortran-toolchains matrix: family nvf) |
| `tests-nvf-debug` | Tests, nvfortran, all checks on |
| `tests-nvf-oac` | Tests, nvfortran, OpenACC on the GPU (`$GPU_CC`; medooza: --varset iac); the host-array kernel tests excluded |
| `tests-nvf-omp` | Tests, nvfortran, OpenMP offload to the GPU (`$GPU_CC`; medooza: --varset iac): ADAM's DEV_OMP path (#15 1.3) |
| `tests-intel` | Tests, ifx, optimised (fortran-toolchains matrix: family intel) |
| `tests-intel-debug` | Tests, ifx, all checks on |
| `tests-lfortran` | Tests, LFortran (fortran-toolchains matrix: family lfortran) |
| `bench-nvf-oac` | Benchmark, nvfortran, OpenACC on the GPU (`$GPU_CC`; medooza: --varset iac): SELAH vs ADAM's FNL kernels |
| `bench-gnu` | Benchmark, gfortran, host (a build check: the numbers that matter are the device ones) |
| `bench-gnu-omp` | Benchmark, gfortran, host OpenMP: the box kernels and the collapse(4) + simd prototypes (#15 4.1) |
| `bench-nvf-omp` | Benchmark, nvfortran, host OpenMP: the box kernels and the collapse(4) + simd prototypes (#15 4.1) |
| `bench-stepper-nvf-oac` | Benchmark, nvfortran, OpenACC on the GPU (`$GPU_CC`; medooza: --varset iac): whole steps, stepper vs ADAM |
| `bench-stepper-gnu` | Benchmark of whole steps, gfortran, host (a build check: the numbers that matter are the device ones) |
| `bench-firk-nvf-oac` | Benchmark, nvfortran, OpenACC on the GPU (`$GPU_CC`; medooza: --varset iac): FIRK vs DIRK, work-precision |
| `bench-firk-gnu` | Benchmark of the fully implicit schemes, gfortran, host (a build check; a smoke run: selah_bench_firk 1 256) |
| `bench-newton-nvf-oac` | Benchmark, nvfortran, OpenACC on the GPU (`$GPU_CC`; medooza: --varset iac): the Newton block per width |
| `bench-newton-gnu` | Benchmark of the Newton block per width, gfortran, host (a build check; a smoke run: selah_bench_newton 1000) |
| `static-gnu-r4` | Static library, gfortran, optimised, single precision (R_P = R4P) |
| `shared-gnu-r4` | Shared library, gfortran, optimised, single precision (R_P = R4P) |
| `static-nvf-r4` | Static library, nvfortran, optimised, single precision (R_P = R4P) |
| `shared-nvf-r4` | Shared library, nvfortran, optimised, single precision (R_P = R4P) |
| `static-intel-r4` | Static library, ifx, optimised, single precision (R_P = R4P) |
| `shared-intel-r4` | Shared library, ifx, optimised, single precision (R_P = R4P) |
| `tests-gnu-r4` | Tests, gfortran, optimised, single precision (R_P = R4P) |
| `tests-gnu-debug-r4` | Tests, gfortran, all checks on, single precision (R_P = R4P) |
| `tests-nvf-r4` | Tests, nvfortran, optimised, CPU, single precision (R_P = R4P) |
| `tests-nvf-oac-r4` | Tests, nvfortran, OpenACC on the GPU (`$GPU_CC`), single precision (R_P = R4P) |
| `tests-intel-r4` | Tests, ifx, optimised, single precision (R_P = R4P) |

- **Library modes** (`static-*`, `shared-*`) build `src/lib/selah.F90`'s tree, PENF and FUNDAL into
  `lib/<compiler>/<static|shared>/`; `static-nvf-oac`, the OpenACC library, into `lib/nvf/static-oac/`
  ([The OpenACC library](#the-openacc-library)). `static-gideon-gnu` builds GIDEON's library into
  `lib/gnu/static-gideon/`, for the documentation examples ([Quick start](./quickstart)), and `static-gideon-nvf-oac`
  its device build into `lib/nvf/static-gideon-oac/`, for Tutorial 9; the SELAH library modes never compile GIDEON.
- **Single precision** (`*-r4`): `R_P` is `R4P` (`-D_R_P_IS_R4P`, for SELAH and PENF alike). The libraries are
  `libselah_r4.a` and `libselah_r4.so`, in `lib/<compiler>/<static|shared>-r4/`; the tests go into `exe-r4/` and
  leave out the programs that compare with ADAM's double-precision code ([C7 Precision](/verification/contracts/precision)).
- **Test modes** (`tests-*`) compile the library with every program of `src/tests/` into `exe/`; `tests-nvf-oac`
  leaves out the programs that hand host arrays to the kernels (their device twins run instead). **Benchmarks**
  (`bench-*`) go into `exe-bench/`.
- **GPU builds** (`-acc -gpu=$GPU_CC -DDEV_OAC -DCOMPILER_NVF`): the library `static-nvf-oac`, and the test and
  benchmark modes (`tests-nvf-oac`, `tests-nvf-oac-r4`, `bench-nvf-oac`, `bench-stepper-nvf-oac`, `bench-firk-nvf-oac`, `bench-newton-nvf-oac`), which compile
  SELAH's sources with their programs. `static-nvf` and `shared-nvf` are host builds: nvfortran without `-acc`.

The OpenACC modes compile for the compute capability `$GPU_CC`: `cc89` by default (the `fobos`'s
`[common-variables]`), another with `--varset`:

| Varset | `$GPU_CC` | For |
|---|---|---|
| `cc80` | `cc80` | compute capability 8.0 (the A30 of the runs above) |
| `cc89` | `cc89` | compute capability 8.9 (the default) |
| `cc90` | `cc90` | compute capability 9.0 |
| `iac` | `cc80,cuda12.9` | medooza (CNR-IAC): the A30, with CUDA 12.9, because the nodes' drivers cannot run CUDA 13 |
| `iac-ptxinfo` | `cc80,cuda12.9,ptxinfo` | the same, with the device compiler's report per kernel (registers, stack frame, spills) in the build log |
| `wsl` | `cc89` | the development workstation: an RTX of compute capability 8.9 |
| `wsl-ptxinfo` | `cc89,ptxinfo` | the workstation's RTX 4070, with the device compiler's report per kernel in the build log |

```bash
fobis build --mode tests-nvf-oac --varset cc80
```

### As a FoBiS dependency

Declare SELAH and its own dependencies in your project's `fobos` (`fobis fetch` does not fetch the dependencies of a
dependency), then `fobis fetch && fobis build`:

```ini
[dependencies]
deps_dir = src/third_party
PENF     = https://github.com/szaghi/PENF :: branch=master
FUNDAL   = https://github.com/szaghi/FUNDAL :: branch=main
SELAH    = https://github.com/szaghi/SELAH :: branch=main
```

Build your program with `-DFUNDAL_NO_MPI` (unless it uses FUNDAL's MPI handler) and with FUNDAL's `src/lib` among
the include directories: SELAH's kernels include `fundal.H`.

## The OpenACC library

`static-nvf-oac` is SELAH built for the GPU (issue [#8](https://github.com/szaghi/SELAH/issues/8)): nvfortran with
`-acc -gpu=$GPU_CC -DDEV_OAC -DCOMPILER_NVF -DFUNDAL_NO_MPI`, a static `libselah.a` in `lib/nvf/static-oac/`. Its
kernels are device loops and the stepper's registers device memory, so every array your program hands it is device
memory too ([Tutorial 9](/tutorial/09-gpu)). It is static only: relocatable device code (nvfortran's default
`-gpu=rdc`, kept) is restricted in shared objects. There is no single-precision twin: the R4P device runs are the
test mode `tests-nvf-oac-r4`'s.

From the sources, with the varset of your GPU ([Build modes](#build-modes)):

```bash
fobis build --mode static-nvf-oac --varset cc89
nvfortran -acc -gpu=cc89 -I lib/nvf/static-oac/mod my_program.F90 lib/nvf/static-oac/libselah.a -o my_program
```

Compile and link your program with the library's `-gpu=` (its `$GPU_CC`): `-acc` links the OpenACC runtime and the
device code, and compiles your own device loops. A program that writes them with `fundal.H`'s macros adds
`-DDEV_OAC -DCOMPILER_NVF` and FUNDAL's `src/lib` among its include directories; Tutorial 9 gives the whole command,
GIDEON's device library included.

With the one-line installer, `--acc VARSET` builds this mode with nvfortran for the varset's `$GPU_CC`
(`cc80`, `cc89`, `cc90`; `--acc` implies `--nvidia` and `--build fobis`). The install goes into its own directories,
`lib/selah/nvidia-<version>-oac-<varset>/` and `include/selah/...`, next to a host install, and its pkg-config file,
`selah-nvidia-<version>-oac-<varset>.pc`, carries `-acc -gpu=<cc>` in both its flags. `--acc` is in the released
script since v0.4.0; from a clone:

```bash
bash scripts/install.sh --source . --acc cc89
export PKG_CONFIG_PATH=$HOME/.local/lib/pkgconfig:$PKG_CONFIG_PATH
pkg-config --cflags --libs selah-nvidia-26.9-oac-cc89
```

which prints, for a user whose home is `/home/user`:

```text
-I/home/user/.local/include/selah/nvidia-26.9-oac-cc89 -acc -gpu=cc89 -L/home/user/.local/lib/selah/nvidia-26.9-oac-cc89 -lselah -acc -gpu=cc89
```

`bash scripts/install.sh --uninstall --acc cc89` removes it.

## With fpm

In your project's `fpm.toml`:

```toml
[dependencies]
SELAH = { git = "https://github.com/szaghi/SELAH", branch = "main" }
```

`use selah` in your sources; `fpm build` fetches SELAH, PENF and FUNDAL (from SELAH's own manifest) and compiles them
with your project. Build with `-DFUNDAL_NO_MPI` unless your program uses FUNDAL's MPI handler.

In a clone of SELAH, `fpm build` builds the library and `fpm test` runs the 66 test programs that `fpm.toml` lists:
the regular ones, since fpm counts the expected failures' non-zero exit as a failure. GIDEON and AMOS are dev-dependencies,
fetched for the tests only. CI runs `fpm test` and `fpm build --profile release` with gfortran 16.2 on every push.
Through the one-line installer (`--build fpm`) the library is `libSELAH.a`, and its module files go into the
prefix's `include/` (fpm ignores the installer's include directory for them); pkg-config gives the right flags.

## Check the install

A program that takes a scheme from the catalogue and one step of $u' = -u$ with its Butcher tableau, by hand:

<<< @/examples/snippets/check_install.F90{fortran}

With the one-line installer, compile it through pkg-config; after a FoBiS build from the sources, against the
build's directories:

```bash
gfortran $(pkg-config --cflags selah) check_install.F90 $(pkg-config --libs selah) -o check_install
gfortran -I SELAH/lib/gnu/static/mod check_install.F90 SELAH/lib/gnu/static/libselah.a -o check_install
```

It prints, with a double-precision build:

<<< @/examples/output/check_install.txt{text}

The third-order scheme misses $e^{-0.1}$ by the first term it drops, $\Delta t^4/4!$. A single-precision build
(`*-r4`) prints 6 decimal digits of `R_P`.

## Run the tests

From the repository root, after `fobis fetch`:

```bash
fobis build --mode tests-gnu && bash scripts/run_tests.sh                       # 76/76 passed
fobis build --mode tests-gnu-r4 && bash scripts/run_tests.sh --exe-dir exe-r4   # 72/72 passed
```

`tests-gnu` builds 76 programs: 66 regular ones and 10 expected failures (`selah_test_xfail_*`), which must stop with
their error. `tests-gnu-r4` builds 72: the R4P build leaves out the three programs that compare with ADAM's double-precision
code and the long-time energy check of the high-order splittings. `scripts/run_tests.sh` runs every program of `exe/` (or
of `--exe-dir`), prints `PASS`, `FAIL`, `XFAIL` (an expected failure that failed) or `XPASS` (one that did not) for
each, the output of each failure, then the count, and exits with the number of failures:

```text
  PASS  selah_test_adam_parity
  PASS  selah_test_additive_splitting
  PASS  selah_test_companion
  ...
  XFAIL selah_test_xfail_additive_backward
  XFAIL selah_test_xfail_dq_form
  ...
  PASS  selah_vv_stability

76/76 passed
```

On a GPU node, `fobis build --mode tests-nvf-oac --varset <varset> && bash scripts/run_tests.sh` runs the 65 programs
of the device build. What each program checks: [Test programs](/verification/unit-tests).
