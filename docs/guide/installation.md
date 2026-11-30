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
| **Dependencies** | none to install | [PENF](https://github.com/szaghi/PENF) (the kinds) and [FUNDAL](https://github.com/szaghi/FUNDAL) (device memory, the portable loop directives) are compiled into SELAH's library. [GIDEON](https://github.com/szaghi/GIDEON) supplies the space operators of the tests and the documentation examples; no library mode compiles it. `fobis fetch` clones all three into `src/third_party/`, fpm fetches them itself, and the release tarball carries them. |
| **GPU** (optional) | an NVIDIA GPU and nvfortran 26.9 with OpenACC | Built by the OpenACC test modes only ([FoBiS](#build-modes)). |

## Where it runs

The last recorded run of the test suite on each toolchain and backend. A cell gives the programs that passed out of
those the build has: the expected failures count as passed when they stop with their error.

| Toolchain | Host, R8P | Host, R4P | Host, OpenMP | GPU, OpenACC |
|---|---|---|---|---|
| gfortran 16.2.0 | 37/37 (`tests-gnu`) [1] [2] | 33/33 (`tests-gnu-r4`) [1] [2] | 36/37 with 4 threads (`tests-gnu-omp`): `selah_test_companion` fails; 37/37 with 1 and 2 threads [6] | no mode |
| nvfortran 26.9 | 37/37 (`tests-nvf`) [2] | 33/33 (`tests-nvf-r4`) [2] | no mode | NVIDIA A30: 29/29 (`tests-nvf-oac`) [3], 27/27 (`tests-nvf-oac-r4`) [4]; GeForce RTX 4070: 27/27 (`tests-nvf-oac-r4`) [5] |
| ifx (oneAPI 2026.2) | 37/37 (`tests-intel`) [2] | 33/33 (`tests-intel-r4`) [2] | no mode | no mode |

1. 2026-11-30, on the development machine: the gate of step 04 of the documentation refactor (issue #7), and again
   for this page.
2. 2026-11-30, CI (`Matrix` workflow, run 46374690546, the v0.3.0 commit): `scripts/ci/matrix.sh` builds
   `tests-<family>` and `tests-<family>-r4` in the images `gnu-16.2`, `nvhpc-26.9` and `oneapi-2026.2`; each printed
   `37/37 passed` and `33/33 passed`.
3. 2026-11-30, medooza job 1370967 (e57c664, v0.3.0): 23 passed, 6 expected failures ([C5 Device](/verification/contracts/device)).
4. 2026-11-30, medooza job 1370970 (e57c664): 21 passed, 6 expected failures
   ([C7 Precision](/verification/contracts/precision)).
5. 2026-11-30, the development machine (`--varset wsl`, driver 610.88); the R8P build ran there on 2026-11-29, before
   v0.3.0, on the tree of issue #3: 29/29 ([C5 Device](/verification/contracts/device)).
6. 2026-11-30, on the development machine, for this page. With 4 or 8 threads `selah_test_companion` fails 6 to 11
   of its bitwise checks (field and companion against one state, the two particle layouts), a different number on
   each run; every other program passes. With 1 and 2 threads all 37 pass. The host OpenMP backend is not part of
   the CI matrix.

"no mode": the `fobos` has no mode for that combination.

## Backends

The kernels' loops carry FUNDAL's portable directives (`fundal.H`); the build's macros choose the backend.

| Backend | How | Status |
|---|---|---|
| host, serial | every mode without `-fopenmp` or `-acc` | [Where it runs](#where-it-runs) |
| host, OpenMP | `tests-gnu-omp` (`-fopenmp`): the kernels' loops become `!$omp parallel do` | one program fails with 4 or more threads ([6](#where-it-runs)) |
| GPU, OpenACC | `tests-nvf-oac`, `tests-nvf-oac-r4` (`-acc -DDEV_OAC -DCOMPILER_NVF`) | NVIDIA A30 and GeForce RTX 4070 ([C5 Device](/verification/contracts/device)) |
| GPU, OpenMP offload | the kernels carry the directives (FUNDAL's `DEV_OMP` macros) | **not built or tested**: no fobos mode defines `DEV_OMP` |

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
  `static-nvf`. Each is a host build: none carries OpenACC ([Build modes](#build-modes)).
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
the `fobos`. Every release is
installed by both build systems on a fresh runner right after it is published (the `Install` workflow; for v0.3.0:
`38 files` each, resolved by pkg-config, then uninstalled).

Compile your program through pkg-config:

```bash
export PKG_CONFIG_PATH=$HOME/.local/lib/pkgconfig:$PKG_CONFIG_PATH
gfortran $(pkg-config --cflags selah) my_program.F90 $(pkg-config --libs selah) -o my_program
```

The install holds the library and the module files (SELAH's, PENF's and FUNDAL's), not FUNDAL's `fundal.H`: a program
that writes its own device loops with FUNDAL's directives, as [Tutorial 9](/tutorial/09-gpu) does, builds against
the sources instead.

## With FoBiS

### Build from the sources

```bash
git clone https://github.com/szaghi/SELAH && cd SELAH
fobis fetch                      # PENF, FUNDAL and GIDEON into src/third_party/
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
| `static-intel` | Static library, ifx, optimised |
| `shared-intel` | Shared library, ifx, optimised |
| `tests-gnu` | Tests, gfortran, optimised (fortran-toolchains matrix: family gnu) |
| `tests-gnu-debug` | Tests, gfortran, all checks on |
| `tests-gnu-coverage` | Tests, gfortran, coverage instrumentation (rule makecoverage) |
| `tests-gnu-omp` | Tests, gfortran, optimised, host OpenMP: the kernels' parallel loops (run with OMP_NUM_THREADS > 1) |
| `tests-nvf` | Tests, nvfortran, optimised, CPU (fortran-toolchains matrix: family nvf) |
| `tests-nvf-debug` | Tests, nvfortran, all checks on |
| `tests-nvf-oac` | Tests, nvfortran, OpenACC on the GPU (`$GPU_CC`; medooza: --varset iac); the host-array kernel tests excluded |
| `tests-intel` | Tests, ifx, optimised (fortran-toolchains matrix: family intel) |
| `tests-intel-debug` | Tests, ifx, all checks on |
| `bench-nvf-oac` | Benchmark, nvfortran, OpenACC on the GPU (`$GPU_CC`; medooza: --varset iac): SELAH vs ADAM's FNL kernels |
| `bench-gnu` | Benchmark, gfortran, host (a build check: the numbers that matter are the device ones) |
| `bench-stepper-nvf-oac` | Benchmark, nvfortran, OpenACC on the GPU (`$GPU_CC`; medooza: --varset iac): whole steps, stepper vs ADAM |
| `bench-stepper-gnu` | Benchmark of whole steps, gfortran, host (a build check: the numbers that matter are the device ones) |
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
  `lib/<compiler>/<static|shared>/`. `static-gideon-gnu` builds GIDEON's library into `lib/gnu/static-gideon/`, for
  the documentation examples ([Quick start](./quickstart)); the SELAH library modes never compile GIDEON.
- **Single precision** (`*-r4`): `R_P` is `R4P` (`-D_R_P_IS_R4P`, for SELAH and PENF alike). The libraries are
  `libselah_r4.a` and `libselah_r4.so`, in `lib/<compiler>/<static|shared>-r4/`; the tests go into `exe-r4/` and
  leave out the programs that compare with ADAM's double-precision code ([C7 Precision](/verification/contracts/precision)).
- **Test modes** (`tests-*`) compile the library with every program of `src/tests/` into `exe/`; `tests-nvf-oac`
  leaves out the programs that hand host arrays to the kernels (their device twins run instead). **Benchmarks**
  (`bench-*`) go into `exe-bench/`.
- **No mode builds an OpenACC library yet.** `static-nvf` and `shared-nvf` are host builds: nvfortran without `-acc`.
  The GPU builds are the test and benchmark modes (`tests-nvf-oac`, `tests-nvf-oac-r4`, `bench-nvf-oac`, `bench-stepper-nvf-oac`), which
  compile SELAH's sources with the test programs and `-acc -gpu=$GPU_CC -DDEV_OAC -DCOMPILER_NVF`; a program of your
  own does the same ([Tutorial 9](/tutorial/09-gpu#building-it-for-the-gpu)). An OpenACC library mode is a follow-up
  issue of [#7](https://github.com/szaghi/SELAH/issues/7) (its decision D4).

The OpenACC modes compile for the compute capability `$GPU_CC`: `cc89` by default (the `fobos`'s
`[common-variables]`), another with `--varset`:

| Varset | `$GPU_CC` | For |
|---|---|---|
| `cc80` | `cc80` | compute capability 8.0 (the A30 of the runs above) |
| `cc89` | `cc89` | compute capability 8.9 (the default) |
| `cc90` | `cc90` | compute capability 9.0 |
| `iac` | `cc80,cuda12.9` | medooza (CNR-IAC): the A30, with CUDA 12.9, because the nodes' drivers cannot run CUDA 13 |
| `wsl` | `cc89` | the development workstation: an RTX of compute capability 8.9 |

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

## With fpm

In your project's `fpm.toml`:

```toml
[dependencies]
SELAH = { git = "https://github.com/szaghi/SELAH", branch = "main" }
```

`use selah` in your sources; `fpm build` fetches SELAH, PENF and FUNDAL (from SELAH's own manifest) and compiles them
with your project. Build with `-DFUNDAL_NO_MPI` unless your program uses FUNDAL's MPI handler.

In a clone of SELAH, `fpm build` builds the library and `fpm test` runs the 31 test programs that `fpm.toml` lists:
the regular ones, since fpm counts the expected failures' non-zero exit as a failure. GIDEON is a dev-dependency,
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
fobis build --mode tests-gnu && bash scripts/run_tests.sh                       # 37/37 passed
fobis build --mode tests-gnu-r4 && bash scripts/run_tests.sh --exe-dir exe-r4   # 33/33 passed
```

`tests-gnu` builds 37 programs: 31 regular ones and 6 expected failures (`selah_test_xfail_*`), which must stop with
their error. `tests-gnu-r4` builds 33: the R4P build leaves out the three programs that compare with ADAM's double-precision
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

37/37 passed
```

On a GPU node, `fobis build --mode tests-nvf-oac --varset <varset> && bash scripts/run_tests.sh` runs the 29 programs
of the device build. What each program checks: [Test programs](/verification/unit-tests).
