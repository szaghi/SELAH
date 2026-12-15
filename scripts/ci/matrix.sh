#!/usr/bin/env bash
# The project's pipeline on one toolchain, run by .github/workflows/matrix.yml on each toolchain of the fobos
# [scaffold] matrix, with the fortran-toolchains environment contract: FC, CC, CXX, TOOLCHAIN, TOOLCHAIN_OS and
# TOOLCHAIN_FAMILY (gnu, nvf, intel, lfortran: the mode tests-<family>). Created once by fobis scaffold, then the
# project's: edit it freely. The same script runs locally, in `docker run <image>` and in CI.
set -euo pipefail
echo "toolchain: $TOOLCHAIN ($TOOLCHAIN_OS, $TOOLCHAIN_FAMILY), FC=$FC"
# check_docs.py's --about and --facts (and their self-test cases) read the release tags and the previous release's tree:
# a shallow checkout has neither
if [ -n "${CI:-}" ]; then git config --global --add safe.directory "$PWD"; fi  # the CI container's checkout
if [ "$(git rev-parse --is-shallow-repository)" = true ]; then git fetch --quiet --unshallow --tags origin; fi
# the separation of time (SELAH) and space (GIDEON, SETH) operators: no copy in the tests (SELAH issue #2)
python3 scripts/check_separation.py --self-test
python3 scripts/check_separation.py
# the facts the pages state (counts, exported names, fpm tests, GPU claims) against the source (SELAH issue #7)
python3 scripts/check_docs.py --self-test
python3 scripts/check_docs.py
python3 scripts/check_docs.py --facts --redirects --examples --pages
python3 scripts/make_gallery.py --check
fobis fetch
fobis build --mode "tests-$TOOLCHAIN_FAMILY"
bash scripts/run_tests.sh
# single precision (R_P = R4P): the same programs, built into exe-r4/; LFortran has no single-precision mode (its job is
# the ecosystem's LFortran check, ~/fortran/lfortran-ci.md: the tests in double precision)
if [ "$TOOLCHAIN_FAMILY" != lfortran ]; then
  fobis build --mode "tests-$TOOLCHAIN_FAMILY-r4"
  bash scripts/run_tests.sh --exe-dir exe-r4
fi
# host OpenMP (gfortran's family only: no other family has an OpenMP host mode): the kernels' loops in parallel, with
# 4 threads, since a combination order that depends on the threads shows from 3 on (SELAH issue #9)
if [ "$TOOLCHAIN_FAMILY" = gnu ]; then
  fobis build --mode tests-gnu-omp
  OMP_NUM_THREADS=4 bash scripts/run_tests.sh
fi
