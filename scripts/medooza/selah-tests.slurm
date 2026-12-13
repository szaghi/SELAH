#!/bin/bash
# SELAH on medooza (CNR-IAC): build a test mode on a compute node and run every test program on an A30.
#
# On medooza only sbatch runs on the login node: no unpacking, copying inside the cluster or building there. The
# usual way in is a tarball (scripts/medooza/make-tarball.sh, on WSL: a git tree and the fetched dependencies),
# copied over with scp and unpacked by this job into <run dir>/src, where it is built. The script itself can come
# from WSL on stdin, so no checkout on medooza is needed:
#
#   scripts/medooza/make-tarball.sh HEAD selah.tar.gz
#   scp selah.tar.gz medooza:/ifs/hpc/home/szaghi/selah-tests/
#   ssh medooza 'sbatch --export=ALL,SELAH_TARBALL=/ifs/hpc/home/szaghi/selah-tests/selah.tar.gz' \
#       < scripts/medooza/selah-tests.slurm                                   # tests-nvf-oac, varset iac
#   ... SELAH_MODE=bench-nvf-oac,SELAH_RUN_GLOB='selah_bench_*' ...            # the device benchmark
#   ... SELAH_MODE=tests-nvf-oac-r4 ...                                         # single precision (exe-r4/)
#   ... SELAH_MODE=bench-gnu-omp,SELAH_TOOLCHAIN=gnu,SELAH_THREADS='1 8',SELAH_ARGS='32 1' ...  # host OpenMP (#15 4.1)
#
# SELAH_TOOLCHAIN=gnu sources the gfortran 16.2 + Open MPI 5.0.11 environment instead of nvhpc; SELAH_THREADS runs
# every program once per OMP_NUM_THREADS value (logs <name>-t<n>.log); SELAH_ARGS are the programs' arguments.
#
# Without SELAH_TARBALL the tree is built where it lies, SELAH_SRC (default /home/szaghi/selah). Either way the
# programs run from their own run directory on /ifs (default /ifs/hpc/home/szaghi/selah-tests/<job id>).
#
# The node drivers (545 on prod-gn, 575 on dev-gn) cannot run CUDA 13: varset iac builds for cc80 with CUDA 12.9.
#SBATCH -A iacroma
#SBATCH -p dev-gn
#SBATCH -J selah-tests
#SBATCH -N 1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:1
#SBATCH --mem=32G
#SBATCH -t 00:50:00
#SBATCH -o /ifs/hpc/home/szaghi/selah-tests/selah-%j.out
#SBATCH -e /ifs/hpc/home/szaghi/selah-tests/selah-%j.out
set -uo pipefail

TARBALL=${SELAH_TARBALL:-}
MODE=${SELAH_MODE:-tests-nvf-oac}
VARSET=${SELAH_VARSET:-iac}
RUN_GLOB=${SELAH_RUN_GLOB:-selah_*}
RUN=${SELAH_RUN:-/ifs/hpc/home/szaghi/selah-tests/$SLURM_JOB_ID}
if [[ -n $TARBALL ]]; then SRC=${SELAH_SRC:-$RUN/src}; else SRC=${SELAH_SRC:-/home/szaghi/selah}; fi
export SELAH_SRC="$SRC" # the golden test finds src/tests/golden/ from the run directory

if [[ ${SELAH_TOOLCHAIN:-nvhpc} == gnu ]]; then
   source /ifs/hpc/home/szaghi/gnu/gnu.sh || exit 1
else
   source /ifs/hpc/home/szaghi/nvidia/nvhpc.sh || exit 1
fi
THREADS=${SELAH_THREADS:-}
ARGS=${SELAH_ARGS:-}
WRAP=${SELAH_WRAP:-} # a command each program runs under, e.g. a profiler (#15 5.1: SELAH_WRAP='nsys profile --stats=true')
export PATH=$HOME/.local/bin:$PATH
mkdir -p "$RUN"
{
   echo "job $SLURM_JOB_ID on $(hostname), $(date -Is)"
   echo "source $SRC${TARBALL:+ (unpacked from $TARBALL)}, mode $MODE, varset $VARSET"
   if [[ ${SELAH_TOOLCHAIN:-nvhpc} == gnu ]]; then gfortran --version | sed -n 1p; else nvfortran --version | sed -n 2p; fi
   nvidia-smi --query-gpu=name,driver_version,clocks.max.sm,memory.total --format=csv,noheader
} | tee "$RUN/env.txt"

if [[ -n $TARBALL ]]; then # unpack inside the job (the tarball's paths are under selah/)
   [[ -f $TARBALL ]] || { echo "SELAH_TARBALL not found: $TARBALL" | tee "$RUN/summary.txt"; exit 1; }
   mkdir -p "$SRC" && tar -xzf "$TARBALL" -C "$SRC" --strip-components=1 || {
      echo "UNPACK FAILED: $TARBALL" | tee "$RUN/summary.txt"; exit 1; }
fi
cd "$SRC" || exit 1
if ! fobis build --mode "$MODE" --varset "$VARSET" > "$RUN/build.log" 2>&1; then
   echo "BUILD FAILED: see $RUN/build.log" | tee "$RUN/summary.txt"
   exit 1
fi
# the build directory of the mode (fobos: tests-* build into exe/, tests-*-r4 into exe-r4/, bench-* into exe-bench/)
if [[ $MODE == bench-* ]]; then exe_dir=exe-bench; elif [[ $MODE == *-r4 ]]; then exe_dir=exe-r4; else exe_dir=exe; fi

cd "$RUN" || exit 1
for t in "$SRC/$exe_dir"/$RUN_GLOB; do
   [ -x "$t" ] && [ -f "$t" ] || continue
   name=$(basename "$t")
   if [[ $name == *_xfail_* ]]; then # expected failure: must exit non-zero (scripts/run_tests.sh convention)
      if "$t" > "$name.log" 2>&1; then echo "FAIL  $name (XPASS: exited 0)"; else echo "PASS  $name (XFAIL)"; fi
   elif [[ -n $THREADS ]]; then # once per thread count
      for n in $THREADS; do
         if OMP_NUM_THREADS=$n "$t" $ARGS > "$name-t$n.log" 2>&1; then echo "PASS  $name (OMP_NUM_THREADS=$n)"
         else echo "FAIL  $name (OMP_NUM_THREADS=$n, exit $?)"; fi
      done
   elif $WRAP "$t" $ARGS > "$name.log" 2>&1; then
      echo "PASS  $name"
   else
      echo "FAIL  $name (exit $?)"
   fi
done | tee "$RUN/summary.txt"
if grep -q '^FAIL' "$RUN/summary.txt" || ! grep -q '^PASS' "$RUN/summary.txt"; then
   echo "some program failed, or none ran" | tee -a "$RUN/summary.txt"
   exit 1
fi
echo "all passed" | tee -a "$RUN/summary.txt"
