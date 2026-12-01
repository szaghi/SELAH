#!/bin/bash
# SELAH on medooza (CNR-IAC): build the OpenACC library (static-nvf-oac) on a compute node, link Tutorial 9's program
# (docs/examples/src/gpu.F90) against it as the tutorial tells a user to, and run it on an A30 (issue #8, step 1.3).
#
# As selah-tests.slurm: only sbatch runs on the login node; the tree comes as a tarball made on WSL
# (scripts/medooza/make-tarball.sh), unpacked and built by this job, and the script itself comes on stdin:
#
#   scripts/medooza/make-tarball.sh HEAD selah.tar.gz
#   scp selah.tar.gz medooza:/ifs/hpc/home/szaghi/selah-tests/
#   ssh medooza 'sbatch --export=ALL,SELAH_TARBALL=/ifs/hpc/home/szaghi/selah-tests/selah.tar.gz' \
#       < scripts/medooza/selah-lib.slurm
#
# Two builds of the same program, each a PASS/FAIL line of <run dir>/summary.txt:
#   tutorial      fobis build of static-nvf-oac and static-gideon-nvf-oac, then Tutorial 9's nvfortran line;
#   install       scripts/install.sh --acc <varset> into <run dir>/prefix, then the program through pkg-config.
# Each passes when the program exits 0, prints the line of the committed host output (docs/examples/output/gpu.txt:
# the error at t = 0.25 to 4 digits, the same on the host and the RTX 4070), and its run under NV_ACC_NOTIFY=1
# launches kernels of SELAH's library (src/lib/selah_kernel_*) on the GPU. The last line is "all passed" or "FAILED";
# a node without pkg-config skips the second build (a SKIP line).
#
# The node drivers (545 on prod-gn, 575 on dev-gn) cannot run CUDA 13: varset iac builds for cc80 with CUDA 12.9.
#SBATCH -A iacroma
#SBATCH -p dev-gn
#SBATCH -J selah-lib
#SBATCH -N 1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:1
#SBATCH --mem=32G
#SBATCH -t 00:40:00
#SBATCH -o /ifs/hpc/home/szaghi/selah-tests/selah-lib-%j.out
#SBATCH -e /ifs/hpc/home/szaghi/selah-tests/selah-lib-%j.out
set -uo pipefail

TARBALL=${SELAH_TARBALL:-}
VARSET=${SELAH_VARSET:-iac}
RUN=${SELAH_RUN:-/ifs/hpc/home/szaghi/selah-tests/$SLURM_JOB_ID}
if [[ -n $TARBALL ]]; then SRC=${SELAH_SRC:-$RUN/src}; else SRC=${SELAH_SRC:-/home/szaghi/selah}; fi

source /ifs/hpc/home/szaghi/nvidia/nvhpc.sh || exit 1
export PATH=$HOME/.local/bin:$PATH
mkdir -p "$RUN"
{
   echo "job $SLURM_JOB_ID on $(hostname), $(date -Is)"
   echo "source $SRC${TARBALL:+ (unpacked from $TARBALL)}, modes static-nvf-oac static-gideon-nvf-oac, varset $VARSET"
   nvfortran --version | sed -n 2p
   nvidia-smi --query-gpu=name,driver_version,clocks.max.sm,memory.total --format=csv,noheader
} | tee "$RUN/env.txt"

if [[ -n $TARBALL ]]; then # unpack inside the job (the tarball's paths are under selah/)
   [[ -f $TARBALL ]] || { echo "SELAH_TARBALL not found: $TARBALL" | tee "$RUN/summary.txt"; exit 1; }
   mkdir -p "$SRC" && tar -xzf "$TARBALL" -C "$SRC" --strip-components=1 || {
      echo "UNPACK FAILED: $TARBALL" | tee "$RUN/summary.txt"; exit 1; }
fi
cd "$SRC" || exit 1
if ! { fobis build --mode static-nvf-oac --varset "$VARSET" &&
       fobis build --mode static-gideon-nvf-oac --varset "$VARSET"; } > "$RUN/build.log" 2>&1; then
   echo "BUILD FAILED: see $RUN/build.log" | tee "$RUN/summary.txt"
   exit 1
fi
# the compute capability the library was built for, $GPU_CC of the varset (after the build: introspect rewrites the
# build's cflags heritage); the program is compiled and linked with the same -gpu=
gpu=$(fobis introspect --mode static-nvf-oac --varset "$VARSET" --compile-commands 2> /dev/null \
      | grep -o '"-gpu=[^"]*"' | sed -n '1s/"//gp')
[[ -n $gpu ]] || { echo "FAILED: no -gpu= flag in static-nvf-oac --varset $VARSET" | tee "$RUN/summary.txt"; exit 1; }
expected=$(sed -n 2p docs/examples/output/gpu.txt) # the line after "$ gpu"
echo "compile flag $gpu; expected output: $expected" | tee -a "$RUN/env.txt"

check() { # check NAME EXE: run it, compare its output with the expected line, count the library's kernel launches
   local name=$1 exe=$2 out status launches
   out=$(cd "$RUN" && "$exe" 2>&1); status=$?
   printf '%s\n' "$out" > "$RUN/$name.log"
   launches=$(cd "$RUN" && NV_ACC_NOTIFY=1 "$exe" 2>&1 | tee "$RUN/$name.notify.log" \
              | grep -c 'launch CUDA kernel.*src/lib/selah_kernel_')
   if [[ $status -ne 0 ]]; then echo "FAIL  $name (exit $status)"
   elif [[ $out != "$expected" ]]; then echo "FAIL  $name (printed \"$out\", expected \"$expected\")"
   elif [[ $launches -eq 0 ]]; then echo "FAIL  $name (no kernel of SELAH's library launched on the GPU)"
   else echo "PASS  $name ($out; $launches launches of SELAH's kernels)"; fi
}

{
   # Tutorial 9: the program against the libraries of the fobis build, the tutorial's nvfortran line
   if nvfortran -acc "$gpu" -DDEV_OAC -DCOMPILER_NVF -DFUNDAL_NO_MPI \
                -I lib/nvf/static-oac/mod -I lib/nvf/static-gideon-oac/mod -I src/third_party/FUNDAL/src/lib \
                docs/examples/src/gpu.F90 lib/nvf/static-gideon-oac/libgideon.a lib/nvf/static-oac/libselah.a \
                -o "$RUN/gpu" > "$RUN/compile-tutorial.log" 2>&1; then
      check tutorial "$RUN/gpu"
   else
      echo "FAIL  tutorial (compile: see $RUN/compile-tutorial.log)"
   fi
   # the one-line installer with --acc, then the program through the pkg-config file it writes
   if ! command -v pkg-config > /dev/null; then
      echo "SKIP  install (no pkg-config on $(hostname))"
   elif bash scripts/install.sh --source "$SRC" --acc "$VARSET" --prefix "$RUN/prefix" > "$RUN/install.log" 2>&1; then
      pc=$(cd "$RUN/prefix/lib/pkgconfig" && ls selah-nvidia-*-oac-"$VARSET".pc | sed -n '1s/\.pc$//p')
      if nvfortran -DDEV_OAC -DCOMPILER_NVF -DFUNDAL_NO_MPI \
                   -I src/third_party/FUNDAL/src/lib -I lib/nvf/static-gideon-oac/mod \
                   docs/examples/src/gpu.F90 lib/nvf/static-gideon-oac/libgideon.a \
                   $(PKG_CONFIG_PATH=$RUN/prefix/lib/pkgconfig pkg-config --cflags --libs "$pc") \
                   -o "$RUN/gpu-pc" > "$RUN/compile-install.log" 2>&1; then
         check install "$RUN/gpu-pc"
      else
         echo "FAIL  install (compile through pkg-config $pc: see $RUN/compile-install.log)"
      fi
   else
      echo "FAIL  install (scripts/install.sh --acc $VARSET: see $RUN/install.log)"
   fi
} | tee "$RUN/summary.txt"
if grep -q '^FAIL' "$RUN/summary.txt" || ! grep -q '^PASS' "$RUN/summary.txt"; then
   echo "FAILED" | tee -a "$RUN/summary.txt"
   exit 1
fi
echo "all passed" | tee -a "$RUN/summary.txt"
