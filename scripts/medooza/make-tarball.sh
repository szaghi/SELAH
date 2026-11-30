#!/usr/bin/env bash
# Pack a SELAH tree and its fetched dependencies into one tarball for medooza, where nothing is unpacked or built on
# the login node: copy the tarball over, and let the job unpack it (scripts/medooza/selah-tests.slurm, SELAH_TARBALL).
#
# Usage: scripts/medooza/make-tarball.sh [TREE-ISH] [OUT]
#   TREE-ISH  a commit, tag or tree id (default HEAD): the tracked files, as `git archive` gives them
#   OUT       the tarball (default selah-<short id>.tar.gz in the current directory)
#
# The fetched dependencies (src/third_party/*, not tracked) are added from the working tree, without their build
# products and git metadata. Every path is under selah/. Then, from WSL:
#
#   scp selah-<id>.tar.gz medooza:/ifs/hpc/home/szaghi/selah-tests/tarballs/
#   ssh medooza 'sbatch --export=ALL,SELAH_TARBALL=/ifs/hpc/home/szaghi/selah-tests/tarballs/selah-<id>.tar.gz' \
#       < scripts/medooza/selah-tests.slurm
set -euo pipefail
cd "$(dirname "$0")/../.."
TREE=${1:-HEAD}
id=$(git rev-parse --short=12 "$TREE")
OUT=${2:-selah-$id.tar.gz}
OUT=$(realpath -m "$OUT")
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
git archive --format=tar --prefix=selah/ "$TREE" > "$tmp/selah.tar"
deps=()
for d in src/third_party/*/; do
   [ -d "$d" ] && deps+=("${d%/}")
done
[ -f src/third_party/fobos.lock ] && deps+=(src/third_party/fobos.lock)
if [ ${#deps[@]} -gt 0 ]; then
   tar -rf "$tmp/selah.tar" --transform 's,^,selah/,' --exclude=.git --exclude='exe*' --exclude=build \
       --exclude=node_modules --exclude='*.o' --exclude='*.mod' --exclude='*.a' "${deps[@]}"
fi
gzip -c "$tmp/selah.tar" > "$OUT"
echo "$OUT: tree $id, dependencies: ${deps[*]:-none}"
