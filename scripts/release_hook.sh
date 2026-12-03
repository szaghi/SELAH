#!/usr/bin/env bash
# The project hook of scripts/release.sh: the facts a release tag changes, committed with the release (see
# scripts/release_facts.py). release.sh runs it twice:
#   scripts/release_hook.sh --check vX.Y.Z   in the pre-flight: non-zero stops the release before anything changes
#   scripts/release_hook.sh vX.Y.Z           after VERSION: writes the files and prints their paths, one per line
set -euo pipefail
cd "$(dirname "$0")/.."
exec python3 scripts/release_facts.py "$@"
