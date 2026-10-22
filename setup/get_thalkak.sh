#!/usr/bin/env bash
# Get the Thal-Kak pipeline at the commit used for our new predictions, apply our MSA patch, and build its pixi env.
#   - clone https://github.com/CSSB-SNU/Thal-Kak (skipped if <dest> is already a clone) and check out COMMIT;
#   - apply thalkak_patch/msa_generation.patch (skipped if already applied; refuses a tree that matches neither);
#   - unless --no-install: `pixi install` (about 11 GiB) and `pixi run postinstall` (Thal-Kak's own ColabFold patch).
# Model weights download on each model's first run (about 21 GiB; see Thal-Kak's README).
# Usage: bash setup/get_thalkak.sh [<dest>=$S2_BASE/tools/thalkak] [--no-install]
set -euo pipefail
HERE=$(cd "$(dirname "$0")/.." && pwd)
COMMIT=42adb058df0f06857e17e8ef685ca6cad0bfb108
PATCH=$HERE/thalkak_patch/msa_generation.patch
INSTALL=1; ARGS=()
for a in "$@"; do [ "$a" = --no-install ] && INSTALL=0 || ARGS+=("$a"); done
DEST=${ARGS[0]:-${S2_BASE:?set S2_BASE or give a destination}/tools/thalkak}

if [ ! -d "$DEST/.git" ]; then
  git clone https://github.com/CSSB-SNU/Thal-Kak.git "$DEST"
fi
cd "$DEST"
git checkout -q "$COMMIT"
echo "Thal-Kak at $(git rev-parse HEAD)"

if git apply --reverse --check "$PATCH" 2>/dev/null; then
  echo "MSA patch already applied"
else
  git apply --check "$PATCH"
  git apply "$PATCH"
  echo "MSA patch applied"
fi
git --no-pager diff --stat

if [ $INSTALL = 1 ]; then
  command -v pixi > /dev/null || { echo "pixi not found: see https://pixi.sh" >&2; exit 1; }
  pixi install
  pixi run postinstall
fi
echo "Next: copy setup/env.example.sh to \$S2_BASE/tools/env_thalkak.sh and edit it (or set THALKAK_ENV)."
