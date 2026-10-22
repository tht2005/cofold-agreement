#!/usr/bin/env bash
# Rerun targets whose MSA Thal-Kak built without templates (s2e_audit.sh NOTMPL; 8rdc, 9ckx, 9esg on 21 Oct),
# with a templated MSA and all three models. Decided 21 Oct, 07:20 UTC (A9). Per target:
#   - hold its .claim (skip the target if a worker or the prebuild holds it), so nothing else touches it meanwhile;
#   - keep the no-template run, renamed: msa/colab -> msa/colab_notmpl, structure -> structure_notmpl,
#     top5 -> top5_notmpl (s2e_collect and s2e_audit read only structure/), and remove the .done (or .failed)
#     marker (9h4d: stopped mid-run on a no-template MSA, so .failed);
#   - build a templated MSA with s2e_msa_build.py (up to TRIES tries, WAIT_S apart);
#   - release the claim and append the target's queue line to queue.txt, so a worker runs the three models.
# The no-template run is not an attempt (s2e_make_retry.py drops attempts whose log says Thal-Kak retried without
# templates).
# Usage: [TRIES=3] [WAIT_S=300] bash s2e_redo_notmpl.sh <run_dir> <arm>.<name> ...
set -u
RUN=$(realpath "$1"); shift
TRIES=${TRIES:-3}
WAIT_S=${WAIT_S:-300}
B=${S2_BASE:?set S2_BASE to the project directory}
S=$B/scripts
source "${THALKAK_ENV:-$B/tools/env_thalkak.sh}"
cd "${THALKAK_DIR:-$B/tools/thalkak}"
mkdir -p "$RUN/logs/msa"
say() { echo "$(date -Is) $*" >> "$RUN/logs/msa_prebuild.log"; }
for tag in "$@"; do
  arm=${tag%%.*}; name=${tag#*.}
  input=$RUN/inputs/$arm/$name.yaml
  line=$(awk -v f="$input" '$1 == f' "$RUN/queue.txt" | head -1)
  out=$RUN/outputs/$arm/$name
  [ -n "$line" ] && [ -d "$out/msa/colab" ] || { say "redo $tag: no queue line or no MSA folder, left alone"; continue; }
  mkdir "$RUN/markers/$tag.claim" 2>/dev/null || { say "redo $tag: claimed, left alone"; continue; }
  for d in msa/colab structure top5; do [ -e "$out/$d" ] && mv "$out/$d" "$out/${d}_notmpl"; done
  rm -f "$RUN/markers/$tag.done" "$RUN/markers/$tag.failed"
  say "redo $tag: no-template run kept as *_notmpl, .done/.failed removed"
  for try in $(seq "$TRIES"); do
    t0=$(date +%s)
    echo "=== $(date -Is) MSA rebuild with templates, try $try of $TRIES" >> "$RUN/logs/msa/$tag.log"
    if pixi run python -I "$S/s2e_msa_build.py" "$input" < /dev/null >> "$RUN/logs/msa/$tag.log" 2>&1; then
      say "built $tag in $(( $(date +%s) - t0 )) s (try $try of $TRIES)"; break
    fi
    say "MSA build error $tag in $(( $(date +%s) - t0 )) s (try $try of $TRIES)"
    [ "$try" -lt "$TRIES" ] && sleep "$WAIT_S"
  done
  rmdir "$RUN/markers/$tag.claim"
  echo "$line" >> "$RUN/queue.txt"; say "re-queued $tag"
done
