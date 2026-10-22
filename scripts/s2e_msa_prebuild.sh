#!/usr/bin/env bash
# Build the MSAs of an E+ queue ahead of the GPU workers, one target at a time, with s2e_msa_build.py (ColabFold read
# timeout 120 s instead of 6.02 s; added 21 Oct after ColabFold download timeouts failed the MSA step of 6 targets).
#   - targets: the given tags (<arm>.<name>), else every queue line with no marker yet, from the end of the queue;
#   - a target whose a3m and method_log.yaml already exist, built with templates, is skipped (Thal-Kak will reuse
#     them); an MSA that Thal-Kak's fallback built without templates is rebuilt;
#   - while building, the target's .claim marker is held, so no worker starts it at the same time; a target a worker
#     has claimed is skipped (that worker runs the MSA itself, as before);
#   - a worker that passed the target's line during the build skipped it, so afterwards the line is appended to
#     queue.txt again (workers read the file line by line, so they reach it; a .done target is skipped there). A target
#     with a .failed marker is built without a claim and not re-queued: it is for the retry pass (s2e_make_retry.py);
#   - up to TRIES tries per target (default 3), WAIT_S apart (default 300); no GPU is used, and nothing is an attempt.
# Log: <run_dir>/logs/msa_prebuild.log (one line per try), build output in <run_dir>/logs/msa/<tag>.log.
# Usage: [TRIES=3] [WAIT_S=300] bash s2e_msa_prebuild.sh <run_dir> [tag ...]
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
tag_of() { echo "$(basename "$(dirname "$1")").$(basename "$1" .yaml)"; }
if [ $# -gt 0 ]; then want=" $* "; else want=; fi
lines=$(awk 'NF' "$RUN/queue.txt" | awk '!seen[$1]++')  # first line per input, in queue order
[ -z "$want" ] && lines=$(tac <<< "$lines")  # from the end, so the workers (from the front) rarely meet a held claim
while read -r input need; do
  tag=$(tag_of "$input")
  if [ -n "$want" ]; then [[ $want == *" $tag "* ]] || continue
  else ls "$RUN/markers/$tag".* >/dev/null 2>&1 && continue; fi
  [ -e "$RUN/markers/$tag.done" ] && { say "skip $tag: done"; continue; }
  base=$(sed -n 's/^ *base_dir: *//p' "$input")
  if [ -e "$base/msa/colab/$(basename "$input" .yaml).a3m" ] && [ -e "$base/msa/colab/method_log.yaml" ] \
     && grep -q '"use_templates": true' "$base/msa/colab/config.json" 2>/dev/null; then
    say "skip $tag: MSA already built"; continue
  fi
  failed=0; [ -e "$RUN/markers/$tag.failed" ] && failed=1
  if [ $failed = 0 ]; then mkdir "$RUN/markers/$tag.claim" 2>/dev/null || { say "skip $tag: claimed by a worker"; continue; }; fi
  for try in $(seq "$TRIES"); do
    t0=$(date +%s)
    echo "=== $(date -Is) MSA prebuild try $try of $TRIES" >> "$RUN/logs/msa/$tag.log"
    if pixi run python -I "$S/s2e_msa_build.py" "$input" < /dev/null >> "$RUN/logs/msa/$tag.log" 2>&1; then
      say "built $tag in $(( $(date +%s) - t0 )) s (try $try of $TRIES)"; ok=1; break
    fi
    say "MSA build error $tag in $(( $(date +%s) - t0 )) s (try $try of $TRIES)"; ok=0
    [ "$try" -lt "$TRIES" ] && sleep "$WAIT_S"
  done
  if [ $failed = 0 ]; then
    rmdir "$RUN/markers/$tag.claim"
    echo "$input${need:+ $need}" >> "$RUN/queue.txt"; say "re-queued $tag"
  fi
done <<< "$lines"
say "prebuild finished"
