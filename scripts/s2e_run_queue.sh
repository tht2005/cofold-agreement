#!/usr/bin/env bash
# Run the E+ queue one target at a time on a shared multi-GPU server, politely:
#   - before each target, take the GPU with the most free memory, and wait while none has >= MIN_FREE_MIB;
#   - one Thal-Kak `full` run at a time per worker (MSA on the ColabFold server, then the three models);
#   - a target with a .done marker is skipped, so the queue can be stopped and restarted;
#   - a failed target gets a .failed marker and the queue moves on; this queue never retries it, not even when it is
#     restarted or another worker reaches that line (A8 allows one retry, run by s2e_make_retry.py in its own run dir);
#   - several workers may share one queue: each claims a target with an atomic mkdir;
#   - workers never share a GPU: a GPU running one of our Thal-Kak jobs (seen in /proc, or a gpuN.busy marker) is skipped,
#     since two Boltz-2 runs on one card ran out of memory;
#   - a queue line may carry its own threshold after the path (`<input.yaml> <min_free_mib>`), for large targets;
#   - no target starts while /data has under DISK_MIN_GB free (default 40): other users filled /data at ~50 GB/h on
#     20-21 Oct, and a run that hits a full disk can leave a half-written MSA folder that a retry would reuse;
#   - a rerun appends to the target's log, so the first attempt's error text is kept;
#   - with VRAM_HOOK=1, each model process holds RESERVE_MIB (default: the target's threshold - 2048) for its whole
#     run and waits for it if it is gone (s2e_vram_hook/); peaks are logged to <run_dir>/logs/vram.csv;
#   - an input that does not exist (seen from tools/thalkak, where Thal-Kak runs) is logged as BAD INPUT and marked
#     .failed with no start line, so it never counts as an attempt (a relative path broke the 9d5y hook test, 21 Oct);
#   - a try that failed in the MSA step before any model started (FAIL-msa and no structure line in this try's log;
#     ColabFold timed out on 4 targets on 21 Oct) is not an attempt: it is logged as MSA-FAILED, the GPU is released,
#     and the target is tried again after MSA_WAIT_S (default 900), up to MSA_TRIES tries in all (default 3), then
#     marked .failed. s2e_make_retry.py does not count these tries;
#   - with YIELD_QUEUE=<other run_dir>/queue.txt, this worker leaves cards with >= YIELD_MIB (default 45000) free to that
#     queue while one of its targets needing >= YIELD_MIB is neither done, failed nor running (22 Oct: the <=40 GB retry
#     workers took a 59 GB card that a waiting 45 GB target could have used); POLL_S (default 300) is the wait between checks.
# Usage: [DISK_MIN_GB=40] [POLL_S=300] [YIELD_QUEUE=... [YIELD_MIB=45000]] [MSA_TRIES=3] [MSA_WAIT_S=900] [VRAM_HOOK=1 [RESERVE_MIB=...]] bash s2e_run_queue.sh <run_dir> [min_free_mib]
set -u
RUN=$(realpath "$1")
MIN_FREE_MIB=${2:-30000}
DISK_MIN_GB=${DISK_MIN_GB:-40}
VRAM_HOOK=${VRAM_HOOK:-0}
MSA_TRIES=${MSA_TRIES:-3}
MSA_WAIT_S=${MSA_WAIT_S:-900}
POLL_S=${POLL_S:-300}
YIELD_QUEUE=${YIELD_QUEUE:-}
YIELD_MIB=${YIELD_MIB:-45000}
B=${S2_BASE:?set S2_BASE to the project directory}
source "${THALKAK_ENV:-$B/tools/env_thalkak.sh}"
cd "${THALKAK_DIR:-$B/tools/thalkak}"
mkdir -p "$RUN/logs" "$RUN/markers"
our_gpus() {  # GPUs where one of our Thal-Kak runs is going
  for p in $(pgrep -f "thalkak full --input"); do
    tr '\0' '\n' < "/proc/$p/environ" 2>/dev/null | sed -n 's/^CUDA_VISIBLE_DEVICES=//p'
  done
  for m in "$RUN"/markers/gpu*.busy; do [ -e "$m" ] && basename "$m" .busy | sed 's/^gpu//'; done
}
big_waiting() {  # targets of YIELD_QUEUE needing >= YIELD_MIB that are not done, failed or running
  [ -n "$YIELD_QUEUE" ] || { echo 0; return; }
  local m n=0 i k t
  m=$(dirname "$YIELD_QUEUE")/markers
  while read -r i k; do
    [ -n "$i" ] && [ "${k:-0}" -ge "$YIELD_MIB" ] || continue
    t=$(basename "$(dirname "$i")").$(basename "$i" .yaml)
    [ -e "$m/$t.done" ] || [ -e "$m/$t.failed" ] || pgrep -f "thalkak full --input $i" > /dev/null || n=$((n + 1))
  done < "$YIELD_QUEUE"
  echo $n
}
msa_only() {  # did the try logged from byte $2 of log $1 fail in the MSA step before any model started?
  tail -c +"$(( $2 + 1 ))" "$1" | grep -q "FAIL-msa" && ! tail -c +"$(( $2 + 1 ))" "$1" | grep -q "| structure |"
}
while read -r input need; do
  [ -z "$input" ] && continue
  need=${need:-$MIN_FREE_MIB}
  name=$(basename "$input" .yaml); arm=$(basename "$(dirname "$input")")
  tag="$arm.$name"
  [ -e "$RUN/markers/$tag.done" ] || [ -e "$RUN/markers/$tag.failed" ] && continue
  if [ ! -f "$input" ]; then
    echo "$(date -Is) BAD INPUT $tag: $input not found from $PWD" >> "$RUN/logs/queue.log"
    touch "$RUN/markers/$tag.failed"; continue
  fi
  mkdir "$RUN/markers/$tag.claim" 2>/dev/null || continue
  for try in $(seq "$MSA_TRIES"); do
  while :; do
    busy=" $(our_gpus | sort -u | tr '\n' ' ')"
    gpu=; free=0; cap=999999
    big=$(big_waiting); [ "$big" -gt 0 ] && cap=$YIELD_MIB  # leave the large cards to the waiting large targets
    read -r gpu free < <(nvidia-smi --query-gpu=index,memory.free --format=csv,noheader,nounits | tr -d ' ' | tr ',' ' ' \
                           | while read -r g f; do [[ $busy == *" $g "* ]] || [ "$f" -ge "$cap" ] || echo "$g $f"; done \
                           | sort -k2 -nr | head -1)
    disk=$(df --output=avail -BG /data | tail -1 | tr -dc 0-9)
    [ "$disk" -ge "$DISK_MIN_GB" ] && [ -n "$gpu" ] && [ "$free" -ge "$need" ] \
      && mkdir "$RUN/markers/gpu$gpu.busy" 2>/dev/null && break
    echo "$(date -Is) waiting for $tag: best free GPU ${gpu:-none} has ${free:-0} of $need MiB (ours:$busy); /data ${disk} of $DISK_MIN_GB GB; cards >= $cap MiB left to $big large" >> "$RUN/logs/queue.log"
    sleep "$POLL_S"
  done
  echo "$(date -Is) start $tag on GPU $gpu ($free MiB free)" >> "$RUN/logs/queue.log"
  t0=$(date +%s)
  # stdin from /dev/null: otherwise pixi/thalkak eat the rest of queue.txt and the loop ends after one target
  hook=()
  [ "$VRAM_HOOK" = 1 ] && hook=(PYTHONPATH="$B/scripts/s2e_vram_hook" S2_RESERVE_MIB="${RESERVE_MIB:-$((need - 2048))}"
                                S2_VRAM_TAG="$tag" S2_VRAM_LOG="$RUN/logs/vram.csv")
  off=$(stat -c %s "$RUN/logs/$tag.log" 2>/dev/null || echo 0)
  echo "=== $(date -Is) attempt on GPU $gpu ($free MiB free, /data $disk GB) ${hook[*]}" >> "$RUN/logs/$tag.log"
  if env "${hook[@]}" CUDA_VISIBLE_DEVICES=$gpu pixi run thalkak full --input "$input" < /dev/null >> "$RUN/logs/$tag.log" 2>&1; then
    touch "$RUN/markers/$tag.done"; rm -f "$RUN/markers/$tag.failed"; status=done
  elif msa_only "$RUN/logs/$tag.log" "$off"; then
    status=MSA-FAILED
  else
    touch "$RUN/markers/$tag.failed"; status=FAILED
  fi
  rmdir "$RUN/markers/gpu$gpu.busy"
  echo "$(date -Is) $status $tag in $(( $(date +%s) - t0 )) s (try $try of $MSA_TRIES)" >> "$RUN/logs/queue.log"
  [ "$status" = MSA-FAILED ] || break
  if [ "$try" -lt "$MSA_TRIES" ]; then sleep "$MSA_WAIT_S"; else touch "$RUN/markers/$tag.failed"; fi
  done
  rmdir "$RUN/markers/$tag.claim"
done < "$RUN/queue.txt"
echo "$(date -Is) queue finished" >> "$RUN/logs/queue.log"
