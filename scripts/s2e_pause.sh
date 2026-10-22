#!/usr/bin/env bash
# Pause or resume the E+ workers of a run without stopping them: a gpuN.busy marker on every GPU makes
# s2e_run_queue.sh wait before its next target, as if all cards were ours. A target already running is left alone;
# its own marker is skipped here, and the worker removes that marker when the run ends, so pause again afterwards.
# Usage: bash s2e_pause.sh <run_dir> pause|resume [reason]
set -u
RUN=$1; what=$2; why=${3:-}
case $what in
  pause)
    busy=" $(for p in $(pgrep -f "thalkak full --input"); do tr '\0' '\n' < "/proc/$p/environ" 2>/dev/null \
                | sed -n 's/^CUDA_VISIBLE_DEVICES=//p'; done | sort -u | tr '\n' ' ')"
    for g in $(nvidia-smi --query-gpu=index --format=csv,noheader); do
      if [[ $busy == *" $g "* ]]; then echo "gpu$g: a run of ours is active, left alone"
      else mkdir "$RUN/markers/gpu$g.busy" 2>/dev/null && echo "gpu$g: paused"; fi
    done
    echo "$(date -Is) paused: $why. Resume: bash s2e_pause.sh $RUN resume" >> "$RUN/PAUSED.txt" ;;
  resume)
    rm -f "$RUN/PAUSED.txt"
    busy=" $(for p in $(pgrep -f "thalkak full --input"); do tr '\0' '\n' < "/proc/$p/environ" 2>/dev/null \
                | sed -n 's/^CUDA_VISIBLE_DEVICES=//p'; done | sort -u | tr '\n' ' ')"
    for m in "$RUN"/markers/gpu*.busy; do
      [ -e "$m" ] || continue
      g=$(basename "$m" .busy); g=${g#gpu}
      [[ $busy == *" $g "* ]] && continue
      rmdir "$m" && echo "gpu$g: resumed"
    done ;;
esac
ls "$RUN/markers" | grep busy | tr '\n' ' '; echo
