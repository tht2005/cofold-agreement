#!/usr/bin/env bash
# Audit an E+ run: for every target marked .done, check each model's raw output the way s2e_collect.py does
# (structure/<model>/common/ has <pdb>_seed_1_sample_0..4.pdb and a *_results_summary.csv).
# Thal-Kak counts a model whose run ran out of memory as "completed" (seen for Chai-1 on 8vbw and 9cxr,
# 2026-10-20), so a target can be marked .done with a model missing. Thal-Kak's top5/ folders are not used:
# its bond-length filter can empty them even when all 5 samples exist (Protenix on 9cxr).
# A rerun writes each model to <name>_YYYY_MM_DD_HH_MM_SS next to the first attempt; as in s2e_collect, a model
# counts as complete if any attempt is.
# Prints one HOLE line per incomplete target (counts = whole samples in the newest attempt, '-' = no summary or
# fewer than 5 rows in it,
# xN = N attempts), then a summary line.
# Also prints NOTMPL for a .done target whose MSA folder was built without templates: when colabfold_batch fails,
# Thal-Kak quietly reruns it without templates (8rdc, 9ckx, 9esg on 21 Oct, during ColabFold download timeouts).
# The check reads the MSA folder's current config.json, so it describes the newest MSA, not every attempt's.
# Usage: bash s2e_audit.sh <run_dir>
set -u
RUN=$1
declare -A DIR=([B2]=boltz_results_%s_colab_boltz2 [C1]=chai-1_results_%s_colab_chai1
                [P1]=protenix_v1_results_%s_colab_protenix_v1)
ok=0; hole=0; rerun=0; notmpl=0
for m in "$RUN"/markers/*.done; do
  [ -e "$m" ] || continue
  tag=$(basename "$m" .done); arm=${tag%%.*}; p=${tag#*.}
  counts=; full=1; tries_max=1
  for md in B2 C1 P1; do
    base=$RUN/outputs/$arm/$p/structure/$(printf "${DIR[$md]}" "$p")
    good=0; first=; tries=0
    for t in $(ls -d "$base"_20[0-9][0-9]_* 2>/dev/null | sort -r) "$base"; do
      [ -d "$t" ] || continue
      tries=$((tries + 1)); d=$t/common
      n=0  # whole samples only: a file cut short (e.g. /data full mid-write) has no final END record
      for k in 0 1 2 3 4; do
        f=$d/${p}_seed_1_sample_$k.pdb
        [ -e "$f" ] && tail -c 400 "$f" | grep -v '^ *$' | tail -1 | grep -q '^END' && n=$((n + 1))
      done
      s=-; for c in "$d"/*_results_summary.csv; do [ -e "$c" ] && [ "$(grep -c . "$c")" -ge 6 ] && s=; break; done
      [ -z "$first" ] && first=$n$s
      [ "$n" -eq 5 ] && [ -z "$s" ] && good=1
    done
    [ $tries -gt 1 ] && first="${first}x$tries"
    [ $tries -gt $tries_max ] && tries_max=$tries
    counts="$counts $md=${first:-0-}"
    [ $good = 1 ] || full=0
  done
  [ $tries_max -gt 1 ] && rerun=$((rerun + 1))
  grep -q '"use_templates": true' "$RUN/outputs/$arm/$p/msa/colab/config.json" 2>/dev/null \
    || { notmpl=$((notmpl + 1)); echo "NOTMPL $tag"; }
  if [ $full = 1 ]; then ok=$((ok + 1)); else hole=$((hole + 1)); echo "HOLE $tag$counts"; fi
done
echo "done=$((ok + hole)) complete=$ok hole=$hole rerun=$rerun notmpl=$notmpl failed=$(ls "$RUN"/markers | grep -c '\.failed$')"
