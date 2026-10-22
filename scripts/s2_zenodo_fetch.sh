#!/usr/bin/env bash
# Parallel HTTP-range download with per-chunk retry and md5 check.
# Usage: s2_zenodo_fetch.sh <url> <out_file> <md5> [n_parallel=16] [chunk_mb=256]
set -euo pipefail
url=$1; out=$2; md5=$3; npar=${4:-16}; chunk=$(( ${5:-256} * 1024 * 1024 ))
size=$(curl -sIL "$url" | tr -d '\r' | awk 'tolower($1)=="content-length:"{v=$2} END{print v}')
parts="$out.parts"; mkdir -p "$parts"
n=$(( (size + chunk - 1) / chunk ))
echo "$(date -Is) $out: $size bytes, $n chunks"
seq 0 $((n - 1)) | xargs -P "$npar" -I{} bash -c '
  i={}; s=$((i * '"$chunk"')); e=$((s + '"$chunk"' - 1)); [ $e -ge '"$size"' ] && e=$(('"$size"' - 1))
  want=$((e - s + 1)); f="'"$parts"'/$(printf %05d $i)"
  for try in $(seq 1 30); do
    have=$( [ -f "$f" ] && stat -c %s "$f" || echo 0 )
    [ "$have" -eq "$want" ] && exit 0
    [ "$have" -gt "$want" ] && rm -f "$f" && have=0
    curl -s -m 900 -r $((s + have))-$e "'"$url"'" >> "$f" || sleep 10
  done
  echo "chunk $i failed" >&2; exit 1'
cat "$parts"/* > "$out"
got=$(md5sum "$out" | cut -d" " -f1)
if [ "$got" = "$md5" ]; then rm -rf "$parts"; echo "$(date -Is) $out: md5 OK"; else echo "$(date -Is) $out: md5 MISMATCH $got" >&2; exit 1; fi
