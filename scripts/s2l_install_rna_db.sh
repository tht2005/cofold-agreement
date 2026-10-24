#!/usr/bin/env bash
# Install Thal-Kak's RNA MSA databases (Rfam, RNAcentral) into rna_root (see Thal-Kak's db_paths.yaml); only one
# A13(h) entry (8QJK, a 4-nt poly-A RNA chain) needs them. Rfam's default easy-cluster died in mergeclusters at
# ~510 GB of RAM with mmseqs 18.8cc5c, so before running this, switch Rfam to easy-linclust in Thal-Kak's
# install/lib/build.sh (their own documented workaround for that failure; we also set mem="50G" there). A
# watchdog kills any mmseqs of this install whose RSS passes RSS_MAX_GB (default 300), to protect other jobs on a
# shared node. Our install: Rfam 15.1, RNAcentral release 28. Avoid the static mmseqs 76de5d8: its linclust v2
# segfaulted in align2clust on Rfam.
# Usage: [MM=<mmseqs>] bash s2l_install_rna_db.sh <log>
set -u
B=${S2_BASE:?set S2_BASE to the project directory}; LOG=$(realpath -m "$1")
T=${THALKAK_DIR:-$B/tools/thalkak}
MM=${MM:-$T/.pixi/envs/default/bin/mmseqs}
RSS_MAX_KB=$(( ${RSS_MAX_GB:-300} * 1024 * 1024 ))
cd "$T" && source "${THALKAK_ENV:-$B/tools/env_thalkak.sh}"
pixi run --manifest-path pixi.toml ./install_db.sh --family rna --threads 32 --keep-archives --mmseqs "$MM" >>"$LOG" 2>&1 &
IPID=$!
echo "$(date -Is) install pid $IPID; watchdog at ${RSS_MAX_GB:-300} GB" >>"$LOG.watchdog"
while kill -0 $IPID 2>/dev/null; do
  for p in $(pgrep -u "$(id -u)" -x mmseqs); do
    grep -q thalkak_db/rna /proc/$p/cmdline 2>/dev/null || continue
    rss=$(awk '/VmRSS/{print $2}' /proc/$p/status 2>/dev/null); [ -n "$rss" ] || continue
    if [ "$rss" -gt "$RSS_MAX_KB" ]; then
      echo "$(date -Is) killing mmseqs $p at $((rss/1048576)) GB: $(tr '\0' ' ' </proc/$p/cmdline | cut -c1-200)" >>"$LOG.watchdog"
      kill $p
    fi
  done
  sleep 30
done
wait $IPID; rc=$?
echo "$(date -Is) install exited $rc" >>"$LOG.watchdog"
