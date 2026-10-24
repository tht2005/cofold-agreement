#!/usr/bin/env bash
# A13(h): re-queue 8qjk (RNA chain; failed in the MSA step on 22 Oct because Thal-Kak's RNA MSA databases were not
# installed) once install_db.sh --family rna has finished. Waits for the install's "installed 2 database(s)" line and
# the six files msa_generation.py checks, then builds <run_dir>/retry2 with s2e_make_retry.py (MSA-only failures are
# not attempts, so 8qjk is queued with all three models at its own threshold) and starts one VRAM_HOOK worker on it.
# The saved protein MSA is reused; only the RNA search runs. Gives up if the install log shows an ERROR line.
# Usage: bash s2l_requeue_after_rna_db.sh <run_dir> <install_log>
set -u
B=${S2_BASE:?set S2_BASE to the project directory}; cd $B
T=${THALKAK_DIR:-$B/tools/thalkak}
PY=${PY:-$B/venv/bin/python}
RUN=$(realpath "$1"); LOG=$2
RNA=$(sed -n 's/^rna_root: *//p' "$T/db_paths.yaml")
say() { echo "$(date -Is) $*"; }
while :; do
  grep -q "^ERROR" "$LOG" && { say "install failed; see $LOG"; exit 1; }
  grep -q "=== installed 2 database(s)" "$LOG" && break
  sleep 300
done
for f in rfam/rfam_v_latest.mdf rfam/rfam_clust_rep_seq.fasta rfam/rfam_clust_rep_seq.fasta.ssi \
         rnacentral/rnacentral_v_latest.mdf rnacentral/rnacentral_clust_rep_seq.fasta \
         rnacentral/rnacentral_clust_rep_seq.fasta.ssi; do
  [ -s "$RNA/$f" ] || { say "missing $RNA/$f"; exit 1; }
done
say "RNA databases in $RNA; building $RUN/retry2"
$PY -I scripts/s2e_make_retry.py "$RUN" "$RUN/retry2" || exit 1
grep -v 8qjk "$RUN/retry2/queue.txt" && { say "retry2 queues more than 8qjk; not starting"; exit 1; }
say "starting worker on $RUN/retry2"
VRAM_HOOK=1 DISK_MIN_GB=40 bash scripts/s2e_run_queue.sh "$RUN/retry2"
say "worker finished"
