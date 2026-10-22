"""Build the A8 retry queue for an E+ run: one more attempt for every model that has no complete attempt yet.

A target qualifies if it was attempted (a .done or .failed marker) and some model has no complete attempt by
s2e_collect's rule (5 raw samples plus a summary CSV, in any attempt folder). Thal-Kak runs a model whose run
ran out of memory as "completed", so .done targets can qualify too. The retry input is the original input with
Method.structure cut down to the missing models; base_dir is unchanged, so Thal-Kak reuses the saved MSA and
writes each model to a new <name>_YYYY_MM_DD_HH_MM_SS folder, where s2e_collect finds it.
Every retry waits for max(the target's own threshold, --min-free) MiB, since all failures so far were other jobs
filling the card after the claim.

Each model gets at most --max-attempts attempts in all (A9, 21 Oct: 3, since every failure so far was other jobs
filling the card). A start of the target in <run_dir>/logs/queue.log counts as an attempt of all three models; a start
in <run_dir>/retry*/logs/queue.log counts for the models in that retry's input. A model at the cap is listed as
exhausted and left out. A try that failed in the MSA step before any model started (FAIL-msa and no structure line
in its section of the target's log) is not an attempt; a target whose only tries were such failures waits for its own
threshold (default 30,000 MiB), not --min-free, and is not flagged. A try whose models ran on an MSA that Thal-Kak rebuilt
without templates (its log section says "retrying without templates") is not an attempt either: such targets are
rerun by s2e_redo_notmpl.sh. A target that is running (a .claim marker) is skipped. Models with no out-of-memory message in
any of the target's logs are flagged, since A9's extra attempts are for out-of-memory failures only.

Writes <retry_dir>/inputs/<arm>/<target>.yaml and <retry_dir>/queue.txt (lines `<input.yaml> <min_free_mib>`,
in the original queue order). Run it with: VRAM_HOOK=1 bash s2e_run_queue.sh <retry_dir>
Usage: python -I s2e_make_retry.py <run_dir> <retry_dir> [--min-free MiB] [--max-attempts N]
"""
import glob
import importlib.util
import os
import re
import sys

import yaml

MODEL_NAME = {"B2": "boltz2", "C1": "chai1", "P1": "protenix_v1"}
DEFAULT_MIN_FREE = 30000  # the main queue's threshold for lines without their own
OOM = re.compile(r"out of memory|OutOfMemoryError|CUSOLVER_STATUS_ALLOC_FAILED|cusolver.*handle", re.I)


def attempts(run, arm, name):
    """Attempts per model so far, from the start lines of the main queue and of every retry queue."""
    tag = f"{arm}.{name}"

    def starts(q):  # start lines, less the tries that failed in the MSA step or ran without templates (log sections)
        if not os.path.exists(q):
            return 0
        n = sum(1 for l in open(q) if f" start {tag} on " in l)
        log = os.path.join(os.path.dirname(q), f"{tag}.log")
        if os.path.exists(log):
            # text before the first "=== ... attempt" header (early runs had none) holds no MSA failure (checked 21 Oct)
            for sec in re.split(r"^=== .* attempt on GPU", open(log, errors="replace").read(), flags=re.M)[1:]:
                n -= "FAIL-msa" in sec and "| structure |" not in sec
                # Thal-Kak's no-template fallback: not the E+ setting, rerun from scratch (s2e_redo_notmpl.sh)
                n -= "retrying without templates" in sec and "| structure |" in sec
        return n

    n = dict.fromkeys(MODEL_NAME.values(), starts(os.path.join(run, "logs", "queue.log")))
    for q in glob.glob(os.path.join(run, "retry*", "logs", "queue.log")):
        k = starts(q)
        if k:
            inp = os.path.join(os.path.dirname(os.path.dirname(q)), "inputs", arm, f"{name}.yaml")
            for m in yaml.safe_load(open(inp))["Method"]["structure"]:
                n[m] += k
    return n


def running(run, tag):
    return any(os.path.isdir(p) for p in [os.path.join(run, "markers", f"{tag}.claim")]
               + glob.glob(os.path.join(run, "retry*", "markers", f"{tag}.claim")))


def oom_seen(run, tag):
    logs = [os.path.join(run, "logs", f"{tag}.log")] + glob.glob(os.path.join(run, "retry*", "logs", f"{tag}.log"))
    return any(OOM.search(open(f, errors="replace").read()) for f in logs if os.path.exists(f))


def load_collect():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "s2e_collect.py")
    spec = importlib.util.spec_from_file_location("s2e_collect", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    args = sys.argv[1:]
    min_free, max_attempts = 50000, 3
    if "--min-free" in args:
        i = args.index("--min-free")
        min_free = int(args[i + 1])
        del args[i:i + 2]
    if "--max-attempts" in args:
        i = args.index("--max-attempts")
        max_attempts = int(args[i + 1])
        del args[i:i + 2]
    run, retry = args
    collect = load_collect()
    os.makedirs(retry, exist_ok=True)
    lines, exhausted = [], []
    for line in open(os.path.join(run, "queue.txt")):
        if not line.strip():
            continue
        path, *need = line.split()
        arm, name = os.path.basename(os.path.dirname(path)), os.path.basename(path)[:-5]
        tag = f"{arm}.{name}"
        if not any(os.path.exists(os.path.join(run, "markers", f"{tag}.{s}")) for s in ("done", "failed")):
            continue
        runs = collect.run_dirs(run, arm, name)
        missing = [MODEL_NAME[k[4:]] for k, v in runs.items() if v is None]
        if not missing:
            continue
        if running(run, tag):
            print(f"{tag:28s} running now, skipped")
            continue
        tries = attempts(run, arm, name)
        exhausted += [f"{tag}:{m}({tries[m]})" for m in missing if tries[m] >= max_attempts]
        missing = [m for m in missing if tries[m] < max_attempts]
        if not missing:
            continue
        msa_only = all(tries[m] == 0 for m in missing)
        flag = "" if msa_only or oom_seen(run, tag) else "  NO OUT-OF-MEMORY MESSAGE IN LOGS: check before retrying"
        flag += "  (MSA failures only)" if msa_only else ""
        d = yaml.safe_load(open(path))
        assert sorted(d["Method"]["structure"]) == sorted(MODEL_NAME.values()), path
        d["Method"]["structure"] = missing
        out = os.path.join(retry, "inputs", arm, f"{name}.yaml")
        os.makedirs(os.path.dirname(out), exist_ok=True)
        with open(out, "w") as f:
            yaml.safe_dump(d, f, sort_keys=False)
        own = int(need[0]) if need else DEFAULT_MIN_FREE
        n = own if msa_only else max(own, min_free)
        lines.append(f"{os.path.abspath(out)} {n}")  # absolute: the worker runs from tools/thalkak
        print(f"{tag:28s} {','.join(missing):26s} {n} MiB  attempts so far "
              f"{','.join(str(tries[m]) for m in missing)}{flag}")
    with open(os.path.join(retry, "queue.txt"), "w") as f:
        f.write("".join(l + "\n" for l in lines))
    print(f"retry queue: {len(lines)} targets -> {os.path.join(retry, 'queue.txt')}")
    print(f"exhausted ({max_attempts} attempts): {', '.join(exhausted) or 'none'}")


if __name__ == "__main__":
    main()
