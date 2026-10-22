"""Give large E+ targets their own free-GPU-memory threshold in a queue file (in place; the original is kept as
queue.orig.txt).

Under the repository defaults, Boltz-2 ran out of memory on 8iq5 (1,836 residues) twice with ~48 GB free, and the
release's settings use the full MSA, which needs more. Targets above 1,500 residues wait for >= 70 GB free and go
to the end of the queue, so a long wait holds up nothing else; targets above 1,000 residues wait for >= 45 GB.
Usage: python -I s2e_queue_thresholds.py <run_dir>
"""
import os
import shutil
import sys

import yaml

TIERS = [(1500, 70000), (1000, 45000)]  # (residues above, MiB needed)


def n_residues(path):
    d = yaml.safe_load(open(path))
    return sum(len(e["seq"]) * int(e.get("copy", 1)) for e in d["Entity"])


def main():
    run = sys.argv[1]
    q, orig = os.path.join(run, "queue.txt"), os.path.join(run, "queue.orig.txt")
    if not os.path.exists(orig):
        shutil.copyfile(q, orig)
    head, tail = [], []
    for line in open(orig).read().split("\n"):
        if not line.strip():
            continue
        path = line.split()[0]
        n = n_residues(path)
        need = next((mib for cut, mib in TIERS if n > cut), None)
        if need is None:
            head.append(path)
        else:
            (tail if need == TIERS[0][1] else head).append(f"{path} {need}")
            print(f"{need} MiB  {n:5d} residues  {path}")
    with open(q, "w") as f:
        f.write("\n".join(head + tail) + "\n")
    print(f"queue {len(head) + len(tail)} lines, {len(tail)} moved to the end")


if __name__ == "__main__":
    main()
