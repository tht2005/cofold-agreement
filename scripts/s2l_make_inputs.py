"""Amendment A13(h) of the analysis protocol: Thal-Kak inputs to rerun the core entries whose release runs had
ligands, with those ligands, under the release's settings (as E+, s2e_make_inputs.py).

Proteins: the chains of the released Boltz-2 seed-1 sample-0 prediction (as the bridge arm). Ligands: the ligand
chains of the released Protenix-v1 seed-1 sample-0 prediction, which keeps CCD codes, grouped by code with copy
numbers. Left out: entries with a SMILES-only ligand (release names l01-l04) and entries whose Protenix and Boltz-2
ligand-chain counts differ. Queue thresholds as s2e_queue_thresholds.py (protein residues): > 1,500 -> 70 GB,
> 1,000 -> 45 GB, else the queue default; large targets go last.

Writes <run_dir>/inputs/ligand/<pdb_id>.yaml, <run_dir>/queue.txt and <run_dir>/ligand_entries.csv.
Usage: python -I s2l_make_inputs.py <s2_targets.csv> <run_dir> <model_config.yaml>
"""
import csv
import os
import sys

import gemmi
import yaml

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # our own scripts dir; -I leaves it out
from s2e_make_inputs import METHOD, entities  # noqa: E402

TIERS = [(1500, 70000), (1000, 45000)]


def ligand_chains(path):
    st = gemmi.read_structure(path)
    out = []
    for ch in st[0]:
        het = [r for r in ch if r.het_flag == "H" and r.name not in ("HOH", "WAT")]
        if het and not any(r.het_flag != "H" for r in ch):
            out.append([r.name for r in het])
    return out, st


def main():
    targets, run_dir, model_config = sys.argv[1], os.path.abspath(sys.argv[2]), os.path.abspath(sys.argv[3])
    seen, rows, queue = set(), [], []
    for r in csv.DictReader(open(targets)):
        p = r["pdb_id"]
        if p in seen:
            continue
        seen.add(p)
        b2_lig, b2 = ligand_chains(os.path.join(r["run_B2"], f"{p}_seed_1_sample_0.pdb"))
        if not b2_lig:
            continue
        p1_lig, _ = ligand_chains(os.path.join(r["run_P1"], f"{p}_seed_1_sample_0.pdb"))
        names = [n for lig in p1_lig for n in lig]
        note = ""
        if any(n.lower().startswith("l0") for n in names):
            note = "smiles ligand"
        elif len(p1_lig) != len(b2_lig) or any(len(l) != 1 for l in p1_lig):
            note = f"ligand chains differ (B2 {len(b2_lig)}, P1 {len(p1_lig)})"
        prot = [gemmi.one_letter_code([res.name for res in ch]) for ch in b2[0]
                if any(res.het_flag != "H" for res in ch)]
        ents = entities(prot)
        n_res = sum(len(e["seq"]) * e["copy"] for e in ents)
        rows.append({"pdb_id": p, "protein_residues": n_res, "ligands": ";".join(names), "note": note})
        if note:
            continue
        counts = {}
        for n in names:
            counts[n] = counts.get(n, 0) + 1
        ents += [{"type": "ligand", "ccd": n, "copy": c} for n, c in counts.items()]
        d = os.path.join(run_dir, "inputs", "ligand")
        os.makedirs(d, exist_ok=True)
        doc = {"Method": {"jobname": p, **METHOD, "model_config": model_config,
                          "base_dir": os.path.join(run_dir, "outputs", "ligand", p)},
               "Entity": ents}
        path = os.path.join(d, f"{p}.yaml")
        with open(path, "w") as fh:
            yaml.safe_dump(doc, fh, sort_keys=False)
        need = next((mib for n, mib in TIERS if n_res > n), None)
        queue.append((need or 0, path, need))
    queue.sort(key=lambda x: x[0])  # large targets last
    with open(os.path.join(run_dir, "queue.txt"), "w") as fh:
        fh.write("".join(f"{path} {need}\n" if need else f"{path}\n" for _, path, need in queue))
    with open(os.path.join(run_dir, "ligand_entries.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} ligand entries; {len(queue)} inputs; left out: "
          + str([(x['pdb_id'], x['note']) for x in rows if x['note']]))
    print("thresholds:", {k: sum(1 for q in queue if q[2] == k) for k in (None, 45000, 70000)})


if __name__ == "__main__":
    main()
