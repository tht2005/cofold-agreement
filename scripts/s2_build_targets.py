"""Build the S2 target list: FoldBench protein-protein interfaces released on or after
2024-01-01 with a seed-1 run (5 samples + CSV) for all three models.

FoldBench's chain IDs are label_asym_ids of its own reference assembly files, which can differ
from RCSB's asymmetric-unit IDs. So entities, sequences and hetero/homo are re-derived here from
those reference files; the earlier RCSB-based label is kept as kind_rcsb for comparison.

Usage: python -I s2_build_targets.py <foldbench_ppi_classified.csv> <extracted_dir> <foldbench_ref_dir> <out.csv>
<extracted_dir> holds boltz2/, chai1/, protenix_v1_base/ from the Zenodo release.
"""
import csv
import glob
import os
import sys
from collections import Counter

import gemmi

MODELS = {"B2": "boltz2", "C1": "chai1", "P1": "protenix_v1_base"}


def ref_entities(path):
    """subchain -> (entity_id, canonical one-letter sequence) from a reference mmCIF."""
    block = gemmi.cif.read(path).sole_block()
    seqs = {r[0]: gemmi.cif.as_string(r[1]).replace("\n", "")
            for r in block.find("_entity_poly.", ["entity_id", "pdbx_seq_one_letter_code_can"])}
    st = gemmi.read_structure(path)
    st.setup_entities()
    return {sc: (ent.name, seqs[ent.name]) for ent in st.entities if ent.name in seqs for sc in ent.subchains}


def find_run(extracted, model_dir, pdb_id):
    """Return the run's common/ dir, preferring the plain _foldbench run over _chain_ligand."""
    hits = sorted(glob.glob(os.path.join(extracted, model_dir, f"{model_dir}_results_{pdb_id}_foldbench*", "common")))
    for h in hits:
        seed1 = [os.path.join(h, f"{pdb_id}_seed_1_sample_{k}.pdb") for k in range(5)]
        csvs = glob.glob(os.path.join(h, "*_results_summary.csv"))
        if all(os.path.exists(p) for p in seed1) and csvs:
            return h
    return None


def main():
    classified, extracted, ref_dir, out_csv = sys.argv[1:]
    rows = [r for r in csv.DictReader(open(classified)) if r["release_date"] >= "2024-01-01"]
    out, dropped = [], Counter()
    for r in rows:
        runs = {m: find_run(extracted, d, r["pdb_id"]) for m, d in MODELS.items()}
        missing = [m for m, v in runs.items() if v is None]
        if missing:
            dropped["+".join(missing)] += 1
            continue
        ents = ref_entities(os.path.join(ref_dir, f"{r['pdb_id']}.cif"))
        (e1, s1), (e2, s2) = ents[r["chain_1"]], ents[r["chain_2"]]
        r = {**r, "kind_rcsb": r["kind"], "entity_1": e1, "entity_2": e2,
             "kind": "homo" if s1 == s2 else "hetero", "len_1": len(s1), "len_2": len(s2),
             "seq_1": s1, "seq_2": s2}
        out.append({**r, **{f"run_{m}": v for m, v in runs.items()}})
    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    print(f"post-2024 interfaces: {len(rows)}; kept {len(out)}; entries {len({r['pdb_id'] for r in out})}")
    print("kept by kind:", dict(Counter(r["kind"] for r in out)),
          "entries:", {k: len({r["pdb_id"] for r in out if r["kind"] == k}) for k in ("hetero", "homo")})
    print("kind changed from the RCSB-based label:",
          [(r["pdb_id"], r["chain_1"], r["chain_2"], r["kind_rcsb"], r["kind"]) for r in out if r["kind"] != r["kind_rcsb"]])
    print("dropped (missing models):", dict(dropped))
    print("chain_ligand runs used:", sum("chain_ligand" in r[f"run_{m}"] for r in out for m in MODELS))


if __name__ == "__main__":
    main()
