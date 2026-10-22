"""Classify FoldBench protein-protein interfaces as hetero/homo and by release date.

Usage: python -I s2_classify_targets.py <interface_protein_protein.csv> <rcsb_meta_dir> <out.csv>
"""
import csv
import json
import os
import sys
from collections import Counter


def main():
    targets_csv, meta_dir, out_csv = sys.argv[1:]
    rows_out = []
    missing = []
    with open(targets_csv) as fh:
        for row in csv.DictReader(fh):
            pdb = row["pdb_id"].split("-")[0].upper()
            path = os.path.join(meta_dir, f"{pdb}.json")
            if not os.path.exists(path):
                missing.append(pdb)
                continue
            entry = json.load(open(path))
            # FoldBench chain IDs are auth IDs for most entries and label IDs for a few.
            chain_to_entity = {}
            label_to_entity = {}
            entity_seq = {}
            for ent in entry["polymer_entities"]:
                ids = ent["rcsb_polymer_entity_container_identifiers"]
                for c in ids["auth_asym_ids"] or []:
                    chain_to_entity[c] = ent["rcsb_id"]
                for c in ids["asym_ids"] or []:
                    label_to_entity[c] = ent["rcsb_id"]
                entity_seq[ent["rcsb_id"]] = ent["entity_poly"]["pdbx_seq_one_letter_code_can"]
            c1 = row["interface_chain_id_1"].split("-")[0]
            c2 = row["interface_chain_id_2"].split("-")[0]
            e1, e2 = chain_to_entity.get(c1), chain_to_entity.get(c2)
            if e1 is None or e2 is None:
                e1, e2 = label_to_entity.get(c1), label_to_entity.get(c2)
            if e1 is None or e2 is None:
                kind = "unmapped"
            elif e1 != e2 and entity_seq[e1] != entity_seq[e2]:
                kind = "hetero"
            else:
                kind = "homo"
            rows_out.append({
                "pdb_id": row["pdb_id"],
                "chain_1": row["interface_chain_id_1"],
                "chain_2": row["interface_chain_id_2"],
                "entity_1": e1, "entity_2": e2, "kind": kind,
                "release_date": entry["rcsb_accession_info"]["initial_release_date"][:10],
                "method": entry["exptl"][0]["method"] if entry["exptl"] else "",
                "n_protein_entities": entry["rcsb_entry_info"]["polymer_entity_count_protein"],
                "len_1": len(entity_seq.get(e1) or ""), "len_2": len(entity_seq.get(e2) or ""),
            })
    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows_out[0]))
        w.writeheader()
        w.writerows(rows_out)
    post = [r for r in rows_out if r["release_date"] >= "2024-01-01"]
    print("missing metadata:", missing)
    print("all interfaces:", Counter(r["kind"] for r in rows_out))
    print("released >= 2024-01-01:", Counter(r["kind"] for r in post))
    het = [r for r in post if r["kind"] == "hetero"]
    print("post-2024 hetero: unique entries", len({r["pdb_id"] for r in het}))
    print("methods:", Counter(r["method"] for r in het))
    print("protein entities per entry:", Counter(r["n_protein_entities"] for r in het))


if __name__ == "__main__":
    main()
