"""E+ target list: keep picked familiar pairs whose two entities are in contact in assembly 1.

For each pick (in the random order of picked.csv) the RCSB assembly-1 mmCIF is downloaded, and the
chain pair of the two entities with the most inter-chain residue contacts (heavy atoms within 5 A)
is the interface; it is kept if it has >= 10 such residue pairs. The first <n_hetero> and <n_homo>
kept interfaces form the set. Chain IDs are the file's subchain (label) IDs, as in the core study.

Writes <out_csv> in the layout of s2_targets.csv (run_* columns empty until the runs exist) and
<out_dir>/inputs/<pdb_id>.fasta: every protein chain of assembly 1, one record per chain.

Usage: python -I s2e_build_targets.py <picked.csv> <cif_dir> <n_hetero> <n_homo> <out_csv> <out_dir>
"""
import csv
import os
import sys
import time
import urllib.request
from collections import Counter

import gemmi
from scipy.spatial import cKDTree

CONTACT_A, MIN_CONTACTS = 5.0, 10


def fetch(pdb_id, cif_dir):
    path = os.path.join(cif_dir, f"{pdb_id.lower()}-assembly1.cif.gz")
    if not os.path.exists(path):
        url = f"https://files.rcsb.org/download/{pdb_id.lower()}-assembly1.cif.gz"
        for attempt in range(4):
            try:
                urllib.request.urlretrieve(url, path + ".part")
                os.rename(path + ".part", path)
                break
            except Exception:  # noqa: BLE001 - network retries
                time.sleep(3 * (attempt + 1))
    return path if os.path.exists(path) else None


def chains_by_entity(st):
    """subchain -> (entity_id, residues) for polymer protein subchains of model 1."""
    st.setup_entities()
    ent_of = {sc: ent.name for ent in st.entities if ent.entity_type == gemmi.EntityType.Polymer
              for sc in ent.subchains}
    out = {}
    for ch in st[0]:
        for sub in ch.subchains():
            sid = sub.subchain_id()
            if sid in ent_of:
                out[sid] = (ent_of[sid], [r for r in sub if r.het_flag != "H" or r.name == "MSE"])
    return out


def n_contacts(res_a, res_b):
    xa = [(i, a.pos.tolist()) for i, r in enumerate(res_a) for a in r if a.element.name != "H"]
    xb = [(j, a.pos.tolist()) for j, r in enumerate(res_b) for a in r if a.element.name != "H"]
    if not xa or not xb:
        return 0
    ta, tb = cKDTree([p for _, p in xa]), cKDTree([p for _, p in xb])
    pairs = set()
    for i, js in enumerate(ta.query_ball_tree(tb, CONTACT_A)):
        for j in js:
            pairs.add((xa[i][0], xb[j][0]))
    return len(pairs)


def main():
    picked, cif_dir, n_het, n_hom, out_csv, out_dir = sys.argv[1:]
    os.makedirs(cif_dir, exist_ok=True)
    os.makedirs(os.path.join(out_dir, "inputs"), exist_ok=True)
    want = {"hetero": int(n_het), "homo": int(n_hom)}
    out, why = [], Counter()
    for r in csv.DictReader(open(picked)):
        if want[r["kind"]] == 0:
            continue
        path = fetch(r["pdb_id"], cif_dir)
        if path is None:
            why["download failed"] += 1
            continue
        st = gemmi.read_structure(path)
        st.remove_hydrogens()
        subs = chains_by_entity(st)
        e1, e2 = r["entity_1"], r["entity_2"]
        best = (0, None, None)
        for s1, (ea, ra) in subs.items():
            for s2, (eb, rb) in subs.items():
                if s1 < s2 and {ea, eb} == {e1, e2} and (e1 != e2 or ea == eb):
                    n = n_contacts(ra, rb)
                    if n > best[0]:
                        best = (n, s1, s2) if ea == e1 else (n, s2, s1)
        if best[0] < MIN_CONTACTS:
            why["no interface"] += 1
            continue
        block = gemmi.cif.read(path).sole_block()
        seqs = {row[0]: gemmi.cif.as_string(row[1]).replace("\n", "")
                for row in block.find("_entity_poly.", ["entity_id", "pdbx_seq_one_letter_code_can"])}
        with open(os.path.join(out_dir, "inputs", f"{r['pdb_id'].lower()}-assembly1.fasta"), "w") as fh:
            for sid, (ent, _) in sorted(subs.items()):
                fh.write(f">{sid}|entity_{ent}\n{seqs[ent]}\n")
        want[r["kind"]] -= 1
        out.append({"pdb_id": f"{r['pdb_id'].lower()}-assembly1", "chain_1": best[1], "chain_2": best[2],
                    "entity_1": e1, "entity_2": e2, "kind": r["kind"], "release_date": r["release_date"],
                    "method": r["method"], "n_protein_entities": len({e for e, _ in subs.values()}),
                    "len_1": len(seqs[e1]), "len_2": len(seqs[e2]), "kind_rcsb": r["kind"],
                    "seq_1": seqs[e1], "seq_2": seqs[e2], "n_res": r["n_res"], "n_chains": len(subs),
                    "n_contacts": best[0], "train_entry": r["train_entry"], "train_id_1": r["train_id_1"],
                    "train_id_2": r["train_id_2"], "native_cif": path, "run_B2": "", "run_C1": "", "run_P1": ""})
    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    print(f"kept {len(out)}: {dict(Counter(r['kind'] for r in out))}; short by {want}; dropped {dict(why)}")


if __name__ == "__main__":
    main()
