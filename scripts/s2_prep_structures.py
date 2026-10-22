"""Prepare S2 structures for DockQ scoring.

For each interface (entry, c1, c2):
  native/<iface>.pdb   FoldBench's reference assembly restricted to c1 -> A, c2 -> B
                       (polymer residues only, MSE -> MET, no H, no altlocs).
For each model x entry x seed 1-5 x sample 0-4:
  pred/<model>/<entry>/s<seed>_<k>.pdb          protein chains of the prediction, cleaned the same way.
  pred/<model>/<iface>/s<seed>_<k>_pair.pdb     the predicted interface, found without the native:
                       the chain pair with the entities of c1, c2 that has the most inter-chain
                       heavy-atom contacts within 5 A, renamed A (side of c1) and B (side of c2).
predictions.csv holds the release's confidence scores and the predicted-pair choice for each one.

FoldBench's interface chain IDs are label_asym_ids (checked on 2026-10-20 for all 122), so the
native chains are looked up as subchains first and as auth chains only as a fallback.

Usage: python -I s2_prep_structures.py <s2_targets.csv> <foldbench_ref_dir> <out_dir> [n_proc]
Entity sequences come from s2_targets.csv (seq_1, seq_2), taken from the reference files.
"""
import csv
import os
import sys
from multiprocessing import Pool

import gemmi
import numpy as np
from Bio import Align
from scipy.spatial import cKDTree

MODELS = ("B2", "C1", "P1")
SEEDS = range(1, int(os.environ.get("S2_N_SEEDS", "5")) + 1)  # E+ runs seed 1 only: S2_N_SEEDS=1
SAMPLES = range(5)
CONTACT_A = 5.0
SEQ_ID_MIN = 0.9

ALIGNER = Align.PairwiseAligner(mode="global", match_score=5, mismatch_score=0,
                                open_gap_score=-4, extend_gap_score=-0.5)


def iface_id(row):
    return f"{row['pdb_id']}_{row['chain_1']}_{row['chain_2']}"


def is_amino_acid(name):
    info = gemmi.find_tabulated_residue(name)
    return info is not None and info.is_amino_acid()


def clean_residues(residues):
    """Copy polymer residues as ATOM records: MSE -> MET, drop other HETATM, H and altlocs."""
    out = []
    for res in residues:
        if res.name == "MSE":
            res = res.clone()
            res.name = "MET"
            for atom in res:
                if atom.name == "SE":
                    atom.name, atom.element = "SD", gemmi.Element("S")
        elif res.het_flag == "H" or res.is_water() or not is_amino_acid(res.name):
            # nucleotides too: DockQ would read a poly-A RNA as "AAAA" and match it to a protein
            continue
        else:
            res = res.clone()
        res.het_flag = "A"
        out.append(res)
    return out


def write_chains(chains, path):
    """chains: list of (name, [residues]). Writes a one-model PDB."""
    st = gemmi.Structure()
    model = gemmi.Model("1")
    for name, residues in chains:
        ch = gemmi.Chain(name)
        for res in residues:
            ch.add_residue(res)
        model.add_chain(ch)
    st.add_model(model)
    st.remove_hydrogens()
    st.remove_alternative_conformations()
    st.setup_entities()
    st.write_pdb(path)


def native_chain(model, name):
    span = model.get_subchain(name)
    if len(span):
        return list(span), "label"
    for ch in model:
        if ch.name == name:
            return list(ch.get_polymer()), "auth"
    raise KeyError(name)


def prep_native(args):
    row, ref_dir, out_dir = args
    st = gemmi.read_structure(os.path.join(ref_dir, f"{row['pdb_id']}.cif"))
    st.setup_entities()
    r1, how1 = native_chain(st[0], row["chain_1"])
    r2, how2 = native_chain(st[0], row["chain_2"])
    path = os.path.join(out_dir, "native", f"{iface_id(row)}.pdb")
    write_chains([("A", clean_residues(r1)), ("B", clean_residues(r2))], path)
    return {"iface": iface_id(row), "lookup": f"{how1}/{how2}",
            "n_res_1": sum(1 for r in clean_residues(r1) if r.find_atom("CA", "*")),
            "n_res_2": sum(1 for r in clean_residues(r2) if r.find_atom("CA", "*"))}


def seq_identity(a, b):
    c = ALIGNER.align(a, b)[0].counts()
    return c.identities / max(1, min(len(a), len(b)))


def heavy_xyz(residues):
    return np.array([a.pos.tolist() for r in residues for a in r if a.element.name != "H"])


def read_scores(run_dir, pdb_id):
    path = os.path.join(run_dir, f"{pdb_id}_results_summary.csv")
    out = {}
    for r in csv.DictReader(open(path)):
        out[r["seed-sample"]] = r
    return out


def prep_entry(args):
    model_key, run_dir, pdb_id, ifaces, out_dir = args
    scores = read_scores(run_dir, pdb_id)
    rows = []
    os.makedirs(os.path.join(out_dir, "pred", model_key, pdb_id), exist_ok=True)
    for row in ifaces:
        os.makedirs(os.path.join(out_dir, "pred", model_key, iface_id(row)), exist_ok=True)
    for seed in SEEDS:
        for k in SAMPLES:
            src = os.path.join(run_dir, f"{pdb_id}_seed_{seed}_sample_{k}.pdb")
            st = gemmi.read_structure(src)
            chains = []
            for ch in st[0]:
                res = clean_residues(list(ch))
                if res:
                    chains.append((ch.name, res))
            write_chains(chains, os.path.join(out_dir, "pred", model_key, pdb_id, f"s{seed}_{k}.pdb"))
            seqs = {name: gemmi.one_letter_code([r.name for r in res]) for name, res in chains}
            xyz = {name: heavy_xyz(res) for name, res in chains}
            trees = {}
            sc = scores[f"seed_{seed}_sample_{k}"]
            for row in ifaces:
                s1, s2 = row["seq_1"], row["seq_2"]
                side1 = [n for n in seqs if seq_identity(seqs[n], s1) >= SEQ_ID_MIN]
                side2 = [n for n in seqs if seq_identity(seqs[n], s2) >= SEQ_ID_MIN]
                if s1 == s2:
                    pairs = [(a, b) for i, a in enumerate(side1) for b in side1[i + 1:]]
                else:
                    pairs = [(a, b) for a in side1 for b in side2 if a != b]
                best, best_n = None, -1
                for a, b in pairs:
                    for n in (a, b):
                        if n not in trees:
                            trees[n] = cKDTree(xyz[n])
                    n_contacts = trees[a].count_neighbors(trees[b], CONTACT_A)
                    if n_contacts > best_n:
                        best, best_n = (a, b), n_contacts
                note = "" if best else "no candidate pair"
                if best:
                    by_name = dict(chains)
                    write_chains([("A", by_name[best[0]]), ("B", by_name[best[1]])],
                                 os.path.join(out_dir, "pred", model_key, iface_id(row), f"s{seed}_{k}_pair.pdb"))
                rows.append({
                    "model": model_key, "iface": iface_id(row), "pdb_id": pdb_id, "kind": row["kind"],
                    "seed": seed, "sample": k,
                    "ranking_score": sc["ranking_score"], "iptm": sc["iptm"], "ptm": sc["ptm"],
                    "mean_plddt": sc["mean_plddt"], "n_chains": len(chains),
                    "pair_1": best[0] if best else "", "pair_2": best[1] if best else "",
                    "pair_contacts": best_n, "n_candidate_pairs": len(pairs), "note": note,
                })
    return rows


def main():
    targets_csv, ref_dir, out_dir = sys.argv[1:4]
    n_proc = int(sys.argv[4]) if len(sys.argv) > 4 else 16
    targets = list(csv.DictReader(open(targets_csv)))
    os.makedirs(os.path.join(out_dir, "native"), exist_ok=True)
    with Pool(n_proc) as pool:
        natives = pool.map(prep_native, [(r, ref_dir, out_dir) for r in targets])
    with open(os.path.join(out_dir, "natives.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(natives[0]))
        w.writeheader()
        w.writerows(natives)
    by_entry = {}
    for r in targets:
        by_entry.setdefault(r["pdb_id"], []).append(r)
    jobs = []
    for pdb_id, ifaces in by_entry.items():
        for m in MODELS:
            jobs.append((m, ifaces[0][f"run_{m}"], pdb_id, ifaces, out_dir))
    with Pool(n_proc) as pool:
        rows = [r for part in pool.imap_unordered(prep_entry, jobs) for r in part]
    rows.sort(key=lambda r: (r["model"], r["iface"], r["seed"], r["sample"]))
    with open(os.path.join(out_dir, "predictions.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    lookups = {}
    for n in natives:
        lookups[n["lookup"]] = lookups.get(n["lookup"], 0) + 1
    print(f"natives: {len(natives)} (chain lookup: {lookups})")
    print(f"predictions: {len(rows)}; without a candidate pair: {sum(1 for r in rows if r['note'])}")


if __name__ == "__main__":
    main()
