"""Thal-Kak full-mode inputs for E+, with the release's settings: colab MSA (ColabFold server MSA +
templates), Boltz-2, Chai-1 and Protenix-v1 with the release's model_config (the file the Thal-Kak
authors sent on 2026-10-20: 10 recycles, 200 steps, full MSA; the repository default has 3 recycles
for Boltz-2 and Chai-1), seed 1 only (5 samples per model), no relaxation, top-5 by ranking_score.

Two arms:
  familiar  every protein chain of assembly 1, from <eplus_dir>/inputs/<pdb_id>.fasta
            (built by s2e_build_targets.py).
  bridge    <n_bridge> core targets picked at random (fixed seed) among the entries whose released
            Boltz-2 prediction is protein-only and whose reference has no nucleic acid; the chains
            are read from that released prediction, so the input is the one the release used.
            The bridge checks that our runs reproduce the release before the arms are compared.

Entities are distinct sequences in order of first appearance, with their copy counts.
Writes <run_dir>/inputs/<arm>/<pdb_id>.yaml and <run_dir>/queue.txt (arms interleaved: one bridge
target after every three familiar ones, so both arms fill in from the start).

Usage: python -I s2e_make_inputs.py <eplus_targets.csv> <eplus_dir> <s2_targets.csv> <ref_dir> <run_dir> <model_config.yaml>
                                     [n_bridge] [seed]
"""
import csv
import os
import random
import sys

import gemmi
import yaml

METHOD = {"msa": "colab", "structure": ["boltz2", "chai1", "protenix_v1"], "relax": "none",
          "top5_metric": "ranking_score", "n_seed": 1, "seed_start": 1}


def entities(seqs):
    """Unknown residues (X: caps, unmodelled modified residues) are dropped; so is a chain left
    shorter than 4 residues."""
    out = []
    for s in (q.replace("X", "") for q in seqs):
        if len(s) < 4:
            continue
        for e in out:
            if e["seq"] == s:
                e["copy"] += 1
                break
        else:
            out.append({"type": "protein", "seq": s, "copy": 1})
    return out


def write_input(run_dir, model_config, arm, pdb_id, seqs):
    d = os.path.join(run_dir, "inputs", arm)
    os.makedirs(d, exist_ok=True)
    doc = {"Method": {"jobname": pdb_id, **METHOD, "model_config": model_config,
                      "base_dir": os.path.join(run_dir, "outputs", arm, pdb_id)},
           "Entity": entities(seqs)}
    path = os.path.join(d, f"{pdb_id}.yaml")
    with open(path, "w") as fh:
        yaml.safe_dump(doc, fh, sort_keys=False)
    return path


def read_fasta(path):
    seqs, cur = [], None
    for line in open(path):
        if line.startswith(">"):
            cur = len(seqs)
            seqs.append("")
        elif cur is not None:
            seqs[cur] += line.strip()
    return seqs


def bridge_pool(s2_targets, ref_dir):
    pool, seen = [], set()
    for r in csv.DictReader(open(s2_targets)):
        p = r["pdb_id"]
        if p in seen:
            continue
        seen.add(p)
        st = gemmi.read_structure(os.path.join(r["run_B2"], f"{p}_seed_1_sample_0.pdb"))
        if any(res.het_flag == "H" for ch in st[0] for res in ch):
            continue
        ref = gemmi.read_structure(os.path.join(ref_dir, f"{p}.cif"))
        ref.setup_entities()
        if any(e.polymer_type not in (gemmi.PolymerType.PeptideL, gemmi.PolymerType.PeptideD)
               for e in ref.entities if e.entity_type == gemmi.EntityType.Polymer):
            continue
        seqs = [gemmi.one_letter_code([res.name for res in ch]) for ch in st[0]]
        pool.append((p, seqs))
    return pool


def main():
    eplus_csv, eplus_dir, s2_targets, ref_dir, run_dir = sys.argv[1:6]
    model_config = os.path.abspath(sys.argv[6])
    n_bridge = int(sys.argv[7]) if len(sys.argv) > 7 else 30
    seed = int(sys.argv[8]) if len(sys.argv) > 8 else 27
    fam = []
    for r in csv.DictReader(open(eplus_csv)):
        fam.append(write_input(run_dir, model_config, "familiar", r["pdb_id"],
                               read_fasta(os.path.join(eplus_dir, "inputs", f"{r['pdb_id']}.fasta"))))
    pool = bridge_pool(s2_targets, ref_dir)
    rng = random.Random(seed)
    rng.shuffle(pool)
    bri = [write_input(run_dir, model_config, "bridge", p, seqs) for p, seqs in pool[:n_bridge]]
    queue, b = [], iter(bri)
    for i, f in enumerate(fam):
        queue.append(f)
        if i % 3 == 2:
            nxt = next(b, None)
            if nxt:
                queue.append(nxt)
    queue += list(b)
    with open(os.path.join(run_dir, "queue.txt"), "w") as fh:
        fh.write("\n".join(queue) + "\n")
    print(f"familiar {len(fam)}, bridge {len(bri)} of a pool of {len(pool)}; queue {len(queue)}")


if __name__ == "__main__":
    main()
