"""Hand-look helper: is a scored homo interface one lattice contact among several, and which one do the models build?

From the deposited crystal structure (asymmetric unit plus cell), every copy of chain j under each space-group
operation and unit-cell shift in [-1, 1]^3 is placed next to each chain i of the asymmetric unit, both of the given
entity. Every pair making >= 10 residue contacts (heavy atoms within 5 A) is a lattice dimer, written as a two-chain
PDB. Each model's seed-1 top-1 interface pair is then scored with DockQ against every lattice dimer.
Usage: python -I s2_lattice_contacts.py <deposited.cif.gz> <entity_id> <prep_dir> <iface> <out_dir>
"""
import csv
import itertools
import logging
import os
import sys

import gemmi
from DockQ.DockQ import get_all_chain_maps, group_chains, load_PDB, run_on_all_native_interfaces

logging.disable(logging.CRITICAL)
MODELS = ("B2", "C1", "P1")


def n_contacts(ca, cb):
    st = gemmi.Structure()
    m = gemmi.Model("1")
    b = gemmi.Chain("B")
    for r in cb:
        b.add_residue(r)
    m.add_chain(b)
    st.add_model(m)
    ns = gemmi.NeighborSearch(st[0], gemmi.UnitCell(), 5.0).populate()
    pairs = set()
    for r in ca:
        for a in r:
            for mk in ns.find_atoms(a.pos, "\0", radius=5.0):
                pairs.add((r.seqid.num, mk.to_cra(st[0]).residue.seqid.num))
    return len(pairs)


def dockq(model_path, native_path):
    model, native = load_PDB(model_path), load_PDB(native_path)
    mch, nch = [c.id for c in model], [c.id for c in native]
    clusters, reverse = group_chains(model, native, mch, nch, 0)
    best = 0.0
    for cmap in get_all_chain_maps(clusters, {}, reverse, mch, nch):
        res, total = run_on_all_native_interfaces(model, native, chain_map=cmap)
        if res:
            best = max(best, total / len(res))
    return best


def main():
    cif, entity, prep, iface, out = sys.argv[1:6]
    os.makedirs(out, exist_ok=True)
    st = gemmi.read_structure(cif)
    st.setup_entities()
    st.remove_ligands_and_waters()
    st.remove_hydrogens()
    ent = next(e for e in st.entities if e.name == entity)
    asu = [ch for ch in st[0] if ch.get_polymer() and ch.get_polymer()[0].subchain in ent.subchains]
    print(f"{os.path.basename(cif)}: entity {entity} chains in the asymmetric unit {[c.name for c in asu]}, "
          f"space group {st.spacegroup_hm}")
    cell, ops = st.cell, st.find_spacegroup().operations()
    dimers = []
    for ci, cj in itertools.product(asu, repeat=2):
        for k, op in enumerate(ops):
            for shift in itertools.product((-1, 0, 1), repeat=3):
                if ci.name == cj.name and k == 0 and shift == (0, 0, 0):
                    continue
                cb = cj.clone()
                for r in cb:
                    for a in r:
                        f = cell.fractionalize(a.pos)
                        x, y, z = op.apply_to_xyz([f.x, f.y, f.z])
                        a.pos = cell.orthogonalize(gemmi.Fractional(x + shift[0], y + shift[1], z + shift[2]))
                n = n_contacts(ci.get_polymer(), cb.get_polymer())
                if n >= 10:
                    dimers.append((n, ci, cb, f"{ci.name}+{cj.name}:op{k}{shift}"))
    # the same contact appears from both sides and through equivalent shifts; keep distinct contact counts per pair
    seen, uniq = set(), []
    for n, ci, cb, lab in sorted(dimers, key=lambda d: -d[0]):
        key = (n, tuple(sorted((ci.name, lab.split(":")[0].split("+")[1]))))
        if key not in seen:
            seen.add(key)
            uniq.append((n, ci, cb, lab))
    preds = list(csv.DictReader(open(os.path.join(prep, "predictions.csv"))))
    top = {}
    for p in preds:
        if p["iface"] == iface and p["seed"] == "1":
            if p["model"] not in top or float(p["ranking_score"]) > float(top[p["model"]]["ranking_score"]):
                top[p["model"]] = p
    print(f"{len(uniq)} distinct lattice dimers with >= 10 residue contacts")
    for d, (n, ci, cb, lab) in enumerate(uniq):
        s = gemmi.Structure()
        m = gemmi.Model("1")
        a, b = ci.clone(), cb.clone()
        a.name, b.name = "A", "B"
        m.add_chain(a)
        m.add_chain(b)
        s.add_model(m)
        s.setup_entities()
        path = os.path.join(out, f"lattice_{d}.pdb")
        s.write_pdb(path)
        scores = {mm: dockq(os.path.join(prep, "pred", mm, iface, f"s1_{top[mm]['sample']}_pair.pdb"), path)
                  for mm in MODELS}
        print(f"  lattice dimer {d} ({lab}): {n} residue contacts; DockQ of top-1 vs it: "
              + ", ".join(f"{mm} {v:.2f}" for mm, v in scores.items()))


if __name__ == "__main__":
    main()
