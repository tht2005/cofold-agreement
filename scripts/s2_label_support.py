"""Amendment A12(f) (docs/report/s2_protocol.tex): biological support of the scored interfaces.

For every core interface: the entry's experimental method (RCSB), whether assembly 1 is author-defined
(pdbx_struct_assembly.details contains "author"), and PDBe-PISA 2.0 on assembly 1: the assembly's dissociation
energy and the scored interface's area, solvation energy and p-value. Interface names use label asym ids and PISA
uses auth chain ids, so each label is mapped to its auth id (and entity) through FoldBench's reference file. The PISA
interface is the one whose auth chains match the reference's (copy suffixes ignored) with the largest overlap of
interface residues (rule "chain"); if none matches, the one whose two chains have the reference's entities, again by
overlap and only if that overlap (Jaccard) is at least 0.5 (rule "entity", for symmetry copies PISA names differently).
Otherwise the interface is unmatched (e.g. PISA lists no such interface). Reference interface residues have a heavy atom
within 5 A of the other chain.

Classes (X-ray): supported = author-defined and dG_diss > 0; partly = one of the two; unsupported = neither.
Cryo-EM and NMR entries have no crystal lattice and count as supported.
Sensitivity, as A11(c) with r_m re-ranked: (f1) drop the unsupported; (f2) keep only the supported.
All CIs: 95% percentile bootstrap over PDB entries, 10,000 draws, seed 20261023.

Usage:
  python -I s2_label_support.py fetch   <per_target_primary.csv> <download_dir>
  python -I s2_label_support.py analyze <per_target_primary.csv> <download_dir> <foldbench_ref_dir> <out_dir>
"""
import csv
import json
import os
import sys
import time
import urllib.request

import gemmi
import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # our own scripts dir; -I leaves it out
from s2_extra_checks import MODELS, check_c, load  # noqa: E402

SEED = 20261023
CONTACT_A = 5.0
MIN_ENTITY_JACCARD = 0.5  # an entity-only match must share most interface residues
URLS = {"entry": "https://data.rcsb.org/rest/v1/core/entry/{P}",
        "assembly": "https://data.rcsb.org/rest/v1/core/assembly/{P}/1",
        "pisa_assembly": "https://www.ebi.ac.uk/pdbe/api/pisa/assembly/{p}/1",
        "pisa_interfaces": "https://www.ebi.ac.uk/pdbe/api/pisa/interfaces/{p}/1"}


def pdb_of(entry):
    return entry.split("-")[0].lower()


def fetch(core_csv, dl):
    entries = sorted({r["entry"] for r in csv.DictReader(open(core_csv))})
    os.makedirs(dl, exist_ok=True)
    for e in entries:
        p = pdb_of(e)
        for kind, url in URLS.items():
            path = os.path.join(dl, f"{p}_{kind}.json")
            if os.path.exists(path):
                continue
            for attempt in range(4):
                try:
                    with urllib.request.urlopen(url.format(p=p, P=p.upper()), timeout=60) as fh:
                        data = fh.read()
                    json.loads(data)
                    open(path, "wb").write(data)
                    break
                except Exception as ex:  # noqa: BLE001 - retried, then recorded
                    err = f"{type(ex).__name__}: {ex}"
                    time.sleep(2 * (attempt + 1))
            else:
                print(f"FAILED {p} {kind}: {err}", flush=True)
    print(f"{len(entries)} entries fetched into {dl}")


def ref_residues(ref_dir, entry, c1, c2):
    """label_seq_ids of reference residues with a heavy atom within 5 A of the other chain, and the reference's
    polymer chains as {label asym id: (auth chain id, entity id)}."""
    st = gemmi.read_structure(os.path.join(ref_dir, f"{entry}.cif"))
    st.remove_hydrogens()
    atoms = {c1: [], c2: []}
    chains = {}
    for ch in st[0]:
        for res in ch:
            if res.entity_type == gemmi.EntityType.Polymer:
                chains.setdefault(res.subchain, (ch.name, res.entity_id))
            if res.subchain in atoms:
                for at in res:
                    atoms[res.subchain].append((res.label_seq, at.pos.tolist()))
    if not atoms[c1] or not atoms[c2]:
        raise RuntimeError(f"{entry}: chains {c1}/{c2} not found as subchains")
    out = []
    for a, b in ((c1, c2), (c2, c1)):
        tree = cKDTree(np.array([x for _, x in atoms[b]]))
        near = tree.query_ball_point(np.array([x for _, x in atoms[a]]), CONTACT_A)
        out.append({atoms[a][i][0] for i, nb in enumerate(near) if nb})
    return out[0], out[1], chains


def base(chain):
    return chain.split("-")[0]


def match_pisa(interfaces, c1, c2, r1, r2, chains):
    """Best PISA interface for reference chains c1, c2 (label ids): by auth chain ids, else by entities."""
    (a1, e1), (a2, e2) = chains[c1], chains[c2]
    entity = {base(a): e for a, e in chains.values()}
    rules = (("chain", lambda n: base(n), (base(a1), base(a2))),
             ("entity", lambda n: entity.get(base(n)), (e1, e2)))
    for rule, key, want in rules:
        best = None
        for itf in interfaces:
            mols = itf["molecules"]
            if len(mols) != 2:
                continue
            sets = [{int(s) for s, b in zip(m["residue_label_seq_ids"], m["buried_surface_areas"]) if b and b > 0}
                    for m in mols]
            names = [m["chain_id"] for m in mols]
            for (p1, p2), (n1, n2) in (((sets[0], sets[1]), names), ((sets[1], sets[0]), names[::-1])):
                if (key(n1), key(n2)) != want:
                    continue
                j = (len(r1 & p1) + len(r2 & p2)) / max(1, len(r1 | p1) + len(r2 | p2))
                if best is None or j > best[0]:
                    best = (j, itf, {n1, n2} == {a1, a2}, rule)
        if best and (rule == "chain" or best[0] >= MIN_ENTITY_JACCARD):
            return best
    return None


def classify(method, author, dg):
    if "X-RAY" not in method.upper():
        return "supported"
    n = int(author) + int(dg is not None and dg > 0)
    return {2: "supported", 1: "partly", 0: "unsupported"}[n]


def analyze(core_csv, dl, ref_dir, out):
    core = load(core_csv)
    rows = []
    for r in core:
        p = pdb_of(r["entry"])
        c1, c2 = r["iface"].split("_", 1)[1].split("_")
        J = lambda k: json.load(open(os.path.join(dl, f"{p}_{k}.json")))
        method = ";".join(x["method"] for x in J("entry").get("exptl", []))
        details = J("assembly").get("pdbx_struct_assembly", {}).get("details", "")
        pa = next(iter(J("pisa_assembly").values()))["assembly"]
        pis = next(iter(J("pisa_interfaces").values()))["assembly"].get("interfaces", [])
        r1, r2, chains = ref_residues(ref_dir, r["entry"], c1, c2)
        m = match_pisa(pis, c1, c2, r1, r2, chains)
        dg = pa.get("dissociation_energy")
        dg = None if dg in ("", None) else float(dg)
        author = "author" in details.lower()
        rows.append({"iface": r["iface"], "entry": r["entry"], "kind": r["kind"],
                     "all_fail": int(not any(r[f"y_{x}"] for x in MODELS)), "method": method,
                     "assembly_details": details, "author_defined": int(author), "pisa_dG_diss": dg,
                     "pisa_mmsize": pa.get("mmsize"), "ref_res_1": len(r1), "ref_res_2": len(r2),
                     "pisa_interface_id": m[1]["interface_id"] if m else "",
                     "pisa_area": m[1]["interface_area"] if m else "",
                     "pisa_dG_i": m[1]["solvation_energy"] if m else "",
                     "pisa_p_value": m[1]["p_value"] if m else "",
                     "auth_1": chains[c1][0], "auth_2": chains[c2][0],
                     "match_jaccard": round(m[0], 3) if m else "", "match_labels_equal": int(m[2]) if m else "",
                     "match_rule": m[3] if m else "",
                     "support": classify(method, author, dg)})
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "label_support.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    sup = {x["iface"]: x["support"] for x in rows}
    n_tf = sum(x["all_fail"] for x in rows)
    assert n_tf == 29, n_tf
    table = {}
    for grp, sel in (("all_fail", 1), ("others", 0)):
        g = [x for x in rows if x["all_fail"] == sel]
        table[grp] = {"n": len(g), "kind": {k: sum(x["kind"] == k for x in g) for k in ("homo", "hetero")},
                      "method": {k: sum(k in x["method"].upper() for x in g) for k in ("X-RAY", "ELECTRON", "NMR")},
                      "support": {k: sum(x["support"] == k for x in g) for k in ("supported", "partly", "unsupported")},
                      "author_defined": sum(x["author_defined"] for x in g),
                      "pisa_stable": sum(x["pisa_dG_diss"] is not None and x["pisa_dG_diss"] > 0 for x in g),
                      "median_pisa_area": float(np.median([x["pisa_area"] for x in g if x["pisa_area"] != ""]))}
    res = {"classes": table,
           "unmatched": [x["iface"] for x in rows if x["pisa_interface_id"] == ""],
           "match_rule": {k: sum(x["match_rule"] == k for x in rows) for k in ("chain", "entity")},
           "low_jaccard": [(x["iface"], x["match_jaccard"]) for x in rows
                           if x["match_jaccard"] != "" and x["match_jaccard"] < 0.5]}
    res["f1_drop_unsupported"] = check_c([dict(r) for r in core if sup[r["iface"]] != "unsupported"],
                                         np.random.default_rng(SEED))
    res["f2_supported_only"] = check_c([dict(r) for r in core if sup[r["iface"]] == "supported"],
                                       np.random.default_rng(SEED))
    with open(os.path.join(out, "label_support.json"), "w") as fh:
        json.dump(res, fh, indent=1)

    fmt = lambda d: f"{d['est']:+.3f} [{d['lo']:+.3f}, {d['hi']:+.3f}]"
    print(json.dumps(table, indent=1))
    print("unmatched:", res["unmatched"], " jaccard<0.5:", res["low_jaccard"])
    for k in ("f1_drop_unsupported", "f2_supported_only"):
        c = res[k]
        print(f"{k}: n={c['n_interfaces']} ({c['n_entries']} entries); triple {c['n_triple_fail']}; "
              f"agree-on-wrong {c['agree_on_wrong']['summed']}")
        print("   joint/product:", {f"{m}-{n}": (round(c[f'joint_{m}-{n}'], 3), round(c[f'product_{m}-{n}'], 3))
                                   for m, n in (("B2", "C1"), ("B2", "P1"), ("C1", "P1"))})
        print("   AUROC:", {s: fmt(v) for s, v in c["auroc"].items()}, " D1", fmt(c["delta1"]), " D2", fmt(c["delta2"]))
        print(f"   medoid {c['medoid']:.3f} vs max r {c['max_rank_iptm']:.3f}; diff {fmt(c['medoid_minus_max_rank_iptm'])}")


if __name__ == "__main__":
    if sys.argv[1] == "fetch":
        fetch(*sys.argv[2:4])
    else:
        analyze(*sys.argv[2:6])
