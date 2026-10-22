"""E+ familiar-interface control set: post-2024 protein-protein interfaces that FoldBench's
low-homology filter would have dropped, because both chains have homologs in one training complex.

Steps (each reads only what the previous one wrote; <work> is one directory):
  search  <work>
          RCSB search: released 2024-01-01 .. 2025-05-20 (the window of FoldBench's references),
          X-ray or EM at <= 3.0 A, no nucleic acids, 1-3 protein entities -> candidates.json.
  meta    <work>
          RCSB GraphQL: entities (sequence, description, chains) and assembly 1 size -> meta.json.
          Kept: assembly 1 has 2-6 protein chains and <= 1200 residues, no entity under 20 aa,
          no antibody-like description (antibody-antigen is out of scope, as in the core study).
  fasta   <work> <pdb_protein.fasta>
          query.fasta with the kept entities' unique sequences.
  search2 <work> <mmseqs_binary> [threads]
          MMseqs2 against the PDB chains, with the same settings as s2_homologs.py.
  dates   <work> <dates.json>
          Release dates of the hit entries (reuses and extends the core study's dates.json).
  label   <work> <dates.json> <foldbench_ppi.csv> [<exclude_ids.csv>]
          (optional extra PDB IDs to leave out, column pdb_id; the list used for the paper held only
          entries released before 2007, outside the search window, so it removed nothing)
          Per entity pair of an entry (homo pairs need >= 2 copies): familiar if one entry released on
          or before 2021-01-12 (Chai-1's cutoff, the earliest of the three models) has two different
          chains hit by the pair's two entities: FoldBench's exclusion rule, inverted.
          -> pairs.csv, with the best such training entry and the identities of its two chains.
  pick    <work> <n_hetero> <n_homo> [seed]
          One pair per entry; greedy de-duplication so that no two picks share a homologous chain at
          >= 40% identity; random order with a fixed seed -> picked.csv.

Usage: python -I s2e_select_familiar.py <step> <args...>
"""
import csv
import json
import os
import random
import re
import subprocess
import sys
import time
import urllib.request
from collections import Counter, defaultdict

RELEASE_FROM, RELEASE_TO = "2024-01-01", "2025-05-20"
TRAIN_CUTOFF = "2021-01-12"
MAX_RES, MIN_CHAINS, MAX_CHAINS, MIN_LEN = 1200, 2, 6, 20
ANTIBODY = re.compile(r"antibod|\bfab\b|fab fragment|nanobod|\bvhh\b|scfv|immunoglobulin|heavy chain|light chain"
                      r"|\bigg|t[- ]cell receptor|\btcr\b|monobod|darpin|sybod", re.I)


def post_json(url, payload):
    req = urllib.request.Request(url, data=json.dumps(payload).encode(), headers={"Content-Type": "application/json"})
    for attempt in range(5):
        try:
            with urllib.request.urlopen(req, timeout=180) as resp:
                return json.load(resp)
        except Exception:  # noqa: BLE001 - network retries
            if attempt == 4:
                raise
            time.sleep(5 * (attempt + 1))


def step_search(work):
    os.makedirs(work, exist_ok=True)

    def term(attr, op, value):
        return {"type": "terminal", "service": "text",
                "parameters": {"attribute": attr, "operator": op, "value": value}}
    nodes = [
        term("rcsb_accession_info.initial_release_date", "range",
             {"from": RELEASE_FROM, "to": RELEASE_TO, "include_lower": True, "include_upper": True}),
        term("exptl.method", "in", ["X-RAY DIFFRACTION", "ELECTRON MICROSCOPY"]),
        term("rcsb_entry_info.resolution_combined", "less_or_equal", 3.0),
        term("rcsb_entry_info.polymer_entity_count_nucleic_acid", "equals", 0),
        term("rcsb_entry_info.polymer_entity_count_nucleic_acid_hybrid", "equals", 0),
        term("rcsb_entry_info.polymer_entity_count_protein", "range",
             {"from": 1, "to": 3, "include_lower": True, "include_upper": True}),
    ]
    ids, start = [], 0
    while True:
        q = {"query": {"type": "group", "logical_operator": "and", "nodes": nodes}, "return_type": "entry",
             "request_options": {"paginate": {"start": start, "rows": 10000}}}
        res = post_json("https://search.rcsb.org/rcsbsearch/v2/query", q)
        ids += [r["identifier"] for r in res.get("result_set", [])]
        start += 10000
        if start >= res["total_count"]:
            break
    json.dump(sorted(ids), open(os.path.join(work, "candidates.json"), "w"))
    print(f"{len(ids)} candidate entries")


GQL = """query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id
 rcsb_accession_info{initial_release_date} exptl{method} rcsb_entry_info{resolution_combined}
 polymer_entities{rcsb_id entity_poly{type pdbx_seq_one_letter_code_can rcsb_entity_polymer_type}
   rcsb_polymer_entity{pdbx_description}
   rcsb_polymer_entity_container_identifiers{asym_ids auth_asym_ids entity_id}}
 assemblies{rcsb_id rcsb_assembly_info{polymer_entity_instance_count polymer_monomer_count}
   pdbx_struct_assembly_gen{asym_id_list oper_expression}}}}"""


def step_meta(work):
    ids = json.load(open(os.path.join(work, "candidates.json")))
    path = os.path.join(work, "meta_raw.json")
    raw = json.load(open(path)) if os.path.exists(path) else {}
    todo = [i for i in ids if i not in raw]
    for k in range(0, len(todo), 200):
        res = post_json("https://data.rcsb.org/graphql", {"query": GQL, "variables": {"ids": todo[k:k + 200]}})
        for e in res["data"]["entries"] or []:
            raw[e["rcsb_id"]] = e
        if k % 2000 == 0:
            json.dump(raw, open(path, "w"))
        time.sleep(0.2)
    json.dump(raw, open(path, "w"))
    kept, why = {}, Counter()
    for pid, e in raw.items():
        asm = next((a for a in e["assemblies"] or [] if a["rcsb_id"].endswith("-1")), None)
        if asm is None:
            why["no assembly 1"] += 1
            continue
        info = asm["rcsb_assembly_info"]
        ents = e["polymer_entities"] or []
        # copies of each entity in assembly 1, from the generator's asym lists
        asym_to_ent = {a: p["rcsb_polymer_entity_container_identifiers"]["entity_id"]
                       for p in ents for a in p["rcsb_polymer_entity_container_identifiers"]["asym_ids"] or []}
        copies = Counter()
        for g in asm["pdbx_struct_assembly_gen"] or []:
            n_ops = len(expand_opers(g["oper_expression"]))
            for a in g["asym_id_list"]:
                if a in asym_to_ent:
                    copies[asym_to_ent[a]] += n_ops
        n_chains = sum(copies.values())
        seqs = {p["rcsb_polymer_entity_container_identifiers"]["entity_id"]:
                p["entity_poly"]["pdbx_seq_one_letter_code_can"].replace("\n", "") for p in ents}
        desc = " ".join(p["rcsb_polymer_entity"]["pdbx_description"] or "" for p in ents)
        if not (MIN_CHAINS <= n_chains <= MAX_CHAINS):
            why["chains"] += 1
        elif info["polymer_monomer_count"] > MAX_RES:
            why["size"] += 1
        elif any(len(seqs[c]) < MIN_LEN for c in copies):
            why["short entity"] += 1
        elif any(p["entity_poly"]["rcsb_entity_polymer_type"] != "Protein" for p in ents):
            why["non-protein"] += 1
        elif ANTIBODY.search(desc):
            why["antibody-like"] += 1
        else:
            kept[pid] = {"release_date": e["rcsb_accession_info"]["initial_release_date"][:10],
                         "method": e["exptl"][0]["method"],
                         "resolution": (e["rcsb_entry_info"]["resolution_combined"] or [None])[0],
                         "n_res": info["polymer_monomer_count"], "copies": dict(copies), "seqs": seqs,
                         "desc": {p["rcsb_polymer_entity_container_identifiers"]["entity_id"]:
                                  p["rcsb_polymer_entity"]["pdbx_description"] for p in ents}}
    json.dump(kept, open(os.path.join(work, "meta.json"), "w"))
    print(f"{len(raw)} entries with metadata; kept {len(kept)}; dropped {dict(why)}")


def expand_opers(expr):
    """'(1-3)' -> 3 operators, '1,2' -> 2, '(1)(2,3)' -> 2 (products); enough for counting copies."""
    groups = re.findall(r"\(([^)]*)\)", expr) or [expr]
    total = 1
    for g in groups:
        n = 0
        for part in g.split(","):
            if "-" in part:
                a, b = part.split("-")
                n += int(b) - int(a) + 1 if a.isdigit() and b.isdigit() else 1
            else:
                n += 1
        total *= n
    return range(total)


def step_fasta(work, pdb_fasta):
    meta = json.load(open(os.path.join(work, "meta.json")))
    seqs = {}
    for e in meta.values():
        for s in e["seqs"].values():
            seqs.setdefault(s, f"f{len(seqs):05d}")
    with open(os.path.join(work, "query.fasta"), "w") as fh:
        for s, q in seqs.items():
            fh.write(f">{q}\n{s}\n")
    if not os.path.exists(os.path.join(work, "pdb_protein.fasta")):
        os.symlink(os.path.abspath(pdb_fasta), os.path.join(work, "pdb_protein.fasta"))
    print(f"{len(seqs)} unique query sequences")


def step_search2(work, mmseqs, threads="48"):
    cmd = [mmseqs, "easy-search", os.path.join(work, "query.fasta"), os.path.join(work, "pdb_protein.fasta"),
           os.path.join(work, "hits.m8"), os.path.join(work, "mmseqs_tmp"),
           "--min-seq-id", "0.4", "-c", "0.5", "--cov-mode", "2", "-e", "1e-3", "-s", "7.5",
           "--max-seqs", "100000", "--threads", str(threads),
           "--format-output", "query,target,fident,alnlen,qcov,tcov,evalue,bits"]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
    print(f"{sum(1 for _ in open(os.path.join(work, 'hits.m8')))} hits")


def step_dates(work, dates_path):
    dates = json.load(open(dates_path)) if os.path.exists(dates_path) else {}
    ids = sorted({line.split("\t")[1].split("_")[0].upper() for line in open(os.path.join(work, "hits.m8"))} - set(dates))
    q = "query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id rcsb_accession_info{initial_release_date}}}"
    for k in range(0, len(ids), 300):
        res = post_json("https://data.rcsb.org/graphql", {"query": q, "variables": {"ids": ids[k:k + 300]}})
        for e in res["data"]["entries"] or []:
            dates[e["rcsb_id"]] = e["rcsb_accession_info"]["initial_release_date"][:10]
        time.sleep(0.2)
    json.dump(dates, open(os.path.join(work, "dates.json"), "w"))
    print(f"{len(dates)} entry dates ({len(ids)} fetched now)")


def step_label(work, dates_path, foldbench_csv, exclude_csv=None):
    meta = json.load(open(os.path.join(work, "meta.json")))
    dates = json.load(open(dates_path))
    qid = {}
    for line in open(os.path.join(work, "query.fasta")):
        if line.startswith(">"):
            q = line[1:].strip()
        else:
            qid[line.strip()] = q
    hits = defaultdict(list)  # query -> [(entry, chain, identity)] for training-era entries only
    for line in open(os.path.join(work, "hits.m8")):
        q, t, fid = line.split("\t")[:3]
        entry, chain = t.split("_", 1)
        if dates.get(entry.upper(), "9999") <= TRAIN_CUTOFF:
            hits[q].append((entry.upper(), chain, float(fid)))
    foldbench = {r["pdb_id"].split("-")[0].upper() for r in csv.DictReader(open(foldbench_csv))}
    exclude = {r["pdb_id"].upper() for r in csv.DictReader(open(exclude_csv))} if exclude_csv else set()
    rows = []
    for pid, e in meta.items():
        if pid in foldbench or pid in exclude:
            continue
        ents = sorted(e["copies"])
        pairs = [(a, b) for i, a in enumerate(ents) for b in ents[i:] if a != b or e["copies"][a] >= 2]
        for a, b in pairs:
            sa, sb = e["seqs"][a], e["seqs"][b]
            kind = "homo" if sa == sb else "hetero"
            ha, hb = defaultdict(dict), defaultdict(dict)
            for t, c, f in hits[qid[sa]]:
                ha[t][c] = max(f, ha[t].get(c, 0))
            for t, c, f in hits[qid[sb]]:
                hb[t][c] = max(f, hb[t].get(c, 0))
            best = None
            for t in set(ha) & set(hb):
                for ca, fa in ha[t].items():
                    for cb, fb in hb[t].items():
                        if ca != cb and (best is None or min(fa, fb) > best[3]):
                            best = (t, ca, cb, min(fa, fb), fa, fb)
            rows.append({"pdb_id": pid, "entity_1": a, "entity_2": b, "kind": kind,
                         "release_date": e["release_date"], "method": e["method"], "resolution": e["resolution"],
                         "n_res": e["n_res"], "len_1": len(sa), "len_2": len(sb),
                         "familiar": int(best is not None),
                         "train_entry": best[0] if best else "", "train_chains": f"{best[1]}+{best[2]}" if best else "",
                         "train_id_1": f"{best[4]:.3f}" if best else "", "train_id_2": f"{best[5]:.3f}" if best else "",
                         "q_1": qid[sa], "q_2": qid[sb], "desc_1": e["desc"][a], "desc_2": e["desc"][b]})
    with open(os.path.join(work, "pairs.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    fam = [r for r in rows if r["familiar"]]
    print(f"{len(rows)} entity pairs in {len({r['pdb_id'] for r in rows})} entries; familiar {len(fam)} "
          f"in {len({r['pdb_id'] for r in fam})} entries; by kind {dict(Counter(r['kind'] for r in fam))}")


def step_pick(work, n_hetero, n_homo, seed="27"):
    rows = [r for r in csv.DictReader(open(os.path.join(work, "pairs.csv"))) if r["familiar"] == "1"]
    # homology clusters among the queries: two queries are linked if they hit a common PDB chain
    by_target = defaultdict(set)
    for line in open(os.path.join(work, "hits.m8")):
        q, t = line.split("\t")[:2]
        by_target[t].add(q)
    neighbours = defaultdict(set)
    for qs in by_target.values():
        for q in qs:
            neighbours[q] |= qs
    rng = random.Random(int(seed))
    rng.shuffle(rows)
    want = {"hetero": int(n_hetero), "homo": int(n_homo)}
    used_q, used_entry, picked = set(), set(), []
    for r in rows:
        if want[r["kind"]] == 0 or r["pdb_id"] in used_entry:
            continue
        block = neighbours[r["q_1"]] | neighbours[r["q_2"]] | {r["q_1"], r["q_2"]}
        if block & used_q:
            continue
        picked.append(r)
        want[r["kind"]] -= 1
        used_entry.add(r["pdb_id"])
        used_q |= {r["q_1"], r["q_2"]}
    with open(os.path.join(work, "picked.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(picked[0]))
        w.writeheader()
        w.writerows(picked)
    print(f"picked {len(picked)}: {dict(Counter(r['kind'] for r in picked))}; short by {want}; "
          f"residues median {sorted(int(r['n_res']) for r in picked)[len(picked) // 2]}")


def main():
    step, args = sys.argv[1], sys.argv[2:]
    {"search": step_search, "meta": step_meta, "fasta": step_fasta, "search2": step_search2,
     "dates": step_dates, "label": step_label, "pick": step_pick}[step](*args)


if __name__ == "__main__":
    main()
