"""Chain-level homologs of the S2 targets in the PDB, for gate G1 and novelty (E4).

Steps (each reads only what the previous one wrote):
  fasta   <s2_targets.csv> <pdb_seqres.txt.gz> <work_dir>
          query.fasta (unique interface sequences) and pdb_protein.fasta (protein chains >= 10 aa).
  search  <mmseqs_binary> <work_dir> [threads]
          MMseqs2 easy-search, >= 40% identity, >= 50% coverage of the query, e-value <= 1e-3.
  dates   <work_dir> <dates_dir>
          RCSB initial release date of every hit entry (network; written to <dates_dir>/dates.json).
  label   <s2_targets.csv> <work_dir> <dates_dir> <out.csv>
          Per interface:
            hom_pre_1/2    the chain has a hit released before 2021-09-30 (the Protenix-v1 / AF3 cutoff)
            N_chain        hom_pre_1 + hom_pre_2
            W              a homologous complex (both chains hit, as different chains of one entry)
                           released 2021-10-01 .. 2023-06-01 (inside Boltz-2's data only)
            tmpl_1/2       best identity of a hit released on or before 2023-05-17, the ColabFold
                           template snapshot (pdb100_230517): what a template could have offered.

Usage: python -I s2_homologs.py <step> <args...>
"""
import csv
import gzip
import json
import os
import subprocess
import sys
import time
import urllib.request

PRE_CUTOFF = "2021-09-30"
W_START, W_END = "2021-10-01", "2023-06-01"
TEMPLATE_SNAPSHOT = "2023-05-17"


def step_fasta(targets_csv, seqres_gz, work):
    os.makedirs(work, exist_ok=True)
    seqs = {}
    for r in csv.DictReader(open(targets_csv)):
        for s in (r["seq_1"], r["seq_2"]):
            seqs.setdefault(s, f"q{len(seqs):04d}")
    with open(os.path.join(work, "query.fasta"), "w") as fh:
        for s, q in seqs.items():
            fh.write(f">{q}\n{s}\n")
    n = 0
    with gzip.open(seqres_gz, "rt") as src, open(os.path.join(work, "pdb_protein.fasta"), "w") as out:
        header = None
        for line in src:
            if line.startswith(">"):
                header = line[1:].split()[0] if " mol:protein " in line else None
            elif header:
                seq = line.strip()
                if len(seq) >= 10:
                    out.write(f">{header}\n{seq}\n")
                    n += 1
    print(f"{len(seqs)} query sequences; {n} PDB protein chains")


def step_search(mmseqs, work, threads="32"):
    cmd = [mmseqs, "easy-search", os.path.join(work, "query.fasta"), os.path.join(work, "pdb_protein.fasta"),
           os.path.join(work, "hits.m8"), os.path.join(work, "mmseqs_tmp"),
           "--min-seq-id", "0.4", "-c", "0.5", "--cov-mode", "2", "-e", "1e-3", "-s", "7.5",
           "--max-seqs", "100000", "--threads", str(threads),
           "--format-output", "query,target,fident,alnlen,qcov,tcov,evalue,bits"]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
    n = sum(1 for _ in open(os.path.join(work, "hits.m8")))
    print(f"{n} hits")


def step_dates(work, dates_dir):
    os.makedirs(dates_dir, exist_ok=True)
    path = os.path.join(dates_dir, "dates.json")
    dates = json.load(open(path)) if os.path.exists(path) else {}
    ids = sorted({line.split("\t")[1].split("_")[0].upper() for line in open(os.path.join(work, "hits.m8"))} - set(dates))
    q = "query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id rcsb_accession_info{initial_release_date}}}"
    for k in range(0, len(ids), 300):
        body = json.dumps({"query": q, "variables": {"ids": ids[k:k + 300]}}).encode()
        req = urllib.request.Request("https://data.rcsb.org/graphql", data=body,
                                     headers={"Content-Type": "application/json"})
        with urllib.request.urlopen(req, timeout=120) as resp:
            for e in json.load(resp)["data"]["entries"] or []:
                dates[e["rcsb_id"]] = e["rcsb_accession_info"]["initial_release_date"][:10]
        time.sleep(0.2)
    json.dump(dates, open(path, "w"))
    print(f"{len(dates)} entry dates ({len(ids)} fetched now)")


def step_label(targets_csv, work, dates_dir, out_csv):
    qid = {}
    for line in open(os.path.join(work, "query.fasta")):
        if line.startswith(">"):
            q = line[1:].strip()
        else:
            qid[line.strip()] = q
    dates = json.load(open(os.path.join(dates_dir, "dates.json")))
    hits = {}  # query -> list of (entry, chain, identity, date)
    for line in open(os.path.join(work, "hits.m8")):
        q, t, fid = line.split("\t")[:3]
        entry, chain = t.split("_", 1)
        hits.setdefault(q, []).append((entry.upper(), chain, float(fid), dates.get(entry.upper(), "9999")))
    rows = []
    for r in csv.DictReader(open(targets_csv)):
        own = r["pdb_id"].split("-")[0].upper()
        h1 = [h for h in hits.get(qid[r["seq_1"]], []) if h[0] != own]
        h2 = [h for h in hits.get(qid[r["seq_2"]], []) if h[0] != own]
        pre1 = any(h[3] <= PRE_CUTOFF for h in h1)
        pre2 = any(h[3] <= PRE_CUTOFF for h in h2)
        win = {}
        for h in h1:
            if W_START <= h[3] <= W_END:
                win.setdefault(h[0], [set(), set()])[0].add(h[1])
        for h in h2:
            if W_START <= h[3] <= W_END:
                win.setdefault(h[0], [set(), set()])[1].add(h[1])
        w_entries = sorted(e for e, (a, b) in win.items() if a and b and len(a | b) >= 2)
        t1 = max([h[2] for h in h1 if h[3] <= TEMPLATE_SNAPSHOT], default=0.0)
        t2 = max([h[2] for h in h2 if h[3] <= TEMPLATE_SNAPSHOT], default=0.0)
        rows.append({"iface": f"{r['pdb_id']}_{r['chain_1']}_{r['chain_2']}", "kind": r["kind"],
                     "hom_pre_1": int(pre1), "hom_pre_2": int(pre2), "N_chain": int(pre1) + int(pre2),
                     "W": int(bool(w_entries)), "W_entries": " ".join(w_entries[:5]),
                     "tmpl_1": f"{t1:.3f}", "tmpl_2": f"{t2:.3f}"})
    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    from collections import Counter
    print("N_chain:", dict(Counter(r["N_chain"] for r in rows)), "W:", dict(Counter(r["W"] for r in rows)))


def main():
    step, args = sys.argv[1], sys.argv[2:]
    {"fasta": step_fasta, "search": step_search, "dates": step_dates, "label": step_label}[step](*args)


if __name__ == "__main__":
    main()
