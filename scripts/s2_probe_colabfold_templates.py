"""Gate G1 probe: which PDB snapshot do ColabFold-server template hits come from?

Submits a few target sequences (public PDB sequences) to the ColabFold MSA server in
mode "env", the call `colabfold_batch --templates` makes, and saves pdb70.m8. Then reports
each hit's RCSB release date, and whether a target's own entry is among its hits.

Usage: python -I s2_probe_colabfold_templates.py <s2_targets.csv> <rcsb_meta_dir> <out_dir> [n_seq]
"""
import csv
import io
import json
import os
import sys
import tarfile
import time
import urllib.parse
import urllib.request

HOST = "https://api.colabfold.com"
UA = "aaai27-s2-gate-check/0.1"


def http(url, data=None, timeout=60):
    body = urllib.parse.urlencode(data).encode() if data else None
    req = urllib.request.Request(url, data=body, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()


def release_dates(ids):
    q = "query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id rcsb_accession_info{initial_release_date}}}"
    out = {}
    ids = sorted(ids)
    for k in range(0, len(ids), 200):
        body = json.dumps({"query": q, "variables": {"ids": ids[k:k + 200]}}).encode()
        req = urllib.request.Request("https://data.rcsb.org/graphql", data=body,
                                     headers={"Content-Type": "application/json"})
        with urllib.request.urlopen(req, timeout=60) as resp:
            for e in json.load(resp)["data"]["entries"] or []:
                out[e["rcsb_id"]] = e["rcsb_accession_info"]["initial_release_date"][:10]
    return out


def main():
    targets_csv, meta_dir, out_dir = sys.argv[1:4]
    n_seq = int(sys.argv[4]) if len(sys.argv) > 4 else 10
    os.makedirs(out_dir, exist_ok=True)
    rows = list(csv.DictReader(open(targets_csv)))
    # One sequence per entry, spread over release dates, hetero entries first.
    rows.sort(key=lambda r: (r["kind"] != "hetero", r["release_date"]))
    seen, picks = set(), []
    for r in rows[:: max(1, len(rows) // (2 * n_seq))]:
        pdb = r["pdb_id"].split("-")[0].upper()
        if pdb in seen:
            continue
        meta = json.load(open(os.path.join(meta_dir, f"{pdb}.json")))
        seq = {e["rcsb_id"]: e["entity_poly"]["pdbx_seq_one_letter_code_can"] for e in meta["polymer_entities"]}[r["entity_1"]]
        seen.add(pdb)
        picks.append((pdb, r["release_date"], seq.replace("\n", "")))
        if len(picks) == n_seq:
            break
    query = "".join(f">{101 + i}\n{s}\n" for i, (_, _, s) in enumerate(picks))
    ticket = json.loads(http(f"{HOST}/ticket/msa", {"q": query, "mode": "env"}))
    print("ticket:", ticket)
    while ticket.get("status") in ("PENDING", "RUNNING", "UNKNOWN"):
        time.sleep(10)
        ticket = json.loads(http(f"{HOST}/ticket/{ticket['id']}"))
    if ticket.get("status") != "COMPLETE":
        sys.exit(f"server status: {ticket}")
    blob = http(f"{HOST}/result/download/{ticket['id']}", timeout=300)
    with tarfile.open(fileobj=io.BytesIO(blob)) as tar:
        m8 = tar.extractfile("pdb70.m8").read().decode()
    open(os.path.join(out_dir, "pdb70.m8"), "w").write(m8)
    hits = {}
    for line in m8.splitlines():
        p = line.split()
        hits.setdefault(int(p[0]) - 101, []).append((p[1], float(p[2]), float(p[10])))
    dates = release_dates({h[0].split("_")[0].upper() for v in hits.values() for h in v})
    all_dates = []
    for i, (pdb, rel, seq) in enumerate(picks):
        hs = hits.get(i, [])
        ds = [dates.get(h[0].split("_")[0].upper(), "?") for h in hs]
        all_dates += [d for d in ds if d != "?"]
        top4 = [(h[0], h[1], dates.get(h[0].split("_")[0].upper(), "?")) for h in hs[:4]]
        own = any(h[0].split("_")[0].upper() == pdb for h in hs)
        print(f"{pdb} rel {rel} len {len(seq)}: {len(hs)} hits, own entry hit: {own}, "
              f"latest hit release {max(ds) if ds else '-'}; top4 {top4}")
    print("latest release date over all hits:", max(all_dates) if all_dates else "-")
    json.dump({"picks": picks, "dates": dates}, open(os.path.join(out_dir, "probe.json"), "w"))


if __name__ == "__main__":
    main()
