"""Fetch RCSB entry metadata (release date, entities, chains, sequences) for FoldBench targets.

Usage: python -I s2_fetch_rcsb_meta.py <targets.csv> [<targets.csv> ...] <out_dir>
Writes one JSON per PDB ID into <out_dir>. Network only; no parsing of downloaded code.
"""
import csv
import json
import os
import sys
import time
import urllib.request

QUERY = """
query($ids: [String!]!) {
  entries(entry_ids: $ids) {
    rcsb_id
    rcsb_accession_info { initial_release_date deposit_date }
    exptl { method }
    rcsb_entry_info { resolution_combined polymer_entity_count_protein }
    polymer_entities {
      rcsb_id
      entity_poly { rcsb_entity_polymer_type pdbx_seq_one_letter_code_can }
      rcsb_polymer_entity_container_identifiers { auth_asym_ids asym_ids }
      rcsb_entity_source_organism { ncbi_scientific_name }
      rcsb_polymer_entity { pdbx_description }
    }
  }
}
"""


def main():
    *csvs, out_dir = sys.argv[1:]
    ids = set()
    for path in csvs:
        with open(path) as fh:
            for row in csv.DictReader(fh):
                ids.add(row["pdb_id"].split("-")[0].upper())
    todo = sorted(i for i in ids if not os.path.exists(os.path.join(out_dir, f"{i}.json")))
    for k in range(0, len(todo), 50):
        batch = todo[k:k + 50]
        body = json.dumps({"query": QUERY, "variables": {"ids": batch}}).encode()
        req = urllib.request.Request("https://data.rcsb.org/graphql", data=body,
                                     headers={"Content-Type": "application/json"})
        with urllib.request.urlopen(req, timeout=60) as resp:
            data = json.load(resp)
        for entry in data["data"]["entries"]:
            with open(os.path.join(out_dir, f"{entry['rcsb_id']}.json"), "w") as fh:
                json.dump(entry, fh)
        time.sleep(0.5)
    print(f"{len(ids)} ids, fetched {len(todo)}")


if __name__ == "__main__":
    main()
