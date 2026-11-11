"""Thal-Kak inputs to rerun the familiar control with its ligands, under the release's settings and with the familiar
runs' own MSAs and templates, so that the ligands are the only change.

Ligands: every residue of a non-polymer or branched entity in the RCSB assembly-1 file, waters removed, minus
AlphaFold3's 16 crystallization aids (AIDS below) and the two placeholder codes for unknown atoms and ligands (UNX,
UNL; no main entry's assembly-1 file has either). On the 104 main entries this rule gives the release's ligand
split exactly (50 entries with ligands, 54 without). Each residue is one CCD ligand, grouped
by code with copy numbers in order of first appearance; the inputs carry no covalent bonds. A code missing from
Boltz-2's mols dir is given as SMILES to all three models (the release does the same: its ligands l01-l04 are SMILES
inputs); the SMILES is the CACTVS canonical one from Protenix's components.cif, else OpenEye's, else any SMILES.
Proteins: the familiar input's own Entity list (<old_run>/inputs/familiar/<pdb_id>.yaml), unchanged and in the
same order, so Thal-Kak writes the same FASTA and stoichiometry.
MSAs and templates: the familiar run's msa/colab folder is copied into the new base_dir, and the text files in it
(.yaml, .json, .txt) are pointed at the new base_dir. Thal-Kak's colab mode reuses an MSA when method_log.yaml has
the same msa, seq (FASTA path) and stoi, so the run logs "MSA already generated with the same parameters".
Entries without ligands under the rule keep their familiar runs and get no input.

Queue thresholds (free GPU memory before a start): tokens = protein residues + ligand heavy atoms; > 1,500 -> 70 GB,
> 1,000 -> 45 GB, else the worker default; 8bik waits for 70 GB (its ligand-free Boltz-2 peak was 58.8 GB).
Targets under 45 GB go to <new_run>/queue.txt, smallest first; the others to <new_run>/retry0big/queue.txt, largest
first, for their own worker. That folder is named retry* so that s2e_make_retry.py counts its starts as attempts; its
inputs/ and markers/ are links to the run's own, so claims and GPU markers are shared.

Checks before anything is written: every ligand code is in Protenix's components.cif, with a SMILES when Boltz-2 lacks it;
the old FASTA equals what Thal-Kak will write; the old method_log.yaml names the old FASTA and the same stoi.
Writes <new_run>/inputs/familiar/<pdb_id>.yaml, the two queue files and <new_run>/famlig_entries.csv.
Usage: python -I s2fl_make_inputs.py <familiar_targets.csv> <S2 base> <old_run> <new_run> <boltz_mols_dir>
                                     <protenix_components.cif>
"""
import csv
import hashlib
import os
import shutil
import string
import sys

import gemmi
import yaml

UNKNOWN = {"UNX", "UNL"}  # unknown atom or ion / unknown ligand: no defined chemistry, no SMILES
AIDS = {"SO4", "GOL", "EDO", "PO4", "ACT", "PEG", "DMS", "TRS", "PGE", "PG4", "FMT", "EPE", "MPD", "MES", "CD", "IOD"}
TIERS = [(1500, 70000), (1000, 45000)]  # (tokens above, MiB needed)
OVERRIDE = {"8bik-assembly1": 70000}
LIG_TYPES = (gemmi.EntityType.NonPolymer, gemmi.EntityType.Branched)


def ligands(cif):
    st = gemmi.read_structure(cif)
    st.remove_waters()
    st.setup_entities()
    codes, heavy, branched = {}, 0, False
    for ch in st[0]:
        for res in ch:
            if res.het_flag != "H" or res.entity_type not in LIG_TYPES or res.name in AIDS | UNKNOWN:
                continue
            codes[res.name] = codes.get(res.name, 0) + 1
            heavy += sum(1 for a in res if a.element.name not in ("H", "D"))
            branched |= res.entity_type == gemmi.EntityType.Branched
    return codes, heavy, branched


def smiles_of(comp, codes):
    """SMILES of the given codes from components.cif, read block by block (the file is about 400 MB)."""
    want, blocks, cur = set(codes), {}, None
    for line in open(comp):
        if line.startswith("data_"):
            cur = line[5:].strip() if line[5:].strip() in want else None
            if cur:
                blocks[cur] = []
        if cur:
            blocks[cur].append(line)
    out = {}
    for c, lines in blocks.items():
        b = gemmi.cif.read_string("".join(lines)).sole_block()
        t = b.find("_pdbx_chem_comp_descriptor.", ["type", "program", "descriptor"])
        rows = [(gemmi.cif.as_string(r[0]), gemmi.cif.as_string(r[1]), gemmi.cif.as_string(r[2])) for r in t]
        for want_type, want_prog in (("SMILES_CANONICAL", "CACTVS"), ("SMILES_CANONICAL", "OpenEye OEToolkits"),
                                     ("SMILES", None)):
            hit = [d for ty, pr, d in rows if ty == want_type and (want_prog is None or pr == want_prog)]
            if hit:
                out[c] = hit[0]
                break
    return out


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def main():
    fam_csv, base, old_run, new_run, mols, comp = sys.argv[1:7]
    old_run, new_run = os.path.abspath(old_run), os.path.abspath(new_run)
    known = {l[5:].strip() for l in open(comp) if l.startswith("data_")}
    plan, rows, missing, no_boltz = [], [], [], set()
    for r in csv.DictReader(open(fam_csv)):
        p = r["pdb_id"]
        codes, heavy, branched = ligands(os.path.join(base, r["native_cif"]))
        if not codes:
            rows.append({"pdb_id": p, "kind": r["kind"], "protein_residues": r["n_res"], "ligands": "",
                         "ligand_heavy_atoms": 0, "branched": 0, "tokens": r["n_res"], "need_mib": "",
                         "a3m_sha256": "", "note": "no ligands: keeps its familiar run"})
            continue
        for c in codes:
            if c not in known:
                missing.append((p, c, "protenix components"))
            elif not os.path.exists(os.path.join(mols, f"{c}.pkl")):
                no_boltz.add(c)
        old = yaml.safe_load(open(os.path.join(old_run, "inputs", "familiar", f"{p}.yaml")))
        prot = old["Entity"]
        assert all(e["type"] == "protein" for e in prot), p
        old_base = old["Method"]["base_dir"]
        new_base = os.path.join(new_run, "outputs", "familiar", p)
        # what Thal-Kak's full_args_from_input will write as the FASTA and stoi
        fasta = "\n".join(f">{p}_{string.ascii_uppercase[i]}\n{''.join(str(e['seq']).split())}"
                          for i, e in enumerate(prot)) + "\n"
        stoi = "".join(f"{string.ascii_uppercase[i]}{int(e.get('copy', 1))}" for i, e in enumerate(prot))
        assert open(os.path.join(old_base, f"{p}.fa")).read() == fasta, f"{p}: FASTA differs"
        ml = yaml.safe_load(open(os.path.join(old_base, "msa", "colab", "method_log.yaml")))
        assert ml["msa"] == "colab" and ml["seq"] == os.path.join(old_base, f"{p}.fa") and ml["stoi"] == stoi, p
        n_res = sum(len(e["seq"]) * int(e.get("copy", 1)) for e in prot)
        tokens = n_res + heavy
        need = OVERRIDE.get(p) or next((mib for n, mib in TIERS if tokens > n), None)
        doc = {"Method": {**old["Method"], "base_dir": new_base}, "Entity": prot, "_codes": codes}
        plan.append((p, old_base, new_base, doc, need, tokens))
        rows.append({"pdb_id": p, "kind": r["kind"], "protein_residues": n_res,
                     "ligands": ";".join(f"{c}x{n}" for c, n in codes.items()), "ligand_heavy_atoms": heavy,
                     "branched": int(branched), "tokens": tokens, "need_mib": need or "",
                     "a3m_sha256": sha(os.path.join(old_base, "msa", "colab", f"{p}.a3m")), "note": ""})
    all_codes = {c for *_, doc, _, _ in plan for c in doc["_codes"]}
    smi_all = smiles_of(comp, all_codes)  # Chai-1 fetches every ligand's SMILES from RCSB, so each needs one
    missing += [("-", c, "no SMILES in components.cif") for c in all_codes - set(smi_all)]
    smi = {c: smi_all[c] for c in no_boltz if c in smi_all}
    if missing:
        sys.exit(f"ligand codes missing from a model's library: {missing}")
    for p, _, _, doc, _, _ in plan:
        codes = doc.pop("_codes")
        doc["Entity"] = doc["Entity"] + [{"type": "ligand", "smiles": smi[c], "copy": n} if c in smi
                                         else {"type": "ligand", "ccd": c, "copy": n} for c, n in codes.items()]
        row = next(r for r in rows if r["pdb_id"] == p)
        row["note"] = ";".join(f"{c} as SMILES" for c in codes if c in smi)
    if os.path.exists(os.path.join(new_run, "inputs")):
        sys.exit(f"{new_run}/inputs exists; refusing to overwrite")
    os.makedirs(os.path.join(new_run, "inputs", "familiar"))
    os.makedirs(os.path.join(new_run, "retry0big"))
    os.makedirs(os.path.join(new_run, "markers"))
    os.symlink("../inputs", os.path.join(new_run, "retry0big", "inputs"))
    os.symlink("../markers", os.path.join(new_run, "retry0big", "markers"))
    small, big = [], []
    for p, old_base, new_base, doc, need, tokens in plan:
        src, dst = os.path.join(old_base, "msa", "colab"), os.path.join(new_base, "msa", "colab")
        shutil.copytree(src, dst, symlinks=True)
        for d, _, files in os.walk(dst):
            for f in files:
                fp = os.path.join(d, f)
                if os.path.islink(fp) or not f.endswith((".yaml", ".yml", ".json", ".txt")):
                    continue
                text = open(fp, errors="surrogateescape").read()
                if old_base in text:
                    with open(fp, "w", errors="surrogateescape") as fh:
                        fh.write(text.replace(old_base, new_base))
        ml = yaml.safe_load(open(os.path.join(dst, "method_log.yaml")))
        assert ml["seq"] == os.path.join(new_base, f"{p}.fa"), p
        assert sha(os.path.join(dst, f"{p}.a3m")) == sha(os.path.join(src, f"{p}.a3m")), p
        path = os.path.join(new_run, "inputs", "familiar", f"{p}.yaml")
        with open(path, "w") as fh:
            yaml.safe_dump(doc, fh, sort_keys=False)
        (big if need and need >= 45000 else small).append((tokens, path, need))
    small.sort()
    big.sort(reverse=True)
    for q, items in ((os.path.join(new_run, "queue.txt"), small), (os.path.join(new_run, "retry0big", "queue.txt"), big)):
        with open(q, "w") as fh:
            fh.write("".join(f"{path} {need}\n" if need else f"{path}\n" for _, path, need in items))
    with open(os.path.join(new_run, "famlig_entries.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"{len(plan)} entries with ligands ({sum(1 for r in rows if r['ligands'] and r['kind'] == 'hetero')} hetero), "
          f"{len(rows) - len(plan)} without; queue {len(small)} small, {len(big)} big "
          f"({sum(1 for _, _, n in big if n == 70000)} at 70 GB); branched {sum(r['branched'] for r in rows)}; "
          f"as SMILES {sorted(smi)}")


if __name__ == "__main__":
    main()
