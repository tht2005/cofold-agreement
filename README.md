# Between-model agreement as a reliability signal for co-folding models

Code and per-interface results for the paper *"Open Co-Folding Models Fail Together, but Not the Same Way:
Between-Model Agreement as a Reliability Signal for Protein Interfaces"* (anonymous submission). The study asks,
on protein–protein interfaces released after the models' training cutoffs:

1. do Boltz-2, Chai-1 and Protenix-v1 fail on the same interfaces?
2. when two of them fail, do they build the same wrong interface?
3. does their agreement say more about correctness than each model's own confidence (ipTM)?
4. can agreement pick better structures, and does any of this change on interfaces close to the training data?

No model code was changed. Predictions for the 122 low-homology interfaces are the public Thal-Kak
release of FoldBench predictions (Zenodo record 21947699). We ran new predictions only for the
familiar-interface control and for a 30-entry check that our pipeline reproduces that release.

## Layout

```
scripts/          analysis and run scripts (Python 3, bash)
  s2e_msa_shim/   colabfold_batch wrapper with a longer download read timeout
  s2e_vram_hook/  optional GPU-memory reservation for runs on a shared server
thalkak_patch/    patch to Thal-Kak's MSA step (commit 42adb05), used for the new runs
data/             target lists, DockQ scores and per-interface results (all CSV/JSON)
```

## Data

| path | content |
|---|---|
| `data/s2_targets.csv` | the 122 low-homology interfaces (104 entries): chains, entities, sequences, release dates |
| `data/novelty_labels.csv` | chain-level homologs per interface (see glossary) |
| `data/scores/dockq_*.csv` | DockQ: `nat` prediction vs native; `C5`/`C25` top-1 vs the other samples of the same run; `A5`/`A25` top-1 vs the other models' top-1 |
| `data/endpoints/per_target_<tag>.csv` | one row per interface: every quantity in the paper |
| `data/endpoints/endpoints_<tag>.json` | the endpoints with bootstrap CIs; `primary` = all 122 interfaces, seed 1 (K = 5); also `hetero`, `homo`, `K25`, `medium` (agreement threshold 0.49) |
| `data/eplus/eplus_targets.csv` | the familiar control set and the reproduction-check entries |
| `data/eplus/final_2026-10-22/` | the new runs: target lists, scores and endpoints for the familiar set (`*_familiar`) and the reproduction check (`*_bridge`, `bridge_final.csv`); `arm_checks.*` = familiar vs low-homology comparison, with the size-matched check |
| `data/assembly_check/` | robustness check with whole-assembly instead of interface agreement |
| `data/extra_checks_2026-10-22/extra_checks.json` | the post-hoc checks (other models' confidence as a baseline, agreement threshold, two doubtful labels removed, flag-rate view) |
| `data/g1_screen.csv` | self-template screen: chains copied almost exactly from their own crystal structure |

### Glossary

- Model codes: `B2` Boltz-2, `C1` Chai-1, `P1` Protenix-v1.
- Interface id: `<entry>_<chain1>_<chain2>`; chain ids are the label (subchain) ids of FoldBench's reference files.
- Top-1: the sample with the highest ranking score among the 5 samples of seed 1 (K = 5) or of seeds 1–5 (K = 25).
- `q_m`: DockQ of model m's top-1 against the native; `y_m` = 1 if `q_m` ≥ 0.23 (success).
- `iptm_m`: the model's ipTM for the top-1; `r_m`: its rank within the set analysed (scaled to 0–1).
- `C_m`: within-model consensus, mean symmetrised DockQ between the top-1 and the other samples of the run.
- `A_mn`: symmetrised DockQ between the top-1s of models m and n; `A_m`: mean of `A_mn` over the other two models.
  A model–model comparison whose reference has no interface counts as 0.
- `N_chain`: number of the two chains with a PDB homolog released before 30 Sep 2021; `W` = 1 if a homologous
  complex was released 1 Oct 2021 – 1 Jun 2023 (inside Boltz-2's training window only); `tmpl_1/2`: best identity of
  a hit in the ColabFold template snapshot (pdb100_230517).
- Familiar interface: both chains ≥ 40% identical to two chains of one complex released by 12 Jan 2021 (Chai-1's cutoff,
  the earliest of the three).
- Labels in the code: E1 joint failures, E2 correctness signals (AUROC), E3 structure selection, E4 novelty
  (descriptive); G1/G2 are pre-analysis checks (templates; success rates against FoldBench's published numbers);
  A4–A11 refer to amendments of the analysis protocol, each fixed before the numbers it governs were computed.
- CIs are 95% percentile bootstrap intervals over PDB entries (10,000 draws; the interfaces of an entry move together).

## Reproducing the analysis (CPU only)

Python packages: numpy, scipy, scikit-learn, pandas, matplotlib, gemmi, DockQ 2.1.3. Set `S2_BASE` to a working
directory with `scripts/`, `data/`, `downloads/` and `tmp/`.

1. Predictions: `scripts/s2_zenodo_fetch.sh` and `scripts/s2_get_predictions.sh` (Zenodo 21947699); FoldBench's
   reference CIFs.
2. Targets: `s2_fetch_rcsb_meta.py`, `s2_classify_targets.py`, `s2_build_targets.py`; homologs: `s2_homologs.py`
   (MMseqs2 against the PDB seqres file).
3. Structures and scores: `s2_prep_structures.py`, then `s2_score_dockq.py` (kinds `nat`, `C5`, `A5`, `C25`, `A25`).
4. Endpoints: `s2_endpoints.py` (writes `data/endpoints/`); figure and tables: `s2_figure1.py`, `s2_tables.py`.
5. Checks: `s2_gate_g1_screen.py`, `s2_gate_g2.py`, `s2_assembly_check.sh` (uses `s2_assembly_agreement.py`),
   `s2_lattice_contacts.py`, `s2_extra_checks.py`.

Each script's docstring gives its usage. To recompute only the statistics, steps 4–5 can start from the CSVs in
`data/`.

## New predictions (familiar control and reproduction check; GPU)

- Selection: `s2e_select_familiar.py` (steps `search` … `pick`), then `s2e_build_targets.py`.
- Inputs: `s2e_make_inputs.py` writes Thal-Kak `full`-mode inputs with the settings of the public release, as
  confirmed by its authors: MSAs from the ColabFold server (`mmseqs2_uniref_env`) with templates; Boltz-2, Chai-1 and
  Protenix-v1 with 10 recycles, 200 sampling steps, 5 diffusion samples, each model's default MSA depth (no
  subsampling); seed 1 only; no relaxation. The release's `model_config.yaml` is not included here (it was shared
  with us privately); the settings above are the ones that differ from the repository's example config
  (3 recycles and MSA subsampling for Boltz-2, 3 trunk recycles for Chai-1).
- Running: Thal-Kak at commit 42adb05 with `thalkak_patch/msa_generation.patch` applied (longer ColabFold read
  timeout, cleanup of a half-downloaded template folder, and a failure instead of a silent rerun without templates).
  `s2e_msa_prebuild.sh` / `s2e_msa_build.py` build MSAs ahead of the GPU queue, `s2e_run_queue.sh` runs the queue,
  `s2e_audit.sh`, `s2e_make_retry.py` and `s2e_redo_notmpl.sh` find and redo incomplete runs.
- Scoring: `s2e_score_all.sh` (collect, prepare, DockQ, endpoints, reproduction check with `s2e_bridge.py`);
  comparison with the low-homology set: `s2e_arm_checks.py`, `s2e_side_by_side.py`, `s2e_figure2.py`.

## License

MIT (see `LICENSE`). The predictions and reference structures belong to their original sources (Thal-Kak release,
FoldBench, RCSB PDB) and are not redistributed here.
