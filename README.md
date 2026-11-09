# Between-model agreement as a reliability signal for co-folding models

Code and per-interface results for *"Open Co-Folding Models Fail Together, but Rarely the Same Way:
Between-Model Agreement as a Reliability Signal for Protein Interfaces"* (anonymous submission).

The main analysis scores the public Thal-Kak predictions of Boltz-2, Chai-1 and Protenix-v1 on FoldBench
(Zenodo record 21947699): 122 low-homology protein–protein interfaces in 104 entries. No model code was changed.
We ran new predictions only for the familiar-interface control (100 interfaces), for 30 low-homology entries to
check that our runs reproduce the release, and for 45 ligand-bearing entries to get chain-pair ipTM.

Run every command from the repository root. The analysis needs Python 3.12:

```bash
pip install -r requirements.txt
```

## Check the paper's numbers (CPU, about 5 minutes)

```bash
bash reproduce_from_data.sh    # writes repro_out/; JOBS=n parallel steps (default: number of cores, at most 8)
```

The script recomputes every result in the paper from the DockQ scores and prepared-structure tables in `data/`,
redraws both figures and the tables into `repro_out/figures/`, and compares each recomputed file with the shipped
one. Bootstraps use fixed seeds, so it should end with `39 files identical to the shipped ones, 0 differ`, followed
by the headline numbers next to the paper's values.

## Rebuild from the public predictions (CPU, several hours)

```bash
export FOLDBENCH_PPI_CSV=/path/to/interface_protein_protein.csv   # github.com/BEAM-Labs/FoldBench
export FOLDBENCH_REF=/path/to/ground_truth_20250520                # FoldBench reference CIFs, linked from its README
export PDB_SEQRES=/path/to/pdb_seqres.txt.gz                       # files.wwpdb.org/pub/pdb/derived_data/
export MMSEQS=/path/to/mmseqs                                      # MMseqs2 binary

bash run_from_scratch.sh                             # stages: predictions targets homologs prep score endpoints; output in scratch/data/
python3 -I scripts/compare_with_shipped.py scratch   # one line per file: same or DIFF
```

The `predictions` stage downloads about 30 GB from Zenodo, and DockQ scoring takes several hours on 32 cores
(`NPROC`, default 32). Stages can be run on their own, e.g. `bash run_from_scratch.sh prep score`. `SUBSET=3` keeps
3 entries for a quick run; the per-row scores then match the shipped ones, the endpoints do not. After a rebuild
the comparison skips the headline summary, which needs the full output of `reproduce_from_data.sh`.

Two further checks (how often failing top-1s agree, against chance and against the same model
across seeds; biological support of the scored interfaces from the depositors' assembly and PDBe-PISA) need the
`prep` and `score` outputs and network access:

```bash
W=scratch/data
python3 -I scripts/s2_same_way.py $W/prep $W/scores $W/checks/same_way 32      # about 4 min on 32 cores
python3 -I scripts/s2_label_support.py fetch   data/endpoints/per_target_primary.csv $W/pisa_rcsb
python3 -I scripts/s2_label_support.py analyze data/endpoints/per_target_primary.csv $W/pisa_rcsb "$FOLDBENCH_REF" $W/checks/label_support
```

Both check the paper's counts first (15 of 93 agreeing joint failures; 29 interfaces where all three fail).
`s2_label_support.py` maps FoldBench's label chain ids to the auth chain ids PISA uses through the reference files,
then matches PISA interfaces by chain, or by entity when PISA names a symmetry copy differently (120 of 122 match by
chain; 8RXA and one 8WMT symmetry copy have no PISA interface).

## Run the three models on a new complex (GPU)

Our runs used Thal-Kak at commit 42adb05 with a patch to its MSA step (`thalkak_patch/`: longer ColabFold read
timeout, cleanup of a half-downloaded template folder, and an error instead of a silent rerun without templates).
Setup needs pixi (https://pixi.sh) and a CUDA GPU. The environment takes about 11 GiB, and the model weights,
downloaded on first run, about 21 GiB.

```bash
export S2_BASE=$PWD                 # the patch calls $S2_BASE/scripts/s2e_msa_shim: keep the repository root here
bash setup/get_thalkak.sh           # clone into tools/thalkak, check out 42adb05, apply the patch, pixi install
cp setup/env.example.sh tools/env_thalkak.sh

# the paper's settings: Thal-Kak's example config with 10 recycles and no MSA subsampling
sed -e 's/recycling_steps: 3/recycling_steps: 10/' \
    -e 's/subsample_msa: True/subsample_msa: False/' \
    -e 's/num-trunk-recycles: 3/num-trunk-recycles: 10/' \
    tools/thalkak/examples/model_config.yaml > tools/model_config.yaml
```

The Thal-Kak authors shared the config of their release with us privately, so it is not included; the `sed` above
gives the same Boltz-2, Chai-1 and Protenix-v1 sections.

Each complex is one YAML file. The example is 7iai, a heteromer of the familiar control (46 + 168 residues):

```bash
SEQ1=SMGKSVDMYIERAGDITWEKDAEVTGNSPRLDVALDESGDFSLVEE
SEQ2=MKEVKKGETTDGVYRVMTRRLLGSTQVGVGVMQEGVFHTMWHVTKGAALRSGEGRLDPYWGDVKQDLVSYCGPWKLDAAWDGLSEVQLLAVPPGERAKNIQTLPGIFKTKDGDIGAVALDYPAGTSGSPILDKCGRVIGLYGNGVVIKNGSYVSAITQGKREEETPVE
mkdir -p runs
cat > runs/7iai-assembly1.yaml <<EOF
Method:
  jobname: 7iai-assembly1
  msa: colab                  # ColabFold server MSA, with templates
  structure: [boltz2, chai1, protenix_v1]
  relax: none
  top5_metric: ranking_score
  n_seed: 1                   # seed 1, 5 samples per model
  seed_start: 1
  model_config: $S2_BASE/tools/model_config.yaml
  base_dir: $S2_BASE/runs/7iai-assembly1
Entity:
- type: protein
  seq: $SEQ1
  copy: 1
- type: protein
  seq: $SEQ2
  copy: 1
EOF

# in a subshell, because env_thalkak.sh points HOME and every cache into $S2_BASE
(source tools/env_thalkak.sh && cd tools/thalkak && pixi run thalkak full --input $S2_BASE/runs/7iai-assembly1.yaml)
```

Each model writes 5 samples (`7iai-assembly1_seed_1_sample_{0..4}.pdb`) and `7iai-assembly1_results_summary.csv`
(ranking score, ipTM, pTM, pLDDT) to `runs/7iai-assembly1/structure/<model folder>/common/`. Large complexes need a
large GPU: even under Thal-Kak's default settings, Boltz-2 ran out of memory on a 1,836-residue target with about
48 GB free, and the full MSA used here needs more.

## Score agreement against a reference structure

Success is DockQ ≥ 0.23 to the native, so scoring needs each complex's reference structure; the scripts cannot
score a complex without one. Write one row per interface into a target list (`kind` is `hetero` or `homo`; chain
IDs are the label IDs of the reference file) and into a novelty table, then run the paper's three steps:

```bash
mkdir -p mine/ref
curl -sL https://files.rcsb.org/download/7iai-assembly1.cif.gz | gunzip > mine/ref/7iai-assembly1.cif

R=runs/7iai-assembly1/structure
cat > mine/targets.csv <<EOF
pdb_id,chain_1,chain_2,kind,seq_1,seq_2,run_B2,run_C1,run_P1
7iai-assembly1,A,B,hetero,$SEQ1,$SEQ2,$R/boltz_results_7iai-assembly1_colab_boltz2/common,$R/chai-1_results_7iai-assembly1_colab_chai1/common,$R/protenix_v1_results_7iai-assembly1_colab_protenix_v1/common
EOF
printf 'iface,N_chain,W\n7iai-assembly1_A_B,0,0\n' > mine/novelty.csv   # only the descriptive E4 split reads these

S2_N_SEEDS=1 python3 -I scripts/s2_prep_structures.py mine/targets.csv mine/ref mine/prep 8
python3 -I scripts/s2_score_dockq.py mine/prep mine/scores 8 nat,C5,A5
python3 -I scripts/s2_endpoints.py mine/prep mine/scores mine/targets.csv mine/novelty.csv mine/out --K 5
```

`mine/out/per_target_primary.csv` has one row per interface with each model's DockQ to the native, ipTM,
within-model consensus `C` and between-model agreement `A` (columns below). For 7iai, the shipped row is in
`data/eplus/final_2026-10-22/endpoints_familiar/per_target_eplus_familiar.csv`; a new run will be close to it but
not equal, because the MSA is fetched from the ColabFold server again and GPU runs are not bit-for-bit reproducible.
The statistics in `endpoints_primary.json` need successes and failures spread over several entries, so on a set
this small the script writes the per-interface table only and says so.

## Re-run the paper's GPU runs (familiar control and reproduction check)

This needs the setup above, `FOLDBENCH_PPI_CSV` and `FOLDBENCH_REF` set as in the rebuild section, and the
released predictions in their default place (`bash run_from_scratch.sh predictions`), because the 30
reproduction-check inputs are read from them.

```bash
RUN=$S2_BASE/runs_eplus    # absolute: Thal-Kak runs from tools/thalkak

# inputs: every protein chain of assembly 1 for the 100 control entries, and 30 low-homology entries (fixed seed)
mkdir -p eplus
sed '1!s/-assembly1,/,/' data/eplus/eplus_targets.csv > eplus/picked.csv
python3 -I scripts/s2e_build_targets.py eplus/picked.csv downloads/rcsb_eplus_assembly1_2026-10-20 50 50 eplus/eplus_targets.csv eplus
python3 -I scripts/s2e_make_inputs.py data/eplus/eplus_targets.csv eplus data/s2_targets.csv $FOLDBENCH_REF $RUN tools/model_config.yaml

# the 130 runs, one at a time; running the loop again skips finished targets and retries failed ones
mkdir -p $RUN/markers $RUN/logs
(source tools/env_thalkak.sh && cd tools/thalkak &&
 while read -r f _; do
   t=$(basename $(dirname $f)).$(basename $f .yaml)
   [ -e $RUN/markers/$t.done ] && continue
   pixi run thalkak full --input $f < /dev/null > $RUN/logs/$t.log 2>&1 && touch $RUN/markers/$t.done
 done < $RUN/queue.txt)
bash scripts/s2e_audit.sh $RUN    # HOLE: a model is missing; remove that target's marker and run the loop again

# collect, prepare, DockQ and endpoints for both sets, then the reproduction check against the release
RUN_DIR=$RUN PY=python3 bash scripts/s2e_score_all.sh eplus_out 32
```

The inputs built this way are identical to the 130 the paper ran (sequences, settings and queue order). `eplus_out/` corresponds to the shipped
`data/eplus/final_2026-10-22/`, and `reproduce_from_data.sh` shows the later steps (familiar vs low-homology checks,
Figure 2). Thal-Kak reports a model that ran out of GPU memory as finished, which is why the audit step is there.

## Re-run the ligand-bearing entries with ligands (GPU)

The release gives only complex-level ipTM. To score chain-pair ipTM of the predicted interface, we reran the 50
low-homology entries whose release runs had ligands, with those ligands and the release's settings (seed 1, five
samples). 45 ran; 5 were left out because a ligand is given only as SMILES. The setup and `FOLDBENCH_REF` are as
above, and the released predictions must be in their default place, because the proteins and ligand codes are read
from them.

```bash
RUN=$S2_BASE/runs_ligand
python3 -I scripts/s2l_make_inputs.py data/s2_targets.csv $RUN tools/model_config.yaml   # inputs, queue, ligand_entries.csv
# run $RUN/queue.txt with the loop of the previous section (or scripts/s2e_run_queue.sh), then audit
RUN_DIR=$RUN PY=python3 bash scripts/s2l_score.sh ligand_out 32   # collect, prep, DockQ, endpoints, chain-pair ipTM
python3 -I scripts/s2l_stats.py ligand_out/endpoints_ligand/per_target_ligand.csv ligand_out/pair_iptm_ligand.csv \
  ligand_out/prep_ligand/predictions.csv data/eplus/final_2026-10-22/endpoints_bridge/per_target_eplus_bridge.csv \
  data/a13_checks_2026-10-23/pair_iptm_bridge.csv data/eplus/final_2026-10-22/prep_bridge/predictions.csv \
  data/endpoints/per_target_primary.csv ligand_out/a13h_stats.json
```

One entry (8QJK) has an RNA chain, so Thal-Kak needs its RNA MSA databases (`scripts/s2l_install_rna_db.sh`; read
its header first: Rfam must be switched to `easy-linclust` in Thal-Kak's `install/lib/build.sh`, as Thal-Kak itself
documents, or the install can exhaust memory). `reproduce_from_data.sh` recomputes the endpoints and statistics of
this check, and the direct AUROC contrasts (`s2_direct_contrasts.py`), from the shipped tables.

## What is in `data/`

| path | content |
|---|---|
| `s2_targets.csv` | the 122 low-homology interfaces: chains, entities, sequences, release dates |
| `foldbench_ppi_classified.csv` | all FoldBench protein–protein interfaces with release dates and hetero/homo class |
| `novelty_labels.csv` | homologs per interface (`N_chain`, `W`, `tmpl_1/2`) |
| `prep/` | one row per prediction sample: ranking score, ipTM, pTM, pLDDT, the chain pair used; native interface sizes |
| `scores/dockq_*.csv` | DockQ: `nat` prediction vs native; `C5`/`C25` top-1 vs the other samples of its run; `A5`/`A25` top-1 vs the other models' top-1 |
| `endpoints/` | `per_target_<tag>.csv` (every per-interface quantity) and `endpoints_<tag>.json` (endpoints with CIs) for `primary` (K = 5), `hetero`, `homo`, `K25` and `medium` (success at DockQ ≥ 0.49) |
| `eplus/` | familiar control (`*_familiar`) and reproduction check (`*_bridge`): targets, scores, endpoints; `arm_checks.*` compares familiar with low-homology, with the size-matched check; `size_matched_pairs.csv` lists its matched pairs (`scripts/s2e_matched_pairs.py`) |
| `assembly_check/` | whole-assembly instead of interface agreement |
| `extra_checks_2026-10-22/` | other models' confidence as a baseline, agreement threshold, two doubtful labels removed, flag-rate view |
| `a12_checks_2026-10-23/` | agreement of failing top-1s between models, within a model across seeds, and with random docked poses (`same_way_*`); method, assembly provenance and PISA stability per interface, and the endpoints on supported interfaces (`label_support.*`) |
| `a13_checks_2026-10-23/` | AUROC of A against ipTM and against C, pooled and per model (`direct_contrasts.json`); the ligand reruns (`ligand/`: targets, prepared-structure tables, DockQ scores, endpoints, chain-pair ipTM per sample, statistics in `a13h_stats.json`), the 50 entries and why 5 were left out (`ligand_entries.csv`), and chain-pair ipTM of the ligand-free reruns (`pair_iptm_bridge.csv`) |
| `weakpoints_2026-10-31/` | the gain from adding agreement to ipTM per model and without Boltz-2 (the paper quotes the latter), the same with chain-pair ipTM on the reruns, and how often a second model shares a failure on homomeric and heteromeric interfaces (`weakpoints.json`, printout `weakpoints.txt`) |
| `iptm_level_2026-10-22/` | AUROCs and the gain from adding agreement to ipTM on all 122 interfaces and by number of protein chains and presence of ligands; with two protein chains and no ligands, complex ipTM is the interface's own (the paper quotes that subset; printout `check_a_subsets.txt`) |
| `flags_seeds_2026-11-09/` | flagging without labels: the top-1s that agree with neither other model (96 of 366) against the same number with the lowest ipTM, rank-transformed ipTM and consensus; how often the top-1s of two seeds of one model both fail, against two models, with the split by homomeric and heteromeric interfaces (`flags_seeds.json`, printout `flags_seeds.txt`; the paper quotes both) |
| `g1_screen.csv` | self-template screen: chains copied almost exactly from their own crystal structure |

## Columns and labels

- Models: `B2` Boltz-2, `C1` Chai-1, `P1` Protenix-v1. Interface id: `<entry>_<chain1>_<chain2>`, with the label
  (subchain) IDs of FoldBench's reference files.
- Top-1: the sample with the highest ranking score among the 5 samples of seed 1 (K = 5) or the 25 of seeds 1–5
  (K = 25).
- `q_m`: DockQ of model m's top-1 to the native; `y_m` = 1 if `q_m` ≥ 0.23. `iptm_m`: its ipTM; `r_m`: its ipTM
  rank within the set analysed, scaled to 0–1.
- `C_m`: mean symmetrised DockQ between the top-1 and the other samples of its run. `A_mn`: symmetrised DockQ
  between the top-1s of models m and n; `A_m`: mean of `A_mn` over the other two models. A model–model comparison
  whose reference has no interface counts as 0.
- `N_chain`: how many of the two chains have a PDB homolog released before 30 Sep 2021. `W` = 1 if a homologous
  complex was released 1 Oct 2021 – 1 Jun 2023, inside Boltz-2's training window only. `tmpl_1/2`: best identity
  of a hit in the ColabFold template snapshot (pdb100_230517).
- Labels in the code and JSON: E1 joint failures, E2 correctness signals (AUROC), E3 structure selection, E4 novelty
  (descriptive); G1/G2 input checks (templates; success rates against FoldBench's published numbers);
  A4–A13 numbered analysis choices and further checks, cited in code comments.
- CIs are 95% percentile bootstrap intervals over PDB entries (10,000 draws; an entry's interfaces move together).

## License

MIT (see `LICENSE`). The predictions and reference structures belong to their sources (Thal-Kak release,
FoldBench, RCSB PDB) and are not redistributed here.
