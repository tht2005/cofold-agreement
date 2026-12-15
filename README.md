# Between-model agreement as a reliability signal for co-folding models

Code and per-interface results for *"Same Targets, Different Answers: How Co-folding Models Fail on
Protein–Protein Interfaces"* (Duong Nguyen and Kien Thai). Releases up to 1.1.1 accompanied an earlier version of
the manuscript, titled *"Three Open Co-Folding Models Fail Together, but Mostly in Different Ways: Between-Model
Agreement Flags Wrong Protein Interface Predictions"*; the study and its data are the same. Release 1.1.0 added the
results of December 2026: the 434 newer interfaces and the later checks (see "Results added in December 2026").
Release 1.1.1 added one difference, the gain without Boltz-2 on the newer interfaces, and Holm's adjustment over
107 differences. Release 1.2.0 adds the scripts that build the tables and figures of the paper as rewritten, and
Holm's adjustment over the 67 differences that this paper states (see "The paper's tables and figures").

The main analysis scores the public Thal-Kak predictions of Boltz-2, Chai-1 and Protenix-v1 on FoldBench
(Zenodo record 21947699): 122 low-homology protein–protein interfaces in 104 entries. No model code was changed.
We ran new predictions only for the familiar-interface control (100 interfaces, then its 89 ligand-bearing entries
again with their ligands), for 30 low-homology entries to check that our runs reproduce the release, and for 45
ligand-bearing entries to get chain-pair ipTM.

Run every command from the repository root. The analysis needs Python 3.12:

```bash
pip install -r requirements.txt
```

## Check the paper's numbers (CPU, about 16 minutes with 8 parallel steps)

```bash
bash reproduce_from_data.sh    # writes repro_out/; JOBS=n parallel steps (default: number of cores, at most 8)
```

The script recomputes every result of the main analysis (the state of 11 November 2026; the results added in
December are shipped as computed, see below) from the DockQ scores and prepared-structure tables in `data/`,
redraws both figures and the tables into `repro_out/figures/`, and compares each recomputed file with the shipped
one. Bootstraps use fixed seeds, so it should end with `86 files identical to the shipped ones, 0 differ`, followed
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

Two more checks need the `prep` outputs: DockQ between every sample of one model and every sample of another on the
same interface, seeds 1 to 5 (457,500 runs), and, for each joint failure, agreement when any chain copy of the other
model's whole top-1 assembly may match:

```bash
python3 -I scripts/s2_allpairs.py score $W/prep $W/checks/allpairs 64        # about 15 min on 64 cores
python3 -I scripts/s2_copyinv.py score $W/prep $W/scores data/per_seed_2026-11-10/scores data/s2_targets.csv $W/checks/copyinv 32
```

The release ships both tables (`data/allpairs_2026-11-11/dockq_A25x25.csv.gz`, `data/copyinv_2026-11-11/copyinv.csv`),
and `reproduce_from_data.sh` recomputes the paper's two numbers from them: over the 93 seed-1 joint failures, 14% of
all pairs of the two models' wrong samples (seeds 1 to 5) agree (7,623 of 56,311; over every interface, 8,324 of
60,886), and 16 of the 93 (17%) agree when any chain copy may match.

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

## Re-run the familiar control with its ligands (GPU)

The familiar control was first run without ligands (`data/eplus/`). The paper's familiar numbers come from a rerun of
its 89 entries that have ligands, with those ligands. Each rerun reuses the familiar run's own MSAs and templates, so
the ligands are the only change; the other 11 entries keep their runs. Ligands are every non-polymer and branched
entity of assembly 1, without waters and AlphaFold3's 16 crystallization aids; on the 104 low-homology entries this
rule gives the release's own split (50 entries with ligands). A code missing from Boltz-2's ligand library is given as
SMILES to all three models. The setup is as above, and `eplus_out/` and `$S2_BASE/runs_eplus` come from the previous
section.

```bash
RUN=$S2_BASE/runs_famlig
python3 -I scripts/s2fl_make_inputs.py eplus_out/familiar_targets.csv $S2_BASE $S2_BASE/runs_eplus $RUN \
  $S2_BASE/cache/boltz/mols $S2_BASE/cache/protenix/common/components.cif   # inputs, two queues, famlig_entries.csv
# run $RUN/queue.txt and $RUN/retry0big/queue.txt (the larger entries) as in the previous section, then audit
FILLS=data/famlig_2026-11-10/fills.txt EPLUS_OUT=eplus_out MAIN_PREP=scratch/data/prep \
  bash scripts/s2fl_score_fill.sh $RUN famlig_out 32
```

Four entries needed more GPU memory than our main server's 80 GB cards could give Boltz-2: 9MHD and 8BIK ran on an
A100 80 GB card with nothing else on it, and 8U0F and 8VTJ on an H200 NVL (141 GB), because their Boltz-2 run does not
fit in 80 GB with the ligands. Those runs used the same software, weights, inputs and settings, and an entry is never
mixed across machines: `s2fl_score_fill.sh` takes an entry from the main run when all three models finished there,
else whole from the run listed in `fills.txt` (`data/famlig_2026-11-10/platforms.csv` gives every entry's run and GPU).
On three low-homology entries rerun on each rented GPU, all three models' top-1s stayed close to the main server's.
`MAIN_ONLY=1` leaves the four entries out instead; `data/famlig_2026-11-10/main_run_only/` holds that result.

## Multiple comparisons

This section and the next describe the adjustments of earlier versions of the manuscript (over 42, then 106 and
107 differences). The paper as rewritten adjusts over the 67 differences it states; see "The paper's tables and
figures".

The paper's intervals are not adjusted. The paper reports Holm's adjustment at family-wise 0.05 over the 42
differences that its Results section reports or summarises. `data/holm_2026-11-11/family.csv` lists them, each with the script
that computes it and whether the text calls it detectable. Each p-value is two-sided and comes from the bootstrap draws
behind the interval: `scripts/s2_holm_recorder.py` runs an analysis script unchanged and records, for every 95%
interval it computes, how many draws fall at or below 0 and at or above 0, so p = min(1, 2 min(n≤0, n≥0) / n).
Recording changes no output (`reproduce_from_data.sh` under the recorder still ends with every file identical).
A p-value within a factor of 2 of its Holm threshold is recomputed with 100,000 draws instead of 10,000, which applies
to 9 differences. A draw whose statistic is undefined (NaN, for example a resample with no failure) is left out of
the interval (`np.nanpercentile`) and of the counts, so R22 keeps 99,973 of 100,000 draws (and 9,999 of 10,000).

| file in `data/holm_2026-11-11/` | content |
|---|---|
| `family.csv` | the 42 differences: interval as printed (`scale` 1: three decimals; 100: points; `exact`: summarised in the text, not printed, so the script's own bounds), source script, detectable as written |
| `first_pass/holm.csv`, `.txt` | counts, p-values and Holm's verdicts from 10,000 draws, as the commands below recompute them |
| `recheck_100k.csv` | the 9 differences recomputed with 100,000 draws: the record that gives each (script, calling line, call number), its counts and both p-values |
| `holm.csv`, `.txt` | the final adjustment: the 100,000-draw counts and bounds for those 9, so their bounds differ slightly from the paper's 10,000-draw ones; 31 of the 35 differences called detectable stay so, and R04, R09, R31 and I08 do not |

```bash
mkdir -p rec && HOLM_REC=$PWD/rec PY="python3 -I $PWD/scripts/s2_holm_recorder.py" bash reproduce_from_data.sh rec_out
# R27 and R28 come from the label-support check, which needs the PISA files (see the rebuild section)
HOLM_REC=$PWD/rec python3 -I scripts/s2_holm_recorder.py scripts/s2_label_support.py analyze \
  data/endpoints/per_target_primary.csv $W/pisa_rcsb "$FOLDBENCH_REF" rec_out/label_support
python3 -I scripts/s2_holm_match.py data/holm_2026-11-11/family.csv rec holm_out   # equals first_pass/
```

In a copy of the repository with `N_BOOT = 100_000` in `scripts/s2_endpoints.py` and `scripts/s2_extra_checks.py`
(the other scripts import it), the same recording gives, at the call sites in `recheck_100k.csv`, the counts shipped
there. `reproduce_from_data.sh` itself recomputes the p-values and the adjustment from the shipped counts
(`holm.csv`).

## Results added in December 2026

The paper also reports analyses made after the main analysis: 434 newer interfaces, ipTM of the scored chain pair on
112 of the 122 interfaces, other thresholds for calling two top-1s agreeing, a same-information baseline on the newer
interfaces, and Holm's adjustment over the 107 differences that the earlier version of the paper printed or cited (106 until 10 December,
when the gain without Boltz-2 on the newer interfaces was added). Their outputs are shipped
as computed, with the scripts that computed them. `reproduce_from_data.sh` does not recompute them.

| Folder | Content | Scripts |
|---|---|---|
| `data/newer_2026-12-05/` | the 434 newer interfaces (`targets_all.csv`); per-interface scores at seeds 1 and 2 and on the subsets (`ep/per_target_*.csv`, columns as in `data/endpoints/`); endpoints and the paper's lines with their intervals (`ep/endpoints_*`, `ep/lines_*.json`, `extra.json`, `extra_e2.json`); a summary (`x1_summary.md`) | `x1_lines.py`, `x1_e2.py`, `x1_collect.py` |
| `data/newer_five_models_2026-12-05/` | the same interfaces with OpenFold3-preview2 and RoseTTAFold3 added: per-interface scores at seed 1 and the five-model lines | `x1_lines.py` (job `five`) |
| `data/newer_pvals_2026-12-05/` | two-sided bootstrap p-values of the differences on the newer interfaces (10,000 draws; 100,000 for those close to a Holm threshold) and the Holm passes of 5 December | `x1_pvals.py`, `x1_holm.py`, `x1_holm_complete.py`, `x1_holm_m29_appendix.py` |
| `data/pair_iptm_112_2026-12-05/` | ipTM of the scored chain pair on the main set: the 23 interfaces run later (`stageA/`) and the statistics on the 112 interfaces that have it (`x2_stats.json`, `.txt`) | `x2_stats.py` |
| `data/thresholds_2026-12-06/` | how often two failing top-1s agree when agreement is set at DockQ 0.10, 0.23 or 0.49, on the 122 and on the newer interfaces, with the Holm pass of that step (`holm109.txt`) | `b5_shares.py`, `b5_holm109.py` |
| `data/same_info_newer_2026-12-06/` | the same-information baseline on the newer interfaces | `b6_control.py` |
| `data/holm_2026-12-06/` | Holm's adjustment over 106 differences, the paper's count until 10 December (`holm106.txt`); the earlier passes (`holm104.txt`, `holm/`); the p-values computed for it (`family_new_pvalues_10000.csv`, `out/`) | `fam_pvals.py`, `fam_holm99.py`, `fam_pass2_table.py`, `b5_holm104.py`, `b6_holm106.py` |
| `data/holm_2026-12-10/` | the 107th difference and Holm's adjustment as the paper reports it: the gain from adding agreement to ipTM without Boltz-2 on the 434 newer interfaces, +0.029 [0.013, 0.046] (`without_b2_newer.json`, `.txt`); its rule, written before the value was computed (`RULE_without_boltz2_newer.md`, sha256 `517c27dd...bb98cc`); the adjustment over 107 (`holm107.txt`: 92 differences called detectable, 70 stay so, and no verdict of the 106 changes) | `without_b2_newer.py`, `holm107.py` |
| `paper_results/` | the tables that the paper's numbers are read from, one quantity per row, described in `paper_results/data-dictionary.md` | |

What this part of the release does and does not let you redo:

- `x2_stats.py`, `b5_shares.py` and `b6_control.py` read only files that this release holds; the usage line of each
  script gives its arguments. They were not run again for this release.
- `without_b2_newer.py` and `holm107.py` also read only files that this release holds, and were run again from them
  for release 1.1.1 (numpy and scipy needed for the first); the outputs are byte-identical to the shipped ones:

  ```bash
  python3 -I scripts/without_b2_newer.py scripts data/endpoints/per_target_primary.csv \
      paper_results/per-model-gain.json data/newer_2026-12-05/ep/per_target_s1_all_all.csv \
      data/newer_2026-12-05/ep/endpoints_s1_all_all.json out.json > out.txt   # equals data/holm_2026-12-10/without_b2_newer.*
  python3 -I scripts/holm107.py data/holm_2026-12-06/holm106.txt out.json    # equals data/holm_2026-12-10/holm107.txt
  ```
- The rule file of the 107th difference is shipped as written; it cites a review and a decision of the authors that
  are not part of the release.
- `x1_lines.py` builds its inputs from the predictions and DockQ scores of the 434 newer interfaces, which this
  release does not hold. Only its outputs are shipped.
- The checks of the main set with 40 seeds and the label checks (`paper_results/forty-seeds-and-label-checks.csv`,
  `paper_results/label-support-joint-failure.csv`) are shipped as result tables only. Their code belongs to a
  follow-up study and is not included.
- Script docstrings and a few output fields cite an internal log (`docs/discussion/log.md`) that is not part of the
  release.
- Three columns that held run folders were removed from `data/pair_iptm_112_2026-12-05/stageA/targets.csv`, and a
  server name from one note in `data/holm_2026-12-06/holm/holm99_final.txt` and `holm/pass2b_table.csv`. Server
  names were also removed from the usage text of five scripts. Nothing else differs from the files as computed.

## The paper's tables and figures (release 1.2.0)

The paper was rewritten in December 2026 from the same results. It states 67 of the 107 tested differences of
`paper_results/multiple-comparisons.csv`, and its Holm adjustment is over these 67. Five differences that an
unadjusted interval calls detectable are not detectable after it (rows 84, 86, 87, 88 and 93 of that file), and the
paper marks them. The last two columns of `multiple-comparisons.csv` and `data/holm_2026-12-10/` hold the earlier
adjustment over all 107.

| File in `data/paper_displays_2026-12-15/` | Content | Script |
|---|---|---|
| `holm67.txt` | Holm's adjustment over the 67 differences: the row of `multiple-comparisons.csv`, the difference, its estimate, p, Holm's p, detectable before and after | `holm67.py` |
| `table1.tex`, `fig1_grid.tex`, `fig1_bars.tex`, `fig2a.tex`, `fig2b.tex` | Table 1, the grid and the bars of Fig. 1 and both panels of Fig. 2, as the LaTeX (TikZ, pgfplots) that the paper includes | `paper_displays.py` |
| `displays-trace.tsv` | for every value these displays print or draw: the file of this release and the key it is read from | `paper_displays.py` |
| `table2.tex`, `appendix-trace.tsv` | the appendix table of checks (Table 3 of the paper), and its trace | `paper_appendix_table.py` |
| `fig1_agreed_case.txt` | how the agreed case of Fig. 1a (PDB entry 9BKA) was chosen: the count of interfaces at each rule in turn | `fig1_agreed_case.py` |
| `figure1/measure_8tlf.txt`, `measure_8z2m.txt`, `measure_9bka.txt` | where the three predicted partners lie against each other and against the experimental partner: the missed case of Fig. 1a (8TLF), the other candidate (8Z2M) and the agreed case (9BKA) | `fig1_measure_cases.py` |
| `figure1/pair_8tlf.png`, `pair_9bka.png`, `pair_*_log.txt` | the two pictures of Fig. 1a as rendered, and the view chosen for each | `fig1_render_pair.py` |

```bash
python3 -I scripts/holm67.py > out.txt             # equals data/paper_displays_2026-12-15/holm67.txt
python3 -I scripts/paper_displays.py               # writes table1.tex, fig1_*.tex, fig2*.tex, displays-trace.tsv again
python3 -I scripts/paper_appendix_table.py         # writes table2.tex, appendix-trace.tsv again
python3 -I scripts/fig1_agreed_case.py > out.txt   # equals data/paper_displays_2026-12-15/fig1_agreed_case.txt
```

These four scripts read only files that this release holds and need only the Python standard library. They were run
again from the release's files for release 1.2.0; every output is byte-identical to the file the paper was built
from (`git status` stays clean after the two commands that write in place).

The two scripts for the pictures of Fig. 1a need structure files that this release does not hold, and open-source
PyMOL with numpy: FoldBench's reference file of the entry's first assembly, and the top prediction of seed 1 of each
model from the public predictions (Zenodo record 21947699,
`<model>/<model>_results_<entry>-assembly1_foldbench/common/<entry>-assembly1_seed_1_sample_<k>.pdb` with the
model folders `boltz2`, `chai1` and `protenix_v1_base`). The usage text of each script gives its arguments; the
samples and chains were:

| Entry | Chains of the interface | Boltz-2: sample, chains | Chai-1: sample, chains | Protenix-v1: sample, chains |
|---|---|---|---|---|
| 8tlf | A, A-2 | 0; A,B | 1; A,B | 0; A,C |
| 9bka | A, A-2 | 0; A,C | 0; A,C | 0; A,C |
| 8z2m | A, A-2 | 0; A,B | 0; A,B | 0; A,B |

The pictures were rendered with the options `ppa=12 dna=1 stack=0.4,0.85,1.3 ptube=2.0 outline=0`. The headings,
the model names and the legend of Fig. 1a are drawn by the paper's LaTeX and are not part of the two images.

## What is in `data/`

| path | content |
|---|---|
| `s2_targets.csv` | the 122 low-homology interfaces: chains, entities, sequences, release dates |
| `foldbench_ppi_classified.csv` | all FoldBench protein–protein interfaces with release dates and hetero/homo class |
| `novelty_labels.csv` | homologs per interface (`N_chain`, `W`, `tmpl_1/2`) |
| `prep/` | one row per prediction sample: ranking score, ipTM, pTM, pLDDT, the chain pair used; native interface sizes |
| `scores/dockq_*.csv` | DockQ: `nat` prediction vs native; `C5`/`C25` top-1 vs the other samples of its run; `A5`/`A25` top-1 vs the other models' top-1 |
| `endpoints/` | `per_target_<tag>.csv` (every per-interface quantity) and `endpoints_<tag>.json` (endpoints with CIs) for `primary` (K = 5), `hetero`, `homo`, `K25` and `medium` (success at DockQ ≥ 0.49) |
| `eplus/` | familiar control without ligands (`*_familiar`, the first version; the paper uses `famlig_2026-11-10/`) and reproduction check (`*_bridge`): targets, scores, endpoints; `arm_checks.*` compares familiar with low-homology, with the size-matched check; `size_matched_pairs.csv` lists its matched pairs (`scripts/s2e_matched_pairs.py`) |
| `assembly_check/` | whole-assembly instead of interface agreement |
| `extra_checks_2026-10-22/` | other models' confidence as a baseline, agreement threshold, two doubtful labels removed, flag-rate view |
| `a12_checks_2026-10-23/` | agreement of failing top-1s between models, within a model across seeds, and with random docked poses (`same_way_*`); method, assembly provenance and PISA stability per interface, and the endpoints on supported interfaces (`label_support.*`) |
| `a13_checks_2026-10-23/` | AUROC of A against ipTM and against C, pooled and per model (`direct_contrasts.json`); the ligand reruns (`ligand/`: targets, prepared-structure tables, DockQ scores, endpoints, chain-pair ipTM per sample, statistics in `a13h_stats.json`), the 50 entries and why 5 were left out (`ligand_entries.csv`), and chain-pair ipTM of the ligand-free reruns (`pair_iptm_bridge.csv`) |
| `weakpoints_2026-10-31/` | the gain from adding agreement to ipTM per model and without Boltz-2 (the paper quotes the latter), the same with chain-pair ipTM on the reruns, and how often a second model shares a failure on homomeric and heteromeric interfaces (`weakpoints.json`, printout `weakpoints.txt`) |
| `iptm_level_2026-10-22/` | AUROCs and the gain from adding agreement to ipTM on all 122 interfaces and by number of protein chains and presence of ligands; with two protein chains and no ligands, complex ipTM is the interface's own (the paper quotes that subset; printout `check_a_subsets.txt`) |
| `flags_seeds_2026-11-09/` | flagging without labels: the top-1s that agree with neither other model (96 of 366) against the same number with the lowest ipTM, rank-transformed ipTM and consensus; how often the top-1s of two seeds of one model both fail, against two models, with the split by homomeric and heteromeric interfaces (`flags_seeds.json`, printout `flags_seeds.txt`; the paper quotes both) |
| `famlig_2026-11-10/` | the familiar control with each entry's ligands, as the paper reports it: the ligands per entry (`famlig_entries.csv`), targets, prepared-structure tables, DockQ scores, endpoints, `arm_checks.*` and `size_matched_pairs.csv`; each entry's run and GPU (`platforms.csv`, `runs.csv`, `fills.txt`); the same checks without the 4 entries run on other GPUs (`main_run_only/`); the 89 ligand-bearing entries with and without their ligands (`paired89/`) |
| `per_seed_2026-11-10/` | the main analysis repeated on each of seeds 1 to 5: DockQ among each seed's top-1s and samples (`scores/dockq_{C5,A5}_s<seed>.csv`), per-seed endpoints and the summary (`analysis/per_seed.json`, printout `per_seed.txt`) |
| `nowindow_2026-11-10/` | the main analysis without the 5 interfaces with `W` = 1 (117 interfaces): endpoints, label-free flags (`endpoints_nowindow.txt`, `flags_seeds_nowindow.*`) |
| `holm_2026-11-11/` | Holm's adjustment over the 42 differences of Results: the list and sources (`family.csv`), the 10,000-draw pass (`first_pass/`), the 9 differences recomputed with 100,000 draws (`recheck_100k.csv`) and the final counts, p-values and verdicts (`holm.csv`, printout `holm.txt`); see "Multiple comparisons" |
| `allpairs_2026-11-11/` | DockQ between every sample of one model and every sample of another, seeds 1 to 5 (`dockq_A25x25.csv.gz`, the layout of `scores/`); the share of all between-model pairs of wrong samples that agree, the top-1 rate against the sample-pair rate over each seed's joint failures, and agreement averaged over all sample pairs against ipTM (`allpairs.json`, printout `allpairs.txt`) |
| `copyinv_2026-11-11/` | each seed's joint failures with the top-1 agreement and the agreement when any chain copy may match (`copyinv.csv`), and the counts per seed (`copyinv.txt`) |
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
