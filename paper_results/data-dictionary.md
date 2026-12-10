# Data dictionary

All files are copies of the result files of the analysis, or small tables derived from them by counting and division (derived-counts.csv). Model columns and keys use a two-character code per model; in every file the three codes stand, in this order, for Boltz-2, Chai-1 and Protenix-v1. Intervals in the JSON files are 95% percentile bootstrap intervals over PDB entries, stored as a point estimate with a low and a high end. Fractions are stored as proportions between 0 and 1; the paper states them as percentages. AUROC is computed for top-1 correctness (correct = DockQ at least 0.23), higher signal meaning more likely correct.

The JSON key names and some column names are code identifiers; the paper never prints them. In particular, the JSON keys spelled as the word Delta followed by the digit 1 or 2 hold the gain over ipTM and the gain over consensus, which the paper writes as the symbols defined in facts.md for these two gains. Chain labels follow FoldBench's reference files: a chain label followed by a hyphen and a copy number names a symmetry copy of that chain within the assembly. The dates in reference-dates.csv are properties of the models, the data sets and the templates (training cutoffs, release windows, template restrictions). Some JSON values are floats written with their full binary precision (long runs of 9s or 0s before the exponent).

## figure1.pdf

The finished Figure 1, used as it is (text converted to outlines; do not edit or redraw). Panels (a) joint failures per model pair against the independent rate, with Cohen's kappa and the same-wrong-answer count per pair in the row labels; (b) fraction correct per fifth of each signal's pooled rank for ipTM, consensus C and agreement A, with 2,000-resample bands; (c) fraction correct of each selection rule with intervals. It is drawn from main-endpoints.json and main-per-interface.csv.

## table-macros.tex

Generated LaTeX macros, used as they are (copy into the paper folder, load with \input, do not edit). Each table macro holds table rows only.
- \STwoAUROCheader: header row of the AUROC table (signal; pooled with 366 predictions and 113 failures; each model with its number of failures).
- \STwoTableAUROC: AUROC with interval for ipTM, consensus C, agreement A, ipTM+C, ipTM+A, pooled and per model; then the gain over ipTM and the gain over consensus (pooled only).
- \STwoTableEone: one row per model pair: joint failure, joint failure expected if independent, Cohen's kappa, Spearman correlation of the two models' DockQ, agreeing joint failures n/N (percent).
- \STwoTableEthree: fraction correct (percent, interval) of each selection rule: random model (expectation), always each model, highest ipTM, highest rank-transformed ipTM, highest consensus, medoid, oracle; then medoid minus highest rank-transformed ipTM and medoid minus highest consensus, in points.
- \STwoTableRobust: one row per variant (main analysis, 25 samples per model, success at DockQ 0.49, homomers only, heteromers only): interfaces; interfaces where all three fail; mean Cohen's kappa over pairs; agreeing joint failures summed over pairs; gain over ipTM; gain over consensus; medoid minus highest rank-transformed ipTM (points).
- \STwoAgreeAny, \STwoAgreeNone: fraction correct of top-1s that agree with at least one / neither of the other two models' top-1s.
- \STwoPairAgree, \STwoPairDisagree: over ordered model pairs and interfaces, the fraction correct of the first model's top-1 when it agrees / does not agree with the second model's top-1 (percent and count).
- \STwoAllAgree, \STwoAllAgreeMedoid, \STwoNoneAgree, \STwoNoneAgreeAny: interfaces on which all three top-1s agree; the medoid's correct count among them; interfaces on which no two top-1s agree; the number of those with any correct top-1.

## main-per-interface.csv

One row per main-set interface (122 rows). Columns: interface id (entry and the two chain labels of FoldBench's reference file); entry; kind (homo or hetero); two homology descriptors (how many of the two chains have a PDB homolog released before the AlphaFold3 training cutoff, and whether a homologous complex was released inside Boltz-2's training window only); then for each model: DockQ of its top-1 to the experimental structure (prefix q), its ipTM (prefix iptm), its within-model consensus (prefix C); then agreement for each model pair (prefix A followed by the two model codes), each model's mean agreement with the other two (prefix A followed by one code), each model's rank-transformed ipTM (prefix r), and each model's correctness, 1 or 0 (prefix y).

## main-endpoints.json

Statistics of the main set (122 interfaces, 104 entries, five samples per model, threshold 0.23). Blocks in order: number of interfaces and entries; fraction correct per model; one block per model pair with joint failure, joint failure expected if independent, their difference, Cohen's kappa, Spearman correlation of DockQ, the counts of joint failures and of agreeing joint failures, and the agreeing share; the all-three-fail count, its rate and the number of those where all pairs agree; the signal block with pooled AUROCs (raw ipTM, consensus, agreement, rank-transformed ipTM and the rank-average combinations), the gain over ipTM and the gain over consensus, AUROC of agreement within ipTM tertiles, leave-one-entry-out logistic models, and per-model AUROCs with each model's failure count; the selection block with fraction correct of each rule (random model, highest raw ipTM, highest rank-transformed ipTM, highest consensus, medoid, oracle, always one model) and the medoid's differences from the highest rank-transformed ipTM and from the highest consensus; a descriptive block on heteromers by homology and the five interfaces whose homologous complex lies in Boltz-2's training window only.

## variant-25-samples.json, variant-medium-threshold.json, variant-homomers.json, variant-heteromers.json, variant-whole-assembly.json

The same layout as main-endpoints.json for the variants: top-1 chosen among 25 samples (seeds 1 to 5); success at DockQ 0.49; homomeric interfaces only (86); heteromeric interfaces only (36); agreement measured over whole assemblies instead of the predicted interface (120 interfaces in 102 entries).

## control-endpoints.json

The same layout for the familiar control (100 interfaces in 100 entries), from its runs with ligands (each entry's ligands in the input, as in the main set; 89 of the 100 entries carry ligands).

## control-vs-main.log

Printout comparing the main set with the familiar control (control run with ligands). First line: main-set entries whose runs include ligands. Then three comparisons, each for all interfaces, heteromers and homomers: unmatched sets (first group), size-matched sets (second group) and main-set runs without ligands against the control (third group). For each, the line with n gives interfaces in the main set and in the control and their median size; then the gain over ipTM, the AUROC of ipTM and the AUROC of agreement, each for the main set, the control, and main minus control, with intervals.

## baseline-and-flagging.json

First block: a reproduction of the main pooled AUROCs. Second and third blocks: the same-information baseline on the main set and on the control (the control block comes from an earlier run of the control without ligands; the paper uses only the main-set block) (AUROC of the baseline, as the mean or minimum of the other two models' rank-transformed ipTM or the mean of their raw ipTM; AUROC of agreement minus the baseline; ipTM+A minus ipTM combined with the baseline). Fourth block: agreeing joint failures at agreement thresholds 0.10, 0.23 and 0.49. Fifth block: the main endpoints after dropping two questionable labels. Last block: flagging, with the pooled failure rate as flag rate and, for flag rates of 10%, 20% and the failure rate, the number flagged and the precision and recall of each signal; then the difference in recall between agreement and ipTM (and rank-transformed ipTM) at the failure rate.

## same-wrong-answer.json

Rates of the same wrong answer, each with count k, total n, estimate and interval: between models at seed 1 (all, and homomers), between models over seeds 1 to 5, within one model across seeds 1 to 5 (all models, and each model), and against random rigid poses and random two-fold symmetric poses; then differences between these rates, and the mean agreement score in each group.

## label-support.json and label-support-per-interface.csv

The JSON gives, for interfaces where all three models fail and for the others: kind, experimental method, support class (supported, partly), the number whose first assembly is author-defined and the number PISA predicts stable, and the median PISA interface area; the two interfaces without a PISA match; then the main endpoints recomputed after dropping unsupported interfaces (none were unsupported, so identical) and on supported interfaces only (72), including fraction correct per model, joint failure and its independent value per pair, agreeing joint failures, AUROCs, gains, and medoid against highest rank-transformed ipTM. The CSV has one row per interface: method, assembly provenance, PISA dissociation energy, interface area, solvation energy and p-value, chain mapping, and the support class.

## direct-contrasts.json

AUROC of agreement minus AUROC of ipTM, and AUROC of agreement minus AUROC of consensus, pooled and per model, each with an interval.

## per-model-gain.json

First block: per model, the gain over ipTM with interval, AUROC of agreement minus ipTM, the same-information baseline, AUROCs of ipTM on homomers and heteromers, and confident failures; the pooled analysis without Boltz-2 (244 predictions, 75 failures) with its gain over ipTM; the pooled gain with rank-transformed ipTM. Second block: how often a second model shares a failure on homomeric and heteromeric interfaces. Third block: per model, on the reruns, AUROCs of complex ipTM, chain-pair ipTM and agreement, and their differences.

## chain-pair-iptm-reruns.json and ligand-rerun-entries.csv

The JSON gives, for the ligand reruns (52 interfaces in 45 entries), the multi-chain part of them, and all reruns pooled (89 interfaces in 75 entries): number of predictions and failures, AUROC of complex ipTM, chain-pair ipTM, agreement and the combinations, the gain from adding agreement to chain-pair ipTM and to complex ipTM, chain-pair minus complex ipTM, and agreement minus chain-pair ipTM; then per model the rerun's fraction correct against the release's on the same interfaces and their difference. The CSV lists the 50 ligand-bearing entries with their protein size and ligand codes, and marks the five left out because a ligand is given only as a SMILES string.

## iptm-by-subset.log

AUROCs (raw ipTM, rank-transformed ipTM, consensus, agreement), the gain over ipTM and agreement minus ipTM, on all 122 interfaces and on subsets by number of protein chains in the run (two, or more) and by presence of ligands. The subset with two chains and no ligands holds 30 interfaces.

## rerun-check.csv

One row per model and rerun interface (37 interfaces in 30 entries): kind, DockQ of the release's top-1 and of our rerun's top-1, and each one's correctness.

## template-screen.csv

One row per chain of the main set: interface, chain length, homolog flag, best template identity in the template database, and for each model the C-alpha RMSD and coverage of its top-1 chain against the experimental chain.

## derived-counts.csv

Counts and ratios computed from the files above by counting and division only. Columns: quantity (plain description), value, the file it is computed from, and how. It holds the joint-failure ratios to the independent rate (main set, control, supported interfaces), failures and failure rates per model, shared failure shares, joint failures by kind, counts of interfaces by number of correct top-1s, fraction correct per fifth of each signal's pooled rank (as in Figure 1b), the rerun check counts, the template screen counts and chain lengths, the oracle and random model on supported interfaces, the number of FoldBench protein-protein interfaces released in 2024 or later, the failed top-1s that agree with neither other model's top-1 (87 of 113) and those that agree with another model's top-1 (26), the flagged top-1s that are wrong (87 of 96), the familiar control's shared failures whose two wrong top-1s agree (20 of 47), the counts of multiple-comparisons.csv, and, for the main set at seed 1, the pairs of two models' top-1s that are both correct and how many of them agree (222 of 233), with the same for pairs of one correct and one wrong top-1 (4 of 40).

## reference-dates.csv

Exact dates behind the training cutoffs, release windows and template restrictions that facts.md states only coarsely, with the source of each. Columns: item, date, meaning, source.

## run-contents-9c68.csv

Contents of the released prediction files of entry 9C68 for each model: chain, residue count, residue name, record type and molecule. Each model's files hold two protein chains of 185 residues and one RNA chain of six adenosines written as ordinary atom records.

## figure1b-bands.json

The numbers behind Figure 1b's bands, recomputed with the same code as the figure: for each signal (ipTM, consensus C, agreement A), the fraction correct per fifth of the signal's pooled rank over the 366 top-1s (est), and the lower and upper ends of the 95% percentile band from entry-level bootstrap resamples over the 104 entries, with 2,000 resamples (as drawn in Figure 1b; lo_2000, hi_2000) and with 10,000 resamples (lo_10000, hi_10000), same random seed; max_abs_diff is the largest change of a band end per signal, and the last field the largest over all three signals.

## flags-seeds.json

Two checks on the main set, recomputed by the code release. "flags": the rule that flags every top-1 agreeing with neither other model's top-1 (number of flags, failures caught, recall, precision), and for raw ipTM ("iptm"), rank-transformed ipTM ("r") and consensus ("C") the failures caught by the same number of lowest-signal top-1s, with the rule's recall minus the signal's recall and its interval. "seeds": per-seed top-1 labels rebuilt from the release's seeds 1 to 5 (gates: seed-1 labels equal the main table; failing seed pairs 369, 356, 378; failing same-seed model pairs 473); per model the failure rate by seed, joint failure of two seeds averaged over the 10 seed pairs, its independent product and ratio, and the share of a seed's failures repeated by another seed; per model pair at seed 1 the joint failure, product and ratio (and joint failure over seeds 1 to 5); pooled estimates with intervals (within_joint, between_joint_seed1, their difference, the ratios); and by interface kind.

## flags-seeds.log

The printout of the same script.

## per-seed.csv

The main analysis repeated with each of the release's seeds 1 to 5 in place of seed 1 (seed 1 reproduces the main results exactly). For seed s, each model's top-1 is the highest ranking score among seed s's five samples; agreement compares the seed-s top-1s of two models (equal seed numbers are paired by convention); consensus uses the other four samples of seed s. One row per seed: failures among the 366 top-1s; the gain over ipTM and the gain over consensus with intervals; the number of top-1s the rule that needs no labels flags, the failures it catches and their percentage; the failures caught by as many lowest-ipTM top-1s and their percentage; the difference in points with its interval.

## without-window.csv

The main analysis without the 5 main-set interfaces whose homologous complex was released only inside Boltz-2's training window (117 interfaces in 99 entries; the same 113 failures, since all 5 are correct for all three models): the gain over ipTM, and the rule that needs no labels (95 flags among 351 top-1s) against as many lowest-ipTM top-1s.

## gain-without-boltz2-newer.json

The gain from adding agreement to ipTM without Boltz-2 on the 434 newer interfaces (the seed-1 top-1s of Chai-1 and Protenix-v1, 868 predictions, 296 failures, 406 entries): the three AUROCs, the gain with its 95% bootstrap interval, the counts of draws at or below and at or above 0 and the two-sided p-value. A copy of `data/holm_2026-12-10/without_b2_newer.json`; the rule and the script are named in the README.

## multiple-comparisons.csv

The differences adjusted together by Holm's method, 107 rows, in the order of their p-values (106 until 10 December 2026; the row "Adding agreement to ipTM without Boltz-2" on the 434 newer interfaces was added then, and the thresholds are those of the adjustment over 107, under which no earlier verdict changes). Columns: plain description; the interfaces it is computed on; estimate and interval (rate differences in percentage points, the others as named in the unit column); unit; whether the difference is called detectable (its interval excludes 0); the two-sided bootstrap p-value from the same draws as the interval (rows within a factor of 2 of their threshold recomputed with 100,000 draws; one row with a 97.5% interval that includes 0 and no stored draws is entered at p 0.025); the number of draws; the Holm threshold at family-wise 0.05; whether it stays detectable after the adjustment. AUROCs, fractions, kappa and Spearman values on their own are estimates, not differences, and are outside the table.

## wrong-pairs-and-chain-copies.csv

Counts behind two checks of the same-wrong-answer rate. First, DockQ between every sample of one model and every sample of another model on the same interface (seeds 1 to 5, five samples each), each sample judged by its own correctness: the share of all between-model pairs of wrong samples that agree, pooled over every interface and model pair; and, over each seed's pairwise joint failures, the top-1 rate against the mean share among that seed's wrong sample pairs. Second, agreement when any chain copy may match: model m's predicted pair against every chain pair of model n's whole top-1 assembly that touches (and the reverse), so that two identical homomer assemblies cannot disagree only because their predicted interfaces use different chain copies. Also agreement averaged over all 5 x 5 sample pairs, with no confidence score picking the samples, as a signal for the seed-1 top-1s.

## newer-interfaces.csv

Results on the 434 newer interfaces, computed with the code of the main analysis. Columns: the interfaces a row is computed on (all 434 at seed 1 or seed 2; the homomeric, the heteromeric, the PISA-stable ones; those with similarity at least 0.5 or below 0.5; all 434 with five models), the quantity in plain words, its value, the ends of its 95% bootstrap interval over PDB entries where it has one, and the unit. Shares are fractions of 1; differences of rates are in percentage points; ratios divide the observed both-fail rate by the product of the two failure rates. Rows on the rule count the top-1s that agree with no other model's top-1, the failures among them, and the failures among as many top-1s with the lowest ipTM.

## scored-pair-iptm-112.csv

ipTM of the scored chain pair on the main set: the 112 interfaces that have it, the 89 from the first reruns, and the 23 from runs on other cards, each with counts, AUROCs and the two differences with intervals; the comparison of the 23 with the release's labels; and the 10 interfaces without it, by reason. Columns as in newer-interfaces.csv.

## forty-seeds-and-label-checks.csv

Analyses of the main set with the release's 40 seeds: the interfaces where all three models are wrong, or correct, in more than 90% of the seeds; how often a failure repeats in later seeds and samples; the label checks on those interfaces (PISA stability, the largest contact of the crystal, matches of wrong top-1s with other contacts of the crystal); alignment depth and similarity; and the 20 interfaces run with further models and newer weights. Columns as in newer-interfaces.csv; the unit column names the two intervals that are 97.5% intervals.

## label-support-joint-failure.csv

On the 72 supported interfaces, the both-fail rate minus the independent rate for each pair of models, in percentage points, with 95% intervals. Columns as in newer-interfaces.csv.

## agreement-thresholds.csv

How often two failing top-1s agree when agreement is set at DockQ 0.10, 0.23 or 0.49, on the 122 (seed 1 between models; seeds 1 to 5 within a model) and on the 434 newer interfaces (seeds 1 and 2). A top-1 fails at DockQ below 0.23 in every row; only the threshold for calling two top-1s agreeing moves. Two ways of counting: all pairs, and the same interfaces, where only interfaces with at least one pair of failing top-1s of two models and at least one pair of failing top-1s of one model from two seeds are used, each interface counts once (its share of agreeing pairs of each kind) and the difference is the mean of the per-interface differences. Columns: the interfaces and the threshold, the quantity in plain words, its value, the ends of its 95% bootstrap interval over PDB entries (10,000 draws), and the unit. Shares are fractions of 1.

## same-information-baseline-newer.csv

The same-information baseline on the 434 newer interfaces at seed 1: for a model's top-1, the mean of the other two models' ipTM on the same interface, each ranked within its model over the 434. Rows: its pooled AUROC, the AUROC of ipTM combined with it, and the two differences that put agreement beside it (agreement minus the baseline; ipTM with agreement minus ipTM with the baseline), each with a 95% bootstrap interval over the 406 PDB entries (10,000 draws) and the number of draws at or below 0. Columns as in newer-interfaces.csv.
