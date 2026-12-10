# Rule for one new difference: the gain without Boltz-2 on the 434 newer interfaces

Written 2026-12-10, before the value was computed or read (clock line below, from `date`).

**Why.** The cold review of 10 December (finding 2) notes that the Discussion answers "Boltz-2 drives the pooled gain" with the gain without Boltz-2 on the 122 only (+0.057). The user said "all yes" to adding the same line for the newer set. The argument needs it whatever its value, so it is printed whatever its value, beside the line of the 122.

**Statistic.** The line of the 122 (`s2_weakpoints.py`, block (b), stored as `w1.pooled_without_B2.delta1`), unchanged, on the newer table: the seed-1 top-1s of Chai-1 and Protenix-v1 on the 434 interfaces (868 predictions). Agreement of a top-1 is its mean agreement with the other two models' top-1s, Boltz-2 included, as everywhere in the paper. ipTM and agreement are ranked among the 868, the combination is the mean of the two ranks, and the gain is AUROC(ipTM with agreement) minus AUROC(ipTM).

**Uncertainty.** 95% percentile bootstrap over the 406 PDB entries, 10,000 draws, seed 20261023 (the seed of the 122's line). Two-sided p = min(1, 2 x min(share of draws at or below 0, share at or above 0)), from the same draws. If p is within a factor of 2 of its Holm threshold, the draws are repeated with 100,000.

**Gate, before anything is printed.** (i) The same code on the 122 gives the stored `pooled_without_B2` block of `per-model-gain.json` (1e-9). (ii) The newer table has 434 interfaces, 406 entries and 1,302 predictions, and its pooled gain over the three models equals the stored endpoint (1e-9).

**Family.** The line joins the 106 differences as number 107. Holm at family-wise 0.05 is counted again over the 107, by the method of `b6_holm106.py`. Every verdict of the 106 that changes is reported; none is chosen.

**Wording fixed now.** Interval above 0: "still gains X on the newer interfaces", with a dagger if it does not stay detectable after the adjustment. Interval includes 0: "gains X on the newer interfaces, which is not detectable".
clock after writing the rule: 2026-12-10 13:58:26 +0700
