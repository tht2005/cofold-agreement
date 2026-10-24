"""Amendment A13(g) of the analysis protocol: direct contrasts AUROC(A) - AUROC(ipTM) and AUROC(A) - AUROC(C),
pooled over model-interface pairs and per model, with paired entry-bootstrap CIs (95% percentile, 10,000 draws,
seed 20261023). First reproduces E2's pooled AUROCs.

Usage: python -I s2_direct_contrasts.py <per_target_primary.csv> <out.json>
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # our own scripts dir; -I leaves it out
from s2_extra_checks import MODELS, auroc, ci, load, pooled  # noqa: E402

SEED = 20261023


def main():
    T = load(sys.argv[1])
    P, groups, y, S = pooled(T)
    for s, v in (("A", 0.9514), ("iptm", 0.8603), ("C", 0.8659)):
        assert abs(auroc(y, S[s]) - v) < 5e-4, (s, auroc(y, S[s]))
    res = {}
    for other in ("iptm", "C"):
        res[f"pooled_A_minus_{other}"] = ci(lambda ix, o=other: auroc(y[ix], S["A"][ix]) - auroc(y[ix], S[o][ix]),
                                           groups, np.random.default_rng(SEED))
    for m in MODELS:
        sel = np.array([mm == m for _, mm in P])
        g = {e: ix[sel[ix]] for e, ix in groups.items() if sel[ix].any()}
        for other in ("iptm", "C"):
            res[f"{m}_A_minus_{other}"] = ci(lambda ix, o=other: auroc(y[ix], S["A"][ix]) - auroc(y[ix], S[o][ix]),
                                            g, np.random.default_rng(SEED))
    json.dump(res, open(sys.argv[2], "w"), indent=1)
    for k, v in res.items():
        print(f"{k}: {v['est']:+.3f} [{v['lo']:+.3f}, {v['hi']:+.3f}]")


if __name__ == "__main__":
    main()
