"""X2 statistics (log 2026-12-05, X2 rule): chain-pair ipTM (+) agreement on the 89 rerun interfaces, the new
stage A interfaces, and both pooled, with the release's s2l_stats.rows/analyse/rerun_vs_release unchanged.
Usage: python3 -I x2_stats.py <release_dir> <x2_dir>
"""
import json, os, sys
rel, X = sys.argv[1:3]
sys.path.insert(0, os.path.join(rel, "scripts"))
import s2l_stats as S  # noqa: E402
D = os.path.join(rel, "data")
G, F = f"{D}/a13_checks_2026-10-23", f"{D}/eplus/final_2026-10-22"
L = S.rows(f"{G}/ligand/endpoints_ligand/per_target_ligand.csv", f"{G}/ligand/pair_iptm_ligand.csv",
           f"{G}/ligand/prep_ligand/predictions.csv", "ligand")
B = S.rows(f"{F}/endpoints_bridge/per_target_eplus_bridge.csv", f"{G}/pair_iptm_bridge.csv",
           f"{F}/prep_bridge/predictions.csv", "bridge")
N = S.rows(f"{X}/stageA/endpoints/per_target_stageA.csv", f"{X}/stageA/pair_iptm_stageA.csv",
           f"{X}/stageA/prep/predictions.csv", "stageA")
ifs = [{r["iface"] for r in R} for R in (L, B, N)]
assert not (ifs[0] & ifs[1]) and not (ifs[0] & ifs[2]) and not (ifs[1] & ifs[2])
res = {"the_89": S.analyse(L + B), "new_stageA": S.analyse(N), "all_with_pair_iptm": S.analyse(L + B + N),
       "rerun_vs_release_new": S.rerun_vs_release(f"{X}/stageA/endpoints/per_target_stageA.csv",
                                                   f"{D}/endpoints/per_target_primary.csv")}
json.dump(res, open(f"{X}/x2_stats.json", "w"), indent=1)
f = lambda d: f"{d['est']:+.3f} [{d['lo']:+.3f}, {d['hi']:+.3f}]"  # noqa: E731
for k in ("the_89", "new_stageA", "all_with_pair_iptm"):
    d = res[k]
    print(f"{k}: {d['n_interfaces']} interfaces, {d['n_entries']} entries, {d['n_predictions']} top-1s, {d['n_failures']} failures")
    for s in ("iptm", "pair", "A", "pair+A"):
        print(f"   AUROC {s:7s} {f(d[f'auroc_{s}'])}")
    for s in ("delta1_pair", "delta1", "pair_minus_iptm", "A_minus_pair"):
        print(f"   {s:16s} {f(d[s])}")
for m, d in res["rerun_vs_release_new"].items():
    print(f"release check {m}: ours {d['rerun']:.3f}, release {d['release']:.3f}, diff {f(d['diff'])} "
          f"(ours only {d['n_rerun_only']}, release only {d['n_release_only']})")
