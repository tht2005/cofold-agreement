#!/usr/bin/env python3
"""Where do the three predicted partners of one main-set interface sit, against each other and
against the experimental partner? Any two chains of the reference file, any two chains of each
prediction; among the quantities are the partner's width, how much two partners overlap and
the fit of each chain.

Needs numpy and gemmi or PyMOL as the script imports them; one core, a few seconds:

    python -I scripts/fig1_measure_cases.py NAME REF.cif CH1 CH2 \
        BOLTZ.pdb P,Q CHAI.pdb P,Q PROTENIX.pdb P,Q OUT.txt

REF.cif is FoldBench's reference file of the entry's first assembly; CH1 and CH2 are the two
chains of the interface by label id, as in the interface's name (a symmetry copy is already in
that file under a label such as A-2: nothing is built here). P,Q are the two chains of the
predicted pair (columns pair_1, pair_2 of data/prep/predictions.csv). Residues are
matched by number (label_seq_id of the reference, the residue number of the prediction); the
share of matched residues with the same name is printed as a check.

Each prediction is laid over the experiment on one chain: the CA atoms of one predicted chain
are fitted to those of the experimental chain CH1 (least squares, all matched residues). For a
pair of identical chains there are two ways to do so; the one that puts the other predicted
chain closer to the experimental chain CH2 is kept ("as drawn"). The
other predicted chain is the "partner". Printed:

  - the experiment: distance between the two chains' centres; the partner's width, taken as
    twice its radius of gyration (CA atoms); CA pairs of the two chains within 8 A;
  - each model: the fit of each predicted chain alone to its experimental chain (CA RMSD); where
    the partner's centre lies (distance to the centre of CH1 and to the centre of the
    experimental partner, and the angle between the two seen from CH1); the RMSD to the
    experimental partner as it lies; the rotation that would turn it into the experimental
    partner; the share of its CA atoms that have a CA atom of the experimental partner within
    4 A (the overlap); CA pairs within 8 A between the two predicted chains;
  - each pair of models: distance between the two partners' centres, the angle seen from CH1,
    the RMSD as they lie, the rotation between them, and the overlap (mean of the two
    directions). Also with the second model laid the other way round; the reading most
    favourable to "they coincide" is the smaller of the two.
  - one summary line: the smallest of the three distances between partners, over the width.
"""
import sys

import numpy as np
from pymol import cmd

name, ref, ch1, ch2 = sys.argv[1:5]
preds = [("Boltz-2", sys.argv[5], sys.argv[6]), ("Chai-1", sys.argv[7], sys.argv[8]), ("Protenix-v1", sys.argv[9], sys.argv[10])]
out = sys.argv[11]
lines = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    lines.append(s)


def chains(obj):
    """CA atoms of the polymer chains of an object: chain -> {residue number: (coord, residue name)}."""
    res = {}
    for a in cmd.get_model(f"{obj} and name CA and polymer and alt ''+A").atom:
        res.setdefault(a.chain, {})[int(a.resi)] = (np.array(a.coord), a.resn)
    return res


def xyz(c):
    return np.array([v[0] for _, v in sorted(c.items())])


def common(a, b):
    keys = sorted(set(a) & set(b))
    return np.array([a[k][0] for k in keys]), np.array([b[k][0] for k in keys]), keys


def kabsch(x, y):
    """Rotation r and shift t that bring x onto y (least squares): x @ r.T + t."""
    xm, ym = x.mean(0), y.mean(0)
    u, _, vt = np.linalg.svd((x - xm).T @ (y - ym))
    d = np.sign(np.linalg.det(u @ vt))
    r = (u @ np.diag([1, 1, d]) @ vt).T
    return r, ym - r @ xm


def moved(c, r, t):
    return {k: (r @ v[0] + t, v[1]) for k, v in c.items()}


def rmsd(a, b):
    x, y, _ = common(a, b)
    return float(np.sqrt(((x - y) ** 2).sum(1).mean()))


def fit_rmsd(a, b):
    x, y, _ = common(a, b)
    r, t = kabsch(x, y)
    return float(np.sqrt((((x @ r.T + t) - y) ** 2).sum(1).mean()))


def rotation_angle(a, b):
    x, y, _ = common(a, b)
    r, _ = kabsch(x, y)
    return float(np.degrees(np.arccos(np.clip((np.trace(r) - 1) / 2, -1, 1))))


def centre(c):
    return xyz(c).mean(0)


def angle(u, v):
    return float(np.degrees(np.arccos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v), -1, 1))))


def near(a, b, cut):
    """Distances between all CA of a and all CA of b; (share of a within cut of b, pairs within cut)."""
    d = np.linalg.norm(xyz(a)[:, None, :] - xyz(b)[None, :, :], axis=2)
    return float((d.min(1) <= cut).mean()), int((d <= cut).sum())


def overlap(a, b):
    return (near(a, b, 4.0)[0] + near(b, a, 4.0)[0]) / 2


cmd.set("cif_use_auth", 0)
cmd.load(ref, "exp")
E = chains("exp")
assert ch1 in E and ch2 in E, (sorted(E), ch1, ch2)
expA, expB = E[ch1], E[ch2]
cA, cB = centre(expA), centre(expB)
width = 2 * float(np.sqrt(((xyz(expB) - cB) ** 2).sum(1).mean()))
say("case %s: experimental chains %s (fixed) and %s (partner); CA atoms %d and %d; polymer chains of the reference file with CA atoms: %s"
    % (name, ch1, ch2, len(expA), len(expB), " ".join(sorted(E))))
say("experiment: centre of %s to centre of %s: %.1f A; width of the partner (twice its radius of gyration): %.1f A; CA pairs of the two chains within 8 A: %d"
    % (ch1, ch2, np.linalg.norm(cB - cA), width, near(expA, expB, 8.0)[1]))

partner, fixed = {}, {}   # (model, which predicted chain is laid on CH1) -> the other chain / the laid chain, moved
kept = {}
for model, path, pq in preds:
    obj = "m_" + model.replace("-", "")
    cmd.load(path, obj)
    P = chains(obj)
    p, q = pq.split(",")
    assert p in P and q in P, (model, sorted(P), pq)
    x, y, keys = common(P[p], expA)
    same = np.mean([P[p][k][1] == expA[k][1] for k in keys])
    say("%s: predicted chains %s and %s of %d polymer chains with CA atoms; %d residues matched by number to the experimental chain, %.0f%% with the same residue name; "
        "fit of each chain alone: %s on %s %.1f A, %s on %s %.1f A; the other way round %.1f A and %.1f A; CA pairs within 8 A between the two predicted chains: %d"
        % (model, p, q, len(P), len(keys), 100 * same, p, ch1, fit_rmsd(P[p], expA), q, ch2, fit_rmsd(P[q], expB),
           fit_rmsd(P[q], expA), fit_rmsd(P[p], expB), near(P[p], P[q], 8.0)[1]))
    for on, other in ((p, q), (q, p)):
        x, y, _ = common(P[on], expA)
        r, t = kabsch(x, y)
        partner[(model, on)] = moved(P[other], r, t)
        fixed[(model, on)] = moved(P[on], r, t)
    rr = {on: rmsd(partner[(model, on)], expB) for on in (p, q)}
    kept[model] = min(rr, key=rr.get)
    pp = partner[(model, kept[model])]
    c = centre(pp)
    say("%s (chain %s laid over the experiment): partner's centre %.1f A from the centre of chain %s, %.1f A from the experimental partner's centre "
        "(%.2f of the width); angle between the two partners seen from chain %s %.0f degrees; RMSD to the experimental partner as it lies %.1f A; "
        "turned by %.0f degrees against it; overlap with the experimental partner %.2f; overlap with the fixed experimental chain %.2f"
        % (model, kept[model], np.linalg.norm(c - cA), ch1, np.linalg.norm(c - cB), np.linalg.norm(c - cB) / width, ch1,
           angle(c - cA, cB - cA), rr[kept[model]], rotation_angle(pp, expB), overlap(pp, expB), overlap(pp, expA)))

names = [m for m, _, _ in preds]
drawn, best = [], []
for i in range(3):
    for j in range(i + 1, 3):
        a, b = names[i], names[j]
        pa = partner[(a, kept[a])]
        pq = preds[j][2].split(",")
        flip = pq[1] if kept[b] == pq[0] else pq[0]
        got = []
        for label, on in (("as drawn", kept[b]), ("second model laid the other way round", flip)):
            pb = partner[(b, on)]
            ca_, cb_ = centre(pa), centre(pb)
            d = float(np.linalg.norm(ca_ - cb_))
            got.append((d, rmsd(pa, pb), rotation_angle(pa, pb), overlap(pa, pb)))
            say("%s and %s (%s): centres %.1f A apart (%.2f of the width); angle seen from chain %s %.0f degrees; RMSD as they lie %.1f A; "
                "one is the other turned by %.0f degrees; overlap %.2f"
                % (a, b, label, d, d / width, ch1, angle(ca_ - cA, cb_ - cA), got[-1][1], got[-1][2], got[-1][3]))
        drawn.append(got[0])
        best.append(min(got, key=lambda g: g[1]))
say("summary %s, as drawn: smallest distance between two partners %.1f A = %.2f of the width (%.1f A); smallest turn between two %.0f degrees; largest overlap between two %.2f; smallest RMSD between two as they lie %.1f A"
    % (name, min(g[0] for g in drawn), min(g[0] for g in drawn) / width, width, min(g[2] for g in drawn), max(g[3] for g in drawn), min(g[1] for g in drawn)))
say("summary %s, the reading most favourable to 'they coincide' (each pair laid the way that gives the smaller RMSD): smallest distance %.1f A = %.2f of the width; smallest turn %.0f degrees; largest overlap %.2f; smallest RMSD %.1f A"
    % (name, min(g[0] for g in best), min(g[0] for g in best) / width, min(g[2] for g in best), max(g[3] for g in best), min(g[1] for g in best)))

with open(out, "w") as fh:
    fh.write("\n".join(lines) + "\n")
