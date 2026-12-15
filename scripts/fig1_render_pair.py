#!/usr/bin/env python3
"""One picture of the pair of cases of Fig. 1a: one interface, the experiment and the three
models' top predictions laid over it, all in one picture.

Runs headless on one core (open-source PyMOL; we used the wheel pymol-open-source-whl 3.2.0.3):

    python -I scripts/fig1_render_pair.py NAME REF.cif CH1 CH2 \
        BOLTZ.pdb P,Q CHAI.pdb P,Q PROTENIX.pdb P,Q OUTDIR [key=value ...]

The arguments up to OUTDIR are those of fig1_measure_cases.py, and the laying is the same: one
predicted chain is fitted to the experimental chain CH1 (CA atoms, least squares), in the one
of the two ways that puts the other predicted chain (the "partner") closer to the experimental
chain CH2.

What is drawn: the experimental chain CH1 (light grey), the experimental partner CH2 (dark
grey) and the three predicted partners in the models' colours. The predicted copies of the
fixed chain are not drawn (they lie on the light grey chain).

The view. The centre of CH1 is the origin, and in the picture the experimental partner
stands above the fixed chain (the line between their centres points up). The direction of
view is chosen from the measurement, by one rule for every case: of 4,000 directions spread
evenly over the sphere, take those in which the five centres (fixed chain, experimental
partner, three predicted partners) lie farthest from each other in the picture, counting only
pairs of centres that are more than 10 A apart in space (largest smallest distance; within 5%
of the best); among these, the direction that shows the chains broadest (smallest spread of
the CA atoms along the line of sight). roll=<degrees> gives a fixed frame
instead (the line of centres exactly in the picture's plane, turned about it by the roll).

The scale is fixed by ppa (pixels per angstrom), so that two cases rendered with the same ppa
are at the same scale; the canvas is the box of everything drawn plus a margin.

Options (key=value): roll=<degrees> (default: the free search above), ppa=<pixels per angstrom, default 10>,
margin=<angstrom, default 4>, rep=cartoon|tube|surface (how the two experimental chains are
drawn), prep=cartoon|tube (how the predicted partners are drawn; default: as rep),
tube=<radius of a tube in angstrom, default 0.6>, split=1 (also one picture for each model
alone, same view and canvas), dna=1 (draw the nucleic acid chains of the reference file as
pale backbone ribbons, without the bases), outline=0 (no black outlines),
stack=R1,R2,R3 (the predicted partners as tubes of these radii, Boltz-2, Chai-1, Protenix-v1,
each moved towards the viewer along the line of sight, the thinnest in front: in this
picture without perspective a move along the line of sight changes no position, only which
tube covers which, so that where the three partners coincide all three colours show as
stripes, thin on thick; the predicted partners then also lie in front of the grey chains),
ptube=R (the experimental partner as a tube of radius R; with a radius above those of stack it
shows as a dark edge on both sides of the stripes where the predictions lie on it; without it
the experimental partner of an agreed case cannot be seen under the predictions),
out=<file stem, default pair_NAME>.

Writes OUTDIR/<out>.png, OUTDIR/<out>_log.txt (the roll, where each centre lies in the picture
in angstrom and in pixels, the canvas).
"""
import os
import sys

import numpy as np
from pymol import cmd

name, ref, ch1, ch2 = sys.argv[1:5]
preds = [("boltz2", sys.argv[5], sys.argv[6], "0x0072B2"), ("chai1", sys.argv[7], sys.argv[8], "0xD55E00"), ("protenix", sys.argv[9], sys.argv[10], "0x009E73")]
outdir = sys.argv[11]
opt = dict(a.split("=", 1) for a in sys.argv[12:])
PPA = float(opt.get("ppa", 10))
MARGIN = float(opt.get("margin", 4))
REP = opt.get("rep", "cartoon")
PREP = opt.get("prep", REP)
TUBE = float(opt.get("tube", 0.6))
STEM = opt.get("out", "pair_" + name)
EXP_A, EXP_B, OTHER = "0xC8C8C8", "0x4D4D4D", "0xE3D3B0"
log = []


def say(*a):
    line = " ".join(str(x) for x in a)
    print(line)
    log.append(line)


def ca(sel):
    """CA atoms of a selection: {chain: {residue number: coord}}."""
    res = {}
    for a in cmd.get_model(f"({sel}) and name CA and polymer and alt ''+A").atom:
        res.setdefault(a.chain, {})[int(a.resi)] = np.array(a.coord)
    return res


def common(a, b):
    keys = sorted(set(a) & set(b))
    return np.array([a[k] for k in keys]), np.array([b[k] for k in keys])


def kabsch(x, y):
    xm, ym = x.mean(0), y.mean(0)
    u, _, vt = np.linalg.svd((x - xm).T @ (y - ym))
    d = np.sign(np.linalg.det(u @ vt))
    r = (u @ np.diag([1, 1, d]) @ vt).T
    return r, ym - r @ xm


def ttt(r, t):
    return [r[0, 0], r[0, 1], r[0, 2], t[0], r[1, 0], r[1, 1], r[1, 2], t[1], r[2, 0], r[2, 1], r[2, 2], t[2], 0, 0, 0, 1]


def centre(c):
    return np.array(list(c.values())).mean(0)


def rmsd(a, b):
    x, y = common(a, b)
    return float(np.sqrt(((x - y) ** 2).sum(1).mean()))


cmd.set("max_threads", 1)
cmd.set("cif_use_auth", 0)
cmd.load(ref, "exp")
cmd.remove("exp and not polymer")
cmd.remove("exp and not alt ''+A")
# chain labels such as A-2 are awkward in selections: give the two chains of the case, and the rest, plain segment names
cmd.alter("exp", "segi='O'")
cmd.alter(f"exp and chain '{ch1}'", "segi='F'")
cmd.alter(f"exp and chain '{ch2}'", "segi='P'")
E = ca("exp")
expA, expB = E[ch1], E[ch2]

for model, path, pq, _ in preds:
    p, q = pq.split(",")
    cmd.load(path, model)
    cmd.remove(f"{model} and not polymer")
    P = ca(model)
    best = None
    for on, other in ((p, q), (q, p)):
        x, y = common(P[on], expA)
        r, t = kabsch(x, y)
        moved = {k: r @ v + t for k, v in P[other].items()}
        d = rmsd(moved, expB)
        if best is None or d < best[0]:
            best = (d, r, t, on, other)
    d, r, t, on, other = best
    cmd.transform_selection(model, ttt(r, t), homogenous=1)
    cmd.remove(f"{model} and not chain {other}")
    say(f"{model}: chain {on} laid over the experimental chain {ch1}; chain {other} is the partner ({d:.1f} A from the experimental partner as it lies)")

# ---- the view
cA, cB = centre(expA), centre(expB)
names = [m for m, _, _, _ in preds]
part = {m: list(ca(m).values())[0] for m in names}
pts = [np.zeros(3), cB - cA] + [centre(part[m]) - cA for m in names]
labels = ["fixed", "experimental partner"] + names
pairs = [(i, j) for i in range(5) for j in range(i + 1, 5) if np.linalg.norm(pts[i] - pts[j]) > 10.0]
allca = np.array([v for c in (expA, expB, *[part[m] for m in names]) for v in c.values()]) - cA


def frame(z):
    """Right, up, towards the viewer, for a line of sight z: the experimental partner above the fixed chain."""
    z = z / np.linalg.norm(z)
    y = (cB - cA) - ((cB - cA) @ z) * z
    y /= np.linalg.norm(y)
    return np.cross(y, z), y, z


def seps(z):
    x, y, _ = frame(z)
    return {(i, j): float(np.hypot((pts[i] - pts[j]) @ x, (pts[i] - pts[j]) @ y)) for i, j in pairs}


if "roll" in opt:
    up = (cB - cA) / np.linalg.norm(cB - cA)
    e1 = np.cross(up, [1.0, 0.0, 0.0])
    if np.linalg.norm(e1) < 0.1:
        e1 = np.cross(up, [0.0, 1.0, 0.0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(up, e1)
    t = np.radians(float(opt["roll"]))
    x = np.cos(t) * e1 + np.sin(t) * e2
    z = np.cross(x, up)
    say("view: the old frame, roll %s" % opt["roll"])
else:
    n = 4000
    cand = []
    for i in range(n):
        th, ph = np.arccos(1 - 2 * (i + 0.5) / n), np.pi * (1 + 5 ** 0.5) * i
        d = np.array([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)])
        if abs(d @ (cB - cA)) / np.linalg.norm(cB - cA) > 0.95:
            continue
        cand.append((min(seps(d).values()), float((allca @ d).std()), d))
    best = max(c[0] for c in cand)
    good = [c for c in cand if c[0] >= 0.95 * best]
    z = min(good, key=lambda c: c[1])[2]
    say("view: free search; the centres lie farthest from each other with a smallest distance of %.1f A in the picture; %d of %d directions within 5%% of that; "
        "used the broadest of these (spread along the line of sight %.1f A; over all directions %.1f to %.1f A)"
        % (best, len(good), len(cand), min(c[1] for c in good), min(c[1] for c in cand), max(c[1] for c in cand)))
x, y, z = frame(z)
say("distances between the centres in the picture (in space), A: " + "; ".join(
    "%s - %s %.1f (%.1f)" % (labels[i], labels[j], v, np.linalg.norm(pts[i] - pts[j])) for (i, j), v in seps(z).items()))
R = np.array([x, y, z])
cmd.transform_selection("all", ttt(R, -R @ cA), homogenous=1)
E = ca("exp")
E0 = E
say("check, centre of the fixed chain after the move:", np.round(centre(E[ch1]), 2), "experimental partner:", np.round(centre(E[ch2]), 1))

# ---- drawing
cmd.hide("everything")
cmd.bg_color("white")
for k, v in (("ray_opaque_background", 1), ("cartoon_fancy_helices", 1), ("ray_trace_mode", 1), ("ray_trace_gain", 0.05),
             ("ray_shadows", 0), ("ambient", 0.45), ("specular", 0.15), ("antialias", 2), ("orthoscopic", 1),
             ("depth_cue", 0), ("field_of_view", 20)):
    cmd.set(k, v)
drawn = ["(exp and segi F)", "(exp and segi P)"] + names
if opt.get("dna") == "1":
    cmd.remove("exp and segi O and not polymer.nucleic")
    if cmd.count_atoms("exp and segi O"):
        drawn.append("(exp and segi O)")
    cmd.set("cartoon_ring_mode", 0)
    cmd.set("cartoon_ladder_mode", 0)
    cmd.set("cartoon_nucleic_acid_mode", 4)
    cmd.show("cartoon", "exp and segi O")
    cmd.color(OTHER, "exp and segi O")
if opt.get("outline") == "0":
    cmd.set("ray_trace_mode", 0)
cmd.set("cartoon_tube_radius", TUBE)
cmd.set("surface_quality", 0)
cmd.set("solvent_radius", 2.5)
for s, how in [(d, REP) for d in drawn[:2]] + [(m, PREP) for m in names]:
    if how == "surface":
        cmd.show("surface", s)
    else:
        if how == "tube":
            cmd.cartoon("tube", s)
        cmd.show("cartoon", s)
if "ptube" in opt:
    cmd.extract("exp_p", "exp and segi P")
    drawn[1] = "exp_p"
    cmd.cartoon("tube", "exp_p")
    cmd.set("cartoon_tube_radius", float(opt["ptube"]), "exp_p")
    cmd.show("cartoon", "exp_p")
if "stack" in opt:
    radii = [float(v) for v in opt["stack"].split(",")]
    zs = [a.coord[2] for a in cmd.get_model("polymer").atom]
    front = max(zs) - min(zs) + 10.0          # in front of everything else that is drawn
    for k, m in enumerate(names):
        cmd.cartoon("tube", m)
        cmd.set("cartoon_tube_radius", radii[k], m)
        step = front + 6.0 * sorted(radii, reverse=True).index(radii[k])
        cmd.translate([0.0, 0.0, step], m, camera=0)
        say("%s: tube of radius %.2f A, moved %.1f A towards the viewer" % (m, radii[k], step))
cmd.color(EXP_A, "exp and segi F")
cmd.color(EXP_B, "exp_p" if "ptube" in opt else "exp and segi P")
for model, _, _, colour in preds:
    cmd.color(colour, model)

# the canvas: the box of everything drawn, in the picture's plane, plus the margin
xyz = np.array([a.coord for a in cmd.get_model(" or ".join(drawn) + " and polymer").atom])
lo, hi = xyz.min(0) - MARGIN, xyz.max(0) + MARGIN
mid = (lo + hi) / 2
w_a, h_a = hi[0] - lo[0], hi[1] - lo[1]
W, H = int(round(w_a * PPA)), int(round(h_a * PPA))
dist = (h_a / 2) / np.tan(np.radians(10.0))
depth = float(max(abs(lo[2] - mid[2]), abs(hi[2] - mid[2]))) + 20
cmd.viewport(W, H)
cmd.set_view([1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, -dist, mid[0], mid[1], mid[2], dist - depth, dist + depth, 20.0])
say("canvas: %.1f A wide, %.1f A high, %d by %d pixels at %.1f pixels per A; its centre lies %.1f A right and %.1f A up of the fixed chain's centre"
    % (w_a, h_a, W, H, PPA, mid[0], mid[1]))


def px(c):
    return "%.1f A right, %.1f A up, %.1f A towards the viewer; pixel (%d, %d) from the top left" % (
        c[0], c[1], c[2], round((c[0] - lo[0]) * PPA), round((hi[1] - c[1]) * PPA))


say("fixed chain %s: centre %s" % (ch1, px(centre(E0[ch1]))))
say("experimental partner %s: centre %s" % (ch2, px(centre(E0[ch2]))))
for m in names:
    say("%s: partner's centre %s" % (m, px(centre(list(ca(m).values())[0]))))

cmd.png(os.path.join(outdir, STEM + ".png"), width=W, height=H, dpi=600, ray=1)
if opt.get("split") == "1":
    for m in names:
        for o in names:
            (cmd.enable if o == m else cmd.disable)(o)
        cmd.png(os.path.join(outdir, "%s_%s.png" % (STEM, m)), width=W, height=H, dpi=600, ray=1)
    for o in names:
        cmd.enable(o)
with open(os.path.join(outdir, STEM + "_log.txt"), "w") as fh:
    fh.write("\n".join(log) + "\n")
