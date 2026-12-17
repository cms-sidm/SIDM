"""Intervention test on the AOD pairs (exact covariance): move track 2's reference point in the transverse plane
along the line of the two circle centres so that the circles cross (target margin -0.5 cm) or do not cross
(+0.5 cm); control: the same displacement perpendicular to that line. Momenta and covariances unchanged.
usage: python intervene.py IN_TXT OUT_TXT"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
# lj_distance.py of dr_truth_match/
sys.path.insert(1, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
import lj_distance as L

inp, outp = sys.argv[1:3]
out = []
n = 0
for line in open(inp):
    p = line.split()
    if p[1] != "fullcsv":
        continue
    v = [float(x) for x in p[2:]]
    t1, t2 = v[:24], v[24:]
    st = lambda t: dict(x=np.array([t[4]]), y=np.array([t[5]]), z=np.array([t[6]]), px=np.array([t[1] * np.cos(t[3])]),
                        py=np.array([t[1] * np.sin(t[3])]), pz=np.array([t[1] * np.sinh(t[2])]), q=np.array([t[0]]))
    A, B = st(t1), st(t2)
    bz = L.bz_parabolic(A["x"], A["y"], A["z"]) * L.C_GEV
    xa, ya, ra = L._circle(A, bz); xb, yb, rb = L._circle(B, bz)
    d = float(np.hypot(xb - xa, yb - ya)); ra, rb = float(ra), float(rb)
    ux, uy = float((xb - xa) / d), float((yb - ya) / d)
    outer = d > max(ra, rb)
    margin = d - (ra + rb) if outer else abs(rb - ra) - d
    target = -0.5 if margin > 0 else 0.5
    dd = (target - margin) if outer else -(target - margin)   # change of d needed
    for name, (sx, sy) in (("move", (dd * ux, dd * uy)), ("ctrl", (-dd * uy, dd * ux))):
        t2n = list(t2); t2n[4] += sx; t2n[5] += sy
        lab = ("tocross_" if margin > 0 else "touncross_") + name
        out.append(" ".join([p[0], lab] + [f"{x:.17g}" for x in t1 + t2n]))
    out.append(" ".join([p[0], ("nocross_orig" if margin > 0 else "cross_orig")] + [f"{x:.17g}" for x in t1 + t2]))
    n += 1
open(outp, "w").write("\n".join(out) + "\n")
print("pairs", n, "lines", len(out))
