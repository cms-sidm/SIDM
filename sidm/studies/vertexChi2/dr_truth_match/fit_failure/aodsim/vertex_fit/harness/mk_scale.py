"""Covariance-scaling interventions on the route-B harness input (knn10, P <= 15 cm, both tracks of every pair).
name = <which><factor>: which in z (lambda, dsz), t (phi, dxy), q (qoverp), a (all five: equivalent to the 100 cm prior at the start point scaled by 1/factor); every error of that group times factor,
correlations unchanged. usage: python mk_scale.py name [name ...]"""
import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, hlib as H
G = {"z": [1, 4], "t": [2, 3], "q": [0], "a": [0, 1, 2, 3, 4]}
d = np.load(H.ME + "out/knn10_P.npz")
for name in sys.argv[1:]:
    w, f = name[0], float(name[1:].replace("p", "."))
    s = np.ones(5); s[G[w]] = f
    S = np.diag(s)
    out = []
    for T in (d["A"], d["B"]):
        C = H.cov(T)
        out.append(H.set_cov(T, S @ C @ S))
    H.write_lines(H.ME + f"out/in_{name}.txt", d["tags"], out[0], out[1], name)
    print("wrote", name)
