"""Helpers for harness interventions (route B: NanoAOD records, knn10 borrowed correlations).
Track line layout (24 numbers): q pt eta phi vx vy vz chi2 ndof c00 c01 c02 c03 c04 c11 c12 c13 c14 c22 c23 c24 c33 c34 c44
covariance in (qoverp, lambda, phi, dxy, dsz) as reco::Track."""
import glob
import numpy as np
import pandas as pd

# PAIR_FIT_DIR: the directory of the pair records (rec2mu2e/ with the input lines m16_in_0*, m16_all_dd.parquet,
# followup/t12_pairs.parquet); HARNESS_DIR: where out/ (inputs in_<name>.txt, refits out/h/) is written.
import os
OV = os.environ["PAIR_FIT_DIR"].rstrip("/") + "/"
ME = os.environ["HARNESS_DIR"].rstrip("/") + "/"
IDX = [(a, b) for a in range(5) for b in range(a, 5)]


def read_inputs(variant="knn10", files=None):
    files = files or sorted(glob.glob(OV + "rec2mu2e/m16_in_0*"))
    tags, A, B = [], [], []
    for fn in files:
        with open(fn) as f:
            for line in f:
                p = line.split()
                if len(p) < 50 or p[1] != variant:
                    continue
                tags.append(int(p[0]))
                A.append([float(v) for v in p[2:26]])
                B.append([float(v) for v in p[26:50]])
    return np.array(tags), np.array(A), np.array(B)


def cov(t):
    C = np.zeros((len(t), 5, 5))
    for k, (a, b) in enumerate(IDX):
        C[:, a, b] = C[:, b, a] = t[:, 9 + k]
    return C


def set_cov(t, C):
    t = t.copy()
    for k, (a, b) in enumerate(IDX):
        t[:, 9 + k] = C[:, a, b]
    return t


def write_lines(path, tags, A, B, variant):
    with open(path, "w") as f:
        for n in range(len(tags)):
            parts = [str(int(tags[n])), variant] + [f"{v:.17g}" for v in A[n]] + [f"{v:.17g}" for v in B[n]]
            f.write(" ".join(parts) + "\n")


def read_out(path):
    h = pd.read_csv(path, sep="\t")
    h["rowid"] = h.tag.astype(int)
    return h


def t12():
    return pd.read_parquet(OV + "followup/t12_pairs.parquet")


def wdiff(df, key, a, b, cells, minn=5, y="no_vtx"):
    """recheck_dsa.std: weighted (b - a) difference of mean y inside cells (weights na nb/(na+nb))."""
    out = []
    for k, g in df.groupby(cells, observed=True):
        ga = g[g[key] == a]; gb = g[g[key] == b]
        if len(ga) >= minn and len(gb) >= minn:
            fa, fb = ga[y].mean(), gb[y].mean()
            w = len(ga) * len(gb) / (len(ga) + len(gb))
            v = fa * (1 - fa) / len(ga) + fb * (1 - fb) / len(gb)
            out.append((w, fb - fa, v, len(ga), len(gb)))
    o = np.array(out)
    if len(o) == 0:
        return dict(cells=0, kept=0.0, diff=np.nan, err=np.nan)
    W = o[:, 0].sum(); d = (o[:, 0] * o[:, 1]).sum() / W; e = np.sqrt((o[:, 0] ** 2 * o[:, 2]).sum()) / W
    na = df[key].eq(a).sum(); nb = df[key].eq(b).sum()
    return dict(cells=len(o), kept=round((o[:, 3].sum() + o[:, 4].sum()) / (na + nb), 3), n_a=int(o[:, 3].sum()),
                n_b=int(o[:, 4].sum()), diff=round(d, 4), err=round(e, 4))
