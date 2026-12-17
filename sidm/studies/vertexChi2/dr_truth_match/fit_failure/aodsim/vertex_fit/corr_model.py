"""Correlation model for DSA track covariances: the stored NanoAOD errors give the diagonal; the 5x5 correlation
matrix is taken from AOD DSA tracks (4Mu M=500 m_Zd=1.2 ctau=19 mm, the only 2018 v10 sample with AODSIM) that look alike.
Methods: 'diag' (identity), 'tmean' (mean matrix per |eta| bin and sign(eta)*charge), 'knnK' (mean of the K nearest
library tracks with the same sign(eta)*charge in standardised features). Means of correlation matrices are valid
correlation matrices, so every model covariance is positive definite."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

BS_ZERR = 0.013973
ETA_BINS = [0, 0.9, 1.2, 1.6, 2.0, 2.5, 10]
COV_COLS = ["c00", "c01", "c02", "c03", "c04", "c11", "c12", "c13", "c14", "c22", "c23", "c24", "c33", "c34", "c44"]

def corr_from_cov_cols(df):
    M = np.zeros((len(df), 5, 5)); k = 0
    for a in range(5):
        for b in range(a, 5):
            M[:, a, b] = M[:, b, a] = df[COV_COLS[k]].values; k += 1
    s = np.sqrt(np.einsum("nii->ni", M))
    return M / s[:, :, None] / s[:, None, :]

def features(pt, eta, ptErr, etaErr, phiErr, dxyErr, dzErr, vx, vy, vz, nst, ndt, ncsc):
    return np.column_stack([np.abs(eta), np.log(pt), np.log(etaErr), np.log(phiErr), np.log(dxyErr), np.log(dzErr),
                            np.log(ptErr / pt), np.hypot(vx, vy), np.abs(vz), nst, ndt, ncsc]).astype(float)

def lib_from_aod(T):
    R = corr_from_cov_cols(T)
    X = features(T.pt.values, T.eta.values, T.ptErr.values, T.etaErr.values, T.phiErr.values, T.dxyErr.values,
                 T.dzErr.values, T.vx.values, T.vy.values, T.vz.values, T.nStations.values, T.nDT.values, T.nCSC.values)
    s = (np.sign(T.eta.values) * T.charge.values).astype(int)
    ok = np.all(np.isfinite(X), axis=1) & np.all(np.isfinite(R.reshape(len(R), -1)), axis=1)
    return dict(R=R[ok], X=X[ok], s=s[ok], aeta=np.abs(T.eta.values)[ok])

def predict(method, lib, X, s):
    n = len(X)
    if method == "diag":
        return np.repeat(np.eye(5)[None], n, axis=0)
    out = np.zeros((n, 5, 5))
    if method == "tmean":
        lb = np.digitize(lib["aeta"], ETA_BINS) ; tb = np.digitize(X[:, 0], ETA_BINS)
        for b in np.unique(tb):
            for sg in (-1, 1):
                m = (lb == b) & (lib["s"] == sg); t = (tb == b) & (s == sg)
                if t.any():
                    out[t] = lib["R"][m].mean(axis=0) if m.any() else np.eye(5)
        return out
    if method.startswith("knn"):
        K = int(method[3:])
        mu, sd = lib["X"].mean(axis=0), lib["X"].std(axis=0)
        sd[sd == 0] = 1
        for sg in (-1, 1):
            m = lib["s"] == sg; t = s == sg
            if not t.any():
                continue
            tree = cKDTree((lib["X"][m] - mu) / sd)
            Xt = (X[t] - mu) / sd
            Xt = np.where(np.isfinite(Xt), Xt, 0)
            _, idx = tree.query(Xt, k=K)
            idx = idx.reshape(len(Xt), -1)
            out[t] = lib["R"][m][idx].mean(axis=1)
        return out
    raise ValueError(method)

def track_cov(pt, eta, q, ptErr, etaErr, phiErr, dxyErr, dzErr, R):
    """5x5 covariance in (qoverp, lambda, phi, dxy, dsz): diagonal from the stored errors (inverting
    reco::TrackBase::ptError/etaError/dzError with the model's qoverp-lambda correlation), correlations R."""
    p = pt * np.cosh(eta); pz = pt * np.sinh(eta); cosl = 1.0 / np.cosh(eta)
    sl = etaErr * cosl
    sdsz = dzErr * cosl
    a = pt * pt * p * p; b = pt * p * pz / q; c = pz * pz
    rho = R[0, 1]
    disc = (b * rho * sl) ** 2 - a * (c * sl * sl - ptErr ** 2)
    sq = (-b * rho * sl + np.sqrt(max(disc, 0.0))) / a
    if not np.isfinite(sq) or sq <= 0:
        sq = ptErr / (pt * p)
    s = np.array([sq, sl, phiErr, dxyErr, sdsz])
    return R * np.outer(s, s)

def fmt_track(q, pt, eta, phi, vx, vy, vz, chi2, ndof, C):
    parts = [f"{v:.17g}" for v in (q, pt, eta, phi, vx, vy, vz, chi2, ndof)]
    parts += [f"{C[a, b]:.17g}" for a in range(5) for b in range(a, 5)]
    return parts
