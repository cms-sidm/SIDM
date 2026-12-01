"""Polar-angle intervention: move a pair to another polar angle while keeping everything it has in transverse units.
Both tracks get cot(theta) -> cot(theta) + Dc (the same Dc), so pT, phi, the reference point, every transverse quantity
and the z separation per unit transverse arc (Delta cot theta) are unchanged; vz is unchanged (shear about the
reference point).  The covariance is held fixed in (q/pT, tan(lambda), phi, dxy, dz) and re-expressed in the track
basis (qoverp, lambda, phi, dxy, dsz) at the new lambda.  Dc moves the pair's summed-momentum sin(theta) to a target:
  <prefix>_b2e : barrel pairs to the endcap median sin(theta); other pairs unchanged
  <prefix>_e2b : endcap pairs to the barrel median sin(theta); other pairs unchanged
What changes in transverse units: the isotropic 100 cm prior at the start point (a transverse excursion u is a 3D one
u / sin(theta)), the field map along the track, the z of the vertex.
usage: python mk_rotate.py B|A   (B: route B knn10 inputs; A: route A AOD inputs)"""
import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, hlib as H

route = sys.argv[1]
if route == "B":
    d = np.load(H.ME + "out/knn10_P.npz"); tags, A, B = d["tags"], d["A"], d["B"]
    reg = H.t12().set_index("rowid").region.reindex(tags).values
    pre = "rot"
else:
    tags, A, B = H.read_inputs("aod_base", [H.ME + "out/in_aod_base.txt"])
    Q = pd.read_parquet(H.ME + "out/aod_Q.parquet").set_index("tag")
    reg = Q.region.reindex(tags).values
    pre = "aod_rot"


def cotsum(A, B):
    px = A[:, 1] * np.cos(A[:, 3]) + B[:, 1] * np.cos(B[:, 3])
    py = A[:, 1] * np.sin(A[:, 3]) + B[:, 1] * np.sin(B[:, 3])
    pz = A[:, 1] * np.sinh(A[:, 2]) + B[:, 1] * np.sinh(B[:, 2])
    return pz / np.hypot(px, py)


c = cotsum(A, B)
sth = 1 / np.sqrt(1 + c * c)
sb, se = np.median(sth[reg == "barrel"]), np.median(sth[reg == "endcap"])
print("median sin(theta) of the pair: barrel %.4f endcap %.4f" % (sb, se))


def jac(k, t, dz):
    """d(qoverp, lambda, phi, dxy, dsz) / d(k = q/pT, t = tan lambda, phi, dxy, dz)."""
    n = len(k); J = np.zeros((n, 5, 5))
    cl = 1 / np.sqrt(1 + t * t); sl = t * cl
    J[:, 0, 0] = cl; J[:, 0, 1] = -k * sl * cl * cl
    J[:, 1, 1] = cl * cl
    J[:, 2, 2] = 1; J[:, 3, 3] = 1
    J[:, 4, 4] = cl; J[:, 4, 1] = -dz * sl * cl * cl
    return J


def move(T, Dc):
    T = T.copy()
    q, pt, eta, vz = T[:, 0], T[:, 1], T[:, 2], T[:, 6]
    t0 = np.sinh(eta); t1 = t0 + Dc
    k = q / pt
    C = H.cov(T)
    J0 = jac(k, t0, vz); J1 = jac(k, t1, vz)
    J0i = np.linalg.inv(J0)
    Cy = J0i @ C @ np.transpose(J0i, (0, 2, 1))
    C1 = J1 @ Cy @ np.transpose(J1, (0, 2, 1))
    T[:, 2] = np.arcsinh(t1)
    return H.set_cov(T, C1)


for nm, sel, target in ((f"{pre}_b2e", reg == "barrel", se), (f"{pre}_e2b", reg == "endcap", sb)):
    ct = np.sign(c) * np.sqrt(1 / target ** 2 - 1)
    Dc = np.where(sel, ct - c, 0.0)
    A1, B1 = move(A, Dc), move(B, Dc)
    s1 = 1 / np.sqrt(1 + cotsum(A1, B1) ** 2)
    print(nm, "pairs moved", int(sel.sum()), "new median sin(theta) of the moved pairs %.4f" % np.median(s1[sel]),
          "|Dc| median %.3f" % np.median(np.abs(Dc[sel])))
    H.write_lines(H.ME + f"out/in_{nm}.txt", tags, A1, B1, nm)
