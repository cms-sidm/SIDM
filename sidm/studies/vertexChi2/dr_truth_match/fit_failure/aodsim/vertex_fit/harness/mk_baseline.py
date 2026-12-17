import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, hlib as H
t = H.t12()
tags, A, B = H.read_inputs("knn10")
keep = np.isin(tags, t.rowid.values)
print("knn10 lines", len(tags), "in P(<=15cm)", keep.sum(), "unique", len(np.unique(tags[keep])))
np.savez(H.ME + "out/knn10_P.npz", tags=tags[keep], A=A[keep], B=B[keep])
H.write_lines(H.ME + "out/base_in.txt", tags[keep], A[keep], B[keep], "knn10")
