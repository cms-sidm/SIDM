"""Shared by lj_vtx_eff_tests.py and lj_vtx_eff_figures.py: reading counts.csv.gz and the cut
that keeps each lifetime sample out of its exponential tail in generated Lxy."""
import numpy as np
import pandas as pd

SEL = "baseNoLj_noTrigger"
MIN_N = 20
OUTC = ["n_lj_other", "n_lj_no_vertex", "n_lj_pass", "n_lj_chi2_ge5"]
LXY_BINS = ["[0, 0.1)", "[0.1, 0.3)", "[0.3, 1)", "[1, 3)", "[3, 10)", "[10, 30)", "[30, 100)",
            "[100, 300)", "[300, 1000)"]


def load(path, final_state="pooled", lxy_tail=None):
    """Rows of SEL with both daughters within |eta| < 2.4, n_lj added; final_state "pooled" keeps
    both final states; lxy_tail as in keep_bulk."""
    t = pd.read_csv(path, dtype={"in_acc": str})
    t = t[(t.selection == SEL) & (t.in_acc == "1")].copy()
    if final_state != "pooled":
        t = t[t.final_state == final_state]
    t["n_lj"] = t[OUTC].sum(axis=1)
    return keep_bulk(t, lxy_tail)


def keep_bulk(t, q):
    """Drop, per sample, the generated-Lxy bins beyond the bin in which the sample's cumulative
    share of dark photons (in this selection and acceptance) first reaches q. None keeps all."""
    if q is None:
        return t
    keep = []
    for _, s in t.groupby("sample"):
        per = s.groupby("lxy_bin").n_genA.sum().reindex(LXY_BINS, fill_value=0)
        cum = (per.cumsum() / max(per.sum(), 1)).to_numpy()
        last = int(np.argmax(cum >= q))
        keep.append(s[s.lxy_bin.isin(LXY_BINS[:last + 1])])
    return pd.concat(keep)
