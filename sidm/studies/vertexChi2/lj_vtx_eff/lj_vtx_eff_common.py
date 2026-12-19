"""Shared by lj_vtx_eff_tests.py and lj_vtx_eff_figures.py: reading counts.csv.gz, the cut
that keeps each lifetime sample out of its exponential tail in generated Lxy, and the
homogeneity test of an efficiency across groups."""
import numpy as np
import pandas as pd
from scipy import stats

SEL = "baseNoLj_noTrigger"
MIN_N = 20
# expected-count rule: a cell enters a test only if every group in it expects >= MIN_EXP passes
# and >= MIN_EXP failures under the cell's pooled efficiency (MIN_N alone lets cells with an
# efficiency near 1 in, where a group expects a handful of failures)
MIN_EXP = 5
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


def homogeneity(k, n):
    """chi2 and ndf of one common binomial fraction across groups (arrays k, n), and the smallest
    expected count of passes or failures of any group under the pooled fraction."""
    p = k.sum() / n.sum()
    min_exp = float(min((n * p).min(), (n * (1 - p)).min()))
    if p <= 0 or p >= 1:
        return 0.0, len(n) - 1, min_exp
    return float((((k - n * p) ** 2) / (n * p * (1 - p))).sum()), len(n) - 1, min_exp


def test(df, cell_keys, group_key, num, den, min_groups=2):
    """Per cell: the groups with >= MIN_N entries of den; for the cells with >= min_groups of them,
    the chi2 of one common efficiency num / den and whether the cell passes the expected-count
    rule (expected_ok)."""
    g = df.groupby(cell_keys + [group_key])[[num, den]].sum().reset_index()
    rows = []
    for cell, c in g.groupby(cell_keys):
        ok = c[c[den] >= MIN_N]
        if len(ok) < min_groups:
            continue
        chi2, ndf, min_exp = homogeneity(ok[num].to_numpy(float), ok[den].to_numpy(float))
        rows.append(dict(zip(cell_keys, cell if isinstance(cell, tuple) else (cell,)),
                         groups=len(ok), n=int(ok[den].sum()), n_cell=int(c[den].sum()),
                         chi2=chi2, ndf=ndf, min_expected=min_exp, expected_ok=min_exp >= MIN_EXP,
                         eff_min=float((ok[num] / ok[den]).min()),
                         eff_max=float((ok[num] / ok[den]).max())))
    return pd.DataFrame(rows)


SUMMARY_COLS = ["cells_minN", "ndf_minN", "chi2_minN", "chi2_ndf_minN", "p_value_minN",
                "cells_used", "n", "chi2", "ndf", "chi2_ndf", "p_value", "cells_dropped",
                "ndf_dropped"]


def summary(cells, keys):
    """Per keys: the test over every cell of test() (suffix _minN: MIN_N alone) and over the cells
    that pass the expected-count rule (no suffix; n = entries of den in them), and the cells and
    ndf the rule drops."""
    if cells.empty:
        return pd.DataFrame(columns=keys + SUMMARY_COLS)
    c = cells.assign(chi2_e=cells.chi2.where(cells.expected_ok, 0.0),
                     ndf_e=cells.ndf.where(cells.expected_ok, 0),
                     n_e=cells.n.where(cells.expected_ok, 0))
    s = c.groupby(keys).agg(cells_minN=("chi2", "size"), n_minN=("n", "sum"),
                            chi2_minN=("chi2", "sum"), ndf_minN=("ndf", "sum"),
                            cells_used=("expected_ok", "sum"), n=("n_e", "sum"),
                            chi2=("chi2_e", "sum"), ndf=("ndf_e", "sum")).reset_index()
    s["chi2_ndf_minN"] = s.chi2_minN / s.ndf_minN
    s["p_value_minN"] = stats.chi2.sf(s.chi2_minN, s.ndf_minN)
    s["chi2_ndf"] = s.chi2 / s.ndf.where(s.ndf > 0)
    s["p_value"] = stats.chi2.sf(s.chi2, s.ndf.where(s.ndf > 0))
    s["cells_dropped"] = s.cells_minN - s.cells_used
    s["ndf_dropped"] = s.ndf_minN - s.ndf
    return s[keys + ["n_minN"] + SUMMARY_COLS]
