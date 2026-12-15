"""How much of the mass dependence of the vertex efficiency of >= 2-muon LJs goes with the
generated dR.

usage: python lj_vtx_eff_vtx_dr.py COUNTS_CSV > vtx_dr.txt

COUNTS_CSV is counts.csv.gz of this folder. As in Figure A: 4Mu, baseNoLj_noTrigger, dark photons
with both daughters in |eta| < 2.4, but every lifetime sample in full (Figure A keeps each lifetime
only up to the Lxy bin of its median decay, --lxy-tail 0.5), and eps_vtx, the vertex efficiency
of >= 2-muon LJs: n_lj_pass / (n_lj_no_vertex + n_lj_pass + n_lj_chi2_ge5), the share of the
matched mu-type LJs with two or more muons whose stored vertex has chi2/ndf < 5. This is the
vertex step alone, conditional on the LJ; Figure A's right column, eps_LJvtx = n_lj_pass /
n_genA, is eps_LJ times it.

For each m_Zd and range of the generated Lxy, eps_vtx is given per mediator mass M:
- "all": every LJ of the range;
- for each set of cells (generated dR bin; dR bin x softer-muon pT bin; dR bin x Lxy bin), only
  the cells that hold at least MIN LJs at every M, first as they are ("same cells") and then
  standardised: each M's eps_vtx per cell, averaged with the cell's LJs summed over the masses as
  weights, so that every M gets the same distribution over the cells. "kept" is the share of the
  range's LJs in those cells; "spread" is the largest minus the smallest value over M.
A spread that falls from "same cells" to "standardised" is the part of the mass dependence that
goes with the cell variables. The dR bins are those of the production, which are wide; inside a
bin the dR distribution still differs between masses.
"""
import sys

import numpy as np
import pandas as pd

MIN = 20
RANGES = {"Lxy < 10 cm": ["[0, 0.1)", "[0.1, 0.3)", "[0.3, 1)", "[1, 3)", "[3, 10)"],
          "Lxy 10-100 cm": ["[10, 30)", "[30, 100)"],
          "Lxy 100-300 cm": ["[100, 300)"]}
CELLS = (["gen_dr_bin"], ["gen_dr_bin", "soft_pt_bin"], ["gen_dr_bin", "lxy_bin"])


def fmt(values):
    return " ".join(f"{v:.4f}" for v in values) + f"  spread {np.ptp(values):.4f}"


t = pd.read_csv(sys.argv[1], dtype={"in_acc": str})
t = t[(t.selection == "baseNoLj_noTrigger") & (t.in_acc == "1") & (t.final_state == "4Mu")].copy()
t["den"] = t.n_lj_no_vertex + t.n_lj_pass + t.n_lj_chi2_ge5
print(f"eps_vtx (vertex efficiency of >= 2-muon LJs), 4Mu, baseNoLj_noTrigger, in acceptance; "
      f"cells with >= {MIN} LJs at every M")
for mzd in sorted(t.m_Zd_GeV.unique()):
    for rname, bins in RANGES.items():
        s = t[(t.m_Zd_GeV == mzd) & t.lxy_bin.isin(bins)]
        masses = sorted(s.m_med_GeV.unique())
        tot = s.groupby("m_med_GeV")[["n_lj_pass", "den"]].sum()
        print(f"\nm_Zd = {mzd} GeV, {rname}; M = " + ", ".join(f"{m:.0f}" for m in masses) + " GeV")
        print(f"  {'all':<22s} {fmt((tot.n_lj_pass / tot.den).values)}  LJs {int(tot.den.sum())}")
        for cells in CELLS:
            c = s.groupby(cells + ["m_med_GeV"], observed=True)[["n_lj_pass", "den"]].sum().reset_index()
            full = c[c.den >= MIN].groupby(cells).m_med_GeV.nunique()
            full = full[full == len(masses)].index
            c = c.set_index(cells).loc[full].reset_index()
            c["w"] = c.groupby(cells).den.transform("sum")
            c["eff"] = c.n_lj_pass / c.den
            same = c.groupby("m_med_GeV")[["n_lj_pass", "den"]].sum()
            std = (c.eff * c.w).groupby(c.m_med_GeV).sum() / c.w.groupby(c.m_med_GeV).sum()
            name = " x ".join(x.replace("_bin", "") for x in cells)
            print(f"  {name:<22s} same cells {fmt((same.n_lj_pass / same.den).values)}")
            print(f"  {'':<22s} standardised {fmt(std.values)}  kept {c.den.sum() / s.den.sum():.3f}")
