"""Figure 3 check: signal-region efficiency of our ntuples against the EXONanoAOD lifetime scan of the MiniAOD-ntuple
study, stored pixel-hit column, at the grid points both have. The two are different events (the EXONanoAOD
production and the MiniAOD one are independent). The 2mu2e comparison is not at equal selection: the 2mu2e signal
region requires Electron_mvaFall17V2noIso_WPL, which EXONanoAOD lacks, and the selection code skips a cut it
cannot evaluate (with a warning in the log), so the EXONanoAOD 2mu2e counts are without that electron ID.

Per sample, the efficiency of its own channel's signal region (4mu SR on 4Mu samples, 2mu2e SR on 2Mu2E samples)
over all events. Per channel: the binomial chi2 of the two efficiencies summed over samples (pooled-proportion
variance, one degree of freedom per sample) with its probability, and a common scale s fitted to
ours = s x EXONanoAOD (chi2 with the binomial variances of both, error at chi2_min + 1, ndf = samples - 1).

usage: python -I fig3_xcheck_compare.py fig3_xcheck_ref_lifetime_summary.txt fig3_yields_2024.csv OUT.json
"""
import csv
import json
import math
import sys

SR = {"4Mu": "4mu_sr", "2Mu2E": "2mu2e_sr"}
OURS = {"4Mu": "4mu_sr", "2Mu2E": "2mu2e_sr_pho2018"}   # the scan reads the photon bitmap with the 2018 positions


def chi2_sf(x, k):
    """Upper tail of the chi2 distribution with k degrees of freedom (integer k)."""
    h = x / 2.0
    if k % 2 == 0:
        return math.exp(-h) * sum(h ** i / math.factorial(i) for i in range(k // 2))
    s = math.erfc(math.sqrt(h))
    for i in range((k - 1) // 2):
        s += math.exp(-h + (i + 0.5) * math.log(h) - math.lgamma(i + 1.5)) if h > 0 else 0.0
    return s


def scale_chi2(pts, s):
    """chi2 of ours = s x reference over (eff_ours, var_ours, eff_ref, var_ref) points."""
    return sum((e1 - s * e2) ** 2 / (v1 + s * s * v2) for e1, v1, e2, v2 in pts if v1 + s * s * v2 > 0)


def fit_scale(pts, lo=0.5, hi=1.5):
    """Golden-section minimum of scale_chi2 on [lo, hi], then the chi2_min + 1 crossings by bisection."""
    g = (5 ** 0.5 - 1) / 2
    a, b = lo, hi
    for _ in range(200):
        c, d = b - g * (b - a), a + g * (b - a)
        if scale_chi2(pts, c) < scale_chi2(pts, d):
            b = d
        else:
            a = c
    s0 = (a + b) / 2
    m = scale_chi2(pts, s0)

    def cross(x_in, x_out):
        for _ in range(200):
            mid = (x_in + x_out) / 2
            if scale_chi2(pts, mid) < m + 1:
                x_in = mid
            else:
                x_out = mid
        return (x_in + x_out) / 2
    return s0, cross(s0, lo), cross(s0, hi), m


def main():
    """Read both tables, compare per channel, write OUT.json and print a summary."""
    ref_path, ours_path, out = sys.argv[1:4]
    ref = {}
    with open(ref_path, encoding="utf-8") as f:
        head = f.readline().split()
        for line in f:
            row = dict(zip(head, line.split()))
            ch = row.get("sample", "").split("_")[0]
            if row.get("config") == "pix-stored_pho-2018" and ch in SR:     # skips the ALL sum row
                ref[row["sample"]] = (int(row[SR[ch]]), int(row["events"]))
    ours = {}
    with open(ours_path, encoding="utf-8") as f:
        for row in csv.DictReader(f):
            if row["column"] == "stored":
                ch = row["sample"].split("_")[0]
                ours[row["sample"]] = (int(row[OURS[ch]]), int(row["events"]))
    missing = sorted(set(ref) - set(ours))
    assert not missing, f"no yields of ours for {missing}"

    result = {"population": "grid points of the EXONanoAOD lifetime scan; stored pixel-hit column", "channels": {}}
    for ch in SR:
        rows, chi2 = [], 0.0
        for s in sorted(x for x in ref if x.startswith(ch + "_")):
            (k1, n1), (k2, n2) = ours[s], ref[s]
            p = (k1 + k2) / (n1 + n2)
            term = (k1 / n1 - k2 / n2) ** 2 / (p * (1 - p) * (1 / n1 + 1 / n2)) if 0 < p < 1 else 0.0
            chi2 += term
            rows.append(dict(sample=s, ours=[k1, n1], exonanoaod=[k2, n2],
                             ratio=round((k1 / n1) / (k2 / n2), 3) if k2 else None, chi2_term=round(term, 2)))
        pts = [(k1 / n1, k1 / n1 * (1 - k1 / n1) / n1, k2 / n2, k2 / n2 * (1 - k2 / n2) / n2)
               for (k1, n1), (k2, n2) in ((ours[r["sample"]], ref[r["sample"]]) for r in rows)]
        s_fit, s_lo, s_hi, chi2_fit = fit_scale(pts)
        result["channels"][ch] = dict(samples=len(rows), chi2=round(chi2, 2), ndf=len(rows),
                                      p=round(chi2_sf(chi2, len(rows)), 4),
                                      scale=round(s_fit, 3), scale_err=[round(s_fit - s_lo, 3), round(s_hi - s_fit, 3)],
                                      scale_chi2=round(chi2_fit, 2), scale_ndf=len(rows) - 1,
                                      scale_p=round(chi2_sf(chi2_fit, len(rows) - 1), 4), per_sample=rows)
    with open(out, "w", encoding="utf-8") as f:
        json.dump(result, f, indent=1)
    for ch, c in result["channels"].items():
        worst = max(c["per_sample"], key=lambda r: r["chi2_term"])
        print(f"{ch}: chi2 {c['chi2']} for {c['ndf']}, p = {c['p']}; largest term {worst['chi2_term']} "
              f"({worst['sample']}, ratio {worst['ratio']}); scale {c['scale']} -{c['scale_err'][0]} "
              f"+{c['scale_err'][1]}, chi2 {c['scale_chi2']} for {c['scale_ndf']}, p = {c['scale_p']}")


if __name__ == "__main__":
    main()
