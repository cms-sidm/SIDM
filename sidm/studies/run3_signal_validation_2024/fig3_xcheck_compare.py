"""Figure 3 check: signal-region efficiency of our ntuples against the EXONanoAOD lifetime scan of the MiniAOD-ntuple
study, stored pixel-hit column, at the grid points both have. The two are different events (the EXONanoAOD
production and the MiniAOD one are independent), so the comparison is statistical only.

Per sample, the efficiency of its own channel's signal region (4mu SR on 4Mu samples, 2mu2e SR on 2Mu2E samples)
over all events, and per channel the binomial chi2 of the two efficiencies summed over samples (pooled-proportion
variance, one degree of freedom per sample) with its probability, and the mean per-sample ratio ours / EXONanoAOD.

usage: python -I fig3_xcheck_compare.py fig3_xcheck_ref_lifetime_summary.txt fig3_yields_2024.csv OUT.json
"""
import csv
import json
import math
import sys

SR = {"4Mu": "4mu_sr", "2Mu2E": "2mu2e_sr"}


def chi2_sf(x, k):
    """Upper tail of the chi2 distribution with k degrees of freedom (integer k)."""
    h = x / 2.0
    if k % 2 == 0:
        return math.exp(-h) * sum(h ** i / math.factorial(i) for i in range(k // 2))
    s = math.erfc(math.sqrt(h))
    for i in range((k - 1) // 2):
        s += math.exp(-h + (i + 0.5) * math.log(h) - math.lgamma(i + 1.5)) if h > 0 else 0.0
    return s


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
                ours[row["sample"]] = (int(row[SR[ch]]), int(row["events"]))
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
        ratios = [r["ratio"] for r in rows if r["ratio"] is not None]
        result["channels"][ch] = dict(samples=len(rows), chi2=round(chi2, 2), ndf=len(rows),
                                      p=round(chi2_sf(chi2, len(rows)), 4),
                                      mean_ratio=round(sum(ratios) / len(ratios), 3), per_sample=rows)
    with open(out, "w", encoding="utf-8") as f:
        json.dump(result, f, indent=1)
    for ch, c in result["channels"].items():
        worst = max(c["per_sample"], key=lambda r: r["chi2_term"])
        print(f"{ch}: chi2 {c['chi2']} for {c['ndf']}, p = {c['p']}, mean ratio {c['mean_ratio']}; "
              f"largest term {worst['chi2_term']} ({worst['sample']}, ratio {worst['ratio']})")


if __name__ == "__main__":
    main()
