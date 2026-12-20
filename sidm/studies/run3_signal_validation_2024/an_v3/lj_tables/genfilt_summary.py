"""Summary of genfilt_scan.py outputs: per sample and year, the events read, the events without exactly four
dark-photon leptons, and the fraction of events with four of them in |eta| < 2.4 above 3, 4 and 5 GeV.

    python genfilt_summary.py SCAN_NPZ...      (files named <sample>_<year>.npz)
"""
import os
import sys

import numpy as np


def main():
    """One line per file, then the events of each year that fail the 4 GeV filter."""
    print(f"{'sample':<30} year files  events nZdLep!=4  pT>3     pT>4     pT>5")
    fail, total = {}, {}
    for path in sorted(sys.argv[1:]):
        sample, year = os.path.basename(path)[:-len(".npz")].rsplit("_", 1)
        z = np.load(path)
        n = len(z["event"])
        frac = [np.mean(z[f"n_acc_pt{t}"] >= 4) for t in (3, 4, 5)]
        print(f"{sample:<30} {year} {len(z['files']):5d} {n:7d} {int(np.sum(z['n_zd_lep'] != 4)):9d}  "
              + "  ".join(f"{f:.5f}" for f in frac))
        fail[year] = fail.get(year, 0) + int(np.sum(z["n_acc_pt4"] < 4))
        total[year] = total.get(year, 0) + n
    for year in sorted(total):
        print(f"{year}: {fail[year]} of {total[year]} events fail pT > 4 GeV, |eta| < 2.4 for four leptons")


if __name__ == "__main__":
    main()
