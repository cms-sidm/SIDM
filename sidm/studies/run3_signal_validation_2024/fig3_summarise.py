"""Raw event counts of the Fig. 3 processor runs (fig3_run.sh), one row per sample and pixel-hit column.

usage: python fig3_summarise.py OUT CSV [--ref REF ...]
  OUT  output directory of fig3_run.sh (files <sample>_pix-{stored,valid}_pho-2018_{cutflow.txt,.log})
  CSV  written: sample, column (stored / valid), events read (first row of the base cutflow), and the last cutflow
       row of the channels 4mu, 4mu_sr, 2mu2e, 2mu2e_sr, base, base_sr
  --ref  EXONanoAOD tables of the selection check of the MiniAOD-ntuple study
         (probes/selection_inputs_run3/summary.txt, lifetime_summary.txt): every
         sample present in both is compared row by row for pix-stored_pho-2018 and pix-valid_pho-2018; prints the
         differences and the summed signal-region rows, exit code 1 if any number differs or a run is missing."""
import argparse
import collections
import csv
import glob
import os
import sys

CH = ["4mu", "4mu_sr", "2mu2e", "2mu2e_sr", "base", "base_sr"]
COLS = {"stored": "pix-stored_pho-2018", "valid": "pix-valid_pho-2018"}


def read_cutflow(path):
    out, ch = collections.OrderedDict(), None
    for line in open(path):
        if line.startswith("== "):
            ch = line[3:].strip()
            out[ch] = []
        elif ch and "raw" in line:
            name, rest = line.split(" raw ", 1)
            out[ch].append((name.strip(), int(float(rest.split()[0]))))
    return out


def summarise(outdir):
    rows, problems = [], []
    samples = sorted({os.path.basename(f).split("_pix-")[0] for f in glob.glob(f"{outdir}/*_pix-*_pho-2018.log")})
    for s in samples:
        for col, cfg in COLS.items():
            p = f"{outdir}/{s}_{cfg}"
            ok = os.path.exists(p + ".log") and any(l.startswith("RESULT: OK") for l in open(p + ".log"))
            if not ok or not os.path.exists(p + "_cutflow.txt"):
                problems.append(f"{s} {col}: run missing or failed")
                continue
            cf = read_cutflow(p + "_cutflow.txt")
            row = {"sample": s, "column": col, "events": cf["base"][0][1]}
            row.update({ch: cf[ch][-1][1] for ch in CH})
            rows.append(row)
    return rows, problems


def read_ref(paths):
    ref = {}
    for path in paths:
        for line in open(path):
            f = line.split()
            if len(f) == 9 and f[1] in COLS.values() and f[0] != "ALL":
                ref[(f[0], f[1])] = dict(zip(CH + ["events"], map(int, f[2:])))
    return ref


ap = argparse.ArgumentParser()
ap.add_argument("out")
ap.add_argument("csv")
ap.add_argument("--ref", nargs="*", default=[])
a = ap.parse_args()
rows, problems = summarise(a.out)
with open(a.csv, "w", newline="") as o:
    w = csv.DictWriter(o, ["sample", "column", "events"] + CH)
    w.writeheader()
    w.writerows(rows)
print(f"{len(rows)} rows -> {a.csv}")
for p in problems:
    print("PROBLEM", p)
bad = bool(problems)
if a.ref:
    ref = read_ref(a.ref)
    ncmp = 0
    tot = collections.defaultdict(collections.Counter)
    for r in rows:
        key = (r["sample"], COLS[r["column"]])
        if key not in ref:
            continue
        ncmp += 1
        diff = {k: (r[k], v) for k, v in ref[key].items() if r[k] != v}
        if diff:
            bad = True
            print("DIFFERS", *key, diff)
        for k in ("4mu_sr", "2mu2e_sr", "events"):
            tot[r["column"]][k] += r[k]
    print(f"compared {ncmp} (sample, column) rows with the reference; "
          f"{'all equal' if not bad else 'differences or problems above'}")
    for col, t in tot.items():
        print(f"  sum over the compared samples, {col:6s}: 4mu_sr {t['4mu_sr']}  2mu2e_sr {t['2mu2e_sr']}  "
              f"events {t['events']}")
sys.exit(1 if bad else 0)
