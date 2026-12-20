"""Raw event counts of the Fig. 3 processor runs (fig3_run.sh), one row per sample and pixel-hit column.

usage: python fig3_summarise.py OUT CSV [--ref REF ...] [--run3 OUT3]
  OUT  output directory of fig3_run.sh (files <sample>_pix-{stored,valid}_pho-2018_{cutflow.txt,.log})
  CSV  written: sample, column (stored / valid), photon_bits (2018 / run3: the photon bit positions of the row),
       events read (first row of the base cutflow), the last cutflow row of the channels 4mu, 4mu_sr, 2mu2e, 2mu2e_sr,
       base, base_sr, and 2mu2e_pho2018, 2mu2e_sr_pho2018: the 2mu2e counts with the 2018 positions
  --run3  output directory of fig3_run.sh with PHOMAP=run3 (files <sample>_pix-*_pho-run3_*): the rows of the 2Mu2E
       samples come from there, those of the 4Mu samples stay the 2018-position ones. Prints, per sample type and
       channel, the counts that differ between the two readings, the 4Mu samples included; exit code 1 if the two
       runs of a sample read different numbers of events.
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


def summarise(outdir, pho="2018"):
    rows, problems = [], []
    samples = sorted({os.path.basename(f).split("_pix-")[0] for f in glob.glob(f"{outdir}/*_pix-*_pho-{pho}.log")})
    for s in samples:
        for col, cfg in COLS.items():
            p = f"{outdir}/{s}_{cfg.replace('_pho-2018', '_pho-' + pho)}"
            ok = os.path.exists(p + ".log") and any(l.startswith("RESULT: OK") for l in open(p + ".log"))
            if not ok or not os.path.exists(p + "_cutflow.txt"):
                problems.append(f"{s} {col}: run missing or failed")
                continue
            cf = read_cutflow(p + "_cutflow.txt")
            row = {"sample": s, "column": col, "photon_bits": pho, "events": cf["base"][0][1]}
            row.update({ch: cf[ch][-1][1] for ch in CH})
            rows.append(row)
    return rows, problems


def merge_run3(rows18, rows3):
    """Rows of the 2Mu2E samples from the Run 3 reading, with the 2018-position 2mu2e counts kept beside them"""
    by18 = {(r["sample"], r["column"]): r for r in rows18}
    by3 = {(r["sample"], r["column"]): r for r in rows3}
    merged, problems = [], []
    changed = collections.defaultdict(lambda: [0, 0, 0])     # (sample type, channel) -> [rows changed, before, after]
    for key, r18 in by18.items():
        r3 = by3.get(key)
        if r3 is None:
            if key[0].startswith("2Mu2E"):
                problems.append(f"{key[0]} {key[1]}: no Run 3 reading")
            merged.append(r18)
            continue
        if r3["events"] != r18["events"]:
            problems.append(f"{key[0]} {key[1]}: events read {r18['events']} (2018) and {r3['events']} (run3)")
        for ch in CH:
            if r3[ch] != r18[ch]:
                c = changed[(key[0].split("_")[0], ch)]
                c[0] += 1
                c[1] += r18[ch]
                c[2] += r3[ch]
        row = dict(r3) if key[0].startswith("2Mu2E") else dict(r18)
        row["2mu2e_pho2018"], row["2mu2e_sr_pho2018"] = r18["2mu2e"], r18["2mu2e_sr"]
        merged.append(row)
    for (typ, ch), (n, before, after) in sorted(changed.items()):
        print(f"run3 vs 2018 photon bits, {typ} samples, {ch}: {n} (sample, column) rows differ, "
              f"summed over them {before} -> {after}")
    if not changed:
        print("run3 vs 2018 photon bits: no count differs")
    return merged, problems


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
ap.add_argument("--run3")
a = ap.parse_args()
rows, problems = summarise(a.out)
rows18 = rows
if a.run3:
    rows3, problems3 = summarise(a.run3, "run3")
    rows, problems_merge = merge_run3(rows18, rows3)
    problems += problems3 + problems_merge
else:
    for r in rows:
        r["2mu2e_pho2018"], r["2mu2e_sr_pho2018"] = r["2mu2e"], r["2mu2e_sr"]
with open(a.csv, "w", newline="") as o:
    w = csv.DictWriter(o, ["sample", "column", "photon_bits", "events"] + CH + ["2mu2e_pho2018", "2mu2e_sr_pho2018"])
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
    for r in rows18:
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
