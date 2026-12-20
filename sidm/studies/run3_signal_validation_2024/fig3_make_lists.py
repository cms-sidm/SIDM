"""Input lists of Fig. 3 (signal-region yields of the 2024 grid against the lab-frame decay length).

Lists the 2024 signal grid of the MiniAOD chain on EOS (/store/user/murtazas/SIDM/run3_signal_miniaod/2024/<NAME>/,
three files per job: <NAME>_2024_<j>.root EXONanoAOD, _MINIAODSIM.root, _SIDMNANO.root our ntuple from the MiniAOD)
and writes, for the processor runs of fig3_run.sh:

  fig3_points_2024.txt   one line per sample: name sample channel m(bound state) m(Zd) ctau[mm]
                         labframe_factor nominal-Lxy[cm] Lxy-class[cm] jobs-on-EOS jobs-used
  fig3_list_2024.txt     one line per file: label sample year url   (the list format of fig3_run.sh)

Lxy-class: ctau x labframe_factor (sidm/configs/signal_grid.yaml, the mean lab-frame transverse decay length of the
dark photon) rounded to the grid's five values 0.3, 3, 30, 150, 300 cm; a sample more than 15% off its class stops
the script. The jobs used are the first --max-jobs SIDMNANO files of a sample in job order (500 events each; the
2,000-event samples have four jobs, the larger samples of 30 cm many more).

Signal simulation only. usage: python fig3_make_lists.py SIGNAL_GRID_YAML OUTDIR [--max-jobs 20]
Runs on cmslpc (needs the eos command)."""
import argparse
import collections
import os
import re
import subprocess

import yaml

ap = argparse.ArgumentParser()
ap.add_argument("grid_yaml")
ap.add_argument("outdir")
ap.add_argument("--max-jobs", type=int, default=20)
ap.add_argument("--era", default="2024")
ap.add_argument("--points-from", help="instead of listing EOS: write only the points file of the samples of this "
                "list (lines 'label sample year file', sample as <4Mu|2Mu2E>_<mbs>GeV_<mzd>GeV_<ctau>mm), e.g. the "
                "EXONanoAOD lifetime scan of the cross-check")
a = ap.parse_args()

REDIR = "root://cmseos.fnal.gov"
BASE = f"/store/user/murtazas/SIDM/run3_signal_miniaod/{a.era}"
NAME_RE = re.compile(r"^SIDM_BsTo2DpTo(?P<ch>4Mu|2Mu2E)_MBs-(?P<mbs>\d+)_MDp-(?P<mzd>[\dp]+)_ctau-(?P<ctau>[\dp]+)$")
CLASSES = [0.3, 3.0, 30.0, 150.0, 300.0]


def num(s):
    return float(s.replace("p", "."))


def eos_ls(path):
    r = subprocess.run(["eos", REDIR, "ls", path], capture_output=True, text=True, check=True)
    return sorted(r.stdout.split())


grid = yaml.safe_load(open(a.grid_yaml))
pts, lines = [], []
if a.points_from:
    names = collections.Counter()
    for line in open(a.points_from):
        ch, mbs, mzd, ctau = re.match(r"^(4Mu|2Mu2E)_(\d+)GeV_([\dp]+)GeV_([\dp]+)mm$", line.split()[1]).groups()
        names[f"SIDM_BsTo2DpTo{ch}_MBs-{mbs}_MDp-{mzd}_ctau-{ctau}"] += 1
else:
    names = None
for name in (sorted(names) if names else eos_ls(BASE)):
    m = NAME_RE.match(name)
    if not m:
        continue
    mbs, mzd, ctau = int(m["mbs"]), num(m["mzd"]), num(m["ctau"])
    fac = float(grid[mbs][mzd]["labframe_factor"])
    lxy = ctau * fac
    cls = min(CLASSES, key=lambda c: abs(lxy / c - 1))
    if abs(lxy / cls - 1) > 0.15:
        raise SystemExit(f"{name}: nominal Lxy {lxy:.3g} cm is not one of the grid's classes")
    jobs = (["file"] * names[name] if names else
            sorted(f for f in eos_ls(f"{BASE}/{name}") if f.endswith("_SIDMNANO.root")))
    use = jobs[: a.max_jobs] if not names else jobs
    sample = f"{m['ch']}_{mbs}GeV_{m['mzd']}GeV_{m['ctau']}mm"     # the sample naming of the EXONanoAOD selection check
    pts.append((name, sample, "4mu" if m["ch"] == "4Mu" else "2mu2e", mbs, mzd, ctau, fac, lxy, cls, len(jobs), len(use)))
    for i, f in enumerate(use):
        lines.append(f"J{i} {sample} {a.era} {REDIR}/{BASE}/{name}/{f}")

os.makedirs(a.outdir, exist_ok=True)
tagname = "_exo_lifetime_scan" if names else ""
with open(os.path.join(a.outdir, f"fig3_points_{a.era}{tagname}.txt"), "w") as o:
    o.write("# name sample channel mbs_GeV mzd_GeV ctau_mm labframe_factor lxy_nominal_cm lxy_class_cm jobs_on_eos jobs_used\n")
    for p in pts:
        o.write("%s %s %s %d %g %g %g %.4g %g %d %d\n" % p)
if names:
    print(f"{len(pts)} samples")
    raise SystemExit(0)
with open(os.path.join(a.outdir, f"fig3_list_{a.era}.txt"), "w") as o:
    o.write("\n".join(lines) + "\n")
print(f"{len(pts)} samples, {len(lines)} files")
