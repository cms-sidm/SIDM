#!/usr/bin/env python3
"""Write the CRAB task configurations of the 2024 ntuple production from MiniAOD (one per input dataset), or print their
sizing. Writes files only; submitting them is a separate decision (README.md).

usage: python3 make_crab_tasks.py --kind data|mc --out-dir DIR --def-commit C [--filter LABEL --hlt-paths P1,P2,...]
                                  [--files-per-job N] [--pset PSET --output NAME.root] [--dataset DS ...]
                                  [--test --total-units N] [--lumi-mask FILE_OR_URL] [--datasets FILE]
       python3 make_crab_tasks.py --summary [--datasets FILE]

  --kind           data or mc: the rows of --datasets used (default datasets_2024.txt beside this script)
  --def-commit     the commit that tags the outputs (required): the pset's definition tag is SIDMNano/MiniAODDSA@<C>
                   and the output directory <def-tag> is <C>_ws20. The script stops unless (1) the SIDMNano sources of
                   the release area CRAB ships ($CMSSW_BASE/src/SIDMNano, symbolic links followed) are those of C, file
                   by file, and (2) ../../cmssw/make_nano_job.py, this script and its inputs (--datasets and
                   results/pass_fractions_mc2024.txt, which sets the files per job) are those of C, so that C holds
                   the whole configuration chain
  --filter         label of the trigger filter; it names the output directory and the tasks, so that two filters never
                   share one. Default l2novtx_mu37: the OR of the four L2 NoVtx paths of the trigger selection and
                   HLT_Mu37_TkMu27 (the reference trigger of the efficiency measurement), for data and simulation
  --hlt-paths      the path list of the filter (default the five paths above); "" for no filter (give --filter none)
  --files-per-job  input files per job (FileBased splitting; one output file per job) for every task; default per task
                   the largest standard value whose expected job takes at most 20 CPU hours (sizing below): 100 or 50
                   for data, 400, 200, 100, 50 or 25 for simulation (the smallest if none does). Few, large jobs keep
                   the number of output files, and so of entries in the group area's file quota, low
  --pset           a configuration written by ../../cmssw/make_nano_job.py --crab, with --output its output file; its
                   definition tag must name --def-commit. Default: make it here, into DIR/pset/
  --dataset        only these datasets of the list (repeatable)
  --test           test tasks: output under .../<def-tag>/crabtest/ instead of the production layout, and
                   Data.totalUnits = --total-units (input files per task)
  --lumi-mask      data only: CRAB Data.lumiMask (a golden JSON); default none, every lumi section
Run in the CMSSW_16_0_10 environment of a release area built with ../../cmssw/setup.sh (the area CRAB ships).

Sizing (filter l2novtx_mu37; results/pass_fractions_mc2024.txt, README.md): CPU per event read = 5.8 ms + 87 ms x f,
output 3.3 kB per written event, with f the pass fraction of the filter: per simulation sample its unweighted fraction
in one central NanoAODv15 file, for data 5.5% (CRAB test). The line goes through the CRAB test (data 10.6 ms at 5.5%,
DYto2Mu 35.7 ms at 34.4%) and the TTto2L2Nu cost measurement (13.6 ms at about 9%). The run-time limit of a task is
twice the expected CPU of its mean job (240 to 2,750 minutes). --summary prints the sizing of every task and the totals.

Output (T3_US_FNALLPC):
  /store/group/lpcmetx/SIDM/run3_ntuples/<def-tag>/<filter>/<kind>/2024/<primary dataset>/<processed dataset>/
  <YYMMDD_HHMMSS>/000N/<name>_<job>.root   (the part after the processed dataset is CRAB's own; with --test the
  <filter> directory is preceded by crabtest/)
The job logs are not copied to EOS (General.transferLogs = False): each would take a file entry of the group area.
"""
import argparse
import hashlib
import math
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CMSSW_DIR = os.path.normpath(os.path.join(HERE, "..", "..", "cmssw"))
LFN_BASE = "/store/group/lpcmetx/SIDM/run3_ntuples"
WINDOW_SCALE = 20
DEFAULT_FILTER = "l2novtx_mu37"
DEFAULT_PATHS = ["HLT_DoubleL2Mu23NoVtx_2Cha_v*", "HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed_v*",
                 "HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4_v*", "HLT_DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4_v*",
                 "HLT_Mu37_TkMu27_v*"]
FILES_PER_JOB = {"data": (100, 50), "mc": (400, 200, 100, 50, 25)}
MAX_CPU_HOURS = 20.0
DATA_PASS = 0.055
PASS_FILE = os.path.join(HERE, "results", "pass_fractions_mc2024.txt")
# Memory per job in MB: the CRAB test of 2026-12-13 peaked at 2,414 and 2,479 MB (RSS) in data and 2,078 to 2,137 MB
# in DYto2Mu; 2,500 is what CRAB guarantees at every site (a larger request may find fewer sites, as CRAB warns), and
# too tight for data.
MEMORY = {"data": 3000, "mc": 2500}

CONFIG = """from CRABClient.UserUtilities import config
config = config()
config.General.requestName = {request!r}
config.General.workArea = {work_area!r}
config.General.transferOutputs = True
config.General.transferLogs = False
config.JobType.pluginName = 'Analysis'
config.JobType.psetName = {pset!r}
config.JobType.disableAutomaticOutputCollection = True
config.JobType.outputFiles = [{output!r}]
config.JobType.numCores = 1
config.JobType.maxMemoryMB = {memory}
config.JobType.maxJobRuntimeMin = {runtime}
config.Data.inputDataset = {dataset!r}
config.Data.inputDBS = 'global'
config.Data.splitting = 'FileBased'
config.Data.unitsPerJob = {files_per_job}
{total}config.Data.publication = False
config.Data.outLFNDirBase = {lfn!r}
config.Data.outputDatasetTag = {tag!r}
{lumi}config.Site.storageSite = 'T3_US_FNALLPC'
"""


def datasets(path):
    pf = {}
    if os.path.exists(PASS_FILE):
        for line in open(PASS_FILE):
            if not line.startswith("#") and line.strip():
                p = line.split()
                pf[p[0]] = float(p[4])
    rows = []
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        kind, ds, nfiles, nev, size = line.split()
        rows.append({"kind": kind, "dataset": ds, "nfiles": int(nfiles), "nevents": int(nev), "bytes": int(size),
                     "pass": DATA_PASS if kind == "data" else pf.get(ds)})
    return rows


def sizing(r, files_per_job=None):
    """Files per job, jobs, expected CPU hours per job, output bytes of the task (filter l2novtx_mu37)."""
    if r["pass"] is None:
        sys.exit(f"no pass fraction for {r['dataset']} in {PASS_FILE}")
    cpu = 0.0058 + 0.087 * r["pass"]
    per_file = cpu * r["nevents"] / r["nfiles"] / 3600
    n = files_per_job
    if n is None:
        std = FILES_PER_JOB[r["kind"]]
        n = next((m for m in std if per_file * m <= MAX_CPU_HOURS), std[-1])
    jobs = math.ceil(r["nfiles"] / n)
    return n, jobs, per_file * n, r["nevents"] * r["pass"] * 3300.0, cpu * r["nevents"] / 3600


def summary(rows):
    print("kind dataset pass files_per_job jobs cpu_h_per_job output_TB cpu_h")
    tot = {}
    for r in rows:
        n, jobs, h, b, cpuh = sizing(r)
        print(f"{r['kind']} {r['dataset']} {r['pass']:.4f} {n} {jobs} {h:.1f} {b / 1e12:.3f} {cpuh:.0f}")
        t = tot.setdefault(r["kind"], [0, 0.0, 0.0])
        t[0] += jobs; t[1] += b; t[2] += cpuh
    for k, (jobs, b, cpuh) in tot.items():
        print(f"total {k}: {jobs} jobs = output files, {b / 1e12:.2f} TB, {cpuh:,.0f} CPU hours")
    print(f"total: {sum(t[0] for t in tot.values())} output files, {sum(t[1] for t in tot.values()) / 1e12:.2f} TB, "
          f"{sum(t[2] for t in tot.values()):,.0f} CPU hours")


def check_commit(commit, datasets_file):
    """Stop unless the shipped SIDMNano sources and the configuration chain, inputs included, are those of the commit."""
    def git(*args):
        return subprocess.run(["git", "-C", CMSSW_DIR, *args], capture_output=True, text=True)
    if git("cat-file", "-e", f"{commit}^{{commit}}").returncode:
        sys.exit(f"{commit} is not a commit of this repository")
    for f in (os.path.join(CMSSW_DIR, "make_nano_job.py"), os.path.abspath(__file__), os.path.abspath(datasets_file),
              PASS_FILE):
        rel = os.path.relpath(f, CMSSW_DIR)
        old = git("show", f"{commit}:./{rel}")
        if old.returncode or old.stdout != open(f).read():
            sys.exit(f"{rel} differs from (or is absent in) {commit}: the commit must hold this configuration chain")
    base = os.environ.get("CMSSW_BASE")
    if not base:
        sys.exit("no CMSSW_BASE: run in the environment of the release area CRAB ships")
    area = os.path.join(base, "src", "SIDMNano")
    tracked = git("ls-tree", "-r", "--name-only", commit, "SIDMNano").stdout.split()
    if not tracked:
        sys.exit(f"no SIDMNano in {commit}")
    shipped = set()
    for d, dirs, files in os.walk(area, followlinks=True):
        dirs[:] = [x for x in dirs if x != "__pycache__"]
        shipped |= {os.path.relpath(os.path.join(d, f), os.path.join(base, "src")) for f in files if not f.endswith(".pyc")}
    if shipped != set(tracked):
        sys.exit(f"{area} and SIDMNano of {commit} hold different files: {sorted(shipped ^ set(tracked))[:10]}")
    for rel in tracked:
        old = subprocess.run(["git", "-C", CMSSW_DIR, "show", f"{commit}:./{rel}"], capture_output=True)
        if old.stdout != open(os.path.join(base, "src", rel), "rb").read():
            sys.exit(f"{rel} in {area} differs from {commit}")


def make_pset(kind, label, paths, commit, out_dir):
    """Run make_nano_job.py --crab; returns (pset path, output file name)."""
    name = f"sidmnano_{kind}2024_{label}"
    cmd = [sys.executable, os.path.join(CMSSW_DIR, "make_nano_job.py"), "--kind", f"{kind}2024",
           "--window-scale", str(WINDOW_SCALE), "--crab", "--name", name, "--hlt-paths", ",".join(paths),
           "--definition-tag", f"SIDMNano/MiniAODDSA@{commit}", "--out-dir", out_dir]
    subprocess.run(cmd, check=True)
    full = f"{name}_production_ws{WINDOW_SCALE}"
    return os.path.join(out_dir, f"{full}_cfg.py"), f"{full}.root"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--datasets", default=os.path.join(HERE, "datasets_2024.txt"))
    ap.add_argument("--summary", action="store_true")
    ap.add_argument("--kind", choices=["data", "mc"])
    ap.add_argument("--filter", default=DEFAULT_FILTER)
    ap.add_argument("--hlt-paths", default=None)
    ap.add_argument("--files-per-job", type=int)
    ap.add_argument("--pset")
    ap.add_argument("--output")
    ap.add_argument("--out-dir")
    ap.add_argument("--def-commit")
    ap.add_argument("--dataset", action="append", default=[])
    ap.add_argument("--test", action="store_true")
    ap.add_argument("--total-units", type=int)
    ap.add_argument("--lumi-mask", default="")
    a = ap.parse_args()
    rows = datasets(a.datasets)
    if a.summary:
        summary(rows)
        return
    if not a.kind or not a.out_dir or not a.def_commit:
        ap.error("--kind, --out-dir and --def-commit are required")
    if bool(a.pset) != bool(a.output):
        ap.error("--pset and --output go together")
    if a.test != bool(a.total_units):
        ap.error("--test and --total-units go together")
    if a.lumi_mask and a.kind != "data":
        ap.error("--lumi-mask is for data")
    if a.hlt_paths is None:
        if a.filter != DEFAULT_FILTER:
            ap.error(f"--filter {a.filter} needs its --hlt-paths")
        paths = DEFAULT_PATHS
    else:
        paths = [p.strip() for p in a.hlt_paths.split(",") if p.strip()]
    if (a.filter == "none") != (not paths):
        ap.error("--filter none goes with an empty --hlt-paths, and only with it")
    if a.filter != DEFAULT_FILTER and not a.files_per_job:
        ap.error(f"the sizing is that of {DEFAULT_FILTER}: give --files-per-job for --filter {a.filter}")
    rows = [x for x in rows if x["kind"] == a.kind and (not a.dataset or x["dataset"] in a.dataset)]
    missing = set(a.dataset) - {x["dataset"] for x in rows}
    if missing:
        ap.error(f"not {a.kind} datasets of {a.datasets}: {sorted(missing)}")
    commit = subprocess.run(["git", "-C", CMSSW_DIR, "rev-parse", "--short=8", a.def_commit], capture_output=True,
                            text=True).stdout.strip() or a.def_commit
    check_commit(commit, a.datasets)
    out = os.path.abspath(a.out_dir)
    os.makedirs(out, exist_ok=True)
    if a.pset:
        pset, output = os.path.abspath(a.pset), a.output
        tags = set(re.findall(r"definitionTag = cms\.string\('([^']*)'\)", open(pset).read()))
        if tags != {f"SIDMNano/MiniAODDSA@{commit}"}:
            sys.exit(f"{pset} carries the definition tags {sorted(tags)}, not SIDMNano/MiniAODDSA@{commit}")
    else:
        pset, output = make_pset(a.kind, a.filter, paths, commit, os.path.join(out, "pset"))
    def_tag = f"{commit}_ws{WINDOW_SCALE}"
    lfn = f"{LFN_BASE}/{def_tag}/" + ("crabtest/" if a.test else "") + f"{a.filter}/{a.kind}/2024"
    njobs = 0
    for r in rows:
        _, pd, proc, _ = r["dataset"].split("/")
        n, jobs, hours, _, _ = sizing(r, a.files_per_job)
        # CRAB task names are at most 100 characters: primary dataset, then a hash of the full dataset name
        h = hashlib.sha1(r["dataset"].encode()).hexdigest()[:8]
        request = ("crabtest_" if a.test else "") + f"sidmnano_{a.filter}_{pd}"
        request = request[:90] + "_" + h
        runtime = min(2750, max(240, int(2 * hours * 60)))
        lumi = f"config.Data.lumiMask = {a.lumi_mask!r}\n" if a.lumi_mask else ""
        total = f"config.Data.totalUnits = {a.total_units}\n" if a.test else ""
        text = CONFIG.format(request=request, work_area=os.path.join(out, "crab_projects"), pset=pset,
                             output=output, runtime=runtime, memory=MEMORY[a.kind], dataset=r["dataset"],
                             files_per_job=n, total=total, lfn=lfn, tag=proc, lumi=lumi)
        open(os.path.join(out, f"crab_{request}.py"), "w").write(text)
        njobs += math.ceil(min(r["nfiles"], a.total_units) / n) if a.test else jobs
    print(f"{len(rows)} task configurations in {out}; {njobs} jobs = output files; output under {lfn}; "
          f"filter {a.filter}: {paths}")


if __name__ == "__main__":
    main()
