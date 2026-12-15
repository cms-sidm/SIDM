#!/usr/bin/env python3
"""Write one NANO-from-MiniAOD job of the SIDM DSA muon tables (run inside the CMSSW_16_0_10 environment of setup.sh).

usage: python3 make_nano_job.py --kind KIND --window-scale S --out-dir DIR --inputs FILE [FILE ...]
                                [--layout production|production-diag|development] [--lumi-mask RUN:LS-RUN:LS,...]
                                [--max-events N] [--threads N] [--name NAME] [--condor] [--process-name NAME]
                                [--conditions-override GT] [--hlt-paths P1,P2,...] [--crab]

  --kind          sample kind (no default); era and global tag come from KINDS below, the tag can be replaced with
                  --conditions-override for comparisons
  --window-scale  windowScalePt in GeV (no default): 0 = definition G (commit 2da1fcd0), 20 = its successor
  --layout        production (default): the definition under the standard names and the counters;
                  production-diag: the same plus the auxiliary table DSAMuonSeg and the diagnostic columns;
                  development: the full layout of the validation (prefixed sets G_*, ref_*, ex_*, rb3_*), not for
                  analysis
  --inputs        MiniAOD files: /store/... (read through xrootd), root://..., or local paths
  --condor        local inputs are transferred by condor: the configuration names them by their base name and the
                  job line lists them for transfer_input_files
  --name          job name; default: the input's identity (base name of the first input, "+N" if more files)
  --process-name  name of the cmsRun process (default NANO); MINIAODSIM written by the SIDM signal chain already has a
                  process NANO, so it needs another name (e.g. SIDMNANO)
  --conditions-override  run with another global tag than the kind's, for comparisons only; the job name gets
                  "_gt-<GT>" appended
  --hlt-paths     trigger filter: only events that fired one of these HLT paths (comma-separated, versions as
                  "_v*") are written (TriggerResultsFilter first on the NANO path). On simulation the generator-weight
                  table also runs on a path of its own, so that the Runs tree (genEventCount, genEventSumw, ...) counts
                  every event read; the skim factor of the sample is then the genWeight sum of the written events
                  over that genEventSumw. Without the option every event is written.
  --crab          configuration for a CRAB task (the pset): no inputs (CRAB sets them), --name required, no job line

Writes DIR/<name>_cfg.py (expanded with edmConfigDump, needs no python of the package at run time). If the job can run
on a condor worker (remote inputs, or --condor), it appends "<name>, <threads>, <memory>, <file to transfer>" to
DIR/<jobs-file> (default jobs.txt) for job.sub; it refuses a name already listed there, and any name whose
<name>_cfg.py exists in DIR (whatever the jobs file). The output file is <name>.root, <name> being --name or the first
input's base name, then the layout, the scale and "_gt-<GT>" with --conditions-override; run_job.sh runs
cmsRun -j <name>_fjr.xml and fails the job unless the events read equal the events written (so a job made with
--hlt-paths runs through CRAB, not run_job.sh).
"""
import argparse
import os
import subprocess
import sys

XRD = "root://cmsxrootd.fnal.gov/"
# era, conditions, data or simulation. Which central NanoAOD each row matches, and what each kind was run on: the
# kinds table of the README.
KINDS = {
    "data2022": ("Run3,run3_nanoAOD_pre142X", "150X_dataRun3_v5", "data"),
    "data2023": ("Run3_2023,run3_nanoAOD_pre142X", "150X_dataRun3_v5", "data"),
    "data2024": ("Run3_2024", "150X_dataRun3_v2", "data"),
    # 2022-23 simulation written by the SIDM signal chain (its MINIAODSIM comes from CMSSW_16_0_10 PAT)
    "mc2022_sidmchain": ("Run3", "130X_mcRun3_2022_realistic_v5", "mc"),
    "mc2022EE_sidmchain": ("Run3", "130X_mcRun3_2022_realistic_postEE_v6", "mc"),
    "mc2023_sidmchain": ("Run3_2023", "130X_mcRun3_2023_realistic_v15", "mc"),
    "mc2023BPix_sidmchain": ("Run3_2023", "130X_mcRun3_2023_realistic_postBPix_v6", "mc"),
    # central 2022-23 MiniAODv4, as central NanoAODv15 reads it (Run3Summer22/22EE/23/23BPix NanoAODv15)
    "mc2022_central": ("Run3,run3_nanoAOD_pre142X", "150X_mcRun3_2022_realistic_v1", "mc"),
    "mc2022EE_central": ("Run3,run3_nanoAOD_pre142X", "150X_mcRun3_2022_realistic_postEE_v1", "mc"),
    "mc2023_central": ("Run3_2023,run3_nanoAOD_pre142X", "150X_mcRun3_2023_realistic_v1", "mc"),
    "mc2023BPix_central": ("Run3_2023,run3_nanoAOD_pre142X", "150X_mcRun3_2023_realistic_postBPix_v1", "mc"),
    # 2024 simulation: central MiniAODv6 and the SIDM chain's MINIAODSIM alike
    "mc2024": ("Run3_2024", "150X_mcRun3_2024_realistic_v2", "mc"),
}
MEMORY = "3200MB"


def package_commit():
    """HEAD of the checkout this script is in, "-dirty" if SIDMNano/ has changes; None if git cannot tell."""
    here = os.path.dirname(os.path.abspath(__file__))
    try:
        c = subprocess.run(["git", "-C", here, "rev-parse", "--short=8", "HEAD"], capture_output=True, text=True, check=True).stdout.strip()
        dirty = subprocess.run(["git", "-C", here, "status", "--porcelain", "--", "SIDMNano"], capture_output=True, text=True, check=True).stdout.strip()
        return c + ("-dirty" if dirty else "")
    except Exception:
        return None


def input_url(path, condor):
    if path.startswith("root://"):
        return path, None
    if path.startswith("/store/"):
        return XRD + path, None
    full = os.path.abspath(path)
    if not os.path.exists(full):
        sys.exit(f"input not found: {path}")
    return ("file:" + os.path.basename(full), full) if condor else ("file:" + full, None)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--kind", required=True, choices=sorted(KINDS))
    ap.add_argument("--window-scale", required=True, type=float)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--inputs", nargs="+", default=[])
    ap.add_argument("--layout", default="production", choices=["production", "production-diag", "development"])
    ap.add_argument("--lumi-mask", default="")
    ap.add_argument("--max-events", type=int, default=-1)
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--name", default="")
    ap.add_argument("--condor", action="store_true")
    ap.add_argument("--process-name", default="NANO")
    ap.add_argument("--conditions-override", default="")
    ap.add_argument("--definition-tag", default="", help="written into the doc strings; default SIDMNano/MiniAODDSA@<git HEAD>")
    ap.add_argument("--jobs-file", default="jobs.txt", help="job list in --out-dir for job.sub (default jobs.txt)")
    ap.add_argument("--hlt-paths", default="", help="trigger filter: comma-separated HLT paths (see above)")
    ap.add_argument("--crab", action="store_true", help="pset of a CRAB task: no inputs, --name required")
    a = ap.parse_args()
    if a.crab and (a.inputs or not a.name or a.condor or a.lumi_mask):
        sys.exit("--crab takes no --inputs, --condor or --lumi-mask (CRAB sets them) and needs --name")
    if not a.crab and not a.inputs:
        sys.exit("--inputs is required (or --crab)")
    a.out_dir = os.path.abspath(a.out_dir)
    if a.window_scale < 0:
        sys.exit("--window-scale must be >= 0")
    era, gt, dm = KINDS[a.kind]
    if a.conditions_override:
        gt = a.conditions_override
    if a.definition_tag:
        tag = a.definition_tag
    else:
        commit = package_commit()
        if commit is None:
            sys.exit("git cannot give the commit of the package: give --definition-tag")
        tag = "SIDMNano/MiniAODDSA@" + commit
    os.makedirs(a.out_dir, exist_ok=True)
    first = os.path.splitext(os.path.basename(a.inputs[0]))[0] if a.inputs else ""
    name = a.name or (first + (f"+{len(a.inputs) - 1}" if len(a.inputs) > 1 else ""))
    name = f"{name}_{a.layout}_ws{a.window_scale:g}" + (f"_gt-{gt}" if a.conditions_override else "")
    urls, transfer = zip(*(input_url(p, a.condor) for p in a.inputs)) if a.inputs else ((), ())
    transfer = [t for t in transfer if t]
    if len(transfer) > 1:
        sys.exit("--condor with more than one local input: copy them to EOS or list them in job.sub")
    jobs_file = os.path.join(a.out_dir, a.jobs_file)
    if os.path.exists(jobs_file) and any(l.split(",")[0].strip() == name for l in open(jobs_file)):
        sys.exit(f"{name} is already listed in {jobs_file}: a second line would run it again over the same output")
    if os.path.exists(os.path.join(a.out_dir, f"{name}_cfg.py")):
        sys.exit(f"{name}_cfg.py exists in {a.out_dir}: a job line may run it; give another --name or --out-dir")

    base = os.path.join(a.out_dir, f"base_{a.kind}_cfg.py")
    tier = "NANOAOD" if dm == "data" else "NANOAODSIM"
    cmd = ["cmsDriver.py", a.kind, "--step", "NANO", f"--{dm}", "--era", era, "--conditions", gt, "--scenario", "pp",
           "--processName", a.process_name, "--datatier", tier, "--eventcontent", tier, "-n", "-1", "--no_exec",
           "--filein", "file:dummy.root", "--fileout", "file:out.root", "--python_filename", base]
    subprocess.run(cmd, check=True, cwd=a.out_dir, stdout=subprocess.DEVNULL)
    text = open(base).read()
    if a.layout == "development":
        ins = ("from SIDMNano.MiniAODDSA.miniaod_dsa_cff import add_lean_diag_tables\n"
               f"process = add_lean_diag_tables(process, windowScalePt={a.window_scale!r}, definitionTag={tag!r})\n")
    else:
        ins = ("from SIDMNano.MiniAODDSA.miniaod_dsa_cff import add_production_tables\n"
               f"process = add_production_tables(process, windowScalePt={a.window_scale!r}, definitionTag={tag!r}, "
               f"diagnostics={a.layout == 'production-diag'})\n")
    paths = [x.strip() for x in a.hlt_paths.split(",") if x.strip()]
    if paths:
        ins += ("from HLTrigger.HLTfilters.triggerResultsFilter_cfi import triggerResultsFilter as _trf\n"
                "process.sidmHLTFilter = _trf.clone(hltResults = cms.InputTag('TriggerResults', '', 'HLT'),\n"
                "    l1tResults = cms.InputTag(''), throw = cms.bool(False),\n"
                f"    triggerConditions = cms.vstring({paths!r}))\n"
                "process.nanoAOD_step.insert(0, process.sidmHLTFilter)\n"
                "for _o in process.outputModules_().values():\n"
                "    _o.SelectEvents = cms.untracked.PSet(SelectEvents = cms.vstring('nanoAOD_step'))\n")
        if dm == "mc":
            ins += ("process.sidmWeightsPath = cms.Path(process.genWeightsTable)\n"
                    "process.schedule.insert(0, process.sidmWeightsPath)\n")
    anchor = "# Add early deletion"
    assert text.count(anchor) == 1
    text = text.replace(anchor, ins + anchor)
    tail = ["", "# ---- job settings ----",
            "process.source.fileNames = cms.untracked.vstring(" + ", ".join(repr(u) for u in urls) + ")",
            f"process.maxEvents.input = {a.max_events}",
            f"process.options.numberOfThreads = {a.threads}",
            "process.options.numberOfStreams = 0"]
    if a.lumi_mask:
        ranges = [r.strip() for r in a.lumi_mask.split(",") if r.strip()]
        tail.append("process.source.lumisToProcess = cms.untracked.VLuminosityBlockRange(" + ", ".join(repr(r) for r in ranges) + ")")
    tail.append("for _o in process.outputModules_().values(): _o.fileName = cms.untracked.string('file:%s.root')" % name)
    tmp = os.path.join(a.out_dir, f"{name}_undumped_cfg.py")
    open(tmp, "w").write(text + "\n".join(tail) + "\n")
    dump = subprocess.run(["edmConfigDump", tmp], check=True, capture_output=True, text=True, cwd=a.out_dir).stdout
    dump = dump[dump.index("import FWCore.ParameterSet.Config as cms\n"):]
    open(os.path.join(a.out_dir, f"{name}_cfg.py"), "w").write(dump)
    os.remove(tmp)
    local = [u for u in urls if u.startswith("file:/")]
    if a.crab:
        print(f"{name}: CRAB pset, output {name}.root")
    elif local:
        print(f"{name}: local input without --condor, no line in {a.jobs_file}; run it with cmsRun -j {name}_fjr.xml {name}_cfg.py")
    else:
        with open(jobs_file, "a") as f:
            # job.sub transfers the fourth field; with nothing to transfer it repeats the configuration
            extra = transfer[0] if transfer else os.path.join(a.out_dir, f"{name}_cfg.py")
            f.write(f"{name}, {a.threads}, {MEMORY}, {extra}\n")
    print(f"{name}: kind {a.kind} era {era} GT {gt} process {a.process_name} windowScalePt {a.window_scale:g} layout {a.layout} tag {tag} "
          f"inputs {len(urls)} lumis {a.lumi_mask or 'all'} max {a.max_events} hlt filter {paths or 'none'}")


if __name__ == "__main__":
    main()
