# miniaod_pilot: 2024 signal chain with the MINIAODSIM kept and the SIDM ntuple made in the same job

Pilot of a signal production that keeps the MINIAODSIM and runs our MiniAOD ntuple producer (`../cmssw/`) on it in
the same condor job, so that signal, data and background share one ntuple definition (section 7, item 3, of the
study README). Four 2024 points of `production/reduced_points.txt`, 9 jobs.

- `chain_job_miniaod_pilot.sh`: copy of `../s4/chain_job_keep_tiers.sh` with a mode `TEST=3` (8th argument). Steps
  1 to 4 run as in `TEST=2` (step 4, PAT,NANO:@EXO in CMSSW_16_0_10, writes `step4_mini.root`); the AODSIM is not
  uploaded. A step 5b, after the flattening of the EXONano, unpacks the release area of `cmssw_area.tgz` into
  `sidmnano_area/` (apart from step 4's release area), links `step4_mini.root` into `sidmnano_run/` and runs
  `sidmnano_production_ws20_cfg.py` there. The sanity check then also requires the same number of events in GEN-SIM,
  MINIAODSIM, EXONano and the ntuple, a `Runs` tree in the ntuple and its production columns (`nDSAMuon`,
  `DSAMuon_nSegments`, `DSAMuon_muonMatch1..5`, `Electron_mvaFall17V2noIso_WPL`, `Muon_numberOfValidPixelHits`, the
  AK4 PF-candidate columns `nJetPFCand`, `JetPFCand_jetIdx`, `JetPFCand_pfCandIdx`, `PFCand_puppiWeight`,
  `puppiWeightNoLep`, `fromPV`, `dz`, `d0`, the 20 `Muon_`/`DSAMuon_` `time*` and `rpcTime*` columns, `nTrigObj`,
  `TrigObj_filterBits`, `genWeight`, `GenPart_vx`); it fails the job otherwise, before any upload (line `SANITY3`
  of the job's output). Every cmsRun step runs under `/usr/bin/time -v`, whose CPU (user + system), wall time and
  peak RSS are added to the step's `STEPSTAT` line (the framework job report of the ntuple step has no timing: its
  configuration has no Timing service). `DISKSTAT` lines give the size of the scratch directory after each step and
  its peak, sampled every 20 s. The modes 0 to 2 are unchanged apart from the `/usr/bin/time` wrapper and the
  `DISKSTAT` lines.
- `s5.sub`: submit file with the resources and container of `production/prod_v2_2024.sub` (4 cores, 9,500 MB,
  4 GB of disk), `max_retries = 2`, `priority = 15`, `+SIDMCampaign = "miniaod_pilot"`. Its queue rows give the
  points, the events per job (`NEV`) and the chunk names.
- `check_s5.sh [CLUSTERS] [SCHEDD] [SUBMIT_DIR]`: read-only. Per queue row: the condor state, the events of the three
  files on EOS (ROOT through xrootd) and the job's `SANITY3` line. Exit 0 when every job completed with exit code 0,
  the three files hold `NEV` events each and the `SANITY3` line reports no missing column. Runs on an el9 node.
- `closure.sh WORK_AREA AREA_TGZ OUT_DIR EOS_BASE...` (inside el8): for a pilot chunk, makes the ntuple again from its
  MINIAODSIM with the same settings through `../cmssw/run_job.sh`, and compares it with the job's ntuple
  (`compare_ntuples.py`: every branch of `Events`, events matched by run, lumi section and event number).

Jobs (`JOBIDX` p000, p001: 500 events; p010: 1,000 events, the size of the column chunks j040 to j119):

| point | chunks |
|---|---|
| `4Mu_500GeV_0p25GeV_0p4mm` | p000, p001, p010 |
| `4Mu_200GeV_5p0GeV_20p0mm` | p000, p001 |
| `2Mu2E_1000GeV_0p25GeV_0p2mm` | p000, p001 |
| `2Mu2E_200GeV_1p2GeV_4p8mm` | p000, p001 |

Output layout, under `root://cmseos.fnal.gov//store/group/lpcmetx/SIDM/run3_samplegen/miniaod_pilot/2024/<NAME>/`:

    <NAME>_2024_<JOBIDX>_MINIAODSIM.root
    <NAME>_2024_<JOBIDX>.root             (flat EXONanoAOD)
    <NAME>_2024_<JOBIDX>_SIDMNANO.root    (our ntuple, uploaded last)

A chunk is complete when the ntuple is there; a job finds it at start and then exits without running.

The output base is the 9th argument of the job script (`TEST=3` only; a `/store` path, default
`/store/group/lpcmetx/SIDM/run3_samplegen/miniaod_pilot`, the pilot's, which `s5.sub` uses). The full 2024 grid
wrote to `/store/user/murtazas/SIDM/run3_signal_miniaod` (decided 2026-12-13: the group area has too few free file
entries; last section), i.e. `arguments = ... $(JOBIDX) 3 /store/user/murtazas/SIDM/run3_signal_miniaod`. Gridpacks are read from
`run3_samplegen/gridpacks/` whatever the output base. The pilot jobs ran the script before this argument existed;
their output paths are those of the default.

## Producer release area and configuration

Built from this checkout at b61f9e2e, the commit whose `SIDMNano/` the jobs ran (no file under `SIDMNano/` changed
after it):

    /cvmfs/cms.cern.ch/common/cmssw-el8 -B /uscms_data -- bash ../cmssw/setup.sh AREA
    bash ../cmssw/make_tarball.sh AREA cmssw_area.tgz                     # 0.8 MB; 12 MB unpacked

and, inside that area's environment, in a directory holding an empty file `step4_mini.root` (`--condor` names a
local input by its base name, and the script checks that it exists):

    python3 ../cmssw/make_nano_job.py --kind mc2024 --window-scale 20 --process-name SIDMNANO --layout production \
      --condor --name sidmnano --out-dir cfg --inputs step4_mini.root

which writes `cfg/sidmnano_production_ws20_cfg.py` (reads `file:step4_mini.root`, writes
`sidmnano_production_ws20.root`, one thread, all events; definition tag `SIDMNano/MiniAODDSA@b61f9e2e`) and a line in
`cfg/jobs.txt` that is not used. The one configuration serves every job.

Submission: from a directory holding `s5.sub`, `chain_job_miniaod_pilot.sh`, `cmssw_area.tgz` and
`sidmnano_production_ws20_cfg.py`, with `logs/`, `cksum/` and `faillog/` created, and `X509_USER_PROXY` set.

## The 2024 grid (lxplus, submitted 2026-12-14)

`lxplus/sig24_prod.sub` ran `chain_job_miniaod_pilot.sh` (this folder, unchanged) in mode `TEST=3` on the CERN
condor pool over the rows of `lxplus/rows.txt`, written by `lxplus/make_rows.py` from the job lists of the private
2024 EXONanoAOD signal production (same points, events per job and chunk names) without m(Bs) = 100 and 150 GeV, that is m(Bs) = 200, 500, 800 and 1000 GeV, 120 points, 3,264 jobs, 2,592,000 events.
Producer area as above (b61f9e2e). Outputs, three files per job as in the pilot, under
`/store/user/murtazas/SIDM/run3_signal_miniaod/2024/<NAME>/`. The signal ntuples carry no trigger filter: every
generated event is written.

Outcome: every job ended with exit code 0. Eleven attempts failed and succeeded on retry (one eviction, ten
`FallbackFileOpenError` on premixed pileup files that CERN EOS could not open at the time). The 9,792 output files
match the checksum and size recorded by their jobs, apart from the three files of one job whose recorded attempt
had found them already written; those three each hold the job's 1,000 events.

A job whose ntuple is already in the output directory exits without running, whatever made it: a rerun with a changed
producer needs a new output base. The header comment of `chain_job_miniaod_pilot.sh` describes the chain it was
copied from; mode `TEST=3` is as described at the top of this file. The files in `lxplus/` record the run (the
proxy and output paths are those of the submitter).
