# CRAB configuration of the 2024 data and background ntuple production from MiniAOD

Configuration of the 2024 production, submitted on 2026-12-13 (66 tasks, tag 65e6969a) after the CRAB test below.
The samples are the 2024 rows of the cost measurement (`../../probes/production_cost/results/sizing.md`): 16 Muon0/Muon1 MINIAOD datasets
(Run2024C-I MINIv6NANOv15; 3.54 billion events in 57,885 files; the A, B and J PromptReco of the measurement are left
out, "Data list" below) and 50
RunIII2024Summer24MiniAODv6 MINIAODSIM datasets (DY, QCD, TT, dibosons; 9.06 billion events in 261,931 files), listed
with their DAS file and event counts in `datasets_2024.txt`.

## Data list

The 16 MINIv6NANOv15 datasets of Muon0 and Muon1, eras C to I: all VALID in DAS on 2026-12-13; Muon1 G and H are
the `-v2` processings (their `-v1` is INVALID); 2024I has two reprocessings, `MINIv6NANOv15-v1` (runs 386478 to
386693) and `MINIv6NANOv15_v2-v1` (386694 to 386951), on disjoint runs, so both are in. Left out, on 2026-12-13:
- Run2024A PromptReco (runs 378919 to 378968; 62 and 51 events): no lumi section in any 2024 certification JSON.
- Run2024J PromptReco (run 387343; 1 and 2 events): no lumi section in any 2024 certification JSON.
- Run2024B PromptReco (runs 378981 to 379391; 4.36 million events in each PD): PromptReco only, there is no
  reprocessing of 2024B; it holds about 2% of the golden lumi sections (5,907 of 287,601), at low instantaneous
  luminosity (360 events per lumi section in Muon0, against 6,094 in C to I).

JSONs: `/cvmfs/cms-griddata.cern.ch/cat/metadata/DC/Collisions24/2026-08-04/` (the same files as `latest/`),
`Cert_Collisions2024_378981_386951_Golden.json` (287,601 lumi sections, 475 runs) and `..._Muon.json` (291,793).

## Data luminosity: requirement for whoever computes it

The luminosity of the data ntuples is computed after the production, from what was processed, not from the golden
JSON as a whole. The lumi mask is the golden JSON intersected with the lumi sections processed in both Muon0 and
Muon1: the `processedLumis.json` of every Muon0 task, merged, intersected with that of every Muon1 task, merged
(`crab report` writes it into each task's `results/`). The two PDs split the events of every lumi section between
them, so a lumi section present in only one of them holds only part of its events; the analysis then applies the
same mask to the events of both PDs. Known gaps on 2026-12-13 (DAS lumi lists of the 16 datasets against the golden
JSON):
- Muon0 run 381164 (era E): 499 of its golden lumi sections are not in `/Muon0/Run2024E-MINIv6NANOv15-v1/MINIAOD`;
  Muon1 has them (Muon0 E has 445 fewer lumi sections than Muon1 E).
- Runs 386615 to 386617 (234 golden lumi sections): in no reprocessed dataset of either PD, only in
  `Run2024I-PromptReco-v1`; not added.
- A few lumi sections per run in further runs, of either PD. Of the 281,662 golden lumi sections of runs 379415 and
  later (eras C to I), 1,470 in 226 runs are in none of the 8 Muon0 datasets and 1,117 in 232 runs in none of the 8
  Muon1 datasets, the two gaps above included.

## Files

- `../../cmssw/make_nano_job.py --crab --name NAME [--hlt-paths P1,P2,...]`: the pset, one per kind (data2024,
  mc2024) and filter. `--crab` leaves the input files to CRAB and writes no job line. `--hlt-paths` puts a
  TriggerResultsFilter on the paths given first on the NANO path, so that only events that fired one of them are
  written; on simulation the generator-weight table also runs on a path of its own, so that the `Runs` tree
  (`genEventCount`, `genEventSumw`, the LHE and parton-shower sums) counts every event read. The path list is the
  parameter; versions are written `_v*`.
- `make_crab_tasks.py`: one CRAB task configuration per dataset of a kind (FileBased splitting, one output file per
  job, no publication, no job logs copied to EOS), or `--summary`, the sizing of every task
  (`results/sizing_l2novtx_mu37.txt`, below). It makes the pset itself with `make_nano_job.py --crab`, with the filter
  chosen on 2026-12-13 for data and simulation alike (`--filter l2novtx_mu37`: the four L2 NoVtx paths of the trigger
  selection OR `HLT_Mu37_TkMu27`, the reference trigger of the efficiency measurement; `--hlt-paths` replaces the
  list). Files per job: per task the largest of 100 and 50 (data) or 400, 200, 100, 50 and 25 (simulation) whose job
  is expected to take at most 20 CPU hours (sizing below): few, large jobs keep the number of output files, and so of
  entries in the group area's file quota, low. `--files-per-job` sets one value for every task. `--def-commit C` (required)
  tags the outputs: the pset's definition tag is `SIDMNano/MiniAODDSA@C` and the output directory `C_ws20`. The script
  stops unless the SIDMNano sources of the release area CRAB ships (`$CMSSW_BASE/src/SIDMNano`) are those of C file by
  file, and `make_nano_job.py` and `make_crab_tasks.py` are those of C, so that C holds the whole configuration chain.
  `--test --total-units N` writes test tasks of N input files under `crabtest/`.
- `pass_fractions_nano.py`: the pass fraction of the filter in one central NanoAODv15 file per simulation sample
  (`results/pass_fractions_mc2024.txt`).
- `disk_replicas.py`: complete disk replicas of the input datasets in Rucio, read-only
  (`results/disk_replicas_2024.txt`).
- `skim_factor.py FILES`: the `skim_factor` of a filtered simulation sample, the `genWeight` sum of the written events
  over the `genEventSumw` of the `Runs` tree. The processor divides the `genWeight` sum of the events it reads by it
  (`scaled_sum_weights` in `sidm/tools/sidm_processor.py`); left at its default of 1.0, a filtered sample is
  normalised too high by the inverse of the pass fraction.
- `trigger_fractions.py`: the pass fractions of the candidate filters in an unfiltered ntuple
  (`results/trigger_fractions.txt`, below).

Making the psets and the tasks: in the environment of a release area built with `../../cmssw/setup.sh` from a
checkout of this repository (the area CRAB ships; `setup.sh` links `SIDMNano/` of the checkout into it), the
configurations of 2026-12-13 were made with

    /cvmfs/cms.cern.ch/common/cmssw-el8 -B /uscms_data -- bash -c 'source /cvmfs/cms.cern.ch/cmsset_default.sh &&
      cd AREA/CMSSW_16_0_10/src && eval $(scramv1 runtime -sh) && cd OUT &&
      python3 CHECKOUT/sidm/studies/run3_miniaod_ntuples/s5/crab/make_crab_tasks.py --kind data --def-commit 65e6969a --out-dir tasks/data &&
      python3 CHECKOUT/sidm/studies/run3_miniaod_ntuples/s5/crab/make_crab_tasks.py --kind mc --def-commit 65e6969a --out-dir tasks/mc'

(AREA, OUT, CHECKOUT: the release area, the output directory, the checkout). 65e6969a is the commit that introduced
this version of `make_crab_tasks.py` and of its inputs `datasets_2024.txt` and `results/pass_fractions_mc2024.txt`;
any later commit with the same SIDMNano sources, `make_nano_job.py`, `make_crab_tasks.py` and inputs passes the check
as well, and a merge that keeps the commit (not a rebase or squash) keeps the tag resolvable. The commands write 16
data tasks (588 jobs) and 50 simulation tasks (2,408 jobs), the psets in `tasks/<kind>/pset/` with the definition tag
`SIDMNano/MiniAODDSA@65e6969a`; all 66 configurations load with `CRABClient.UserUtilities` (`crab-setup.sh`). With
an earlier tag (b61f9e2e, 8076de14, 2d6c381e) or a dataset list other than the committed one the script stops.

Output, at T3_US_FNALLPC (the part after the processed dataset is CRAB's):

    /store/group/lpcmetx/SIDM/run3_ntuples/<def-tag>/<filter>/<data|mc>/2024/<primary dataset>/<processed dataset>/<YYMMDD_HHMMSS>/000N/<name>_<job>.root

with `<def-tag>` = `65e6969a_ws20` (the tagging commit and the window scale). The CRAB test below ran before the tag
was an argument and wrote under `b61f9e2e_ws20/crabtest/`.

## Checks of the filter (2026-12-13, CMSSW_16_0_10, one thread, on an interactive node)

- Data, first 2,000 events of a Run2024G Muon1 file, four-path filter: 96 events written, every one with one of
  the four paths fired, and the same events as those of the unfiltered output of that file that fired one of them.
- DYto2Mu (MLL 50 to 130, powheg, RunIII2024Summer24MiniAODv6), first 1,000 events: 294 written, the same events as
  in the unfiltered output; the `Runs` tree of the filtered output holds `genEventCount` 1,000 and the
  `genEventSumw` of the unfiltered output; `skim_factor.py` gives 0.3158 (1.0000 on the unfiltered output).
- The pilot configuration of `../` regenerated with the changed `make_nano_job.py` (no `--hlt-paths`, no `--crab`) is
  byte-identical to the one the pilot jobs ran.

## CRAB test (2026-12-13)

Two tasks made with `make_crab_tasks.py --test --total-units 4 --files-per-job 2` (filter l2novtx_mu37, the
production pset otherwise, `maxMemoryMB` 3000), submitted at 19:46-19:47 UTC:
`261213_194655:musafdar_crab_crabtest_sidmnano_l2novtx_mu37_Muon1_87872e46` on `/Muon1/Run2024G-MINIv6NANOv15-v2/MINIAOD`
and `261213_194705:musafdar_crab_crabtest_sidmnano_l2novtx_mu37_DYto2Mu_Bin-MLL-50to130_TuneCP5_13p6TeV_powhegMINNLO-pythia_084236c2`
on the DYto2Mu MLL 50 to 130 powheg dataset. All jobs finished at the first attempt; the outputs are under
`/store/group/lpcmetx/SIDM/run3_ntuples/b61f9e2e_ws20/crabtest/l2novtx_mu37/{data,mc}/2024/<primary dataset>/<processed
dataset>/<task time>/0000/`. The DYto2Mu task made 3 jobs, not 2: CRAB gave one of its four files a job of its own.
Events read: from DAS per input file (data) and the `Runs` tree (DYto2Mu); CPU: user plus system time of the job;
RSS: the job's peak (`crab status --json`).

| job | site | files | events read | written | fraction | wall s per file | CPU ms per event | peak RSS MB | output bytes per event read |
|---|---|---|---|---|---|---|---|---|---|
| data 1 | T1_US_FNAL | 2 | 113,691 | 6,235 | 5.48% | 639 | 9.8 | 2,358 | 183 |
| data 2 | T2_ES_CIEMAT | 2 | 150,910 | 8,339 | 5.53% | 908 | 11.4 | 2,479 | 176 |
| DY 1 | T2_BE_IIHE | 2 | 59,427 | 20,384 | 34.30% | 1,354 | 33.0 | 2,087 | 1,114 |
| DY 2 | T2_UK_London_IC | 1 | 25,110 | 8,689 | 34.60% | 1,330 | 44.3 | 2,030 | 1,198 |
| DY 3 | T2_BE_IIHE | 1 | 25,110 | 8,655 | 34.47% | 1,027 | 33.4 | 2,071 | 1,193 |

- The fractions agree with the interactive ones (5.3% and 34.1%, below): 5.51% of 264,601 data events and 34.41% of
  109,647 DYto2Mu events; every written event fired one of the five paths.
- The `Runs` tree of each DYto2Mu output counts every event read (`genEventCount` 59,427, 25,110, 25,110, the events
  of its input files in DAS), and `skim_factor.py` on the three files gives 0.3667 (the generator-weight fraction of
  this filter in the interactive file: 0.368). Every DYto2Mu event has |genWeight| = 2458.78, so the sums depend
  only on the numbers of positive and negative weights; jobs 2 and 3 have equal sums (1,912 negative weights each in
  25,110 events) on disjoint events and lumi sections.
- The per-event CPU is 1.5 to 1.7 times the interactive estimate for data (6.8 ms) and 2 to 3 times the TTto2L2Nu
  cost used for simulation (13.6 ms): DYto2Mu passes the filter three to four times as often. At the measured
  values a data job of 50 files takes about 10 CPU hours, and a simulation job of 100 files 14 to 54 (median 38,
  with the DYto2Mu cost for every simulation sample). This led to the per-task sizing below.
- Memory: the data jobs peaked at 2,358 and 2,479 MB, at the 2,500 MB that CRAB guarantees at every site; the data
  tasks ask for 3,000 MB (CRAB warns that fewer sites may run them; both jobs ran), the simulation tasks for 2,500.

## Pass fractions of the candidate data filters

From the HLT bits of unfiltered ntuples of the study (`results/trigger_fractions.txt`): (a) the OR of the four L2
NoVtx paths, (b) (a) OR `HLT_Mu37_TkMu27`, (c) (b) OR `HLT_IsoMu24`.

| sample | events | (a) | (b) | (c) |
|---|---|---|---|---|
| T24I, Muon0 Run2024I, run 386604 lumi section 223 | 7,900 | 4.38% | 5.29% | 46.6% |
| Muon1 Run2024G, one file (the cost check's) | 10,000 | 4.48% | 5.31% | 51.9% |
| DYto2Mu MLL 50 to 130 powheg 2024 (generator-weight fraction) | 5,000 | 29.7% (32.1%) | 34.1% (36.8%) | 59.5% (63.2%) |

No unfiltered 2024 TTto2L2Nu ntuple of the study was kept, so TT has the four-path fraction of the cost measurement
only (8.6%). Adding `HLT_Mu37_TkMu27` keeps about a fifth more data events than the four paths; adding `HLT_IsoMu24`
keeps about half of all events, close to no filter. Scaled from the measured costs (a filter's cost taken as the
cost of reading plus the pass fraction times the cost of the tables, which gives 0.0058 s for the four paths
against the measured 0.0066), 2024 data take about 6,700 CPU-hours and 0.8 TB with (b) and about 17,500 CPU-hours and
4 TB with (c), against 6,460 and 0.67 TB measured with (a) and 30,200 and 8.1 TB unfiltered. These two are estimates,
not measurements.

## Sizing of the production and the file quota

Cost per event read with the filter: CPU = 5.8 ms + 87 ms x f, output 3.3 kB per written event, f the pass fraction.
The line goes through the CRAB test (data 10.6 ms at 5.5%, DYto2Mu 35.7 ms at 34.4%, means of its jobs) and the
TTto2L2Nu cost measurement (13.6 ms at about 9%); the output per written event is 3.3 kB in both test tasks. f: 5.5%
for data (the test); for each simulation sample the unweighted fraction in the first file (by name) of its central
RunIII2024Summer24NanoAODv15 dataset (the child dataset in DAS with the same processing version; all 50 samples have
one; 776 to 821,000 events per file), from the HLT bits of the five paths, all present in every file
(`results/pass_fractions_mc2024.txt`, generator-weighted fraction beside it). The DYto2Mu MLL 50 to 130 file gives
34.23%, the CRAB test 34.41% on four other files of that dataset.

Totals (`results/sizing_l2novtx_mu37.txt`): data 588 output files, 0.64 TB, 10,400 CPU hours; simulation 2,408 output
files, 2.29 TB, 31,400 CPU hours; together 2,996 files, 2.9 TB and 41,800 CPU hours. Data tasks: all 16 at 100 files
per job, longest expected job 19.7 CPU hours. Simulation tasks: 1 at 400 files per job, 33 at 200, 2 at 100, 13 at 50,
1 at 25 (DYto2Mu-4Jets MLL-50 v3, 558 jobs); longest expected job 19.2 CPU hours. The run-time limits of the tasks
are 1,208 to 2,361 minutes. The group area (`/store/group/lpcmetx` is `/eos/uscms/store/user/lpcmetx`) had 6,435
free file entries of 1,500,000 on 2026-12-13 at 16:47 (`eos quota`, files "exceeded"; 6,769 the same morning) and
155.8 TB of free logical space: the 2,996 planned outputs leave about 3,400 entries (CRAB made 3,568 jobs, last section). The five paths are muon triggers: 12 simulation
tasks pass less than 0.1% of their events (DYto2E, DYto2Tau, QCD below 120 GeV and DYto2Mu below 50 GeV); they are
kept, since the analysis has to show what they contribute.

Each task reads its input where CRAB finds it. In Rucio on 2026-12-13 (`results/disk_replicas_2024.txt`, which also
lists the six data datasets left out since) every block of the 66 datasets has a complete disk replica and none is on
tape only; 65 datasets are complete at a single disk RSE, and DYto2Mu MLL 50 to 130 has 761 of its 765 blocks at
T1_US_FNAL_Disk and the other four complete at other disk RSEs. 33 datasets are complete on FNAL disk and 12 more in
part. Nothing was requested in Rucio.

| kind | sample | processing | pass (weighted) | files per job | jobs | CPU h per job | output TB | disk RSEs with all of it | FNAL disk blocks |
|---|---|---|---|---|---|---|---|---|---|
| data | Muon0 | Run2024C-MINIv6NANOv15-v1 | 5.5% (CRAB test) | 100 | 17 | 17.6 | 0.018 | 3 | 20/20 |
| data | Muon0 | Run2024D-MINIv6NANOv15-v1 | 5.5% (CRAB test) | 100 | 20 | 18.1 | 0.022 | 2 | 46/46 |
| data | Muon0 | Run2024E-MINIv6NANOv15-v1 | 5.5% (CRAB test) | 100 | 28 | 18.2 | 0.031 | 2 | 0/91 |
| data | Muon0 | Run2024F-MINIv6NANOv15-v1 | 5.5% (CRAB test) | 100 | 75 | 17.4 | 0.080 | 2 | 138/138 |
| data | Muon0 | Run2024G-MINIv6NANOv15-v1 | 5.5% (CRAB test) | 100 | 106 | 17.9 | 0.117 | 3 | 210/210 |
| data | Muon0 | Run2024H-MINIv6NANOv15-v1 | 5.5% (CRAB test) | 100 | 17 | 16.9 | 0.017 | 2 | 0/30 |
| data | Muon0 | Run2024I-MINIv6NANOv15-v1 | 5.5% (CRAB test) | 100 | 18 | 16.3 | 0.018 | 2 | 0/63 |
| data | Muon0 | Run2024I-MINIv6NANOv15_v2-v1 | 5.5% (CRAB test) | 100 | 19 | 16.7 | 0.019 | 2 | 82/82 |
| data | Muon1 | Run2024C-MINIv6NANOv15-v1 | 5.5% (CRAB test) | 100 | 17 | 17.6 | 0.018 | 2 | 19/19 |
| data | Muon1 | Run2024D-MINIv6NANOv15-v1 | 5.5% (CRAB test) | 100 | 20 | 18.1 | 0.022 | 2 | 38/38 |
| data | Muon1 | Run2024E-MINIv6NANOv15-v1 | 5.5% (CRAB test) | 100 | 28 | 18.5 | 0.031 | 2 | 25/25 |
| data | Muon1 | Run2024F-MINIv6NANOv15-v1 | 5.5% (CRAB test) | 100 | 73 | 17.9 | 0.080 | 2 | 0/64 |
| data | Muon1 | Run2024G-MINIv6NANOv15-v2 | 5.5% (CRAB test) | 100 | 99 | 19.3 | 0.117 | 2 | 41/41 |
| data | Muon1 | Run2024H-MINIv6NANOv15-v2 | 5.5% (CRAB test) | 100 | 15 | 19.7 | 0.017 | 2 | 9/9 |
| data | Muon1 | Run2024I-MINIv6NANOv15-v1 | 5.5% (CRAB test) | 100 | 18 | 16.7 | 0.018 | 2 | 0/19 |
| data | Muon1 | Run2024I-MINIv6NANOv15_v2-v1 | 5.5% (CRAB test) | 100 | 18 | 17.5 | 0.019 | 2 | 0/23 |
| mc | DYto2E-4Jets_Bin-MLL-10to50_madgraphMLM | -v2 | 0.00% (0.00%) | 200 | 54 | 12.1 | 0.000 | 2 | 360/360 |
| mc | DYto2Mu-4Jets_Bin-MLL-10to50_madgraphMLM | -v2 | 0.17% (0.17%) | 200 | 67 | 11.7 | 0.003 | 1 | 748/748 |
| mc | DYto2Tau-4Jets_Bin-MLL-10to50_madgraphMLM | -v2 | 0.01% (0.01%) | 200 | 64 | 12.5 | 0.000 | 1 | 0/753 |
| mc | DYto2E-4Jets_Bin-MLL-50_madgraphMLM | -v3 | 0.00% (0.00%) | 200 | 64 | 12.6 | 0.000 | 2 | 0/328 |
| mc | DYto2E-4Jets_Bin-MLL-50_madgraphMLM | ext1-v2 | 0.00% (0.00%) | 200 | 43 | 12.0 | 0.000 | 3 | 6/151 |
| mc | DYto2E-4Jets_Bin-MLL-50_madgraphMLM | ext2-v2 | 0.00% (0.00%) | 200 | 46 | 10.1 | 0.000 | 1 | 12/344 |
| mc | DYto2Mu-4Jets_Bin-MLL-50_madgraphMLM | -v3 | 37.07% (37.07%) | 25 | 558 | 10.1 | 0.650 | 2 | 0/461 |
| mc | DYto2Mu-4Jets_Bin-MLL-50_madgraphMLM | ext1-v2 | 37.00% (37.00%) | 50 | 132 | 19.2 | 0.292 | 2 | 154/154 |
| mc | DYto2Mu-4Jets_Bin-MLL-50_madgraphMLM | ext2-v2 | 37.22% (37.22%) | 50 | 207 | 15.5 | 0.372 | 2 | 57/948 |
| mc | DYto2Tau-4Jets_Bin-MLL-50_madgraphMLM | -v5 | 0.08% (0.08%) | 200 | 72 | 12.2 | 0.001 | 2 | 687/687 |
| mc | DYto2Tau-4Jets_Bin-MLL-50_madgraphMLM | ext1-v2 | 0.09% (0.09%) | 200 | 34 | 13.5 | 0.001 | 2 | 95/143 |
| mc | DYto2Tau-4Jets_Bin-MLL-50_madgraphMLM | ext2-v2 | 0.08% (0.08%) | 200 | 42 | 10.6 | 0.001 | 2 | 19/505 |
| mc | DYto2Mu_Bin-MLL-10to50_powhegMINNLO | -v2 | 0.15% (0.19%) | 200 | 28 | 10.4 | 0.001 | 2 | 0/526 |
| mc | DYto2Mu_Bin-MLL-1000to1500_powhegMINNLO | -v2 | 85.05% (85.30%) | 50 | 2 | 12.3 | 0.003 | 2 | 0/54 |
| mc | DYto2Mu_Bin-MLL-130to200_powhegMINNLO | -v2 | 46.22% (48.52%) | 50 | 14 | 14.2 | 0.023 | 2 | 0/212 |
| mc | DYto2Mu_Bin-MLL-1500to2000_powhegMINNLO | -v2 | 87.20% (86.31%) | 50 | 2 | 14.2 | 0.003 | 2 | 42/42 |
| mc | DYto2Mu_Bin-MLL-2000to4000_powhegMINNLO | -v2 | 89.68% (90.20%) | 50 | 2 | 13.5 | 0.003 | 2 | 48/48 |
| mc | DYto2Mu_Bin-MLL-200to400_powhegMINNLO | -v2 | 54.66% (56.70%) | 50 | 4 | 11.8 | 0.005 | 2 | 90/90 |
| mc | DYto2Mu_Bin-MLL-4000to6000_powhegMINNLO | -v2 | 91.63% (92.75%) | 50 | 2 | 17.2 | 0.003 | 2 | 24/24 |
| mc | DYto2Mu_Bin-MLL-400to600_powhegMINNLO | -v2 | 66.52% (66.91%) | 50 | 2 | 14.0 | 0.002 | 2 | 2/33 |
| mc | DYto2Mu_Bin-MLL-50to130_powhegMINNLO | -v2 | 34.23% (36.40%) | 50 | 318 | 15.4 | 0.560 | none (every block on some disk RSE) | 761/765 |
| mc | DYto2Mu_Bin-MLL-6000to13600_powhegMINNLO | -v2 | 91.89% (91.91%) | 50 | 2 | 18.4 | 0.003 | 2 | 23/23 |
| mc | DYto2Mu_Bin-MLL-600to800_powhegMINNLO | -v2 | 74.44% (75.56%) | 50 | 2 | 11.8 | 0.002 | 2 | 45/45 |
| mc | DYto2Mu_Bin-MLL-800to1000_powhegMINNLO | -v2 | 79.26% (80.10%) | 50 | 2 | 14.3 | 0.003 | 2 | 38/38 |
| mc | QCD_Bin-PT-1000_Fil-MuEnriched_pythia8 | -v2 | 7.39% (7.39%) | 200 | 20 | 15.6 | 0.021 | 2 | 0/173 |
| mc | QCD_Bin-PT-120to170_Fil-MuEnriched_pythia8 | -v2 | 0.38% (0.38%) | 200 | 16 | 10.9 | 0.001 | 2 | 134/134 |
| mc | QCD_Bin-PT-15to20_Fil-MuEnriched_pythia8 | -v2 | 0.00% (0.00%) | 200 | 19 | 11.1 | 0.000 | 2 | 0/191 |
| mc | QCD_Bin-PT-170to300_Fil-MuEnriched_pythia8 | -v2 | 0.92% (0.92%) | 200 | 17 | 10.3 | 0.003 | 2 | 154/154 |
| mc | QCD_Bin-PT-20to30_Fil-MuEnriched_pythia8 | -v2 | 0.00% (0.00%) | 200 | 14 | 11.4 | 0.000 | 2 | 136/136 |
| mc | QCD_Bin-PT-300to470_Fil-MuEnriched_pythia8 | -v2 | 2.22% (2.22%) | 200 | 15 | 11.5 | 0.006 | 2 | 0/128 |
| mc | QCD_Bin-PT-30to50_Fil-MuEnriched_pythia8 | -v2 | 0.01% (0.01%) | 200 | 14 | 11.1 | 0.000 | 2 | 0/204 |
| mc | QCD_Bin-PT-470to600_Fil-MuEnriched_pythia8 | -v2 | 3.72% (3.72%) | 200 | 15 | 12.4 | 0.009 | 3 | 132/132 |
| mc | QCD_Bin-PT-50to80_Fil-MuEnriched_pythia8 | -v2 | 0.04% (0.04%) | 200 | 16 | 11.3 | 0.000 | 3 | 153/153 |
| mc | QCD_Bin-PT-600to800_Fil-MuEnriched_pythia8 | -v2 | 4.89% (4.89%) | 200 | 19 | 12.8 | 0.014 | 2 | 205/205 |
| mc | QCD_Bin-PT-800to1000_Fil-MuEnriched_pythia8 | -v2 | 5.97% (5.97%) | 200 | 18 | 13.9 | 0.016 | 2 | 0/133 |
| mc | QCD_Bin-PT-80to120_Fil-MuEnriched_pythia8 | -v2 | 0.14% (0.14%) | 200 | 15 | 10.5 | 0.000 | 2 | 0/168 |
| mc | TTto2L2Nu_powheg | -v3 | 9.52% (9.52%) | 100 | 110 | 16.8 | 0.148 | 3 | 0/81 |
| mc | TTto2L2Nu_powheg | ext1-v2 | 9.53% (9.53%) | 100 | 70 | 11.2 | 0.063 | 2 | 6/151 |
| mc | TTto4Q_powheg | -v2 | 0.28% (0.28%) | 200 | 55 | 14.8 | 0.004 | 2 | 89/89 |
| mc | TTto4Q_powheg | ext1-v2 | 0.29% (0.28%) | 200 | 32 | 10.6 | 0.002 | 2 | 5/119 |
| mc | TTto4Q_powheg | ext2-v2 | 0.27% (0.27%) | 400 | 20 | 17.5 | 0.002 | 2 | 6/225 |
| mc | TTtoLNu2Q_powheg | -v2 | 2.07% (2.06%) | 200 | 56 | 18.6 | 0.033 | 2 | 0/73 |
| mc | TTtoLNu2Q_powheg | ext1-v2 | 2.05% (2.04%) | 200 | 32 | 13.5 | 0.013 | 2 | 6/123 |
| mc | TTtoLNu2Q_powheg | ext2-v2 | 2.10% (2.09%) | 200 | 36 | 11.8 | 0.014 | 2 | 219/219 |
| mc | WW_pythia8 | -v2 | 0.58% (0.58%) | 200 | 9 | 13.0 | 0.001 | 2 | 186/186 |
| mc | WW_pythia8 | ext1-v2 | 0.69% (0.69%) | 200 | 13 | 11.8 | 0.002 | 2 | 7/182 |
| mc | WZ_pythia8 | -v2 | 1.70% (1.70%) | 200 | 5 | 13.2 | 0.002 | 2 | 123/123 |
| mc | WZ_pythia8 | ext1-v2 | 1.75% (1.75%) | 200 | 4 | 12.2 | 0.001 | 3 | 36/36 |
| mc | ZZ_pythia8 | -v2 | 3.27% (3.27%) | 200 | 1 | 12.6 | 0.001 | 2 | 0/58 |
| mc | ZZ_pythia8 | ext1-v2 | 3.61% (3.61%) | 200 | 4 | 15.4 | 0.002 | 2 | 101/101 |

## For the next production

Seen in the 2024 production of tag 65e6969a (66 tasks submitted on 2026-12-13, 22:51-23:00 UTC); to be changed in
`make_crab_tasks.py` before the next one, not for the running tasks, whose tag labels them:
- Jobs are counted per file block. CRAB's FileBased splitting does not merge files of different blocks into one
  job, so each block contributes ceil(files in the block / files per job) jobs. The sizing above divided the files of
  a dataset as a whole: CRAB made 3,568 jobs where 2,996 were planned (593 against 588 in data, 2,975 against 2,408 in
  simulation; up to 58 more in one task, DYto2Mu-4Jets MLL-50 ext2), and so as many more output files. The sizing has
  to take the block sizes from DAS (`file,block dataset=...`) and count per block.
- Simulation memory: 3,500 MB, or per sample. The 2,500 MB requested was taken from DYto2Mu, which peaked at 2.1 GB in
  the CRAB test. In the first hour (memory of 2,842 simulation jobs, `crab status --long`) the main datasets of the
  three TT samples ran at 2.4 to 2.7 GB in most jobs (median 2,513 MB in TTto2L2Nu `-v3`, 2,675 MB in TTto4Q `-v2`,
  2,638 MB in TTtoLNu2Q `-v2`, at all their sites), while their `ext` datasets stayed below 2.2 GB; one job of
  DYto2Mu-4Jets MLL-50 `ext1` reached 3,750 MB; all 15 QCD tasks stayed below 2,270 MB (median 1.7 to 2.1 GB). Jobs
  above 2,500 MB were killed with exit code 50660 at T2_CH_CERN and T2_US_Vanderbilt (some at 2.1 to 2.4 GB in CRAB's
  record), and ran on at other sites. What makes the main TT datasets heavier was not looked into. Data jobs stayed
  below 2,470 MB, within their 3,000 MB.
- CPU per event read: the finished jobs of ten simulation tasks after about 5 h (0.7 to 9.6 million events read
  per task) give 9.9 ms + 68 ms x f (unweighted fit), against the 5.8 ms + 87 ms x f of the sizing: within 13% at
  f = 0.37 to 0.67 (DYto2Mu), but 1.3 to 1.8 times the line at f below 10% (WW, ZZ, QCD, TT, DYto2E; wall time 1.1
  to 1.5 times the CPU). The run-time limit of a task is twice its expected CPU, so the full-size jobs of about 18
  to 31 low-f simulation tasks (200 or 400 files per job) may reach it. The next sizing should use the fitted line
  and a wall-time margin of its own.

`../../cmssw/run_job.sh` is unchanged: it still fails a job that writes fewer events than it reads, which a filtered
job does, but CRAB jobs do not use it.
