# Records of runs outside the closure

Printouts of the scripts of `..`; `<work>/` stands for the directory of the development jobs' outputs, which are not
in the repository.

## Central 2022-23 simulation (`*_central` settings of `make_nano_job.py`)

One DYto2Mu_MLL-50to120 MiniAODv4 file per campaign, production layout, scale 20, read through xrootd (no file of
these datasets is on FNAL disk), for example

    python3 make_nano_job.py --kind mc2022_central --window-scale 20 --layout production --out-dir jobs --max-events 5000 \
        --name DY2022MiniAODv4 --inputs /store/mc/Run3Summer22MiniAODv4/DYto2Mu_MLL-50to120_TuneCP5_13p6TeV_powheg-pythia8/MINIAODSIM/130X_mcRun3_2022_realistic_v5-v2/2520000/9dd0b7ab-9a22-4699-9fe7-d29a4d99005a.root

| `--kind` | MiniAODv4 input (events run) | central NanoAODv15 file of the same events | branches in common: equal / unequal |
|---|---|---|---|
| mc2022_central | `/store/mc/Run3Summer22MiniAODv4/DYto2Mu.../130X_mcRun3_2022_realistic_v5-v2/2520000/9dd0b7ab-9a22-4699-9fe7-d29a4d99005a.root` (743, all) | `/store/mc/Run3Summer22NanoAODv15/DYto2Mu.../150X_mcRun3_2022_realistic_v1-v3/130000/3b8a5f0a-67ed-4c1d-8f48-bb438a2a7108.root` | 2,022: 1,985 / 37 |
| mc2022EE_central | `/store/mc/Run3Summer22EEMiniAODv4/DYto2Mu.../130X_mcRun3_2022_realistic_postEE_v6-v2/2520000/0c21480a-27ca-4d6c-9ee2-17f819301d7d.root` (first 2,000) | `/store/mc/Run3Summer22EENanoAODv15/DYto2Mu.../150X_mcRun3_2022_realistic_postEE_v1-v4/130000/b25fac14-f097-439e-b54a-5e69bb4d9205.root` | 1,885: 1,859 / 26 |
| mc2023_central | `/store/mc/Run3Summer23MiniAODv4/DYto2Mu.../130X_mcRun3_2023_realistic_v14-v2/2560000/02aafb20-8125-4e96-b8d5-7383556a954f.root` (first 2,000) | `/store/mc/Run3Summer23NanoAODv15/DYto2Mu.../150X_mcRun3_2023_realistic_v1-v3/2560000/ac23d2a4-10d4-48a5-86d2-1cb0fc653843.root` | 1,968: 1,944 / 24 |
| mc2023BPix_central | `/store/mc/Run3Summer23BPixMiniAODv4/DYto2Mu.../130X_mcRun3_2023_realistic_postBPix_v2-v3/2520000/00a2d1e6-c689-4b95-b040-88a954f73f82.root` (first 2,000) | `/store/mc/Run3Summer23BPixNanoAODv15/DYto2Mu.../150X_mcRun3_2023_realistic_postBPix_v1-v3/2560000/6d8af7e1-a697-4690-a80d-9a13d6cb71ed.root` | 1,968: 1,928 / 40 |

(`DYto2Mu...` is `DYto2Mu_MLL-50to120_TuneCP5_13p6TeV_powheg-pythia8`.) Job numbers (exit code, events read and
written, CPU per event, peak memory, table rows): `central_dy_jobs.txt`. The comparisons, `branch_diff.py --list`:
`DY20*_vs_central_NanoAODv15.txt`. Central NanoAODv15 has no DSA table and no `Muon_outerEta/Phi`, so the definition
columns are not compared; there is no reference computed from AOD for these samples.

## Central request configurations

`central_nanoaod_cmsdriver_lines.txt`: the cmsDriver lines of the central NanoAOD requests looked up (data Run2022D,
Run2022F, Run2023C, Run2023D, Run2024D; simulation 2022, 2022EE, 2023, 2023BPix, 2024), fetched through DAS from the
request configuration cache. The lookups for the two DYto2Mu NanoAODv12 datasets (2022, 2023) failed: DAS returned no
request configuration; each is one line in the file.

## The two tags of 2022-23 data

T22F and T23D were made with `150X_dataRun3_v8` (`auto:run3_data` in CMSSW_16_0_10) and again with
`150X_dataRun3_v5` (the tag of central NanoAODv15). `T22F_tag_v8_vs_v5_*.txt`, `T23D_tag_v8_vs_v5_*.txt`: the
definition columns (`definition_diff.py`) and every branch (`branch_diff.py` of commit 3635bbe0, which also lists
branches in one file only: none): equal everywhere.
`conddb_diff_150X_dataRun3_v5_v8.txt`: the two tags differ in two `JetCorrectionsRecord` tags only (labels
`AK4PFchs`, `AK8PFPuppi`).

## Regressions across the code changes

`regression.py` (every branch of the Events tree, events joined on run, lumi, event) between outputs of the same
inputs made with two builds of our producer; each file starts with the builds and the command line:

| file | reference build | new build | result |
|---|---|---|---|
| `regression_S1_ad962585_vs_6c1ed9d5.txt` | ad962585 | 6c1ed9d5 | 2,110 common branches equal; exit 1 for 15 development-only DSA branches in the reference only |
| `regression_S1_6c1ed9d5_vs_dee86fd0.txt` | 6c1ed9d5 | dee86fd0 | PASS |
| `regression_Muon_2022D_h1_ad962585_vs_dee86fd0.txt` | ad962585 | dee86fd0 | 1,842 common branches equal; exit 1 for the same 15 branches |
| `regression_S1_dee86fd0_vs_1a535ab8.txt` | dee86fd0 | 1a535ab8 | PASS |
| `regression_Muon_2022D_h1_dee86fd0_vs_1a535ab8.txt` | dee86fd0 | 1a535ab8 | PASS |

The 15 branches (`cls`, `dispMu*`, `nDTStations`, `nCSCStations`, `rb_outer*`) are development-only columns that
6c1ed9d5 moved into the development layout.
