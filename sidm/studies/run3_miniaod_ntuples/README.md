# Run 3 ntuples from standard MiniAOD

The processor reads EXONanoAOD-format ntuples. Central EXONanoAOD is made from AOD and does not follow the
analysis timeline, while MiniAOD exists for all of 2022 to 2024, data and simulation. This folder holds what makes
ntuples the processor can read from standard MiniAOD (a job reads MiniAOD only, one or several files, and writes one
ntuple), and the configuration of the 2024 production that uses it.

| folder | content |
|---|---|
| [`cmssw/`](cmssw/README.md) | the CMSSW package `SIDMNano/MiniAODDSA` (CMSSW_16_0_10) and the job maker `make_nano_job.py`: the standard NANO step on MiniAOD plus our tables |
| [`s5/crab/`](s5/crab/README.md) | the CRAB tasks of the 2024 data and background production, the per-sample skim factor (`skim_factor.py`) |
| [`s5/`](s5/README.md) | the signal chain that keeps the MINIAODSIM and makes the ntuple in the same job, and the 2024 signal grid run with it on lxplus |
| [`validation/`](validation/closure/README.md) | closure of the production tables against the offline evaluation, records of the conditions and of the comparison with central NanoAODv15, and the list of every branch of a 2024 data, background and signal ntuple (`records/content_2024.txt`) |

Terms used in these folders:
- Window scale: the cross-cleaning inputs are rebuilt by comparing each DSA track with windows of 3 cm by 5 cm around
  the segments of the PF muons. Scale 20, the production setting (`ws20` in file and directory names), widens them
  by 20 GeV / pT for DSA muons below 20 GeV; scale 0 keeps them fixed. Definition G is the fixed-window one, and the
  scripts of `validation/` call the scaled one G2.
- `s5`: the fifth step of the study, the production. The sample tags of the validation tables (T22F, TP1, S1, ...)
  are listed in the Samples table of the study README.

## What the ntuple holds

Every branch, with its type and doc string, is listed in `validation/records/content_2024.txt`; the columns
without a doc string, the trigger bits written more than once and the outputs with no event are described in
`cmssw/README.md` ("Content of a file").

- The standard NanoAOD content, made from MiniAOD. Against the central NanoAODv15 of the same events (one DYto2Mu
  file of each 2022-23 simulation campaign) it differs in 24 to 40 of 1,885 to 2,022 shared branches per file,
  mostly jet tagger scores, areas and masses of up to 5% of the jets.
- `DSAMuon`, made from the DSA tracks that MiniAOD keeps; its kinematic and quality columns are identical to
  EXONanoAOD for all 24,659 DSA muons of two central 2024 simulation samples.
- The inputs of the cross-cleaning cut "all" between DSA and PF muons (`nSegments`, `muonMatch1..5`, outer
  directions), rebuilt, since MiniAOD drops the hits that EXONanoAOD counts them from (`cmssw/README.md`). At scale 20
  the cut takes the same decision as with the AOD-level columns of the same events for 99.35 to 99.82% of the
  selected DSA muons, counted per muon on five 2024 signal files, a central TTALPto2Mu sample and 2024I, 2022F and
  2023D data; the signal reference is EXONanoAOD with its `nSegments` corrected (the central producer counts the DT
  segments twice and the CSC segments not at all).
- Generator particles with their production vertices.
- The Fall17V2 electron identification, muon timing, the PF candidates of AK4 jets, and in `TrigObj` the L2 muons
  of the four trigger paths of the selection (bits 32 to 35). These were added after the closure of `validation/`,
  each leaving the existing columns unchanged (commits 48f26c6a and 698a05df on the fork; d3341b6f, which made the
  displaced PAT muons optional, left all 2,791 branches of a 2024 data file unchanged).

Not made: the dimuon vertex tables and the muon-shower cluster tables, which need the tracker tracks and the muon
rec hits that MiniAOD does not keep. No channel of `sidm/configs/selections.yaml` reads them, but the `vtx_chi2`
cuts select nothing on these ntuples. Also not made, and read by nothing: the electron vertex, `DispJet*` and
`JetCHS` tables.

## Production of 2024

- Data (`Muon0`, `Muon1`, eras C to I) and Summer24 background: CRAB tasks, window scale 20, with a trigger filter
  (the four L2 NoVtx paths of the "pass triggers" cut, or `HLT_Mu37_TkMu27`). Output under
  `/store/group/lpcmetx/SIDM/run3_ntuples/65e6969a_ws20/l2novtx_mu37/`. Only events that fired one of these paths
  are written, so every other trigger bit is biased, and a path missing from a menu passes nothing without an error.
- Normalization: on simulation the Runs tree counts every event read, and `s5/crab/skim_factor.py` gives the
  `skim_factor` of a sample from exactly the files the processor reads. It has to be set in the sample's entry of
  `sidm/configs/ntuples/`, with its `year`: the defaults (1.0 and 2018) normalize a filtered sample too high by the
  inverse of its pass fraction (about 3 for DYto2Mu, far more for samples that pass little). `add_ntuples.py --skim` does
  not apply to these files.
- Data luminosity: from the golden JSON intersected with the lumi sections processed in both `Muon0` and `Muon1`
  (`s5/crab/README.md`); 2024B, PromptReco only, is left out (about 2% of the golden lumi sections).
- Status on 2026-12-15: still running. Tasks with failed or overlong jobs were followed by new tasks over their
  unprocessed files, which write into a second timestamped directory beside the first. The file lists and the data
  luminosity follow when the production ends.
- Signal: 120 points, m(Bs) = 200 to 1000 GeV, no filter, under `/store/user/murtazas/SIDM/run3_signal_miniaod/2024/`.
  Each job wrote three files (MINIAODSIM, EXONanoAOD and the ntuple): a fileset takes the `*_SIDMNANO.root` files.

65e6969a, the definition tag of the data and background production, and b61f9e2e, that of the signal grid, are
commits of the fork murtaza-safdari/SIDM. The producer, the job maker, the CRAB task maker and the job scripts here
are byte for byte those of 65e6969a, whose `SIDMNano/` equals that of b61f9e2e. A new production uses the merge
commit of this folder as its tag (`--def-commit` of `make_crab_tasks.py`).

## Open points

- On data more DSA muons next to a PF muon survive the rebuilt cut than the AOD-level cut: 386 against 345 in
  45,201 events of 2022F (12% more, above the 10% the test allowed) and 308 against 292 in 29,836 events of 2023D.
  Their effect on the background yields has not been measured.
- The processor needs Run 3 changes to select correctly on these ntuples, as on EXONanoAOD: the muon pixel-hit
  column and the photon-ID bitmap (cms-sidm/SIDM pull request 94); the 2024 run periods and corrections, the guard
  for the absent `Muon_dsaMatch*` columns and the photon mass; the MET table (`PFMET`), `Jet_jetId`, the eta-phi
  veto and the MET-filter list of Run 3. `BeamSpot` has no x and y here, which only objects without a stored dxy
  would need.
- Not compared with an AOD-level reference: signal with mean transverse decay lengths of 0.3 and 3 cm, and the
  cross-cleaning of Summer22EE and Summer23BPix simulation.
- For the group: the Fall17V2 electron identification is a Run 2 training without Run 3 support from EGM; the Run 3
  trigger efficiency and b-tag working point are not measured.

The study behind this, with its tests, the 2018 and 2022-23 checks, the alternatives that were tried and the full
list of open points (its section 8), is on the fork at commit 492647a7:
<https://github.com/murtaza-safdari/SIDM/tree/492647a7/sidm/studies/run3_miniaod_ntuples>. The references in
these folders to the study README and to `frozen_test/`, `link_comparison/`, `probes/`, `s4/` and `y2018/` point
there; `production/` in `s5/` is `sidm/studies/run3_signal_validation/v2_census/production/` of the same commit.
