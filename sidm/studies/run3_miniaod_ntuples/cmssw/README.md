# SIDM DSA muon tables from MiniAOD (SIDMNano/MiniAODDSA)

NanoAOD from MiniAOD with the columns the SIDM cross-cleaning cut "all" reads (`sidm/definitions/cuts.py`): per DSA
muon the segments shared with the PF muons and the segment count, and the outer directions of DSA and PF muons. The
central EXO tables compute these from the TrackExtras and hits of the tracks, which MiniAOD does not keep; this
package computes them from what MiniAOD keeps (track parameters and covariance, hit patterns, the PAT muons' chamber
and segment matches).

## Build

CMSSW_16_0_10, `el8_amd64_gcc13`, inside the el8 container:

```
/cvmfs/cms.cern.ch/common/cmssw-el8 -B <the disk you work on> -- bash setup.sh WORK_AREA
```

`setup.sh` creates `WORK_AREA/CMSSW_16_0_10` (`WORK_AREA` is required), links
`SIDMNano/MiniAODDSA` from this directory into `src/` and runs `scram b`.

## Package

- `plugins/MiniAODDSAMuonTableProducer.cc`: the DSA muon table (one row per `displacedStandAloneMuons` track).
- `plugins/MiniAODMuonExtendedTableProducer.cc`: the PF muon extension (copy of the central
  `MuonExtendedTableProducer` with the outer direction rebuilt).
- `interface/GeometricMatchTools.h`: segment counts from the hit pattern, propagation to chambers, the window, the
  outer direction. `interface/MuonSegmentTools.h`, `interface/DiagnosticsV2Tools.h`: development and diagnostic
  columns.
- `plugins/ArbitratedLinkTableProducer.cc`, `python/arbitrated_links_cff.py`: links of the DSA tracks to prompt PF
  muons by segment identity and arbitration, written as the tables `DSAArb` and `DSAArbPair` for the comparison of
  overlap-removal methods ([`../link_comparison/`](https://github.com/murtaza-safdari/SIDM/blob/492647a7/sidm/studies/run3_miniaod_ntuples/link_comparison/README.md)). Development only: not in the
  production content, not read by the analysis.
- `python/miniaod_dsa_cff.py`: `add_production_tables(process, windowScalePt, definitionTag, diagnostics=False)`, the
  production content, which includes `add_analysis_columns` (the electron, timing and PF-candidate columns of the
  next section); `add_lean_diag_tables`, `add_miniaod_dsa_tables`: development layouts used in the validation.

## The definition and its parameters

For every DSA track and each of the first five PF muons of the event (as in the central producer):
- `nDTSegments` = DT stations with valid hits; `nCSCSegments` = sum over CSC stations of ceil(valid CSC hits / 6);
  `nSegments` = their sum (hit pattern of the DSA track).
- A segment match of the PF muon is shared when the DSA track, propagated from its reference point (stepping helix,
  along momentum) to that chamber, lies within |dx| < 3 cm x s and |dy| < 5 cm x s of it, in a station where the DSA
  track has valid hits of that subdetector; s = max(1, `windowScalePt` / pT of the DSA muon). A DT segment without a
  phi (z) projection is not tested in x (y); a failed propagation is never shared. `muonMatchN` is the number of
  chambers with a shared segment; slots are sorted by count, then by PF muon index, both downwards, and padded with
  -1.
- Outer directions: the momentum direction of the propagated track at the outermost station layer with valid hits
  (DSA track; for the PF muon the global track, else standalone, else tuneP; tracker layer if it has no muon hits).

| parameter (module) | values |
|---|---|
| `windowScalePt` (DSA table) | **20: the pT-scaled windows (the 3 cm by 5 cm windows widened by 20 GeV / pT below 20 GeV), the definition of the production**; 0: the fixed windows (3 cm by 5 cm, commit 2da1fcd0), kept for comparison |
| `layout` (both) | `production` (set by `add_production_tables`), `full` (development) |
| `definitionTag` (both) | written into the doc strings; the job script sets `SIDMNano/MiniAODDSA@<commit>`, the HEAD of the checkout that ran `make_nano_job.py` at configuration time ("-dirty" if `SIDMNano/` has changes), not a hash of the compiled library in the tarball |
| `writeAux`, `writeDiagnosticsV2` | off in production; `diagnostics=True` turns both on |

The window half-widths (3, 5 cm), the CSC count (`ceil6`) and the hit-station requirement are parameters of the module
too; they are part of the definition and are not meant to be changed.

## Running: the job script

`make_nano_job.py` writes one expanded configuration per job; era and global tag come from its table of sample types (`--kind`),
and the window scale must be given:

| kind | era list | global tag | run on |
|---|---|---|---|
| data2022 | `Run3,run3_nanoAOD_pre142X` | `150X_dataRun3_v5` | development: Muon_2022D (22,065 events); test: T22F (Run2022F, 45,201) |
| data2023 | `Run3_2023,run3_nanoAOD_pre142X` | `150X_dataRun3_v5` | development: Muon0_2023C (23,556); test: T23D (Run2023D, 29,836) |
| data2024 | `Run3_2024` | `150X_dataRun3_v2` | development: Muon0_2024D (run 380624, lumis 616-617); test: T24I (run 386604, lumi 223) |
| mc2022_sidmchain / mc2022EE_sidmchain | `Run3` | `130X_mcRun3_2022_realistic_v5` / `..._postEE_v6` | development: era_2022 / era_2022EE (the signal production's 200-event file of that era), also run through the job script |
| mc2023_sidmchain / mc2023BPix_sidmchain | `Run3_2023` | `130X_mcRun3_2023_realistic_v15` / `..._postBPix_v6` | development: era_2023 / era_2023BPix (the signal production's 200-event file of that era), also run through the job script |
| mc2022_central | `Run3,run3_nanoAOD_pre142X` | `150X_mcRun3_2022_realistic_v1` | one DYto2Mu Run3Summer22MiniAODv4 file (743 events) |
| mc2022EE_central | `Run3,run3_nanoAOD_pre142X` | `150X_mcRun3_2022_realistic_postEE_v1` | one DYto2Mu Run3Summer22EEMiniAODv4 file (2,000 events) |
| mc2023_central | `Run3_2023,run3_nanoAOD_pre142X` | `150X_mcRun3_2023_realistic_v1` | one DYto2Mu Run3Summer23MiniAODv4 file (2,000 events) |
| mc2023BPix_central | `Run3_2023,run3_nanoAOD_pre142X` | `150X_mcRun3_2023_realistic_postBPix_v1` | one DYto2Mu Run3Summer23BPixMiniAODv4 file (2,000 events) |
| mc2024 | `Run3_2024` | `150X_mcRun3_2024_realistic_v2` | development: S1 (300), TTALPto2Mu ctau 100 mm (3,973) and 1000 mm (4,178), the SIDM chain's 2024 samples; test: TTALPto2Mu ctau 1000 mm other lumis (T1000), five SIDM chain samples (TP1, TP2, TA1, TA2, TB1) |

Use the `*_sidmchain` values only for MINIAODSIM written by the SIDM signal production, and the `*_central` values
for central 2022-23 MiniAODv4. Any MINIAODSIM written by the signal chain (CMSSW_16_0_10 PAT, process `NANO`), `mc2024` included,
needs `--process-name SIDMNANO`. The `*_central` era lists and tags are those of the central NanoAODv15 of each
campaign (cmsDriver lines of the request configurations, `../validation/records/`).

Data tag: the test and every earlier 2022-23 data run of the study used `auto:run3_data`, which is `150X_dataRun3_v8`
in CMSSW_16_0_10; `data2022` and `data2023` now use `150X_dataRun3_v5`, the tag of central NanoAODv15. The two tags differ in two
jet-correction records only (`conddb diff`, `../validation/records/`), and T22F and T23D made with either tag are
equal in every branch.

What was compared in the test of `../frozen_test/`: the decisions of the offline evaluation script (the evaluator)
`../frozen_test/tools/g2_make.py`, run on the output of the diagnostic build at d8734740, against a reference
computed from AOD (the central algorithm on the hits, for the same events). Each of the nine test samples has a reference
(`../frozen_test/samples/refs.txt`): private LLPNanoAOD of the same AOD for T22F and T23D; AOD jobs of this package
for T24I and T1000; the chain's EXONanoAOD of the same job, with `nSegments` recomputed as
`nDTSegments + ceil(trkNumCSCHits / 6)`, for TP1, TP2, TA1, TA2 and TB1. The comparison of the production layout with the
evaluator is in `../validation/closure/README.md`: its tables (development and test samples, the era files of the
`*_sidmchain` settings) all have 0 differing muons. The evaluator recomputes only the ten match slots offline,
from the residuals of the auxiliary table; its `nSegments` and the DSA and PF outer directions are copies of the
columns of the diagnostic build (d8734740), so for these three the comparison is between the production layout and
that build, not an offline calculation. The `mc2022_central` and `mc2023_central` settings were compared after the
test with the hit-based columns of the private LLPNanoAOD, on 18 file pairs of central MiniAODv4 (section 8 of the
study README). Never compared with a reference computed from AOD: `mc2022EE_central` and `mc2023BPix_central`
(checked against the central NanoAODv15 of the same events only, which has no hit-based DSA columns).

`../frozen_test/README.md` for the tags and their roles, `../frozen_test/signal_chain/` for the chain,
`../frozen_test/tools/g2_make.py` for the evaluator.

Inside the CMSSW environment:

```
python3 make_nano_job.py --kind mc2024 --window-scale 20 --out-dir jobs --inputs /store/mc/.../MINIAODSIM/.../file.root
python3 make_nano_job.py --kind mc2023_sidmchain --window-scale 20 --process-name SIDMNANO --out-dir jobs --inputs SIDM_..._MINIAODSIM.root
python3 make_nano_job.py --kind data2024 --window-scale 20 --out-dir jobs --inputs /store/data/.../MINIAOD/.../a.root /store/data/.../b.root
python3 make_nano_job.py --kind data2022 --window-scale 0 --out-dir jobs --lumi-mask 357900:1-357900:50 --inputs ...   # fixed windows, for comparison
cmsRun -j jobs/<name>_fjr.xml jobs/<name>_cfg.py
```

Options: `--layout production|production-diag|development`, `--lumi-mask RUN:LS-RUN:LS[,...]`, `--max-events`,
`--threads`, `--name`, `--process-name`, `--conditions-override` (another tag, for comparisons only; the job name gets
`_gt-<GT>`), `--definition-tag`, `--jobs-file`, `--condor` (a local input is transferred by condor), `--hlt-paths`
(trigger filter, below), `--crab` (the pset of a CRAB task: no inputs, `--name` required, no job line;
`../s5/crab/README.md`). The output is
`<name>.root`; `<name>` is `--name` or the first input's base name (`+N` for N more files), then the layout, the scale
and the `_gt-<GT>` suffix. A job a condor worker can run (remote inputs, or `--condor`) gets a line in
`jobs/jobs.txt` (or the `--jobs-file`); a name already listed there, or one whose `<name>_cfg.py` exists in
`--out-dir`, is refused, so that a rerun does not overwrite a configuration a job line runs or queue a job over an
existing output. Without `--hlt-paths` every event is written. With `--hlt-paths P1,P2,...` (versions as `_v*`) a
TriggerResultsFilter first on the NANO path writes only the events that fired one of the paths, and on simulation the
generator-weight table also runs on a path of its own, so that the `Runs` tree counts every event read (`genEventCount`,
`genEventSumw`, ...); the skim factor of the sample is then the `genWeight` sum of the written events over that
`genEventSumw` (`../s5/crab/skim_factor.py`). `run_job.sh` fails a job that writes fewer events than it reads, so a
filtered configuration runs through CRAB (`../s5/crab/`), not through `job.sub`.

Condor: `bash make_tarball.sh <work_area> cmssw_area.tgz` makes the tarball of the built release area (without `tmp/`,
with the package directories copied), then, from a directory holding `jobs/` and `out/logs/`, with your grid proxy in
`X509_USER_PROXY` (`export X509_USER_PROXY=<your proxy file>`):

    condor_submit job.sub cfgdir=jobs outdir=out area=cmssw_area.tgz

The tarball can have any name; a job list written with `--jobs-file` is submitted with `jobs=<file>` (default
`jobs.txt`). `run_job.sh` runs `cmsRun -j` and fails the job unless the events read equal the events written; a failed
job returns `<name>.failed` (exit code 4 if the tarball cannot be unpacked or the release area entered) and its log,
never a `<name>.root`. An output with 0 events (a lumi mask can leave a file empty) is returned as a good file, with
"WARNING: 0 events read" in its log: `zgrep -l "WARNING: 0 events read" out/*.log.gz` lists such jobs.

Splitting an input that is too large for the condor input sandbox: `cmsRun copy_events_cfg.py inputFiles=<local file>
outputFile=file:<part>.root skip=N max=M` per part, then `../validation/parts_check.py <evaluator or reference>
<part outputs>` checks that the parts hold every event once.

## Output (production layout)

Standard NANO of the release and era, plus:
- `DSAMuon_*`: the kinematics of the central simple table (pt, eta, phi, charge, dxy, dz, chi2, ...), hit-pattern and
  impact-parameter columns (`trkNum*Hits`, `trkNumPlanes`, `dzPV*`, `dxyPV*`, `ip3DPV*`, `displacedID`), and the
  definition under the standard names: `nSegments`, `nDTSegments`, `nCSCSegments`, `muonMatch1..5`,
  `muonMatch1..5idx`, `outerEta`, `outerPhi`. The central algorithm's hit-based columns are not written.
- `Muon_*`: the central PF muon extension (simple and C++ tables of the EXO customisation) with `outerEta/outerPhi`
  replaced by the rebuilt direction; one `Muon_jetIdx` (the standard one). The extension includes
  `Muon_numberInnerHitsMissing`, which is 0 also for a muon without an inner track: read it for tracker or global
  muons only.
- MC: the generator vertex and momentum precision of the EXO customisation (`GenPart_vx`, `px`, ...); `genWeight`,
  LHE and parton-shower weights and the `Runs` tree as in standard NANO.

Added on 2026-12-07 at the analysis's request (`add_analysis_columns`, and the DSA timing in the producer). Apart
from `PFCand` and `FatJetPFCand` (below), none of them changes a column written before
(`../probes/analysis_columns/`):
- `Electron_mvaFall17V2Iso`, `Electron_mvaFall17V2noIso` (scores) and their `_WP80`, `_WP90`, `_WPL` flags, under the
  names of Run 2 NanoAOD and of the 2018 LLPNanoAOD. The Run 3 NANO step computes them as user data of the electrons
  but writes only the Run 3 identification (`mvaIso`, `mvaNoIso` with `_WP80` and `_WP90`, `mvaHZZIso`,
  `mvaIso_WPHZZ`), as does EXONanoAOD. Fall17V2 is a Run 2 training; EGM gives no Run 3 support or
  scale factor for it.
- `Muon_timeAtIpInOut`, `timeAtIpInOutErr`, `timeAtIpOutIn`, `timeAtIpOutInErr`, `timeNDof`: the time of the PF muon
  from DT and CSC combined (`reco::MuonTime`, ns; 0 when `timeNDof` is 0); `Muon_rpcTime*`: the same from RPC. The two out-in RPC columns
  are 0 for every muon: the reconstruction does not fill them (`MuonTimingFiller.cc`).
- `DSAMuon_time*`, `DSAMuon_rpcTime*`: the same columns for the displaced PAT muon linked to the DSA track by its
  standalone track (the DSA track itself carries no time); -999 and `timeNDof` = -1 when no displaced PAT muon is
  linked.
- The PF candidates of the AK4 PUPPI jets of the `Jet` table (pt > 15 GeV), through the option of standard NANO for
  them (`SaveAK4JetConstituents` in `PhysicsTools/NanoAOD/python/jetConstituents_cff.py`). They go into the `PFCand`
  table, which standard NANO fills with the constituents of the AK8 jets above 170 GeV with |eta| <= 2.5; the table
  is then ordered differently, and `FatJetPFCand_pfCandIdx` points into the new order. `FatJetPFCand` also gains
  the pairs of forward AK8 jets (|eta| > 2.5) with those of their candidates that are AK4 constituents, which
  standard NANO leaves out (14 of 1,492 pairs in 300 events of 2024 data). `JetPFCand` has one row per AK4 jet and candidate
  (`JetPFCand_jetIdx`, `JetPFCand_pfCandIdx`). `PFCand_pt` and `PFCand_mass` are weighted with the PUPPI weight;
  we add `PFCand_puppiWeight`, `puppiWeightNoLep`, `fromPV` (0 to 3: no, loose, tight, fit association with the
  leading vertex) and the impact parameters `dz`, `d0` (-999 for candidates without track details). The b-tagging
  option `custom_btv_cff.addPFCands` writes the same candidates in a second table with b-tagging features per jet
  and candidate; it costs about three times as many bytes (`../probes/analysis_columns/`).

Added on 2026-12-08 (`add_analysis_columns`): the HLT muons that passed the last filter of one of the four paths of
the trigger selection (`TRIGGER_PATHS`: `DoubleL2Mu23NoVtx_2Cha`, `DoubleL2Mu25NoVtx_2Cha_Eta2p4` and their
`CosmicSeed` versions, the cut `pass triggers` of the processor), in `TrigObj` with `id` 13 and one bit of
`TrigObj_filterBits` per path, 32 to 35 in that order. They are L2 muons reconstructed without the vertex constraint
(`hltL2MuonCandidatesNoVtx`, and `hltL2MuonCandidatesNoVtxMeanTimerCosmicSeed` for the cosmic-seeded paths), which
the muon selection of standard NANO (L3 muons) leaves out, as does EXONanoAOD. No column outside `TrigObj` changes.
As for every `TrigObj` row, objects of the same `id` closer than ΔR = 0.001 share one row, with the kinematics of
the first and the bits of both: an L2 muon on top of an L3 muon adds its bits to the L3 row, and two L2 muons that
close give one row (`../probes/trigger_objects/`).

Every definition column says in its doc string what it is, including the window, the scale and the definition tag, and
the configuration is stored in the file (`ParameterSets` tree; `../validation/read_definition.py FILE.root` prints the
parameters of the DSA table).

## Counters

| column | meaning |
|---|---|
| `DSAMuon_outerStatus` | 0: outer direction found; 1: propagation failed (`outerEta/Phi` = -999, the outer dR is then about 1000): the outer-direction clause cannot remove the muon; the all-segments clause still can |
| `DSAMuon_nPropFailNear` | chambers of PF muons within dR < 0.5 of the DSA muon (directions at the reference point), in stations with DSA hits, whose propagation failed (those are never shared) |
| `Muon_outerStatus` | 0: outer direction found; 1: none (`outerEta/Phi` = -5) |
| `Muon_nDupChamber` | chambers that appear in more than one chamber match of the PF muon (each counts once) |

## Content of a file

`../validation/content.py FILE ...` lists every branch of the Events tree with its type and doc string;
`../validation/records/content_2024.txt` is its printout for one ntuple each of 2024 data (Muon0 2024C), background
(TTto2L2Nu) and signal (the 2024 grid), and for one output with no event. Apart from the counters `n*` and
`LHEReweightingWeight`, the only columns without a doc string are those of the PF muon extension and the impact
parameters of the DSA table, which our producers write as the central EXO producers do.

`Muon_*` (the track is the global track, else the standalone track, else the tuneP best track; PV is the first
vertex of `offlineSlimmedPrimaryVertices`):

| column | content |
|---|---|
| `trkPt`, `trkPtErr` | pT of the track and its error |
| `normChi2` | χ²/ndof of the track |
| `trkNumPlanes`, `trkNumHits`, `trkNumDTHits`, `trkNumCSCHits` | muon stations with valid hits, and valid muon, DT and CSC hits, of the track |
| `trkNumPixelHits`, `trkNumTrkLayers` | never filled: -1 for every muon. The counts of the inner track are `numberOfValidPixelHits` and `trackerLayersWithMeasurement` |
| `dzPV`, `dzPVErr` | dz of the track to the PV; the error adds the track and PV errors in quadrature |
| `dxyPVTraj`, `dxyPVTrajErr` | transverse impact parameter of the track at its closest approach to the PV |
| `dxyPVSigned`, `dxyPVSignedErr` | the same, signed along the muon momentum |
| `ip3DPVSigned`, `ip3DPVSignedErr` | signed 3D impact parameter to the beam spot, not the PV, despite the name |
| `relIso0p4` | PF isolation in ΔR < 0.4: (charged + max(0, neutral + photon - 0.5 pileup)) / pT |
| `jetPtRatio`, `jetPtRel` | for the AK4 jet that shares a PF candidate with the muon: muon pT over the pT of the lepton-aware jet, and the muon momentum transverse to it; 1/(1 + `relIso0p4`) and 0 without such a jet, 1 and 0 when the jet is the muon |
| `jetSelectedChargedMultiplicity` | charged candidates of that jet within ΔR < 0.4 of the muon, from the PV (`fromPV` >= 2), with pT > 1 GeV, at least 8 hits and 2 pixel hits, χ²/ndof < 5, abs(dz) < 17 cm and abs(dxy) < 0.2 cm |
| `jetFatIdx`, `jetSubIdx` | index of the AK8 jet and of the AK8 subjet that share a PF candidate with the muon, -1 if none, in the MiniAOD collections (`slimmedJetsAK8` and its soft-drop subjets), which need not match the rows of the `FatJet` and `SubJet` tables |
| `numberInnerHitsMissing` | missing inner hits of the inner track; 0 also without an inner track |

`DSAMuon_dzPV`, `dxyPVTraj`, `dxyPVSigned`, `ip3DPVSigned` and their errors: as for the PF muons, for the DSA track,
all four to the PV.

Trigger and filter bits that appear more than once carry the process that wrote them in a suffix (`_pRECO`,
`_pPAT`, `_pNANO`); the unsuffixed copy, which the processor reads, is that of the latest process. In data the L1
bits appear three times (this job, `_pPAT`, `_pRECO`) and the MET-filter flags twice (unsuffixed: the PAT step of
MiniAOD; `_pRECO`: the reconstruction). In signal the L1 bits appear twice (`_pNANO`: the EXONanoAOD step of the
same chain job). The copies were identical in every event compared (20,000 data events for L1, 100,000 for the
flags, 500 signal events). Every flag of the cut `pass flags` is present in data, background and signal;
`Flag_trackingFailureFilter` is only in signal, `Flag_METFilters` only in data.

A job that writes no event (seen in a sample that passes little of the trigger filter) leaves an Events tree with
the five event-number branches only. Such a file stays out of the processor's file list, but
`../s5/crab/skim_factor.py` needs it, for its Runs sums.

## What our configuration leaves out of the central EXO customisation

No channel of `sidm/configs/selections.yaml` reads these. The dimuon vertex tables are read by
`sidm/definitions/objects.py` (`dsaMuonVertex`, `patMuonVertex`, `patDsaMuonVertex`) for the `vtx_chi2` cuts and
histograms and by `sidm/tools/lj_vertex_chi2.py`: on these ntuples `vtx_chi2` is NaN and every `vtx_chi2` cut
selects nothing (`sidm_processor.py`), so the vertex-fit selection cannot run on them.
- MDS cluster tables (`cscMDSshowerTable`, `dtMDSshowerTable`): need DT/CSC rechits, which MiniAOD does not keep;
- `DSAmuonVertexTable` (`DSAMuonVertex`, `PatMuonVertex`, ...): needs `generalTracks`, not in MiniAOD;
- electron vertex table, displaced-jet tables (`DispJet*`, inclusive vertexing), displaced-tau CHS tables: not used.
