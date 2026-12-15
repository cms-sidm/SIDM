# Systematics study: progress log

Read this first when picking the study up again, then [`README.md`](README.md) for the
methods and results. Update it as part of every piece of work on the study: the current
state below, and a dated entry in the log (newest first). [`AGENTS.md`](../../../AGENTS.md)
asks for this.

## Current state (2026-12-13): the review of PR #90 answered

**What changed.** Murtaza Safdari reviewed PR #90 at 7f7c509 (2026-12-13): twelve comments on the
trigger part, a list of small things, and AGENTS.md with the root CLAUDE.md. The user asked whether
the work of 2026-12-12 already addresses them, to verify the rest (no invented problems, no blind
agreement), to fix what needs fixing, and for a reply to paste. Verified one by one:
- **Comments 1 to 8** (the L1 seed list, the labels of the seed flags, "the HLT only"): true, and
  addressed by the work of 2026-12-12 (state below). Comment 3 also asked for a key that says what
  it counts: the stage "no L1 seed" is now "no L1 muon seed" (the stage "single-muon seed only"
  already split the rest).
- **Comment 9** (`corrections: default` in finished campaigns): true, and wider than listed:
  `systematics_v5` and `trigger_eff_v1` to `v4` said `default` too. Each config now names the list
  its sidecars record, and `corrections.yaml` and `template.yaml` say that `default` changes and
  which channels get the trigger factors. Nothing stored is affected: the channels of the trigger
  campaigns have no trigger requirement, so the factors never applied there.
- **Comment 10** (the L1 table outside git): true; the registry check compares only
  `systematics.yaml` and the limit planes, so a rewrite of `trigger_sf_signal.csv` on EOS would go
  unnoticed. The user's decision: commit the table and point `per_point` at it with the L1 update
  (f with the menu's seeds), which reruns notebook 14 and notebooks 03 to 05 anyway.
- **Comment 11** (one name for two measurements): true in principle; no card combines the final
  states, so no fit is wrong. Documented as an exception (README, a comment in `systematics.yaml`,
  `trigger_efficiency.md`); the parsed registry is unchanged.
- **Comment 12** (which code filled the outputs): true. The user's decision: document it. The
  headers of `trigger_eff_v1` to `v4`, `trigger_eff_data_v1`, `trigger_eff_egamma_data_v1` and
  `systematics_v5` say which tree their jobs ran from (from the times of the code tarballs and this
  session's record of the edits): `trigger_eff_v4` the code of the commit that adds this state,
  `trigger_eff_v3` and `trigger_eff_egamma_data_v1` the same with the earlier seed list. Recording
  the tree and uncommitted changes in the sidecars is his suggestion for a PR of its own.
- **Small things**, all true and fixed: where the factor is applied (the |η| of the candidate
  pair's lepton jets, `trigger_efficiency.md`); `trigger_displacement` needs no pair
  (`trigger_efficiency.md`, `sidm/studies/corrections/README.md`); "up to 0.07" is 0.09 (m_Zd =
  1.2 GeV runs from 0.597 to 0.684); notebook 14's "5% from 1.2 to 2.0" was σ_α (α = 0.978 ± 0.049,
  a 2% change); the 97% of the Z probes without another muon is now in the log of 2026-12-02 (from
  the notebook of that day, kept in the local snapshot 9b5d744); the |η| map of `hists.py` is not
  symmetric as filled; `exo_d0_effect(..., "lower")` is the value at the lower bin edges, not a lower
  bound; the current state no longer says "uncommitted"; tests pin the committed
  `trigger_sf_2018.json`, `exo_d0_effect` and `scale_variances`.
- **The two tags of a Z event** (small thing g): measured on three Drell-Yan files, 98.3% of the
  probes above 30 GeV come from events with two tags, so the variances of totals are too small by
  1.98 (the uncertainties by 1.41). `systematics_study.Z_PAIR_VARIANCE_FACTOR` (2) now doubles the
  variances of the Z histograms in notebook 15, which was rerun: every Z uncertainty grew by about
  1.41, no central value moved. The 4mu factor holds within −0.4 ± 2.5% (was ± 1.8%), χ² = 5.3 for
  the 10 cells (was 10.6); the data lose 1.2 ± 1.5 times the simulation's share with no L1 muon seed
  (was ± 1.1); α_data/α_simulation − 1 = +0.3 ± 1.1% (was ± 0.8%). The conclusions stand. For the
  adopted 4mu factor `CMS_trigger_stat` would be about 0.10% instead of 0.07%, which the cards keep
  (a change goes to the group first).
- **AGENTS.md and the root CLAUDE.md:** the overwrite he describes is real (git 2.52.1, scratch
  repository: a CLAUDE.md listed in `.git/info/exclude` was replaced without a warning by a checkout
  of a branch that tracks one). The user's decision: a PR of their own. They leave this branch (kept
  in the working tree, untracked, so the rules still apply here) and are on the local branch
  `agentRules` (6b15d32, on upstream/main 727bca8), not pushed. Some of the rules refer to the
  systematics study, so that PR is best merged after #90.

**Done (on top of 7f7c509):**
- Notebook 13 rerun (the stage names; no number changed; the safety table it rewrites has the same
  checksum). Notebook 15 rerun with the doubled Z variances, its text, `trigger_efficiency.md`, the
  README, the deck and the post updated to the new uncertainties. Notebook 14: the stage key and the
  α wording, not rerun (it writes `trigger_sf_signal.csv` and `trigger_sf_2018.json`, which the
  limits read; the key rename changes nothing it computes).
- Tests: 25 in `tests/test_trigger_efficiency.py`; 203 pass with `condor/test_campaign.py` and
  `sidm/tools/test_corrections.py` (`--ignore=tests/test_lj_vertex_chi2.py`). Pylint on the changed
  Python files: no E or F message, 9.24/10.
- The deck (`slides/trigger_egamma_2026-12-12.pdf`, 17 slides, local only) and its Mattermost post:
  the new Z uncertainties and one bullet on how the Z probes are counted; every changed slide looked
  at.

**Committed** (2026-12-13, two commits on top of 7f7c509): AGENTS.md and CLAUDE.md leave tracking
(they stay in the working tree), then this work and that of 2026-12-12.

**Running:** nothing.

**Next:** the user pushes and replies to the review; the `agentRules` PR when the user wants it.
For the group (unchanged): f with the menu's seeds for `CMS_trigger_l1` (and with it the L1 table
into git, comment 10); the 4mu reference uncertainty (the EGamma test now has a precision of
1.1%); EGamma ntuples for the rest of 2018.

## State of 2026-12-12 (midday): the L1 seeds corrected after a review note

**What changed.** A review note on our progress (2026-12-11, relayed by the user) said that the L1
seeds of the reference Mu37_TkMu27 do not seed the analysis triggers, that our seed list held seeds
of neither, and that the luminosity of the EGamma ntuples is smaller than we said. The user asked to
verify every claim, correct what holds, and carry the corrections into the EGamma cross-check and
its deck. Verified:
- **True: the menu.** In the 2018 HLT menu (CMSSW_10_2_16_UL, `HLT_2018v32_cff.py` and
  `HLT_GRun_cff.py`) the four analysis paths are seeded by L1_DoubleMu_12_5, L1_DoubleMu_15_5_SQ,
  L1_DoubleMu_15_7 and L1_TripleMu_5_3_3, and Mu37_TkMu27 by L1_SingleMu22 and L1_SingleMu25; they
  share no seed. Our earlier statement (the factors measure the HLT only; 2mu2e is lost at the HLT)
  was wrong: the factors measure the second L1 muon and the HLT, and `CMS_trigger_l1` stands for the
  events with no L1 muon seed of either kind. Its form f/(1 − f) and the factors stay.
- **True: the seed list.** `hists.TRIGGER_L1_DIMU` lacked L1_TripleMu_5_3_3 and held
  L1_DoubleMu_15_7_SQ, L1_DoubleMu_15_7_Mass_Min1 and L1_DoubleMu18er2p1. On a few simulated files,
  Mass_Min1 fires without the four (6.0% of a 2mu2e point, 2.4% of two-muon Drell-Yan events above
  30 GeV) and never with a path; the other two never fire without the four. Corrected to the four
  (with tests); the simulation of the signal is rerun as `trigger_eff_v4`.
- **Not verifiable: 7.7 fb⁻¹.** DAS gives the 42 blocks 56% of the events of 2018D, so about 18
  fb⁻¹ (30% of 2018) if every event was processed; 243 job numbers are missing in 18 blocks, and
  the file list cannot tell more. "About 30%" is now "at most about 30%" everywhere. Reading the
  luminosity blocks of the ntuples would settle it, but is beyond the approved use (the
  `trigger_efficiency_egamma` histograms).
- **Not about our code:** PSWeight (not used here), the unskimmed 2018D how-to, the other study's
  EGamma run, the trigger × DSA and 2mu2e-band suggestions (questions for the group), the
  electron remarks (our "converted" is R9 < 0.94; we make no claim on displaced GSF tracks).

**Done (on top of 7f7c509):**
- `hists.py` (the four seeds, labels and codes of `l1_seeds`), `systematics_study.py`
  (`TRIGGER_STAGES` with "single-muon seed only"; `L1_ANY`, `L1_ANALYSIS`, `L1_SINGLE_ONLY`;
  `TRIGGER_V4_DIR`), tests (22 pass; the whole suite 180 with `--ignore=tests/test_lj_vertex_chi2.py`,
  and the 89 checks of `condor/test_campaign.py`).
- `trigger_eff_v4` (simulation only, `condor/campaign_configs/trigger_eff_v4.yaml`, the collection of
  `trigger_eff_v2` with the four seeds): 227 of 227 chunks, the 96 signal points merged into
  `/store/user/scampbel/sidm_coffea_outputs/trigger_eff_v4`; the 2 skipped files hold no events.
  One job stalled on cmswn2254 and was moved (node excluded, held and released).
- Notebook 13, section 9, rerun on `trigger_eff_v4` (no error; the safety table it rewrites is
  unchanged):
  - 2mu2e is lost mostly at L1: a seed of the analysis triggers fires for 74 to 76%, the HLT keeps
    0.83 to 0.87 of those, so L1 holds 66 to 72% of the loss; 20 to 22% have a single-muon seed
    alone, 3.7 to 3.9% no L1 muon seed. 4mu has a seed for 99.5% and keeps 0.96 to 0.98 at the HLT.
  - The paths without the L2-L1 matching add at most 0.1% given a seed of the analysis triggers;
    the 3.9 to 4.4% of `trigger_eff_v2` came from their extra seed, L1_SingleMu22.
  - f/(1 − f) with the menu's seeds: 2mu2e 1.73 to 5.84% (median 3.87%) instead of 1.51 to 5.54%
    (3.61%), +0.10 to +0.47 points; 4mu at most 0.23% (adopted: 0.19%). The adopted column equals
    the `L1` of `trigger_sf_signal.csv`, which the cards read. A proposal for the group only.
- Notebook 15 rebuilt and run (no error): section 6 compares the share with no L1 muon seed (0.23 ±
  0.17% in data, 0.19 ± 0.10% in simulation, 1.2 ± 1.1 times: consistent, too few probes to tell a
  factor of two), checks that almost no probe passes with a single-muon seed alone (−0.19 ± 0.13% of
  the passing probes in data, although 6.1 ± 0.8% of the data probes have one), and no longer
  compares the seeds of the analysis triggers alone (the 1.50 ± 0.26 times of the morning came from
  the wrong list). Luminosity "at most about 30%". Figures copied into `slides/figures_trigger_egamma/`.
- `trigger_efficiency.md` (a section "The L1 seeds of the analysis triggers", the v4 numbers and
  every statement), the README, notebook 14's markdown (not rerun: it writes `trigger_sf_signal.csv`,
  which the cards read), the note of `trigger_sf` in `corrections.yaml` and the comment in
  `systematics.yaml` (the parsed registry is unchanged).
- The deck (17 slides: the correction, where the signal is lost with the menu's seeds, the summary
  and the questions) and the Mattermost post, both with the v4 numbers; every slide looked at.

**Running:** nothing.

**Next:** the user reviews and commits. For the group: whether `CMS_trigger_l1` takes f with the
menu's seeds (the cards keep the adopted f until then, and notebook 14 is not rerun); whether the
4mu reference uncertainty is reduced; whether EGamma ntuples for the rest of 2018 are wanted. The
EGamma data histograms keep the earlier seed list: filling them with the four seeds is a new
campaign over collision data, which needs the group's approval. The share with no L1 muon seed of
either kind, the quantity compared, hardly depends on the list for these probes.

## State of 2026-12-12 (morning): the EGamma cross-check done, its deck written

Superseded in part by the state above: the L1 statements below (the factors measuring the HLT only,
the 1.50 ± 0.26 times with the dimuon seeds, "about 30%" of the luminosity) were corrected at midday.


**What changed.** The group approved (2026-12-11, relayed by the user) reading the EGamma data of
2018 for a cross-check of the trigger corrections. With an OR of electron and photon paths as the
reference, the data measure the L1 and HLT stages of the analysis triggers together, free of the
correlation of the muon reference. The user asked for the whole cross-check, with the signal region
kept blind in the EGamma data. It is done, on top of 7f7c509 (the trigger factors in the
limits, committed by the user):
- **Histograms** (`hists.py`, collection `trigger_efficiency_egamma`): `trigger_z_probes_egamma` and
  `trigger_jpsi_probes_egamma`, the Z and J/ψ probes of notebook 13 in coarser bins, with axes for
  the probe's environment, the analysis triggers, Mu37_TkMu27, the EGamma reference (`egamma_ref`:
  none, single electron, double electron, photon; disjoint, in that order of priority), the L1
  seeds of the analysis triggers (`l1_seeds`: none, dimuon only, single-muon only, both, a menu
  without one of them), the distance of the EGamma trigger objects from the probe's muons
  (`egamma_dR`), and for Z the run period (2018A to D from the run number, 0 in simulation). 1.08
  and 0.48 million bins.
- **Objects and channels:** `objects.egamma_environment`, `dsa_probe_muons_egamma` and
  `jpsi_probe_dimuons_egamma`; the trigger objects (`trigObjs`, loaded on demand) and the run
  number (`run_number`); channels `trigger_cr_Z_to_mumu_egamma` and `trigger_cr_JPsi_to_mumu_egamma`.
- **Blinding**, two independent protections in the channels: the new event cut
  `no signal-region LJ pair` drops every event whose candidate pair is 4mu or 2mu2e with
  m_LJLJ ≥ 150 GeV, which every ABCD region requires; and a probe is kept only alone (environment
  0) or in an event that cannot be in the signal region (environment 1). On top of that, the data
  step reads only the probes of events that fired the reference (the spec's "keep") and only the
  regions the safety table marks safe.
- **Study code** (`systematics_study.py`): `TRIGGER_EGAMMA_CR`, `keep_only` (applied by
  `lj_cr_inputs` and `lj_cr_data`), `egamma_simulation`, `egamma_views`, `reference_bias` (α with
  its uncertainty from four disjoint counts), `corrected_trigger_efficiency` (the simulation with
  the adopted factor), `adopted_trigger_factors`, `map_cells`; `plot_efficiency_comparison` takes a
  numerator. Tests in `tests/test_trigger_efficiency.py` (20 pass); the whole suite passes (178
  tests with `--ignore=tests/test_lj_vertex_chi2.py`, and the 89 checks of `condor/test_campaign.py`).
- **Notebook** `15_trigger_egamma.ipynb`, run on 2026-12-12 with its outputs (about 1 min; figures,
  `egamma_results.json` and `egamma_checks.csv` in `trigger_egamma_results` on EOS): the simulation
  and the safety check (sections 1 to 3), the data (4 to 9) with a result after each section, and
  a summary (section 10). The J/ψ data are compared with the simulation without a reference, since
  the J/ψ simulation given the EGamma reference holds about 70 effective events; the Z data with
  the simulation given the reference and, as a test of that choice, without it.
- **Results** (details in `trigger_efficiency.md`, "The EGamma cross-check"; for the group, the
  limits unchanged):
  - the data hold part of 2018D only (below): 1,307 Z probes above 30 GeV and 98 J/ψ pairs after
    the sideband subtraction;
  - the 4mu factor holds at the L1 and HLT stages together: data/(simulation × factor) − 1 =
    −0.4 ± 1.8% above 30 GeV, χ² = 10.6 for the 10 cells of the |η| map;
  - `CMS_trigger_l1` holds for separated muons: at L1 the data lose 1.2 ± 1.1 times what the
    simulation loses, 1.50 ± 0.26 times with the dimuon seeds alone, within the factor of two it
    covers; the collimated pairs of 2mu2e are not tested;
  - `CMS_trigger_ref` is conservative for 4mu: α_data/α_simulation − 1 = +0.3 ± 0.8% against an
    adopted 2.6% on average (a smaller value is for the group to decide);
  - not tested: the 2mu2e factor and its ΔR dependence (98 J/ψ pairs, +6 ± 31%), the displacement
    term, the run periods other than 2018D.
- **Campaigns:** `trigger_eff_v3`, the simulation (the 96 signal points and every background, as
  `trigger_eff_v1`), is complete: 1,926 chunks done after six retry rounds and all 114 samples
  merged (00:07 on 2026-12-12) in `/store/user/scampbel/sidm_coffea_outputs/trigger_eff_v3`. 29
  signal files whose `TrigObj_pt` cannot be decompressed were dropped (`bad_files.txt`), 10 of the
  50 of 4Mu_800GeV_0p25GeV_0p025mm among them; each merge is normalized by the files it processed.
  `trigger_eff_egamma_data_test`, the data config on 21 files spread over 2018 (untracked), ran
  after the safety table (00:11 to 00:23, 6 jobs): about 23 s of processing per file against
  7.5 min of fixed cost per job (the Python environment), peak memory 0.6 to 0.7 GB. Hence
  `files_per_job: 30` and `request_memory: 2GB` in `trigger_eff_egamma_data_v1`, submitted at 00:26
  (lpcschedd6, cluster 86809443, 1,137 jobs over the 34,103 files; the watcher excluded the 16
  slow nodes from every job before they started) and done at 02:08: every chunk in one execution,
  no file skipped, none moved; median 23 min per job (at most 45), peak memory median 0.74 GB (at
  most 1.51). Merged into `/store/user/scampbel/sidm_coffea_outputs/trigger_eff_egamma_data_v1`.
  The code tarball was remade at 00:08 (the one-line `hists.py` change of 16:00, the
  cut passed without a lambda, came after the tarball of `trigger_eff_v3`).
- **Safety table** (notebook 15, sections 1 to 3, run at 00:08 on all of `trigger_eff_v3`;
  `safety.json` in `/store/user/scampbel/sidm_coffea_outputs/trigger_egamma_results`): every bin
  of the Z probes is safe (the worst point, 4Mu_800GeV_1p2GeV_0p12mm, expects 0.03 events); for
  J/ψ, the pairs of 20 to 150 GeV are safe, and the bin above 150 GeV is "caution" (worst point
  2Mu2E_800GeV_5p0GeV_5p0mm: S = 2.1, S/(S+B) = 0.18%, binned Z = 1.04), so the data step does not
  read it and notebook 15 zeroes it in the simulation too (`zero_unreadable`).
- **Ntuple list:** `sidm/configs/ntuples/data_egamma_nanoaod.yaml`, a byte-for-byte copy of the file
  in sathabbott/SIDM (branch `git_tests`), and `condor/samples_data_egamma_2018.txt`. It holds part
  of 2018D only, not all of 2018 as first assumed: every Z probe of the data lies in 2018D, and its
  42 blocks are 42 of the 71 blocks of `/EGamma/Run2018D-12Nov2019_UL2018-v8/AOD` (DAS; 57% of the
  files, about 30% of the luminosity of 2018). The other 29 blocks of 2018D and all of 2018A to C
  are not in it; whoever made the ntuples would know whether more are coming.
- **Deck and post** (local, not committed): `slides/trigger_egamma_2026-12-12.tex` and `.pdf` (14
  slides; the figures copied from `trigger_egamma_results` on EOS into
  `slides/figures_trigger_egamma/`) and `slides/trigger_egamma_2026-12-12_mattermost.md`. They cover
  the cross-check only; if the group has not seen the limits deck of 2026-12-11, it goes in too.

**Next:** the user sends the deck and the post; then, when the user asks, the commit (explicit
paths; not the test config, job lists, campaigns/, logs or slides/). Open for the group: a smaller
4mu reference uncertainty. More EGamma ntuples (2018A to C, the rest of 2018D) would allow the
period comparison and add J/ψ pairs, though not enough for the 2mu2e factor.

**How to resume:** `export X509_USER_PROXY=/uscms_data/d3/scampbel/x509_proxy.pem` (valid until about
2026-12-18). The campaigns are done and merged (`python3 condor/campaign.py <name> status` from
the repository root). Notebook 15 runs in place from the systematics folder
(`jupyter nbconvert --to notebook --execute --inplace 15_trigger_egamma.ipynb`).

## State of 2026-12-11 (afternoon): the trigger factors in the limits (committed as 7f7c509)

**What changed.** The user asked to put the trigger factors adopted on 2026-12-08 into the limits
and to submit the signal campaign this needs. Everything below was done on top of c08608a and
committed as 7f7c509 (the remote branch was then at 3591062, so that push was a force push).
- **Correction file:** `systematics_study.write_trigger_correction` writes
  `sidm/data/corrections/trigger_sf_2018.json` from notebook 14's `trigger_sf_proposal.json`;
  notebook 14 calls it and checks the file against the proposal. Four corrections, one per factor
  of the event weight: `trigger_sf` (the factor; up and down its statistical uncertainty, every bin
  shifted together), `trigger_dR` (2mu2e), `trigger_reference` and `trigger_displacement` (the
  EXO-21-006 rule at the event's largest generated |d0|, the adopted upper estimate).
- **Framework:** a new kind of correction, `trigger`, tied to the event cut `pass triggers`
  (`corrections.yaml`, `Corrections.trigger_corrections` and `add_trigger_weights`);
  `hists.trigger_sf_inputs` gives the inputs from the candidate pair and the generated dark
  photons; `SidmProcessor` applies the factors in every channel with `pass triggers`. All four are
  in the default list, so the `syst` axis now has 32 categories.
- **Registry:** five entries in `systematics.yaml`: `CMS_trigger_stat`, `CMS_trigger_dR`,
  `CMS_trigger_ref` and `CMS_trigger_d0` read the weight variations; `CMS_trigger_l1` is of a new
  kind, `per_point`, the value of each signal point read from notebook 14's
  `trigger_sf_signal.csv` (column `L1`), since f/(1 − f) is a property of the point, not of an
  event. The table covers the 96 points of the limit grid; the other 84 samples (shorter lifetimes,
  and m_B = 100 and 150 GeV) take the largest value of their final state and m_Zd at the nearest
  m_B (`scale_factor`): L1 varies by at most 1.5 percentage points with the lifetime and grows with
  m_B. `acts_in` takes the point: Combine drops a row of ones (L1 is 0 at one 4Mu point) but keeps
  a row of `1/1` (the ΔR term in 4mu), as for the electron factors there.
- **Campaign:** `condor/campaign_configs/systematics_v5.yaml`, the signal of `systematics_v4` with
  the trigger factors, and the `datacard_tools` Campaign `systematics_v5` (background
  `systematics_v3`, data `systematics_data_v2`). It ran in full: 422 jobs, submitted at 07:27 and
  done by 08:28, none moved by the watcher; the 4 empty files of v4 skipped; 180 samples merged in
  `/store/user/scampbel/sidm_coffea_outputs/systematics_v5`. Job time median 16 min (v4 10.5),
  peak memory median 1.36 GB, at most 1.75 GB, under the 2 GB request.
- **Notebooks:** 14 rerun (writes the correction file); 03 (20 min), 04 (48 min) and 05 (9 min)
  rerun on `systematics_v5`, outputs in `systematics_v5_limits_data` on EOS
  (`systematics_v4_limits_data` keeps the same without the trigger factors); interpretations
  rewritten. 04 skips the size map of a systematic that is zero at every point of a final state (the
  ΔR term in 4Mu), which its log colour scale cannot draw.
- **Docs:** README (the table "In short", the limits and the effects of the systematics),
  `trigger_efficiency.md` ("In the limits"), the corrections README. Deck
  `slides/limits_2026-12-11.pdf` and `slides/limits_2026-12-11_mattermost.md` (local, figures by
  `slides/deck_limits_2026-12-11_figs.py`); the PR description was given in chat.

**Results** (the 48 points of the limit grid per final state; details in the README):
- The trigger factors change the region-A yield by 0.842 to 0.875 (2Mu2E) and 0.935 to 0.954
  (4Mu), within +0.3 to +2.2% and +0.05 to +0.9% of notebook 14's estimate. Uncertainties, medians
  (largest): ΔR 14.1% (14.7%) and none; statistical 3.8% (4.5%) and 0.07%; reference 2.9% (4.2%)
  and 3.0% (3.3%); displacement 0.3% (9.6%) and 0.5% (16.3%); L1 3.6% (5.5%) and 0.07% (0.19%).
  The fifteen systematics come to 16.2% (2Mu2E) and 5.7% (4Mu) in quadrature (5.2% and 4.8%
  before).
- The 4mu regions C and D stay safe: region C expects at most 0.30 signal events (0.32 before).
- Limits with corrections and systematics, over those of 2026-12-10: 2Mu2E a median 1.22 (1.21 to
  1.28, integrated) and 1.20 (binned), 4Mu 1.06 (1.04 to 1.14). Exclusions 3 and 6 (integrated), 10
  and 17 (binned; 2Mu2E was 14); best limits 4.6 and 1.4 fb (integrated), 0.77 and 0.29 fb
  (binned). With the Z_d branching factors: 0 and 0 (integrated), 3 and 4 (binned).
- The systematics alone raise the limits by a median 6.4% (2Mu2E) and 0.6% (4Mu), at most 8.9% and
  7.1%; the ΔR term alone 4.9% (2Mu2E), the displacement term up to 6.0% (4Mu, 200 GeV, 5 GeV,
  300 cm). Impacts at 500 GeV, 1.2 GeV, 30 cm: ΔR −12.4/+16.4% (2Mu2E); the uncertainty of r is
  +62/−69% (2Mu2E) and +57/−58% (4Mu).
- Fit checks (05, at 500 GeV, 1.2 GeV, 30 cm): every fit of the 4 x 504 toys converges, and the
  fit is unbiased with the right uncertainty in both channels (at three times the expected limit
  the mean fitted r is 1.1% low in 2Mu2E and 0.6% high in 4Mu, and the 68% half-widths of the pull
  are 1.01). In 2Mu2E the systematics now widen the scan of r: the background-only scan crosses
  3.84 at 6.5 fb, against 6.1 fb with statistics only, and `CMS_trigger_dR` correlates with r at
  −0.22, about its size over the uncertainty of r. Every nuisance scan lies on θ².

**Next (then; done as 7f7c509):** the user commits (explicit paths, no agent trailer) and
force-pushes (`git push --force-with-lease origin systematicsStudy`), and updates the PR description.

**Advisor's questions of 2026-12-11 (afternoon), answered from simulation** (`systematics_v5`
signal at the model cross sections, background `systematics_v3`): the 4mu prompt-prompt regions
above 400 GeV in m_LJLJ. Region C is not safe: up to 46.4 signal events (800 GeV, 1.2 GeV, 3 cm;
11 of the 48 4Mu points expect 1 or more) against a simulated background of 0.03. Region D is safe,
at most 0.11 signal events against 0.84. Between 150 and 400 GeV (the approved C and D) the maxima
are 0.30 (C) and 0.003 (D). The ceiling of 400 GeV in `limit_regions` stays. The EGamma ntuple list
is at `sathabbott/SIDM`, branch `git_tests`, `sidm/configs/ntuples/data_egamma_nanoaod.yaml`: one
sample, EGamma 2018 unskimmed, 34,103 files under `/store/group/lpcmetx/SIDM/EGamma/EGamma/`. No
EGamma file has been opened; the cross-check (an EGamma reference trigger, which measures L1 and HLT
together with no muon-reference correlation) waits on the group's approval of that use.

**Still open:** the reference trigger, to be discussed with the group; the L1 stage to be
cross-checked in EGamma data (ntuple list found, approval pending; see above); a displacement
estimate from the d0 of each trigger muon (it needs a new signal histogram); the AN's trigger
paragraph (Sec. 7, local `an_systematics/`) still says the study is in progress.

## State of 2026-12-11 (morning): the trigger factors on their way into the limits

**What changed.** The user asked to put the trigger factors adopted on 2026-12-08 into the limits
and to submit the signal campaign this needs.
- **Correction file:** `systematics_study.write_trigger_correction` writes
  `sidm/data/corrections/trigger_sf_2018.json` from notebook 14's `trigger_sf_proposal.json`;
  notebook 14 calls it and checks the file against the proposal. Four corrections, one per factor
  of the event weight: `trigger_sf` (the factor; up and down its statistical uncertainty, every bin
  shifted together), `trigger_dR` (2mu2e), `trigger_reference` and `trigger_displacement` (the
  EXO-21-006 rule at the event's largest generated |d0|, the adopted upper estimate).
- **Framework:** a new kind of correction, `trigger`, tied to the event cut `pass triggers`
  (`corrections.yaml`, `Corrections.trigger_corrections` and `add_trigger_weights`);
  `hists.trigger_sf_inputs` gives the inputs from the candidate pair and the generated dark
  photons; `SidmProcessor` applies the factors in every channel with `pass triggers`. All four are
  in the default list, so the `syst` axis now has 32 categories.
- **Registry:** five entries in `systematics.yaml`: `CMS_trigger_stat`, `CMS_trigger_dR`,
  `CMS_trigger_ref` and `CMS_trigger_d0` read the weight variations; `CMS_trigger_l1` is of a new
  kind, `per_point`, the value of each signal point read from notebook 14's
  `trigger_sf_signal.csv` (column `L1`), since f/(1 − f) is a property of the point, not of an
  event. The table covers the 96 points of the limit grid; the other 84 samples (shorter lifetimes,
  and m_B = 100 and 150 GeV) take the largest value of their final state and m_Zd at the nearest
  m_B (`scale_factor`): L1 varies by at most 1.5 percentage points with the lifetime and grows with
  m_B. Notebook 03 builds every sample, so it stopped on the first missing point twice before this
  rule. `acts_in` takes the point: Combine drops a row of ones (L1 is 0 at one 4Mu point) but
  keeps a row of `1/1` (the ΔR term in 4mu), as for the electron factors there.
- **Campaign:** `condor/campaign_configs/systematics_v5.yaml`, the signal of `systematics_v4` with
  the trigger factors (180 + 242 jobs, job lists made, tarball rebuilt), and the `datacard_tools`
  Campaign `systematics_v5` (background `systematics_v3`, data `systematics_data_v2`). Notebooks
  03 to 05 point to it; 04 names the trigger terms; 05 passes the point to `acts_in`.
- **Checks:** the processor on one file each of `4Mu_500GeV_5p0GeV_80p0mm` and
  `2Mu2E_500GeV_1p2GeV_9p6mm` gives region-A kappas of 0.08%, 3.2%, 9.4% and 0.08% for the
  statistical, reference, displacement and L1 terms (4Mu; ΔR a row of `1/1`), and 3.6%, 14.2%,
  2.9%, 0.7% and 2.7% with ΔR (2Mu2E), close to notebook 14 (the statistical term there is
  added in quadrature over the bins, the displacement taken at the upper bin edge). 200 tests
  pass (every tracked test file but `tests/test_lj_vertex_chi2.py`); pylint shows no new errors,
  one more too-many-locals in `systematics_study.py` and too-many-public-methods (22) in
  `corrections.py`.

**Running:** `systematics_v5`, submitted 2026-12-11 at 07:27 to lpcschedd6: cluster 86806668
(2mu2e, 180 jobs) and 86806669 (4mu, 242 jobs). The known-slow nodes were excluded from every idle
job at once, and the three jobs that had started on them were moved. A watcher runs detached on
cmslpc341 (`condor/campaigns/systematics_v5/watch_campaign.py`, log `watch.log` in the same
directory, out of git): every 30 minutes (10 once 25 jobs or fewer remain) it keeps the slow nodes
out of idle jobs, moves a job running past max(2x, +30 min) of its chunk's `systematics_v4` time
times 1.3, gives a job held for memory 1.5 times its request, and stops when both clusters are
empty. The LPC wrappers of `condor_qedit`, `condor_hold` and `condor_release` need
`-name <schedd>`. Proxy: `/uscms_data/d3/scampbel/x509_proxy.pem`, valid until about
2026-12-18 23:30.

**How to resume:** with `export X509_USER_PROXY=/uscms_data/d3/scampbel/x509_proxy.pem`, from the
repository root: `python condor/campaign.py systematics_v5 status`, then `retry --submit` and
`skipped --submit` until every chunk is DONE, then `merge`. Then rerun 03, 04 and 05
(`CAMPAIGN = "systematics_v5"` already) and rewrite their interpretations; then the README,
`trigger_efficiency.md`, the deck and the PR description.

**Still open:** a displacement estimate from the d0 of each trigger muon (it needs a new signal
histogram); the L1 stage to be checked in EGamma data if possible.

## State of 2026-12-10 (evening): the limits in the ABCD planes the group chose

**What changed.** The user asked to remake the limits, with every correction and systematic, in
the planes the group chose on 2026-11-25 (recorded in the `vr_abcd_4mu` log, on the local branch
`systematicsStudy_preAudit`): 2mu2e keeps isolation against |Δφ|, 4mu takes isolation against
displacement, with no non-closure uncertainty for now.
- **Code** (`systematics_study.py`): `LIMIT_PLANES` and `PROMPT_PROMPT`, the 4mu working point
  with the displacement cut inverted on both lepton jets at 150 ≤ m_LJLJ < 400 GeV; `limit_regions`,
  the four regions of a sample in its channel's plane (in 4mu, A and B of the working point and, as
  C and D, regions A and B of `PROMPT_PROMPT`, padded with empty bins to the edges of A and B), used
  by `variations`, `sample_shapes` and `data_control_regions`; `prompt_prompt_safety`, the group's
  criteria for C and D in simulation (worst case over the 96 points of the limit grid, with the
  stress test), sharing its row logic with `lj_cr_safety` through `safety_row`;
  `data_control_regions(directory, safety)`, which reads data only if C and D are safe;
  `DATA_APPROVAL` and `DATA_REGIONS` per channel, which `abcd_workspace.py` writes into every card;
  `limits_outputs` also checks the planes. `shape_tools.Selection` gains `invert_disp` and
  `mass_ceiling`, and `region_shapes_6d` gains `regions` (restored from the `vr_abcd_4mu` work,
  which the audit had removed with that study). A test checks the regions on a synthetic 6D
  histogram, in simulation and in data.
- **Reruns:** 03, 04 and 05 (outputs on EOS in `systematics_v4_limits_data`; the earlier ones were
  copied first to `systematics_v4_limits_data_backup_2026-12-10/systematics_v4_limits_data/`), then
  07, 09 and 13, which share the safety rows: their text outputs are identical to the committed
  ones, so those notebooks stay as committed.
- **Results, 4mu** (2mu2e unchanged at every point):
  - Regions C and D are safe: at most 0.32 signal events in C (S/(S+B) 0.1%, Z 0.02, 0.48 bin by
    bin) and 0.003 in D, also with the heaviest simulated event removed.
  - Data: B, C, D = 42, 137, 139, a prediction of 41.4 events with 20% (70 with 75% before).
  - Expected exclusions: integrated 6 of 48 (1 before), binned 17 (unchanged); best limits 1.3
    and 0.28 fb. The integrated limits are a median 0.31 times the earlier ones; the binned 0.40
    times at 200 GeV, 0.80 at 500 GeV, within 3% at 800 and 1000 GeV.
  - The 4mu limits match those of the `vr_abcd_4mu` study on the same inputs: integrated identical
    at all 48 points, binned within 0.5%.
  - Effects and fit checks (04, 05): the systematics alone raise the limits by a median 0.6%
    (2Mu2E) and 0.4% (4Mu), at most 0.9% and 0.8%. The 4Mu signal-injection test is now
    unbiased: the mean fitted r is 1.3% low at three times the expected limit and 1.4% high at
    the limit, with 8% of the toys near zero there (29% before); one toy fit of 504 does not
    converge. r correlates most with region B (−0.57), and its uncertainty at the limit is
    +57/−58% (+70/−100% before). 2Mu2E is unchanged (seeded toys, identical outputs).
- **Deck:** `slides/limits_2026-12-10.pdf` and `slides/limits_2026-12-10_mattermost.md` (local;
  the figures in `slides/figures_limits/` are drawn at slide size by `slides/deck_limits_figs.py`,
  also local, from the limits on EOS and the backup of the earlier ones, since the notebook's
  Brazil grids are unreadable on a slide).
- **Checks:** 195 tests pass (every tracked test file but `tests/test_lj_vertex_chi2.py`, which
  opens the data fixture); pylint shows no new messages on the changed files.
- **Not in the limits yet:** the trigger scale factors adopted on 2026-12-08 (next steps below).
- **Git:** the history was rewritten earlier today without the agent trailers (the old state is on
  the local branch `systematicsStudy_preRewrite`, 3591062), so the user force-pushes
  (`git push --force-with-lease origin systematicsStudy`) with this commit on top.

**Open, for the user and the group:** which estimate the analysis quotes (integrated or binned);
the model cross section with B = 1 per final state or with the Z_d branching fractions (then 0
and 0 points expected to be excluded with the integrated estimate, 4 and 4 with the binned one);
a non-closure uncertainty for 4mu (none for now); C/D of the prompt-prompt region is assumed to
hold above 400 GeV, where the validation regions cannot be read.

**Next:** the trigger scale factors into the limits (correctionlib file, entries in
`systematics.yaml`, a new signal campaign, notebooks 03 to 05).

**How to resume:** this file, then the README; the notebooks run in order (kernel
`CMSSW_17_0_0_pre4 (SIDM)`), every input on EOS.

## State of 2026-12-10 (afternoon): the PR audited and consolidated, every result rerun

**What exists.** Every correction and systematic of the study, each derived by the notebooks in
the README table: pileup (01), jet energy (02), the limits with and without them (03 to 05), the
lepton-jet reconstruction efficiency (06 to 12, with the DSA-muon scale factor in
`sidm/data/corrections/dsa_muon_sf_2018.json`), and the trigger efficiency (13 and 14,
[`trigger_efficiency.md`](trigger_efficiency.md); adopted 2026-12-08, not yet in the limits).

**The audit of 2026-12-10.** The user asked for a lean PR that reproduces every result, with no
code duplicated from `main`:
- **Trigger notebooks 13 to 18 became two:** `13_trigger_efficiency.ipynb` (simulation, safety,
  EXO-21-006, where the signal is lost) and `14_trigger_corrections.ipynb` (data against
  simulation, the scale factors and uncertainties, their checks). Dropped, as no correction uses
  them: where the J/ψ pairs are lost in data (version 2 of the data campaign), whether the ΔR
  dependence is a ΔR effect, the first look with the DSA probes, the ΔR shape per signal point and
  the per-muon EXO-21-006 estimate; with them their histograms, the collection
  `trigger_efficiency_control_v2`, the config `trigger_eff_data_v2` and the tag fields
  `tag_idx`/`tag_nStations`. The new notebooks write to `trigger_efficiency_results` and
  `trigger_corrections_results` and reproduce every table of the old ones byte for byte; the old
  result directories stay on EOS. `trigger_eff_v2.yaml` lists only what the notebooks read; its
  outputs were made with the fuller config, as its header says.
- **Not in the PR:** the `vr_abcd_4mu` study, the talk plots of the expected limits, the configs
  `systematics_v1`, `systematics_v2` and `systematics_data_v1`; the limit tools keep only what
  this study uses, the rest as in `main`. `sidm/studies/limit_plotting` (beyond those three tools),
  `sr_mljlj` and `slides/` stay local. The earlier state, every removed file included, is on the
  local branch `systematicsStudy_preAudit` (9b5d744); the untracked scripts in
  `limit_plotting/slides/` need that branch.
- **`main` merged** (4912dda): the MET filters now sit in the base selection, so the selections of
  this study no longer list them a second time (the same cuts). `corrections_v1` and
  `lj_reco_eff_v1` ran without them (README, "Notebooks").
- **Fixed: the J/ψ mass windows** (`systematics_study.mass_window`). `hist.loc(2.9)` on the
  Regular(20, 2.6, 3.6) axis is the bin from 2.85 to 2.9, so the peak was taken from 2.85 to
  3.25 GeV and the sidebands moved with it. The edges are now found by value, with a test.
  Notebooks 07, 08 and 12 change: the J/ψ data/simulation above 50 GeV is 0.992 ± 0.006 (was
  0.988), 1.012 ± 0.007 with the scale factors (was 1.009); the regions nearest the signal give
  1.131 ± 0.089 above 150 GeV and 1.083 ± 0.051 for ΔR 0.03 to 0.05 (were 1.001 and 1.010), within
  1.4 standard deviations of the whole range. `CMS_ljreco_mu` stays 1.7% (set by the DSA pairs) and
  `CMS_ljreco_egm` 4.4%. Their texts, the README and `lj_reco_efficiency.md` are updated. The
  vertex panel of notebook 07 (section 6.4) sliced the peak the same way; it now uses
  `mass_window`, and its text quotes about 2,700 probes without a valid vertex and 4,400 above
  15 cm (were 2,000 and 4,000). Every other `hist.loc` of the study is on a Variable axis, where it
  is exact.
- **Smaller corrections of the text:** the pixel-veto factor per barrel photon is 0.962 (quoted as
  0.964); after the 4mu map the barrel Z ratio is within 0.4% of 1 from 30 to 200 GeV (0.993 ±
  0.012 above, not "above 30 GeV"); in the README, pileup is at most 1.7% on the limit grid (one
  place said 1.6%) and reaches 23% at the shortest lifetime (was 22%); in notebook 04 the 400 to
  600 GeV bin holds 92% (2Mu2E) and 84% (4Mu) of region A (was 91% and 82%).
- **Rerun on 2026-12-10:** 01, 02, 06, 09, 10 and 11 give the committed outputs (kept as
  committed); 13 and 14 reproduce the old tables exactly; 07, 08 and 12 as above; 03, 04 and 05
  give the committed results, every limit included. Tests pass, `tests/test_lj_vertex_chi2.py`
  left out locally (it opens the DoubleMuon fixture).

**Open, for the user and the group** (nothing changed):
- The model cross section of 03 is the bare σ with each forced final state as its own benchmark
  (B = 1); `main` documents the Z_d branching factors in `sidm/tools/dark_photon_br.py`. With
  them no point is expected to be excluded with the integrated estimate and 4 per final state
  with the binned one (3 and 1, 14 and 17 with B = 1); README, "Limits with and without the
  corrections and systematics", and the log below.
- EXO-21-006's displacement uncertainty is taken per muon and added linearly for the two trigger
  muons; if the paper's numbers are per dimuon, the estimate is conservative.
- Notebook 12 compares a nearest region with the whole range that contains it through
  hypot(σ_n, σ); with the correlation it is sqrt(σ_n² − σ²), at most 1.6 instead of 1.4 standard
  deviations: no region crosses 2, so nothing changes.

**Next:** as on 2026-12-08: the correctionlib file of the trigger factors, their entries in
`systematics.yaml`, a new signal campaign, notebooks 03 to 05; the EGamma L1 cross-check if the
group approves that campaign.

**How to resume:** this file, then the README; the notebooks run in order (kernel
`CMSSW_17_0_0_pre4 (SIDM)`), every input on EOS.

## State of 2026-12-08: the trigger corrections and uncertainties adopted and checked (notebooks 17 and 18)

Notebooks 14 to 18 named in this and the older sections were merged into notebooks 13 and 14 on
2026-12-10 (above); the originals are on the branch `systematicsStudy_preAudit`.

**The plan is [`trigger_efficiency.md`](trigger_efficiency.md).** The analysis triggers (two L2
muons) have no correction or uncertainty in the limits yet; AN Sec. 7 has a placeholder.
- **Latest (2026-12-08, afternoon): the answers to the proposal, and two checks.**
  - The answers to the four questions of `slides/trigger_sf_2026-12-08.pdf` (relayed by the user):
    1. the factors and uncertainties are adopted as proposed;
    2. below ΔR = 0.03 is a limitation we accept, neither hidden nor emphasised in the review;
    3. the L1 uncertainty stands, to be cross-checked with EGamma data if possible;
    4. the linear EXO-21-006 rule below 10 cm is reasonable.

    Recorded in `trigger_efficiency.md` (questions 6 to 9) and the README.
  - Two new questions: after the |η| factors, is the data/MC ratio flat in pT? And what does the
    signal MC trigger efficiency look like below ΔR = 0.03? Answered with
    `18_trigger_sf_checks.ipynb`:
    - about 40 s, existing histograms (data through the safety table);
    - generated by a script in the scratchpad, then run;
    - outputs `trigger_sf_checks.json` and five figures (`trigger_sf_check_*`,
      `trigger_signal_dR_*`) in `trigger_eff_v2_results`, user area.
  - **4mu: flat.** The Z ratio after the map is within 1.1% from 26 to above 200 GeV. In the
    endcaps it rises at high pT, by up to 2.5% and 5%. On the 4mu yield that is at most +1.1 to
    +2.5% (an upper estimate), below its 2.8 to 3.3% uncertainty.
  - **2mu2e: not flat in the pair pT.** The J/ψ ratio rises with it (barrel 0.86 to 1.26), but
    this is the ΔR dependence (ΔR ≈ 2m/pT): at fixed ΔR it is flat in the softer muon's pT. 12 of
    the 14 points lie within 1σ of their bands. The two others are the barrel's 150 to 300 GeV
    pairs (1.7σ above) and the 60 to 80 GeV pairs above |η| = 2.0 (2.5σ below).
  - **Signal below ΔR = 0.03:** the efficiency is smooth through 0.03, and at or above its level
    from 0.03 to 0.1 at all points but one. In the barrel it is 0.68 to 0.82 down to ΔR = 0.
  - No change to the factors follows.
  - **Deck:** `slides/trigger_sf_checks_2026-12-08.pdf` (9 slides, every slide checked; figures in
    `slides/figures_trigger_sf_checks/`, data included, local only) and
    `slides/trigger_sf_checks_2026-12-08_mattermost.md`. Not yet sent by the user.
  - **EGamma:** the SIDM ntuples on EOS hold DoubleMuon data only. The L1 cross-check needs
    EGamma ntuples, a new data campaign, which needs the group's approval first.
  - **Next:**
    - the correctionlib file in `corrections.yaml`: the Z map for 4mu, the J/ψ factor for 2mu2e,
      the EXO-21-006 rule per muon;
    - the entries in `systematics.yaml`: ΔR (2mu2e), statistical, reference trigger, L1,
      displacement;
    - a new signal campaign, with the trigger muons matched to generated muons within ΔR < 0.2
      for the per-muon d0;
    - notebooks 03, 04 and 05;
    - the EGamma campaign, if the group approves it.

    The grid proxy expires around 2026-12-09: renew it before any campaign.
- **Before (2026-12-08, morning): the proposal.** The group's answer to the deck of 2026-12-04: the ΔR
  dependence of the J/ψ ratio concerns only 2mu2e and gets a systematic uncertainty; leave the muon
  stations aside for now; propose the corrections and uncertainties explicitly and send them to the
  group. Done with `17_trigger_corrections.ipynb` (about 40 s; existing histograms of
  `trigger_eff_v1`, `trigger_eff_data_v1` through the safety table, and `trigger_eff_v2`; outputs
  `trigger_sf_proposal.json`, `trigger_sf_signal.csv` and figures `trigger_sf_*` in
  `trigger_eff_v2_results` on EOS, user area):
  - 4mu: the Z map at the |η| of the two lepton jets (0.835 to 0.971), yield −5 to −7%, uncertainty
    2.8 to 3.3% (the reference trigger).
  - 2mu2e: the J/ψ factor (both muons above 26 GeV) at the |η| of the muon-type lepton jet, the
    middle of the ratio's range over ΔR 0.03 to 0.12: 0.90, 0.73, 0.77, 0.39; yield −13 to −17%,
    uncertainty 14.6 to 15.6%, mostly the ΔR dependence (half the range, 13.5 to 14.5%).
  - Also: statistical, reference trigger max(|1 − α|, σ_α), the L1 stage (f/(1 − f) of the signal's
    L1 loss), the displacement (EXO-21-006 upper estimate, up to 12% and 21% at m_Zd = 5 GeV).
  - Results in `trigger_efficiency.md` (new section, Step 3, questions 5 to 8) and the README. Deck
    for the group: `slides/trigger_sf_2026-12-08.pdf` (10 slides, every slide checked; figures in
    `slides/figures_trigger_sf/`, data included, local only) and
    `slides/trigger_sf_2026-12-08_mattermost.md`. Not yet sent by the user.
  - **Decided (the user, 2026-12-08):** the 2018C factors serve all of 2018; the question was taken
    out of the deck and the Mattermost summary, and the method slide says so.
  - The group's answers came the same day (above).
- **Before (2026-12-04): the group's question on the deck of 2026-12-02** ("suspicious of the falling
  data efficiency with increasing dR ... some correlated effect"). Answered with
  `16_trigger_efficiency_dR.ipynb` (existing histograms of versions 1 and 2, data through the safety
  tables; figures `dR_*` in `trigger_eff_v2_results`): the fall is the softer muon's pT (ΔR ≈
  m/√(pT1 pT2); above 0.12 the softer muon is below 20 GeV and the reference fires on other muons),
  the data are flat in ΔR at a fixed softer-muon pT, the simulation rises; other muons, bending and
  the subtraction make no trend. New lead: data have more two-station muons (above |η| = 1.2: 14 to
  16% against 1 to 2%), and the paths require two chambers (checked in the 2018 menu of
  CMSSW_10_2_9). Results in `trigger_efficiency.md` and the README. Deck for the group:
  `slides/trigger_dR_2026-12-04.pdf` and its Mattermost summary.
- **Done (uncommitted):**
  - histograms `trigger_sr_muons`, `trigger_sr_displacement`, `trigger_z_probes_alone` and
    `trigger_jpsi_probes_alone` (collections `trigger_efficiency_signal`, simulation only, and
    `trigger_efficiency_control`);
  - channels `SR_2mu2e_noTrigger` and `SR_4mu_noTrigger`;
  - `tag_pt` and `tag_eta` on the Z probes;
  - `tests/test_trigger_efficiency.py`;
  - campaign config `trigger_eff_v1`;
  - notebook 13 run with its interpretations, the results in `trigger_efficiency.md` and the README
    (section "Trigger efficiency"), and the deck for the group.
- **Campaign `trigger_eff_v1` done and merged** (1,926 chunks, simulation only; merged at 19:35
  into `/store/user/scampbel/sidm_coffea_outputs/trigger_eff_v1`, 114 samples).
  - First submitted at 16:42; removed with `condor_rm` at about 17:00 at the user's request
    (clusters 31239187 and 31239188 on lpcschedd5, 5110246 on lpcschedd4), with 107 chunks done.
  - The other 1,819 chunks were resubmitted at 17:11 with the new `retry --include-removed --submit`
    (job list `job_args_trigger_eff_v1_retry1.txt`, cluster 31239737 on lpcschedd5), with the ten
    known-slow nodes excluded and the scratch watcher `trigger_mover.py`. Every chunk finished by
    19:30, none failed. Two jobs were moved off cmswn2209 at submit, and one WW chunk (WW_13) that
    hung on cmswn2250 after writing its output; its requeued copy finished at 20:32 and gave the
    same histograms (the WW chunks, combined as the merge does, equal the merged WW bin by bin).
  - `skipped`: two signal input files were skipped, both without events; nothing to retry.
  - The grid proxy (`/uscms/home/scampbel/x509up_u56788`) was renewed at 17:17 and is valid until
    2026-12-09.
- **Results (simulation, notebook 13):**
  - The triggers keep 0.964 of the 4Mu signal (median; 0.93 to 0.99) and 0.645 of the 2Mu2E signal
    (0.51 to 0.78), falling with the bound-state mass, nearly flat in L_xy.
  - 2Mu2E loses collimated pairs in the barrel-endcap overlap (0.20 to 0.28 kept, 13% of the events)
    and above |η| = 2.0 (0.21 to 0.35, 4%); the barrel keeps 0.75 to 0.79. Separated muons (Z)
    keep 0.84 in the overlap; J/ψ pairs show the overlap loss. So the 2Mu2E factor has to come from
    collimated pairs.
  - The largest muon |d0| is below 10 cm for 98% or more of the signal: the EXO-21-006 displacement
    loss concerns at most 2%.
  - Z (Drell-Yan): 0.855 above 30 GeV, 0.881 given Mu37_TkMu27 (1 to 4% below |η| = 2.0, up to
    12% above). J/ψ (QCD): 5,500 effective pairs; with both muons above 26 GeV, ΔR 0.02 to 0.12.
  - Safety: both control samples safe in every bin (worst 6.9 signal events among 10 million J/ψ
    pairs, binned Z = 0.56); the table is in `trigger_eff_v1_results` on EOS.
- **Shown to the group:** `slides/trigger_efficiency_2026-12-01.pdf` (21 slides, simulation only,
  local) and its Mattermost summary.
- **Answers (2026-12-02, after the presentation):** go ahead with the data/MC comparison as proposed
  (question 1, both uses approved; recorded in `condor/campaign_configs/trigger_eff_data_v1.yaml`);
  refer to the EXO-21-006 d0-dependent factors, used directly or argued not to matter (question 4);
  the reference trigger Mu37_TkMu27 is not settled: proceed and discuss in upcoming meetings
  (question 3). Question 2 (run periods) is open.
- **First look in data** (notebook 14, section 1; the Z probes of `dsa_prompt_data_v1` against
  Drell-Yan of `lj_reco_cr_v3`, given Mu37_TkMu27): above 30 GeV the analysis triggers fire for 0.827
  of the 5.4 million probes in data and 0.881 in Drell-Yan, data/Drell-Yan 0.939; flat in pT (0.94 to
  0.95), 0.962 in the barrel, 0.925 in the overlap, 0.929 from 1.2 to 2.1, 0.853 above 2.1.
- **EXO-21-006 on our signal** (notebook 13, section 8; rule linear in d0, both trigger muons at the
  largest d0, upper bounds): the correction changes the yield by at most 1.2% (2Mu2E) and 2.2% (4Mu);
  its uncertainty is below 0.7% at m_Zd = 0.25 GeV, at most 2.6% and 6.2% at 1.2 GeV, and median 3.3%
  and 6.8%, at most 12% and 21%, at 5 GeV (long-lived points at m_B = 200 GeV). So it does not matter
  at 0.25 GeV; elsewhere it should be used, and the rule below 10 cm decides its size.
- **Campaign `trigger_eff_data_v1` done and merged** (636 data jobs, submitted 08:56, cluster 31248642,
  all done by 09:42, none failed or moved, no file skipped; merged into
  `/store/user/scampbel/sidm_coffea_outputs/trigger_eff_data_v1`). The scratch watcher was
  `data_mover.py` (`trigger_mover.py` was lost with the scratchpad at the restart).
- **Data results** (notebook 14, sections 2 to 4; given Mu37_TkMu27, against `trigger_eff_v1`):
  - Z: data/simulation 0.939 above 30 GeV (as the first look); against the |η| of both muons 0.971 to
    0.835, nearly a product of per-muon factors 0.986 (barrel), 0.954 (overlap), 0.967 (1.2 to 2.0),
    0.914 (above 2.0). The 4Mu scale factor.
  - J/ψ: data/simulation 0.75 (39,400 pairs), rising with pT (0.70 at 60 to 80 GeV, 1.13 above
    150 GeV) or falling with ΔR, 0.63 in the overlap and 0.44 above 2.0. Not the subtraction (same
    background fractions for passing and failing pairs). Open before a 2Mu2E factor: pT or ΔR, the
    small simulated sample, the reference trigger, L1 or HLT.
- **For the group (not sent; superseded):** `slides/trigger_data_2026-12-02.pdf` (10 slides) and its
  Mattermost summary. The user did not send it, so its results are in the combined deck below.
- **Figures of notebook 13** were redrawn for slides (three panels for the muons, two figures of two
  panels for J/ψ, sparse bins not drawn, the legend of the grid below the panels); the
  `jpsi_efficiency_pt` figure is new.
- **Feedback on the simulation deck (2026-12-02):** do not claim the efficiency is flat in ΔR; its
  shape against ΔR, below 0.1 for single samples, is the main open question. Checked (notebook 13,
  section 9): true. 37 of 48 2Mu2E points change significantly below ΔR = 0.1 (median 0.11, opposite
  trends at different masses that the per-mass sums hid); 4Mu much less (13 of 47, median 0.04). The
  "flat" wording is corrected in the notebooks, `trigger_efficiency.md`, the README and the data deck.
  A second question (how the tag and probe works with event-level decisions only) is answered in
  `trigger_efficiency.md` ("How the efficiency is measured from event-level decisions"); the user
  has a Mattermost reply.
- **Approved next step:** find where the J/ψ pairs are lost, then present a more complete study.
  With the user's rule (now in AGENTS.md: a data campaign gets every axis the study may need):
  - histograms of version 2 (`hists.py`: `trigger_sr_*` six, `trigger_jpsi_*_alone` and
    `trigger_z_*_alone` four each; collections `trigger_efficiency_signal_v2` and
    `trigger_efficiency_control_v2`; `objects.py`: the `l1` record, `tag_idx` and `tag_nStations` on
    the Z probes; tests in `tests/test_trigger_efficiency.py`, 7 passing; checked locally on three
    simulated files);
  - **Done and merged (16:30):** `trigger_eff_v2` (simulation, 1,926 jobs, all DONE at 16:26; merged in
    four passes into `/store/user/scampbel/sidm_coffea_outputs/trigger_eff_v2`, 114 samples; `skipped`:
    two empty files only) and `trigger_eff_data_v2` (data, 636 jobs, all DONE at 15:33, no skipped
    file; merged at 15:35 into `.../trigger_eff_data_v2`). Clusters 5112589 and 5112590 on lpcschedd4,
    31249662 on lpcschedd5, data 5112591 on lpcschedd4 and the retry 31250395 on lpcschedd5,
    submitted 10:25 with the 11 slow nodes excluded. The code tarball was rebuilt at 10:22. Version-2
    chunks take about twice as long as version 1 (signal 39 min median, Drell-Yan 26 min, data 5
    min); at 12:03, 765 simulated and 228 data chunks were done, the end expected around 14:00 to
    15:00 (simulation) and earlier for the data.
  - **Watchers run detached** (since 12:04, `setsid nohup`, so they survive a logout): the script is
    `condor/campaigns/trigger_eff_v2/data_mover.py`; logs in `condor/campaigns/trigger_eff_v2/mover.log`
    and `condor/campaigns/trigger_eff_data_v2/mover.log` (gitignored). Each exits when its clusters
    leave the queue. Check them with `ps -u $USER -o pid,args | grep [d]ata_mover`.
  - **Data jobs failing on a missing path (12:33):** part of 2018C lacks
    `HLT_DoubleL2Mu23NoVtx_2Cha_NoL2Matched` (the menu changed between runs; the one file checked
    before the submission had it), so 31 data chunks failed with a FieldNotFoundError. Fixed in
    `hists.py`: a missing bit counts as not fired (`any_bit`), and the stage ("levels") histograms
    leave out files whose menus lack any of their bits (`levels_present`), rather than count those
    runs as not fired; files with every bit fill as before, so the finished chunks stand. Tests
    added (9 pass); checked locally on the failed chunk 252. Tarball rebuilt at 12:29. The 31 chunks
    were resubmitted with the new `campaign.py retry --keep-files --submit` (cluster 31250395 on
    lpcschedd5, slow nodes excluded; the data watcher covers it), since plain `retry` took their
    files for unreadable and dropped them: my dry run had written them to
    `condor/campaigns/trigger_eff_data_v2/bad_files.txt`, which I removed. Chunks still queued from
    the first submission may fail the same way if they run the old tarball: then `retry --keep-files
    --submit` again. In the data, the stage histograms therefore cover only the runs whose menu has
    the paths without the L2-L1 matching; the other histograms cover all of 2018C.
  - **Data jobs starved of slots (13:12 to 13:55):** no data job ran after 13:12; the jobs asked
    for 6 GB (copied from `dsa_prompt_data_v1`, whose jobs peak at 2.8 GB) and only 2 slots in the
    pool could take them. The finished data chunks peak at 2.4 GB (2.2 GB median), so the 368 idle
    jobs (clusters 5112591 and 31250395) were lowered to 4 GB with `condor_qedit` at 13:55, and
    `request_memory` in `trigger_eff_data_v2.yaml` to 4 GB, so that retries ask the same. Jobs
    queued from the first submission read the tarball when they start, so they get the fixed code:
    no chunk that started after 12:29 failed. At 13:55: data 268 of 636 DONE, the rest idle;
    simulation 1,701 of 1,926 DONE, 101 of 114 samples complete, `skipped` clean (two empty
    files). The 101 complete simulated samples were being merged from 14:00 (`merge`, log in
    `condor/campaigns/trigger_eff_v2/merge_1.log`); a second `merge` adds the other 13.
    The 101 merged at 13:58 (all signal; missing: DYJetsToLL_M10to50, the QCD bins, WW, WZ, ZZ).
    The data jobs started at 14:03 once lowered to 4 GB.
  - **Signal results (14:00 to 14:20, sections 3 to 5 run as a scratch script on the merged signal;
    the full notebook runs when everything is merged):** in `trigger_efficiency.md` ("What version 2
    says") and in the interpretation cells of sections 3 to 5. In short: the fine-ΔR shapes are real
    (31 of 48 2mu2e points), but much of them is reconstruction (at 0.25 GeV the generated ΔR is
    below 0.005, the reconstructed one above 0.01 for 12 to 80%); 2mu2e is lost at the HLT (L1 96%,
    the L2-L1 matching an eighth of the HLT loss); EXO per muon is a lower estimate (unmatched
    muons, cone 0.05, up to 31% of the events at long-lived points), bracketed by notebook 13's
    event-max. Notebook 15 gained a check cell in section 3 (generated against reconstructed ΔR), the
    OR of the two 23 GeV paths in `path_table` (the 25 GeV flag is itself two paths: compared alone,
    the 23 GeV paths had looked worse), one x label per signal figure (labels collided).
  - **The last jobs (15:00 to 16:26):** three data jobs sat on cmswn2165 (39 min against a median of
    6) until the watcher moved them at 15:08 (cmswn2165 is now in the slow-node list); the last QCD
    and ZZ chunks ran 2.4 to 3.1 times their version-1 time (checked on the nodes with
    `condor_ssh_to_job`: computing at 94% CPU, not hung; the CpusUsage attribute read 0).
- **Notebook 15 run in full (16:28, 80 s; rerun 16:33 for figure fixes):** results in
  `trigger_efficiency.md` ("What version 2 says"), the README ("Version 2") and the interpretation
  cells of every section; figures and tables in `trigger_eff_v2_results` on EOS (user area). Before
  the run, sections 2, 6 and 7 were tested on simulation only (the simulation standing in for the
  data, nothing written), which found: given Mu37_TkMu27 an L1 seed always fires (the reference's
  own seeds, L1_SingleMu22 and _25, are among ours), so "no L1 seed" is zero by construction and
  the L1 panel now shows the dimuon seeds; `ratio_text` divided by zero. Section 2 gained a check
  that the union of the readable regions is safe (sections 6 and 7 sum them) and stops otherwise;
  section 6 zeroes in the simulation the bins the data step may not read (`zero_unreadable`).
  - Safety: 62 of 64 regions safe; the J/ψ topology histogram above 300 GeV is not (binned Z =
    1.48, the other-muon axis isolates 4mu), so it is read below 300 GeV; every union safe.
  - J/ψ in data (above 64 GeV): lost at the HLT (40% fail against 22%; ratio 0.773), in every path
    alike, not the L2-L1 matching (it recovers 2% in data, 4% in the simulation), not other muons
    (88% have none; ratio 0.77 with none), bending (cowboys fire less in both, same ratio) or
    pileup; worse with ΔR (data flat at 0.62, the simulation rising to 0.81) and with two muon
    stations (0.66). Not the 23 GeV turn-on (notebook 14: 0.74 to 0.76 at a fixed softer-muon pT).
  - Z: 0.939, independent of other muons and pileup; 0.88 with two stations, 0.96 with more.
  - Other muons above 15 GeV (added 2026-12-13 from the notebook's output): none for 88% of the
    J/ψ pairs (0.880 in data, 0.885 in simulation) and 97% of the Z probes (0.968 and 0.976).
- **Deck for the group (17:40): `slides/trigger_efficiency_data_2026-12-02.pdf`** (20 slides, every
  slide checked) and `slides/trigger_efficiency_data_2026-12-02_mattermost.md`: one story from the
  Dec 1 simulation deck (the last one the group saw) through the data/simulation comparison (notebook
  14), the shape against ΔR, where the muons are lost, the tag-and-probe checks and EXO-21-006
  (notebooks 13 and 15), with one summary and one list of questions. It supersedes
  `trigger_data_2026-12-02` and `trigger_v2_2026-12-02` (neither sent). Figures from
  `slides/figures_trigger_data/` (notebook 14, rerun at 17:27 with the ratio-tick fix; numbers
  unchanged) and `slides/figures_trigger_v2/`; data included, local only.
- **Next (as of 2026-12-02; the open points now are under "Latest" above):** the group's answers to
  the deck's questions (a reference seeded otherwise; applying the J/ψ ratio in the signal's
  generated ΔR, answered on 2026-12-08: the ΔR dependence is an uncertainty; why the data are flat in
  ΔR; a next simulated campaign with the per-muon d0 matched within ΔR < 0.2 and the signal's muon
  stations; run periods). Commit when the user asks (pylint first): `hists.py`, `objects.py`,
  `hist_collections.yaml`, `systematics_study.py`, `campaign.py`, `test_campaign.py`,
  `tests/test_trigger_efficiency.py`, the campaign configs `trigger_eff_data_v1`, `trigger_eff_v2`,
  `trigger_eff_data_v2` (and `trigger_eff_v1`), notebooks 13 to 17, `trigger_efficiency.md`, README,
  PROGRESS, AGENTS.md, `condor/README.md`.
- **Notebook 15** (`15_trigger_efficiency_v2.ipynb`): the safety of the version-2 control histograms (written to
  `trigger_eff_v2_results`; section 6 reads the data only through it), the signal in fine ΔR bins
  and against the generated ΔR, by stage and by path, the EXO-21-006 correction per muon
  (`exo_d0_effect_per_muon`), and in data where the J/ψ pairs are lost and the efficiency against
  the other muons, the bending, the muon stations and pileup. New helpers in `systematics_study.py`:
  `selection_fraction`, `total_fraction`, `TRIGGER_STAGES`, `trigger_drawable` and the other display
  helpers (notebooks 13 and 14 keep their local copies; merging them is a possible refactor).

## State of 2026-11-26, 12:30: step 3 done and pushed (e4d40c6); the advisor's answers implemented

**The advisor's answers (2026-11-26).** (1) The FSR closure: MadGraph+Pythia is the most representative of
the signal simulation, so everything stays as it is (the pixel-veto factor per photon, 4.4% for
`CMS_ljreco_egm`). (2) The size rule makes sense: the whole range sets the size unless there is
meaningful evidence of a dependence on the kinematics. (3) Low priority: look at the stability of the
scale factors against the run period where the statistics allow (the DSA question). (4) An uncertainty
that covers the possible trigger bias is reasonable, as it hardly affects the results.
- **Done (2026-11-26).** Notebook 12, section 3.1: the pixel-seed check and the second generator from
  `fsr_pixel_seed_v1`, run (numbers as below), with the decision. Helpers in `systematics_study.py`
  (`pixel_veto_sf`, `fsr_seed_inputs`, `seed_outcomes`, `seed_passing`, `pixel_veto_factors`) and two
  synthetic tests in `tests/test_systematics_helpers.py`. README, `lj_reco_efficiency.md` (questions 2,
  5 and 6 answered), a comment at `CMS_ljreco_egm` in `systematics.yaml` (the registry is unchanged),
  and the AN (local): the generator choice in one sentence of the FSR paragraph, and the
  two-standard-deviation criterion of the size rule stated in the method.
- **Done (2026-11-26): the DSA factor per run period** (notebook 10, section 7; campaign
  `dsa_prompt_data_v2`, collision data approved 2026-11-26 for this use: 2,580 jobs over the skimmed
  DoubleMuon 2018 A to D, analysis triggers, collection `dsa_prompt_probes_z`, 68 blocks merged, the
  463 skipped files are empty). The skim keeps 99% of the 2018C probes with the same data/DY (0.8840).
  Data/DY with the analysis triggers: 0.891 (A), 0.886 (B), 0.884 (C), 0.881 (D), 0.884 for 2018. In
  common bins (those of 2018B after merging) every period agrees with the year within the factor's
  total uncertainty in all 32 bins (largest 1.3% below |eta| 0.9, 4.7% above 2.1), and 2018C sits at
  the average: the factor of 2018C applies to all of 2018. Helpers: `lj_cr_data(samples=)`,
  `in_period`, `period_spread`, `dsa_sf_groups`, `dsa_scale_factors(trigger=, groups=)`.
- **Deck and message (local):** `slides/dsa_periods_2026-11-26.tex` (9 slides) and
  `slides/dsa_periods_2026-11-26_mattermost.md`. The AN (local) has one sentence on the periods in the
  DSA paragraph.
- **Next:** the commit of all of this (asked for 2026-11-26), then the user pushes; the PR
  description is updated in chat.

## State of 2026-11-25, 17:30

**The advisor's answer on step 3 (2026-11-24):** proceed with the corrections and systematics,
taking the value from the nearest populated bin, with scale factors **per constituent** and their
uncertainties, then evaluate the lepton-jet reconstruction and selection with the corrections
applied, and assign an additional systematic if needed. He also asked whether the points of one bin
are offset in x in the deck's figures: they were, on purpose (10 to 12% of the bin width); the bins
are the same, and every point now sits at its bin centre (`CURVE_STYLES`).
- **Done.** The DSA-muon scale factor per DSA muon (notebook 10, section 6,
  `sidm/data/corrections/dsa_muon_sf_2018.json`, `dsa_muon_id` in the default corrections);
  `Histogram(entry_factors=...)` and the `_sf` probe histograms (collection `lj_reco_closure`);
  campaign `lj_reco_cr_v4` (1,699 jobs, no file skipped, 18 samples merged);
  `12_lj_corrected_closure.ipynb` run and interpreted; `CMS_ljreco_mu` (1.7% per muon-type lepton
  jet) and `CMS_ljreco_egm` (4.4% per egamma-type) in `systematics.yaml` (kind `per_lj`);
  `systematics_v4` (signal, 422 jobs); notebooks 03, 04, 05 rerun on it with ten systematics.
- **Results.** With every scale factor applied, data/simulation is 1.009 ± 0.006 for J/ψ lepton
  jets above 50 GeV (1.017 ± 0.003 at displaced vertices), 1.008 ± 0.017 for J/ψ pairs with two
  DSA muons, 1.044 ± 0.041 for FSR photons above 30 GeV. The corrections lower the signal in region
  A by a median 18% (2Mu2E) and 26% (4Mu), most of it the DSA factor; the expected limits rise by
  23% and 37%; the two lepton-jet terms add about 0.5%. Exclusion: 3 and 1 of 48 integrated, 14 and
  17 binned.
- **Checks on a few simulated files (scratch, not committed):** a quarter of the passing J/ψ
  lepton jets above 50 GeV are one PF plus one DSA muon (so the J/ψ closure tests the DSA factor
  inside lepton jets); in the signal a DSA muon of a selected muon-type lepton jet is nearly always
  needed for its two muons (one besides two PF muons in 0.4 to 1.1%). `ljs.muons` holds PF and DSA
  muons together; PF muons alone are `ljs.pfMuons`.
- **Waits on the group:** the size rule (nearest regions regardless would give up to 8.3% and 12%);
  2018A/D for the DSA factor; the trigger part of its uncertainty.
- **Done (2026-11-25): `fsr_pixel_seed_v1`** (see the log; analysed with scratch scripts, not
  yet in a notebook). The pixel seed: 11.5% of the FSR photons above 30 GeV have one; they still
  pass 42% (MiNNLO+PHOTOS) or 32% (MadGraph+Pythia) of the time, always through an electron-only
  lepton jet, so the veto factor applied as an efficiency reweighting lowers Drell-Yan by 2.6 to
  3.0% instead of the 4.9 to 5.0% of the per-photon factor (data/DY x0.976 to 0.979). The
  generator matters more: without scale factors the M50 samples pass 0.894 ± 0.010 (MiNNLO) and
  0.829 ± 0.024 (MadGraph); data/DY above 30 GeV, no SF / SF per photon / veto reweighted, is
  0.991 / 1.044 / 1.022 (MadGraph) and 0.924 / 0.973 / 0.949 (MiNNLO M50 with MadGraph M10to50).
  The 4.4% of `CMS_ljreco_egm` covers both generators as the factors are applied now; with the
  veto reweighted the envelope would be 5.1%.
- **Waits on the user and the advisor:** the follow-up on question 2 (drafted in chat); whether to
  keep the per-photon pixel-veto factor and 4.4% (proposed) or move to the reweighting.
- **Next:** on the answer, put the analysis into notebook 12 and `systematics_study.py` (and the
  README), then commit the new histogram, its test and the campaign config.

## State of 2026-11-24, 14:30

**The review of PR #90 and the feedback on step 2 are done and committed, not yet pushed.**
Part 1 (the limits on the analysis pair) and part 2 (version 3 of the control samples, in
simulation and in data) are finished, and the follow-ups to the reply on step 2 (2026-11-24) are
done: the DSA muons of prompt muons in data and the coverage map. The user pushes, answers the two
review comments, opens the MET-filter PR, and shares the summary deck.
- **Part 1, done.** `systematics_v3` (3,158 chunks, 4 empty files skipped) and
  `systematics_data_v2` (2,580 chunks, 463 empty files skipped) merged; notebooks 03, 04, 05 rerun
  on them with rewritten interpretations; README and AN Sec. 7 (local) updated. Data B, C, D:
  2mu2e 80, 17, 30 (prediction 45.3), 4mu 42, 5, 3 (prediction 70); 79, 19, 28 and 45, 12, 5 on the
  leading pair. The limits are a median 11% (2Mu2E) and 15% (4Mu) lower than on the leading pair,
  mostly from the background; the signal in region A is a median 1.7% and 4.9% lower (up to 26% for
  4Mu at 5 GeV and 300 cm), from the pair selection of PR #71: the axes alone change region A by at
  most 0.15% at eight points (three at 5 GeV, 150 to 300 cm; scratch script
  `abcd_pair_compare_5gev.py`). The 4Mu injection test has more toys near zero (31% at the limit),
  which a counting model of the four regions reproduces (C and D hold 5 and 3 events).
  `sidm/studies/sr_mljlj` (untracked) rerun too.
- **MET filters:** branch `passFlagsInBase` (`28a34f9`, off upstream `main`) for a separate PR,
  not pushed yet; its description is ready for the user. Whichever of it and PR #90 merges second
  drops the explicit `"pass flags"` of `SR_2mu2e`/`SR_4mu`.
- **Part 2, simulation done.** `lj_reco_cr_v3` complete (1,927 chunks, 114 samples merged at
  08:30; 2 empty files skipped). Ten signal files of the v10 production fail every attempt: each
  has a damaged basket (lzma data error) in at least one muon-vertex branch (`PatMuonVertex_*`,
  `PatDSAMuonVertex_*`, `DSAMuonVertex_*`), four of them in other branches too (`LHEPdfWeight`,
  `TrigObj_pt`, ...), found by reading every branch of each file. Only the v3 histograms read
  those branches, so `systematics_v3` read the same files without error. The campaign tool
  dropped them for good (`condor/campaigns/lj_reco_cr_v3/bad_files.txt`); the merge normalizes
  each sample to the events it processed, so this costs statistics only. Notebooks 07 (section 6)
  and 09 run with interpretations; README and `lj_reco_efficiency.md` (step 2, version 3;
  question 5 on DSA muons in data) updated.
- **Safety of version 3:** every region of the FSR Z sample is safe; every J/ψ vertex bin below
  15 cm is safe; the bin above 15 cm is a caution for shape uses (4Mu, 800 GeV, 5 GeV, 5 mm: 4.1
  events against 9,300, binned Z 1.28) and is never read (`lj_cr_data` zeroes it).
- **Part 2, data done.** `lj_reco_cr_data_v2` complete (2,580 chunks, the 463 empty files
  skipped, 68 samples merged at 11:45; the watcher moved 12 slow jobs, which then ran 17 to 27
  minutes). Notebook 08, section 6, run and interpreted. J/ψ above 50 GeV: the passing fraction in
  data is 0.979 to 0.985 at every vertex L_xy from 0 to 15 cm, data/simulation 0.995 ± 0.003
  above 1 mm; below 0.5 mm the simulated passing fraction exceeds one (few simulated prompt
  J/ψ), which the integrated ratio of v2 (0.988 ± 0.006) contains. Converted photons (FSR
  selection, above 30 GeV): data/Drell-Yan 0.94 ± 0.10, limited by the simulated statistics;
  unconverted 1.02 ± 0.04 (0.86 ± 0.09 above 60 GeV). `efficiency_ratio` now gives a positive
  uncertainty where the subtraction leaves a negative passing fraction (below the 30 GeV
  threshold), which had stopped the plot. Sections 1 to 5 print the same as before.
- **Documents:** README, `lj_reco_efficiency.md`, AN Sec. 7 (local: the J/ψ displacement with a
  new figure, the egamma comparison rewritten with the FSR selection for converted and
  unconverted photons) and the summary deck `slides/summary_2026-11-24.tex` (24 pages, local)
  updated.

- **Follow-ups to the reply on step 2 (2026-11-24).** Points 1 to 3 (J/ψ production radius and
  vertex, converted photons, closure) were already done in version 3. Point 4, DSA muons in data:
  approved for 2018C; the safety check of both DSA regions (notebook 09, section 5) found every
  region safe; campaign `dsa_prompt_data_v1` (636 jobs over the unskimmed DoubleMuon 2018C,
  `request_memory: 6GB`, since whole unskimmed files pass 2 GB; jobs that started at 2 GB were
  released with 6 GB) merged at 13:40; notebook 10: data/simulation 0.862 per prompt muon with
  Mu37_TkMu27 (0.80 above 120 GeV, 0.77 above |η| = 2.1; 0.87 to 0.88 with the other triggers),
  0.77 ± 0.01 for J/ψ pairs above 40 GeV with the analysis triggers, the square of the single-muon
  ratio. Point 5: the coverage map (notebook 11, from `lj_reco_eff_v1`): over the limit grid a
  median 97 to 99.7% of the muon-type lepton jets lie below ΔR = 0.03, 65 to 68% beyond 15 cm, 28
  to 29% above 300 GeV; 97% of the egamma-type ones above 120 GeV. README, `lj_reco_efficiency.md`,
  AN Sec. 7 (local: a DSA paragraph and figure) and the deck (25 pages, local) updated.
- Unskimmed DoubleMuon ntuples are on EOS for 2018A (2,762 files) and, in blocks, 2018D (not in
  `data.yaml`); 2018C has 636 of its 637 files.

**Next:** the user pushes `systematicsStudy` and `passFlagsInBase` (replies, PR texts and a
Mattermost summary were given in chat); step 3 (scale factors, with the DSA muons per muon) waits
on the group's answers in `lj_reco_efficiency.md` ("What is needed").

## State of 2026-11-17 (step 2 for the prompt regime)

- **Simulation:** campaign `lj_reco_cr_v2`, notebook 07: every region of both control samples is
  safe (with the sparse-bin rule, switch `STRICT_SPARSE_BINS`).
- **Data:** campaign `lj_reco_cr_data_v1` complete (2,590 chunks; 463 empty files skipped; 68
  samples merged). Notebook 08, read through the safety table: muon-type (J/ψ, above 50 GeV)
  data/simulation 0.988 ± 0.006 (endcaps 0.976 ± 0.008); egamma-type (Z → μμγ, unconverted
  photons above 30 GeV) 1.01 ± 0.04, 0.80 ± 0.08 above 60 GeV (112 probes).
- **AN Sec. 7** holds the measurement (two figures in `an_systematics/`); the deck
  `slides/systematics.tex` (38 pages, local) presents the study only: no AN updates and no
  references to the advisor (the user's rules).
- **Upstream `main` merged** (2026-11-17), with its lepton-jet pair selection (S. Abbott): the
  control-sample histograms are unchanged by it, the signal-region yields are not (−1.3% for 2Mu2E
  500/1.2/30 cm, −3.3% for 4Mu), which `systematics_v3` and `systematics_data_v2` take in.

**The user's workflow (2026-11-16):** after running anything, update the AN (in the advisor's
style, `an_systematics/WRITING_GUIDE.md`), then the summary deck (the study's results, without
the AN updates), then commit and paste an updated PR description in chat. Keep `slides/` and `an_systematics/` local.

## State before step 2 (2026-11-16, 17:10)

**Done: the advisor's comments on the PR, with data-driven results, and AN Sec. 7.** The
advisor asked (via the user) for a data vs simulation plot of the number of primary vertices in
the AN, for the systematics section to be fixed up in general, and for the systematic results
and Combine checks to be based on data-driven expected limits; he approved looking at data in
the control regions we suggested. The user approved: data through `Z_to_mumu_control_region`,
good-PV count only; and data through `SR_2mu2e`/`SR_4mu`, regions B, C and D only (m_LJLJ
included), region A never read, Combine blinded. Every data campaign runs on Condor and saves on
EOS (the user's rule).
- **Campaigns complete:** `npv_data_v1` (172 of 172 chunks, every 100th file of the 2018
  SkimNano V2 DoubleMuon data; 5 skipped files, all empty) and `systematics_data_v1` (2,580 of
  2,580 chunks, all 127,415 files; 463 skipped files, all empty); 68 data samples merged in each.
  30 slow jobs moved (nodes cmswn2176 and cmswn2236 excluded for every queued job).
- **Notebooks rerun:** 01 section 6 (NPV in data against the simulation), 03 (data-driven
  cards, integrated and 8-bin estimates), 04 and 05 (on the integrated cards), each with
  rewritten interpretations; the README is updated to match.
- **AN Sec. 7:** `an_systematics/` (git-ignored as a whole) holds the finished `systematics.tex`,
  its three figures (`npv_data_vs_simulation.pdf` and the two impacts plots), `references.bib`
  (three new references) and `WRITING_GUIDE.md`. Checked against the current `results.tex`
  (labels, macros, conventions) and compiled with stub macros: no errors, the only undefined
  references are those defined elsewhere in the AN. It states that the selection here is not
  the one of Sec. 8 (open question 4) and gives the predicted backgrounds (53.6 events in 2mu2e
  against 38.7 in Sec. 8, and 108 in 4mu at 3 pixel hits).
- **Code, uncommitted:** `campaign.py` `allow_data` (passes `--allow-data` through
  `submit_campaign.sub` and `run_job.sh`; default false) and `file_stride` (every Nth file),
  with tests (61 pass); the configs `npv_data_v1.yaml` and `systematics_data_v1.yaml` and the
  sample list `condor/samples_data_doublemuon_2018.txt`; collections `abcd_limits_data` and
  `pv_npvs_good`; `abcd_workspace.py --sr-data-blinded` (B, C, D from the payload's data block,
  region A's observation the prediction, each workspace checked bin by bin; free bins span 50
  times their content); `systematics_study.data_control_regions`, `write_payloads(data=...)`,
  `an_hypotheses`, `LIMITS_SUFFIX` (`_limits_data`), `LIMITS_METHOD` (`integrated`) and the
  NPV helpers; `systematics.yaml` with the three lepton scale-factor uncertainties; the
  `systematics_v2` Campaign's `data_dir`; notebooks 01, 03, 04 and 05; the README, AGENTS.md and
  `condor/README.md` notes on data campaigns.

**Next steps**
1. The user: review `an_systematics/` and say what to commit (the code, configs and notebooks
   above; `an_systematics/` and `slides/` stay untracked).
2. The lepton-jet efficiency with data (`lj_reco_efficiency.md`, step 2): scope each control
   sample before its first read; the group questions below still apply.

**Earlier, still open:** the slides (`slides/`, untracked, built on the simulation-driven v2
results) await the user's decision; a campaign `lj_reco_eff_v2` splitting the muon-type lepton
jets by constituent was offered.

**Notebooks** (inputs and outputs on EOS, read and written through xrootd)

| notebook | state | input | outputs |
|---|---|---|---|
| `01_pileup` | executed 2026-11-16 (section 6 with data) | campaigns `corrections_v1`, `npv_data_v1` | in the notebook, NPV figure on EOS |
| `02_jet_energy` | executed 2026-11-12 | campaign `corrections_v1` | in the notebook |
| `03_limits` | executed 2026-11-16, data-driven, with interpretations | campaigns `systematics_v2`, `systematics_data_v1` | `.../systematics_v2_limits_data/` |
| `04_systematic_effects` | executed 2026-11-16, with interpretations | outputs of 03 | `.../systematics_v2_limits_data/effects/` |
| `05_fit_checks` | executed 2026-11-16, with interpretations | outputs of 03 | `.../systematics_v2_limits_data/fit_checks/` |
| `06_lj_reco_efficiency` | executed 2026-11-14, with interpretations | campaign `lj_reco_eff_v1` | `.../lj_reco_eff_v1_results/` |

`...` is `root://cmseos.fnal.gov//store/user/scampbel/sidm_coffea_outputs`. After a change to
`systematics.yaml`, rerun 03, then 04 and 05; 04 and 05 stop if 03 is out of date. The
simulation-driven outputs of 2026-11-14 stay in `.../systematics_v2_limits/`.

**Campaigns** (configs in `condor/campaign_configs/`, run with `condor/campaign.py`, working
state in `condor/campaigns/<name>/`)
- `corrections_v1`: input of 01 and 02 (`.../corrections_v1`).
- `systematics_v1`: complete on 2026-11-13; superseded by v2, since it lacks the
  generator-filter efficiency.
- `systematics_v2`: complete on 2026-11-14 (3,158 jobs, 200 samples merged in
  `.../systematics_v2`); signal and simulated background of 03 to 05.
- `npv_data_v1`: complete on 2026-11-16 (`.../npv_data_v1`); data of 01 section 6.
- `systematics_data_v1`: complete on 2026-11-16 (`.../systematics_data_v1`); data of 03 to 05,
  read for regions B, C and D only.
- `lj_reco_eff_v1`: complete on 2026-11-14 (422 jobs, 180 samples merged in
  `.../lj_reco_eff_v1`); input of 06.

**Registry** (`systematics.yaml`, seven entries): `lumi_13TeV` flat 0.83%, `CMS_pileup` from
the pileup weight variations, `CMS_l1_prefiring` flat 1%, `CMS_jet_energy` from the isolation
scaled by 1.10, and `CMS_eff_m_id`, `CMS_eff_e_reco`, `CMS_eff_g_pixelveto` from the scale-factor
variations.

**Results to keep in mind** (details in the README and in the notebooks' interpretations)
- Data control regions: 2mu2e B, C, D = 79, 19, 28 (prediction 53.6); 4mu at 3 pixel hits 45,
  12, 5 (prediction 108). AN Sec. 8 has 66, 17, 29 (38.7) in 2mu2e, with its own selection.
- NPV in the Z region: mean 24.8 in data and 24.4 in the simulation, inside the 23.4 to 25.4 of
  the pileup variations; the data are wider. Reweighting the signal by the data/simulation
  ratio changes it by a median 0.2%, at most 1.0%.
- With corrections and systematics the data-driven expected limits are higher by a median of
  5.2% (2Mu2E) and 1.4% (4Mu) over the AN's 60 hypotheses per final state, nearly all from the
  corrections (signal in region A 4.6% and 1.4% lower); the seven systematics alone change no
  limit of the grid by more than 0.27%.
- Impacts about each nuisance's own size, at most 1%, against 60 to 100% statistical
  uncertainty. Signal injection: every fit converges in both channels, median pulls −0.15 to
  0.01, half-widths 0.96 to 1.02; in 4Mu a quarter of the toys at the expected limit fit r near
  zero (region D holds 5 events), so the mean fitted r is 11 to 12% low.
- At the shortest lifetime, five 2Mu2E points have 22 to 38% signal statistics in region A, and
  their pileup values reach 22% (one limit moves by 4.7%).
- Lepton-jet efficiency, step 1: on the limit grid only the shortest lifetime decays mostly
  inside the pixel layers; the 4Mu muon-type efficiency is 0.91 below 10 cm, 0.82 from 10 to
  100 cm and 0.33 beyond 300 cm; egamma-type 0.89, 0.80, zero beyond 140 cm.

**Open questions for the user or the group**
1. The 4mu method and working point: AN Sec. 8 uses at most 2 pixel hits (C and D empty in
   data); here 3 pixel hits, where the estimate rests on 5 events in region D: group.
2. Lepton-jet reconstruction efficiency (`lj_reco_efficiency.md`, "What is needed"): scale
   factors per lepton jet or per constituent, the provisional value until step 2, and how to set
   the uncertainty of the most collimated muon pairs (m_Zd = 0.25 GeV at 800 and 1000 GeV),
   which no control sample reaches: group. Data control samples may now be read (the advisor's
   approval), one at a time and scoped first.
3. The shortest-lifetime points: cap their per-point values or take pileup from the
   neighbouring lifetimes, if they stay in the limits; and whether to cover the wider NPV
   distribution in data explicitly (README open item 4): group.
4. The selection here is not the one of AN Sec. 8: the HEM electron veto and the `mu_veto` are
   not defined in the repository, and the dz and dxy spread cuts of `SR_2mu2e`/`SR_4mu` filter
   only the `mu_ljs` view, so they never reach the `abcd6d_*` histograms. A fix needs the
   vetoes' definitions, a decision on the spread cuts (drop the lepton jet or veto the event)
   and new campaigns: told the user, not changed.
5. Whether 03 should carry the agreed 4mu bin merging: offered to the user, not done (the
   20% per-bin uncertainty for 2mu2e is in the binned data-driven cards).
6. Write access to the `lpcmetx` group area: until then merged outputs stay in the user area.
7. Lepton-jet control samples that our inputs cannot give (`lj_reco_efficiency.md`, question 5):
   cosmics (no cosmic simulation; both legs always reconstructed in our triggered, skimmed data)
   and J/psi -> ee (needs EGamma data), so the displaced muon-type regime has no data
   measurement: produce those inputs or cover the regime otherwise: group.
8. The sparse-bin rule of the safety check (`lj_reco_efficiency.md`, question 6): used with the
   user's agreement (2026-11-16) until the advisor rules; `STRICT_SPARSE_BINS` in
   `systematics_study.py` switches it off: advisor.

**Committed** (2026-11-14, branch `systematicsStudy`, for a pull request to `main`, not
pushed): the study folder, the framework and limit-tool changes it needs, the campaign configs,
and AGENTS.md and CLAUDE.md; upstream `main` merged in (`d49cb56`), the fix for its
normalization (`2a7d2e2`), the rerun (`adf894c`) and its log (`9190041`). The branch also
carries the campaign-configs commit `c40f468`, not yet in `main`. Left out on purpose
(AGENTS.md): job lists, filelists, logs, `condor/campaigns/`, outputs, and the local notes in
`sidm/studies/limit_plotting/`. Everything of 2026-11-16 is uncommitted; stage by explicit path
only.

**Environment**
- `cmsenv` in `CMSSW_17_0_0_pre4/src`, with `PYTHONUSERBASE` set to the repository's
  `.python_userbase` (`/usr/bin/python3` lacks numba).
- Combine: `/uscms_data/d3/scampbel/CMSSW_14_1_0_pre4` (v10.2.1, with `combineTool.py`); the
  scripts in `sidm/scripts` set it up themselves.
- Grid proxy for Condor and EOS: `X509_USER_PROXY` set to its copy on the shared disk
  (`condor/README.md`, section 11); the current one is valid to about 2026-11-21.
- Executing a notebook, from this folder: `python3 -m jupyter nbconvert --to notebook --execute
  --inplace --ExecutePreprocessor.timeout=7200 --ExecutePreprocessor.kernel_name=python3 <notebook>`.

## Log (newest first)

### 2026-12-13

- (Evening) Murtaza Safdari's review of PR #90 at 7f7c509 (current state above): every comment
  checked against the code, the stored outputs and the menu. Comments 1 to 8 were addressed by the
  work of 2026-12-12; the rest held. Fixed: the stage key "no L1 muon seed" (notebooks 13 and 14,
  the test); the corrections of the finished campaigns written out (eight configs) with notes in
  `corrections.yaml` and `template.yaml`; the provenance of the trigger campaigns and
  `systematics_v5` in their headers (from the tarball times: `trigger_eff_v3` ran from the tarball
  of 2026-12-11 15:52, `trigger_eff_egamma_data_v1` from that of 2026-12-12 00:08, which differed
  only in the form of one fill function, `trigger_eff_v4` from that of 07:55, which differs from
  the working tree of today only in comments and docstrings); the exception for `CMS_trigger_stat`
  and `CMS_trigger_ref` in the README, `systematics.yaml` and `trigger_efficiency.md`; the small
  things. Measured the two-tag share of the Z probes on three Drell-Yan files (98.3% above 30 GeV;
  variance factor 1.98), added `Z_PAIR_VARIANCE_FACTOR` and `scale_variances`, and reran notebook
  15 (no error; every Z uncertainty × 1.41, no central value moved; figures recopied to the deck).
  Reran notebook 13 (no error; numbers and safety table unchanged). Notebook 14 edited, not rerun.
  Tests (three new) and pylint pass. AGENTS.md and CLAUDE.md moved to the local branch `agentRules`
  (user's decision). The reply to the review written for the user to post. Committed in two commits
  (the rule files out of tracking, then the work of 2026-12-12 and 2026-12-13), not pushed.

### 2026-12-12

- (Midday) A review note (relayed by the user) on the L1 seeds, the seed list and the luminosity
  of the EGamma ntuples; each claim checked (current state above). Read the seeds of the four
  analysis paths and of Mu37_TkMu27 from the 2018 menus on CVMFS: they share none, so the earlier
  statement that the factors measure the HLT only was wrong. Checked on a few simulated files which
  seeds of the old list fire without the four (only L1_DoubleMu_15_7_Mass_Min1). Corrected
  `hists.TRIGGER_L1_DIMU` (with tests), remade the code tarball and ran `trigger_eff_v4` on the
  signal (submitted 07:58, merged after one stalled job was moved). Reran notebook 13 on it and
  rebuilt notebook 15; rewrote the L1 statements of `trigger_efficiency.md`, the README, notebook
  14's markdown, `corrections.yaml` and `systematics.yaml`; the deck got two slides on the
  correction and the post a paragraph. While checking the deck, two roundings of the "passes"
  column (from `trigger_eff_v2`) were fixed: 63 to 64% for 2mu2e and 95 to 97% for 4mu (were
  0.63 to 0.65 and 0.96 to 0.97), and "no probe passes with a single-muon seed alone" became "almost
  none" (0.016 ± 0.008% of the passing probes in simulation). The EGamma data were not reprocessed:
  that needs the group's approval.
- (Morning) The deck and Mattermost post on the cross-check (`slides/trigger_egamma_2026-12-12*`),
  every number checked against the outputs of notebook 15 and every slide looked at. The remark
  that the Z rate of the data is about 0.75 times the simulated one went out of notebook 15 (a
  markdown cell; the outputs are unchanged) and `trigger_efficiency.md`: it rested on the 30%
  luminosity estimate from the share of the 2018D files, so the rates are not compared.
- (Early morning) The EGamma data campaign finished at 02:08 and was merged; notebook 15 ran on it,
  first on a scratch copy without its last cell, so that the figures and results went to EOS only
  from the final run (the safety cell rewrote the same `safety.json`). All 1,307 Z probes above 30 GeV fell in 2018D: DAS shows that the 42 blocks of the
  EGamma ntuple list are 42 of the 71 blocks of `/EGamma/Run2018D-12Nov2019_UL2018-v8/AOD`, so the
  ntuples hold part of 2018D, not all of 2018 as the config and the docs said (corrected: config
  header, samples file, `trigger_efficiency.md`). The notebook now says so (section 4), compares
  the mass shapes with the simulation scaled to the data (`plot_mass_data_mc(scale=...)`, as
  notebook 10), drops the 2018C comparison and the period checks when one period has data, prints
  the J/ψ L1 loss instead of a figure with no drawable data bin, gives the χ² of the Z map against
  the adopted one, and has a result after each section and a summary (section 10). Run in place
  (no error; outputs to EOS). Results: current state above. `trigger_efficiency.md`, the README
  and this file updated.

- (Night) Retry rounds 4 to 6 of `trigger_eff_v3` dropped parts 0 and 41 (round 4), 37 (round 5)
  and 36 (round 6) of 4Mu_800GeV_0p25GeV_0p025mm, each in the list of the direct read, and the
  campaign was complete at 00:05: 1,926 chunks, the 2 files that finished chunks skipped hold no
  events, 114 samples merged (the sidecar of 4Mu_800GeV_0p25GeV_0p025mm lists its 40 good files).
  Ran sections 1 to 3 of notebook 15 on all of it, which wrote the safety table to EOS (current
  state above): the Z probes may be read in every bin, the J/ψ pairs from 20 to 150 GeV. The other
  numbers of sections 1 and 3 match those of the evening. Remade the code tarball, then submitted
  the data test (`trigger_eff_egamma_data_test`, 6 jobs, cluster 86809403 on lpcschedd6; the
  watcher excluded the 16 slow nodes while the jobs were idle and moves a job only after about 3
  hours, since no earlier EGamma campaign gives a normal time). The test took 8 to 10 minutes per
  job, of which about 7.5 are the job's Python environment and 23 s per file the processing; peak
  memory 0.6 to 0.7 GB. Merged it and read it through the safety table (`lj_cr_data`, a scratch
  script printing counts only) to check the structure before the full campaign: the gate zeroes
  the events without the reference and the J/ψ pairs above 150 GeV, and the run period is filled
  from the run number (the 4 Z probes of the 21 files are all in 2018D, which holds about half of
  the luminosity). Set 30 files per job and 2 GB (the simulation of `trigger_eff_v3`, with the
  same histograms, peaked at 1.26 GB) and submitted `trigger_eff_egamma_data_v1` at 00:26
  (cluster 86809443, 1,137 jobs). Done at 02:08, every chunk at its first execution, no file
  skipped; merged.

### 2026-12-11

- (Evening) The group approved the EGamma cross-check; the user asked for all of it, with the
  signal region kept blind in the EGamma data. Copied the ntuple list into the repository (checked
  identical to the original) and checked the format of five files from their branch lists alone.
  Built the histograms, objects, channels and blinding (current state above) and checked them on
  simulation: on five Drell-Yan files the EGamma reference fires for 4 of 6,963 Z candidates
  (0.06%, against 88.7% for Mu37_TkMu27); environment 0 of the new Z histogram equals
  `trigger_z_probes_alone` exactly, flow bins included (157,338,614.6 weighted probes, 129,094,000.8
  passing). On three files of each of three signal points (800 GeV, 5 GeV, 0.5 mm in both final
  states; 2Mu2E 200 GeV, 1.2 GeV, 0.48 mm) the blinding cut keeps 30 to 56% of the events, and the
  Z probes left in 4Mu (55 events at 1 fb) all lack the EGamma reference. `trigger_eff_v3` was first
  submitted at 15:40, then removed by its clusters (my own jobs; 3 chunks done, deleted) when the
  run-period axis was added, so that the data and the simulation come from the same code;
  resubmitted at 15:53. Wrote the study helpers, their tests and notebook 15; the AGENTS.md
  definition of collision data now names the EGamma ntuples. Ran every cell of notebook 15 on mock
  inputs and redrew its figures (ratio labels and ticks, the L1 range near one, titles, the mass plot
  on a log scale); the whole test suite passes. By 16:23, 86 of the 1,926 chunks of `trigger_eff_v3`
  were done (median 18 minutes and at most 1.0 GB per job). The first 60 of the 386 Drell-Yan (M50)
  chunks, read before the merge: the EGamma reference fires for 0.0087% of the Z probes (single
  electron 61%, photon 34%, double electron 5%), about 5,600 probes in the 2018 data and 1,700
  simulated events with the full sample; given it, an L1 seed is missing for 0.41% of the probes
  and a dimuon seed for 3.9%; the EGamma trigger object lies within 0.1 of a probe muon for 11% of
  them and none is found for 19%; the period axis holds only 0 and no file lacks an L1 seed (code
  4 empty), as expected in simulation. At 17:54, 1,830 chunks were done and 16 signal chunks had
  failed in all three attempts, each on one file whose `TrigObj_pt` branch cannot be decompressed
  (lzma data error; checked on one file: the other 2,008 branches read). Only this campaign reads
  the trigger objects, so the earlier campaigns never met it. `retry --submit` dropped the 16 files
  (`condor/campaigns/trigger_eff_v3/bad_files.txt`) and resubmitted the chunks (lpcschedd5, cluster
  31349984, its own watcher logging to `watch_retry1.log`); the merge normalizes each sample by the
  weights of the files it processed, so the dropped files do not bias the signal yields. At 19:58
  the retry had left 6 chunks failing, each on another damaged file: the processor stops at the
  first unreadable file of a chunk, so each round can reveal only one per chunk. Read the
  trigger-object branches of the 140 files of those 6 chunks directly (simulation, a scratch
  script): 13 are damaged, all in `TrigObj_pt`. `retry --submit` dropped the 6 that had failed
  (round 2, lpcschedd6, cluster 86808266, `watch_retry2.log`); the 7 left are
  4Mu_800GeV_0p25GeV_0p025mm parts 0 and 13 (chunk 0) and 36, 37, 41 and 48 (chunk 1), and
  4Mu_800GeV_1p2GeV_0p12mm part 21 (chunk 0). That makes 10 of the 50 files of
  4Mu_800GeV_0p25GeV_0p025mm damaged, and 29 found among the 4,701 signal files of the campaign; the
  chunks that finished read every trigger object their histograms needed, so their outputs are
  complete. Merged the 108 complete
  samples (20:09); the watcher moved the last 2 background chunks (DYJetsToLL_M10to50 47,
  QCD_Pt80To120 22) off slow nodes at 19:43. Dry run of sections 1 to 3 on those 108 samples, with the
  outputs in a scratch directory: the safety check refused to judge 92 of the 96 grid points, as it
  should, and wrote nothing; with the safety cell left out, sections 1 and 3 ran. Without
  DYJetsToLL_M10to50 and QCD_Pt80To120: about 8,200 Z probes in the peak fire the EGamma reference
  (Drell-Yan 5,300, diboson 2,600, whose real electrons fire it, tt̄ 300), 5,600 above 30 GeV after
  the subtraction; efficiency 0.872 ± 0.008 given the reference against 0.855 with none (+2.0 ±
  1.0%, from |η| above 2.0: 1.12 ± 0.06); L1 loss given the reference 0.19 ± 0.10%; α 1.031 ± 0.004
  given it against 1.029 with none. The J/ψ pairs given the reference are QCD events of large weight,
  about 60 effective events (efficiency 0.58 ± 0.13, an L1 "efficiency" of 1.04 after the sideband
  subtraction), too few to compare the data with. Notebook 15 therefore compares the J/ψ data with
  the simulation without a reference (sections 6 to 8; what the adopted factor and its α refer to),
  and the Z data with both: given the reference (a bias cancels) and, corrected, without it (a test
  of the assumption the J/ψ comparison makes), also for the |η| map. Section 8 adds a table per |η|
  of the pair against the adopted factor and its uncertainties. Every cell ran again on the mock
  inputs; the figures were checked. Round 2 ended at 21:01 with the 3 chunks the scan predicted;
  round 3 (lpcschedd6, cluster 86808774, `watch_retry3.log`) dropped parts 13 and 48 of
  4Mu_800GeV_0p25GeV_0p025mm and part 21 of 4Mu_800GeV_1p2GeV_0p12mm, all in the scan's list.
  Merged 4 more samples (112 of 114; every background). Sections 1 and 3 again, now on every
  background: the Z numbers are unchanged; the J/ψ pairs given the reference hold 73 effective
  events (2.3 × 10^4 in the peak, QCD 1.9 × 10^4), efficiency 0.71 ± 0.23 given it against
  0.820 ± 0.011 with none, an L1 "efficiency" of 1.18 ± 0.16 and α 0.77 ± 0.18 given it. α without
  a reference, per |η| of the pair, 0.980, 0.831 ± 0.040, 0.981, 1.015 ± 0.196, reproduces the
  adopted values (0.980, 0.830, 0.978, 1.045) from `trigger_eff_v1`. Round 3 ended at 22:08 as
  the scan predicted: 4Mu_800GeV_1p2GeV_0p12mm complete and merged (113 of 114). Round 4
  (lpcschedd6, cluster 86809035, `watch_retry4.log`; both jobs started at once on nodes not known
  to be slow) dropped parts 0 and 41 of 4Mu_800GeV_0p25GeV_0p025mm, both in the scan's list; it
  ended at 23:04 with chunk 0 done. Round 5 (cluster 86809208, `watch_retry5.log`) dropped part 37.
  `trigger_efficiency.md` now quotes the full simulation's Z probe count instead of the estimate
  from five files.
- (Afternoon) The advisor asked for the signal in the 4mu regions C and D above 400 GeV, and for
  the difference between the reference and L1 uncertainties of the trigger. Computed from
  simulation with `region_shapes_6d` and `safety_row` (a scratch script, `PROMPT_PROMPT` with
  `mass_floor=400`, `mass_ceiling=None`): numbers in the current state above. With the Z_d
  branching fractions instead of each final state as its own benchmark, region C above 400 still
  expects about 5.9 events (800 GeV, 0.25 GeV), so it stays unsafe. Downloaded and summarised the
  EGamma ntuple list (not copied into the repository yet); listed the EGamma HLT paths and L1 EG
  seeds in the simulated ntuples (132 EGamma-like HLT paths; those with a muon leg, such as
  Mu37_Ele27 and Mu8_DiEle12, must stay out of a reference).
- (From the night of 2026-12-10) The user asked to put the trigger factors adopted on 2026-12-08 into
  the limits and to submit the signal campaign this needs. Built the correction file, the
  correction kind `trigger`, the registry kind `per_point` and the five `CMS_trigger_*` entries
  (current state above). Checks before the campaign: the processor on one file each of
  `4Mu_500GeV_5p0GeV_80p0mm` and `2Mu2E_500GeV_1p2GeV_9p6mm` gave region-A kappas close to notebook
  14; 200 tests passed.
- `systematics_v5` submitted at 07:27 (lpcschedd6, clusters 86806668 and 86806669), after the user
  made the proxy. The watcher's first `condor_qedit` failed: the LPC wrappers of `condor_qedit`,
  `condor_hold` and `condor_release` need `-name <schedd>`, which it now reads from each job's
  GlobalJobId. By then 111 jobs had started, three of them on known-slow nodes, which were moved by
  hand. The user disconnected after the submit.
- After the user came back: every chunk DONE by 08:28, the watcher had moved none; `skipped` found
  the 4 empty files of v4 and nothing to retry; merged.
- Validation on the 96 points of the limit grid: region A of v5 over v4 is 0.842 to 0.875 (2Mu2E)
  and 0.935 to 0.954 (4Mu), +0.3 to +2.2% and +0.05 to +0.9% from notebook 14's correction (the
  |η| of the lepton jets instead of the muons, and the exact d0 instead of the upper bin edge).
- 03 stopped twice: the L1 table covers the 96 points of the limit grid, while 03 builds the
  kappas of all 180 samples. `scale_factor` first filled a missing point from its final state, m_B
  and m_Zd, which failed at m_B = 100 and 150 GeV; it now takes the largest value of the final
  state and m_Zd at the nearest m_B (all 180 samples checked: 96 measured, 84 filled; test
  extended). The value of 200 GeV overestimates the L1 term at 100 and 150 GeV, since it grows
  with m_B.
- 04 stopped at the size maps: `plot_tools.exclusion_map` draws a log colour scale, which fails on
  the all-zero map of `CMS_trigger_dR` in 4Mu. 04 now skips a map that is zero at every point of a
  final state and says so; `plot_tools` is unchanged.
- 03 (20 min), 04 (48 min) and 05 (9 min) rerun; results in the current state above. The text of 03 quoted
  ±106 on r̂ in the pull plot, which the run of 2026-12-10 gave as ±99; it is ±37 now. The deck's
  figures are drawn at slide size by `slides/deck_limits_2026-12-11_figs.py` (the limits of v5 and
  v4 and the backup of the isolation-|Δφ| plane); the trigger figure needed a wider right margin
  for its row labels.
- 05 rerun (9 min); results in the current state above. The deck, checked slide by slide: five
  slides ran over the page and were shortened, and the trigger figure was redrawn shorter, with
  larger text. The Mattermost post had the change of the yield as 13 to 16% (2Mu2E) and 5 to 7%
  (4Mu); the validation gives 12.5 to 15.8% and 4.6 to 6.5%, so it now says 12 to 16% and 5 to 6%.

### 2026-12-10

- (Evening) The user asked to remake every limit plot in the planes the group chose (2mu2e
  isolation against |Δφ|, 4mu isolation against displacement) with the full set of corrections and
  systematics, to commit it, and for the push commands, an updated PR description and a deck. The
  decision was checked in the `vr_abcd_4mu` log (2026-11-25, evening: 4mu isolation-displacement
  without a non-closure uncertainty for now, 2mu2e keeps isolation-|Δφ| with its 20% per-bin
  uncertainty).
- Implemented as in the current state above; the data the 4mu plane reads (regions A and B of the
  prompt-prompt validation region at 150 to 400 GeV) were approved on 2026-11-21 and are read only
  after `prompt_prompt_safety`, which reproduces the safety rows of that study (B 300.41, S 0.3246
  in C). The outputs of 03 were backed up on EOS first
  (`systematics_v4_limits_data_backup_2026-12-10/systematics_v4_limits_data/`).
- 03 (17 min), 04 and 05 rerun, then 07, 09 and 13 (the shared safety rows). Comparisons on the
  limit grid: 2Mu2E new/old 1.000 at all 48 points in all four sets; 4Mu integrated 0.309 (0.247 to
  0.473) with corrections and 0.311 without; binned 0.907 (0.380 to 1.030); against the
  `vr_abcd_4mu` cards (iso_disp_v4) 1.000 (integrated) and 0.995 to 1.000 (binned). At 800 and 1000
  GeV the binned 4Mu limits rise by up to 3%: region C of the isolation-|Δφ| plane held about 1% of
  the signal of region A there, the new one less than 0.1%. Off the grid, the short-lifetime 4Mu
  points at 100 to 200 GeV put more signal in C than in A (4.3 against 0.15 events per fb at
  150 GeV, 5 GeV, 0.27 mm), so their limits fall by up to a factor 37; they are not drawn.
- With the Z_d branching factors the expected exclusions stay 0 and 0 (integrated) and 4 and 4
  (binned), 5 for 4Mu without corrections and systematics.
- The deck's Brazil grids are redrawn at slide size (`slides/deck_limits_figs.py`, local: the
  panels of `plot_tools.draw_brazil`, 15 to 17 pt text, the legend below; the earlier limits come
  from the EOS backup); the notebook's are 12 by 9 inches with 11 to 13 pt text, about 4 pt on a
  slide. The deck calls the isolation-|Δφ| limits "the previous limits": the last talk the group
  saw was on the trigger, and the methods deck of 2026-11-25 showed only the 4mu exclusion count.
- 04 and 05: 2Mu2E identical to the afternoon run (the toys are seeded). 4Mu: impacts as before
  (`CMS_ljreco_mu` 3.4%, DSA muons 2.1%), the signal statistics of region C no longer act (0.6%
  before); the limit breakdown moves in steps of about 0.197%, the same relative step at limits
  from 1 to 120 fb, so it is the resolution of the limit calculation; injection unbiased (one toy
  fit at three times the limit ends with status −1, r left at its start value); the scan with the
  signal injected reaches −2ΔlnL = 2.6 at r = 0.07 fb (0.46 before); r correlates −0.57 with B and
  ±0.31 with C and D (±0.74 with C and D before).
- Interpretations rewritten: 03 cells 4 and 12, 04 cells 4, 10 and 13, 05 cells 4, 7 and 10. Two
  roundings of the earlier 04 text are corrected (the 2Mu2E impact of `CMS_ljreco_egm` is 4.37%,
  written 4.3%; r is −72%, written −73%), and 03 no longer says the simulation "overestimates" the
  DSA muons by 14% (data are about 14% below it). README: the results of 04 and 05, open item 2,
  and the J/ψ closure of the summary table (1.012 ± 0.007, which still read 1.009 ± 0.006 from
  before the mass-window fix).
- Tests: 195 pass (every tracked test file but `tests/test_lj_vertex_chi2.py`); a docstring added
  to `Selection.describe`, which this work changes.
- pylint: no new errors (the ROOT no-member messages as before), one more refactor message
  (`region_shapes_6d` has 15 branches).

- The user asked to audit the PR before committing and pushing it: only what reproduces the
  systematics and corrections, no code duplicated from `main`, then rerun everything and look for
  errors that could have changed results. Decisions (the user): keep the three limit tools trimmed
  to what this study uses, keep the `AGENTS.md` rule in this PR, merge `main` and keep the outputs,
  and turn the trigger notebooks into two that only derive the corrections. `slides/`, `sr_mljlj`
  and `limit_plotting` (beyond the three tools) are not part of the PR.
- Backup of the earlier state: local branch `systematicsStudy_preAudit` (9b5d744).
- Removed: the `vr_abcd_4mu` study and the talk plots (both in the history of
  `origin/systematicsStudy`, 8f25319), the configs `systematics_v1`, `systematics_v2`,
  `systematics_data_v1` and `trigger_eff_data_v2`, and what the limit tools, `hists.py`,
  `objects.py`, `hist_collections.yaml` and `systematics_study.py` held only for them or for the
  dropped trigger studies. `.gitignore`, `limit_plotting/README.md` and `abcd_datacards.py` are as
  in `main`.
- `main` merged (4912dda, the MET filters in the base selection); the duplicate "pass flags" of
  this study's selections removed (the resolved cuts are the same).
- Trigger notebooks 13 to 18 replaced by `13_trigger_efficiency.ipynb` and
  `14_trigger_corrections.ipynb`, generated from the old ones by a script (sections kept as they
  were, shared helpers from `systematics_study.py`, legends at 19 pt). Every table they write is
  byte-identical to the old one (`signal_efficiency.csv`, `exo_d0_effect.csv`, `safety.json`, the
  stage rows of `signal_stages.csv`, `data_simulation_tables.json`, `jpsi_purity.json`,
  `trigger_sf_proposal.json`, `trigger_sf_signal.csv`, `trigger_sf_checks.json`); every figure
  checked. `trigger_efficiency.md` and the README rewritten for them.
- Auditors on the trigger, lepton-jet and limit parts (three agents, then each finding checked):
  - the J/ψ mass windows were one bin low in `mass_window` (`hist.loc` rounding on a Regular axis).
    Fixed, with a test, and notebooks 07, 08 and 12 rerun; numbers in the current state above. The
    trigger tables do not change (their windows were already on bin edges);
  - the model cross section of 03 has no Z_d branching factor (B = 1, each final state its own
    benchmark). Not changed; the counts both ways are below;
  - EXO-21-006 per muon or per dimuon: the current reading is conservative. Not changed;
  - the nested-region pull of notebook 12 (no effect, see the current state);
  - small text slips fixed (pixel veto 0.962, the barrel Z residual up to 200 GeV).
- Reruns: 01, 02, 06, 09, 10, 11 identical to the committed outputs; 13, 14 as above; 07, 08, 12
  with the new windows. The outputs of 03 on EOS were copied first to
  `systematics_v4_limits_data_backup_2026-12-10`. 03 gives the same printed results and the same
  four `limits.csv` (every expected limit and band edge), and 04 the same printed results, the
  limit breakdown included, and 05 the same (its toys are seeded): all three keep their committed
  outputs (04 with the text fix above).
- After the reruns: notebook 07's vertex panel fixed and rerun (current state); the README numbers
  checked against the outputs: pileup at most 1.70% on the limit grid (03), 23.1% at the shortest
  lifetime (2Mu2E_500GeV_5p0GeV_0p08mm), region A of the two points of 04 91.8% and 83.8% in the
  400 to 600 GeV bin; corrected where they differed. The README says the configs of
  `systematics_v1`, `systematics_v2` and `systematics_data_v1` are not kept (outputs on EOS).
- Expected exclusions with the final-state factors of `main` (`final_state_factor`: 2Mu2E 0.487,
  0.234, 0.048 and 4Mu 0.177, 0.117, 0.024 at 0.25, 1.2 and 5 GeV), against B = 1: with
  corrections and systematics, integrated 0 and 0 of 48 (B = 1: 3 and 1), binned 4 and 4 (14 and
  17), all at 800 GeV; without them 0, 0, 4 and 5 (3, 2, 14, 19). In the README; the convention
  is the group's.
- Committed on top of the merge in seven commits (what the PR leaves out, the selections, two
  options of `campaign.py retry`, the `AGENTS.md` rule, the J/ψ windows, the trigger notebooks,
  the README and this log) and pushed to `origin/systematicsStudy`.
- pylint: no new errors (only the ROOT no-member messages that appear where ROOT is importable),
  whole repository 8.87. Tests: all pass, with `tests/test_lj_vertex_chi2.py` left out locally
  because it opens the DoubleMuon fixture (two earlier runs of the audit included it, one
  finished and one stopped; pytest showed only pass or fail).

### 2026-12-08

- At the user's request, the checks deck was simplified to: question, answer, supporting plots, for
  each question in turn (the intro and summary slides dropped, two backup slides kept). The
  Mattermost summary was shortened to the two answers. Every slide checked again.
- The answers to the proposal deck (relayed by the user): the factors and uncertainties are adopted;
  below ΔR = 0.03 is accepted, neither hidden nor emphasised; the L1 uncertainty stands, with an
  EGamma cross-check if possible; the linear EXO-21-006 rule stands. Two new questions: flat in pT
  after the |η| factors? The signal efficiency below ΔR = 0.03?
- `18_trigger_sf_checks.ipynb` written (generated by a script) and run. The figures were redrawn
  twice:
  - the overlapping labels and legends fixed;
  - the J/ψ figure split into the barrel (main) and the other |η| bins (backup), each with its own
    band;
  - the legends and labels enlarged to 19 to 22 pt, with one legend below the signal panels, so they
    read at slide size.

  The 4mu residual estimate now takes the largest residual above 30 GeV for the leading muon, a true
  upper estimate. The 120 to 200 GeV bin used at first is not the largest in the barrel and the
  overlap. The estimate went from +0.85 to +2.27% to +1.1 to +2.5%.
- Deck `slides/trigger_sf_checks_2026-12-08.pdf` (9 slides, every slide checked) and its Mattermost
  summary. Updated: `trigger_efficiency.md` (the adoption, new section "Checks of the adopted
  factors", Step 3, answers to questions 6 to 9), the README (intro, the adoption, new subsection,
  open item 8, notebook 18) and this log. Nothing committed.
- The user: the 2018C scale factors serve all of 2018. Question 5 removed from the deck and the
  Mattermost summary (now four questions), a sentence added to the method slide, and the decision
  recorded in `trigger_efficiency.md` (question 2), the README and notebook 17's proposal.
- The group's answer to the deck of 2026-12-04 (relayed by the user): a systematic for the ΔR
  dependence (2mu2e only), the muon stations left aside for now, and an explicit proposal of trigger
  corrections and uncertainties for the group.
- `17_trigger_corrections.ipynb` written (generated, then edited in place) and run: the 4mu Z map, the
  2mu2e J/ψ factor per |η| with the ΔR dependence as an uncertainty, the statistical,
  reference-trigger, L1 and displacement uncertainties, and the per-point effect on the signal. The
  two figures were redrawn at a smaller size so their text reads at slide size, and the notebook rerun
  (numbers unchanged).
- Deck `slides/trigger_sf_2026-12-08.pdf` (10 slides, every slide checked) and its Mattermost summary;
  `trigger_efficiency.md` (new section "The proposed corrections and uncertainties", Step 3, questions
  5 to 8), the README (notebook 17, results, open item 8) and this log updated. Nothing committed.

### 2026-12-04

- The deck and its Mattermost summary reworded in plainer language at the user's request (the earlier
  talk is "the last update", not a dated deck; descriptive slide titles; "MC"). The figure titles of
  notebook 16 shortened and the notebook rerun (numbers unchanged). The MC rise at a fixed softer-muon
  pT is now quoted for 26 to 30 GeV and above 40 GeV only: the 30 to 40 GeV MC points (0.92, 0.84,
  0.96) do not rise steadily.
- Deck `slides/trigger_dR_2026-12-04.pdf` (10 slides, every slide checked; figures in
  `slides/figures_trigger_dR/`, data included, local only) and its Mattermost summary
  `slides/trigger_dR_2026-12-04_mattermost.md`, a follow-up to the deck of 2026-12-02 (which the group
  saw: the question came from it).
- The group's question on the ΔR dependence: notebook 16 written and run (40 s), interpreted;
  `trigger_efficiency.md` (new section), README (notebook 16, results) updated. The 2018 menu's
  definitions of the 23 GeV path read from `/cvmfs/.../CMSSW_10_2_9/src/HLTrigger/Configuration/python/HLT_GRun_cff.py`.

### 2026-12-02

- (17:40) The morning data deck was never sent, so the version-2 deck lacked its results: both rebuilt
  into one deck, `slides/trigger_efficiency_data_2026-12-02.pdf` (20 slides) with its Mattermost
  summary. Notebook 14's ratio panels got the tick fix of notebook 15 (rerun, numbers unchanged).
  Memory: a sent deck tells the whole story since the last deck the group saw.
- (17:00) Version 2 done: both campaigns merged, notebook 15 run in full and interpreted (sections 2
  to 8; no other muon above 15 GeV for 88% of the J/ψ pairs, 0.880 in data and 0.885 in simulation,
  and 97% of the Z probes, 0.968 and 0.976, numbers added on 2026-12-13 from its output, kept in
  the local snapshot 9b5d744), `trigger_efficiency.md` ("What version 2 says", answered checks, questions 3 and 5) and the
  README ("Version 2") updated; deck `slides/trigger_v2_2026-12-02.pdf` (15 slides) and its
  Mattermost summary written, every slide checked. Memory: cmswn2165 slow; size `request_memory`
  from the finished jobs' peak.
- (12:33 to 16:30) Campaign operations: the missing-path fix and `retry --keep-files`; the data jobs
  lowered from 6 to 4 GB (starved of slots); the signal sections run on the merged signal while the
  background finished; sections 2, 6 and 7 tested on simulation only.
- (10:31) Feedback: the ΔR shape (verified, notebook 13 section 9) and the tag-and-probe question
  (answered in `trigger_efficiency.md`). Version 2 written (histograms, collections, configs
  `trigger_eff_v2` and `trigger_eff_data_v2`, tests), tested locally, and submitted. AGENTS.md: data
  campaigns get every axis the study may need.
- (09:53) `trigger_eff_data_v1` done and merged; notebook 14 run in full (sections 2 to 4, with the
  purity check of the J/ψ peak) and interpreted; `trigger_efficiency.md` (new section "What the data
  say") and the README (data results, notebook 14 in the table) updated. Deck
  `slides/trigger_data_2026-12-02.pdf` and its Mattermost summary written; every slide checked.
- (09:06) The group's answers (see the current state). Campaign `trigger_eff_data_v1` written (header
  records the approved use) and submitted. Notebook 14 created: section 1, the first look with the Z
  probes of `dsa_prompt_data_v1` (data/Drell-Yan 0.939 above 30 GeV); sections 2 and 3 written for the
  new campaign. Notebook 13 gained section 8, the EXO-21-006 d0 correction on each signal point
  (`systematics_study.exo_d0_effect`), and its section 4 now points to it.

### 2026-12-01

- (20:53) Deck: the In short slide removed (user). EXO-21-006 describes its 2018 triggers
  without naming them; the description (two L2 muons, no beamspot constraint, pT > 23 GeV,
  |η| < 2.0, plus a version seeded for displaced muons) matches two of our four paths,
  `DoubleL2Mu23NoVtx_2Cha` and its `CosmicSeed` version, not the 25 GeV `Eta2p4` versions that take
  our acceptance to |η| = 2.4. Said so in the deck, `trigger_efficiency.md` and the Mattermost summary.
- (20:47) EXO-21-006 checked against the paper (arXiv:2205.08582, JHEP 05 (2023) 228): the
  displacement numbers match (0.99 and 0.96 per muon at d0 = 10 and 100 cm, uncertainties of about
  10% and 35%, correlated among its categories). Two statements fixed in `trigger_efficiency.md` and
  the deck: the paper describes its triggers without naming the paths (two L2 muons, no beamspot
  constraint, pT > 23 GeV, |η| < 2.0 in 2018, plus a version seeded for displaced muons), and the
  phrase "arise mostly from imperfect modeling of the HLT efficiencies" belongs to its tracker-muon
  range (0.74 to 1.08), not to the standalone-muon range (0.78 to 1.13).
- (20:00) Notebook 13 run on `trigger_eff_v1` (48 s), interpretations written, `trigger_efficiency.md`,
  the README and this file updated with the numbers. The figures were redrawn to stay legible at
  slide size (checked on every rendered slide). The deck `slides/trigger_efficiency_2026-12-01.pdf`
  and its Mattermost summary present the results, the safety table and questions 1 to 4. The
  numbers are in the current state above.
- (19:40) `trigger_eff_v1` done: every chunk finished by 19:30 (none failed), merged at 19:35.
  Chunk times: QCD 42 to 60 min (median per bin), DYJetsToLL_M10to50 72, signal 20. One WW chunk
  hung on cmswn2250 after writing its output and was moved; its output is complete (all its files
  processed, same size as the other WW chunks), so the merge did not wait for the requeued copy.
  Two signal input files were skipped, both without events. Notebook 13 started on the merged
  outputs. The results go to the group as a deck and a Mattermost summary
  (`slides/trigger_efficiency_2026-12-01.tex`, fixed slides drafted).
- (17:20) `trigger_eff_v1`: 107 chunks done before the `condor_rm`, 1,819 REMOVED, none failed.
  `campaign.py retry --include-removed` added (with `retryable` and a test in
  `condor/test_campaign.py`), since `retry` leaves removed chunks to a human; the 1,819 were
  resubmitted with it (cluster 31239737). Chunk times so far: signal a median 12 min, Drell-Yan 10.
- **Trigger efficiency started** (`trigger_efficiency.md`).
  - **Ntuple content:** all 651 HLT paths and the L1 seeds are stored; there are no trigger
    objects for the L2 legs, so the efficiency is measured per event.
  - **Samples:** the background skims `skimmed_llpNanoAOD_v2` do not require the analysis triggers
    (one Drell-Yan file: 27% pass them, and events with no muon are kept), so the simulation is
    unbiased. Only 2018C exists unskimmed in data.
  - **EXO-21-006 (same 2018 triggers):** prompt corrections 0.78 to 1.13 (STA-STA) from tag and
    probe; per-muon displacement corrections of 0.99 (0.96) at d0 = 10 (100) cm, with an
    uncertainty of about 10% (35%), from cosmic muons.
  - **New code:** four histograms, two channels and a unit test, checked with a local run on two
    files each of two signal points, Drell-Yan and QCD (no fill warnings).
  - **Campaign:** `trigger_eff_v1` submitted at 16:42.
  - **A watcher bug, fixed:** my first watcher read job Requirements evaluated rather than raw, and
    set "(undefined) && ..." on 127 idle jobs; I repaired them by `condor_qedit` (the original
    expression plus the exclusions). The watcher now reads them raw (`-af:tr`) and edits idle jobs
    in groups.

- (12:30) `dsa_prompt_data_v2` submitted 10:00 (cluster 86619898, lpcschedd6), the nine known-slow nodes
  excluded at submission and the 30-minute mover running; done 11:44. The last 21 jobs sat on a new slow
  node, cmswn2246 (58 min, period medians 20 to 31 min), and were moved by hand. Merged (68 blocks).
  Notebook 10, section 7: a first comparison against the factor's systematic alone, with each period's
  own merging of sparse bins, flagged 3 of 32 bins; two were sparse bins within the factor's total
  uncertainty, and one compared differently merged bins (80-200 GeV of 2018B against 120-200 GeV of
  2018). With common bins and the total uncertainty, which is what the correction applies, no bin
  departs. The rerun rewrites `dsa_muon_sf_2018.json` byte for byte.
- Advisor's answers (above). Notebook 12, section 3.1 added and run: it reproduces the scratch
  analysis of 2026-11-25 (seeded 11.2% / 11.5%, recovered through electrons 32% / 42%, veto factor
  per photon x0.9505 / x0.9509 against x0.9705 / x0.9744 reweighted, M10to50 -77.0 +- 24.2 probes
  from 22 effective events of mean weight 9.4, data/DY 0.991 / 1.044 / 1.022 and 0.924 / 0.973 /
  0.949). The pixel-veto factors are read through `Corrections` (0.9623, 0.8833, the same from CVMFS
  and the CI copy). The scratchpad was cleared again overnight; nothing in use depended on it.
- `dsa_prompt_data_v2` prepared (see above); its submission was blocked by the permission check and
  waits for the user. The 2018C safety table already covers it: notebook 09 judged the DSA probes at
  the luminosity of all of 2018 (64 million background events), with the trigger axes kept.

### 2026-11-25

- (18:30) Deck `slides/fsr_pixel_seed_2026-11-25.tex` (10 slides, local like every deck): seeded
  FSR photons, the veto per photon against reweighted, the two generators against the data, the
  M10to50 sample in the subtraction, data/Drell-Yan for every prediction, the egamma-type size and
  open points. Figures in `slides/figures_fsr_seed/`, drawn at slide size by the scratch script
  `fsr_deck_figures.py`; it shows control-sample data, so it stays off the MC-only EOS area.
- (17:30) `fsr_pixel_seed_v1` analysed. The last chunk (`DYJetsToLL_M50` 125) sat 3 h 10 min
  on cmswn2245, a known slow node that was not excluded at submission (sample median 9 min);
  moved at 16:34, done 16:46; merged 16:51, no file skipped. Checks: the campaign's
  `DYJetsToLL_M50` reproduces `lj_reco_cr_v4` exactly (0.8288 ± 0.0238 without factors), and the
  seed histogram gives the closure histogram's efficiencies (the m_mmg bins are the peak and
  sidebands). Gen-matched FSR probes above 30 GeV, MiNNLO+PHOTOS / MadGraph+Pythia: seeded 11.5% /
  11.2%; seeded pass 0.422 ± 0.024 / 0.321 ± 0.055, all through electron-only lepton jets;
  unseeded probes that pass the other photon cuts always pass; the other photon cuts pass 91.0% /
  88.4%. The veto reweighted (pass x SF, fail x (1 - SF e)/(1 - e), e the simulated fraction
  without a seed, 0.94 barrel and 0.72 endcap) against per photon, all probes after the
  subtraction: 2.6% / 3.0% against 4.9% / 5.0%. `DYJetsToLL_M10to50` is about 22 events of weight
  about 10, mostly in the upper sideband: -77 ± 24 probes at 0.19 ± 0.10 against 1,482 for
  `DYJetsToLL_M50`, which lowers data/DY by about 4%. To add it to `DYJetsToMuMu_M50`, the latter
  goes through `corrections_study.drop_genweight_outliers` (the 1.45e14 event, x632). Data/DY
  above 30 GeV, no SF / SF / reweighted: MadGraph M50 only 1.033 / 1.088 / 1.066; MadGraph
  M10to50 + M50 0.991 ± 0.039 / 1.044 ± 0.041 / 1.022; MiNNLO M50 only 0.958 ± 0.022 / 1.008 ±
  0.023 / 0.984; MiNNLO M50 + MadGraph M10to50 0.924 ± 0.025 / 0.973 ± 0.026 / 0.949. Scratch
  scripts (scratchpad, may be cleared): `fsr_seed_analysis.py`, `fsr_seed_closure_reweighted.py`,
  `fsr_closure_by_generator.py`.
- (13:15) Campaign `fsr_pixel_seed_v1` submitted (1,412 jobs, cluster 5088141, lpcschedd4;
  simulation only): `DYJetsToLL_M50` and `DYJetsToMuMu_M50` (independent, about three times the
  skimmed events, PHOTOS), channel `lj_cr_Z_to_mumugamma_alone`, collection `lj_reco_pixel_seed`:
  the new `lj_cr_zmmg_fsr_probes_alone_seed` (`zmmg_probe_seed_hist`: the probe's pixel seed,
  whether it passes the other lepton-jet photon cuts, a selected electron within dR < 0.025, and
  the photons and electrons of the lepton jet that makes it pass, `lj_composition`) and the FSR
  closure histogram with the scale factors (a second Drell-Yan sample for the closure).
  `zmmg_probe_gen_fsr` now also accepts a photon whose mother is the Z: PHOTOS attaches the
  radiation to the decaying Z, Pythia to the muon (checked on one file of each). Tested locally
  on 46 files (fills, no warnings); unit test for `lj_composition`; code tarball remade.
- First look from `lj_reco_cr_v3` (Drell-Yan, gen-matched FSR probes above 30 GeV): 11.6% have
  a pixel seed; with a seed they still pass 32% of the time (n_eff 72), without 88% (n_eff 577).
  About a third of the photons that fail the veto are recovered, so the per-photon pixel-veto
  factor (about 0.95 on these photons) would over-correct by about 2% of its 5%.
- Advisor's follow-up on step 3 (reply drafted in chat, not yet sent): (2) why the EGM scale
  factors do not improve the FSR closure (0.991 ± 0.039 without, 1.044 ± 0.041 with; mostly the
  pixel-seed veto, EGM 2018 Loose 0.962 barrel, 0.883 endcap, inclusive in R9 as applied): within
  the 4% precision of the test, plus the recovery above; (3) the derivation of the additional
  systematic, explained step by step. The scratchpad was cleared overnight (old drafts, the
  watcher, the unused AN figures).

### 2026-11-24

- (23:00) Step 3 finished: `lj_reco_cr_v4` merged (no file skipped), notebook 12 run and
  interpreted, `CMS_ljreco_mu`/`CMS_ljreco_egm` registered, notebooks 03, 04 and 05 rerun on
  `systematics_v4` with ten systematics and their interpretations rewritten; README,
  `lj_reco_efficiency.md`, AN Sec. 7 (local), the deck `slides/lj_corrections_2026-11-24.tex`
  (results, questions) updated; a variable in `nearest_factors` renamed for pylint;
  `systematics_study.acts_in`, so that notebook 05 skips `CMS_ljreco_egm` in 4mu (a row of ones,
  which Combine leaves out of the workspace; the scan failed on it); committed.
- (17:30) Step 3 code and campaigns: the DSA scale factor, the `sf` axis, `lj_reco_cr_v4` and
  `systematics_v4` submitted; the plots without x offsets.
- (14:30) Follow-ups to the reply on step 2: DSA safety check (notebook 09, section 5),
  `dsa_prompt_data_v1` on the unskimmed 2018C (approved), notebook 10 (DSA data/simulation 0.862
  per muon, 0.77 per J/ψ pair), notebook 11 (the coverage map). `integrated_efficiency` takes a
  `passing` argument, `plot_mass_data_mc` a `scale`; `LJ_COVERAGE`, `fraction_inside` and
  `coverage_fractions` are new. README, `lj_reco_efficiency.md`, AN Sec. 7 and the deck updated;
  committed.
- (12:20) `lj_reco_cr_data_v2` complete and merged; notebook 08 section 6 run with interpretations
  (J/ψ flat in the vertex displacement out to 15 cm, data/simulation 0.995 ± 0.003 above 1 mm;
  converted photons data/Drell-Yan 0.94 ± 0.10; unconverted 1.02 ± 0.04). `efficiency_ratio`
  fixed for negative passing fractions. README, `lj_reco_efficiency.md`, AN Sec. 7 and the deck
  (two data slides) updated; committed.
- (09:00) `lj_reco_cr_v3` complete and merged (the last QCD chunk ran 175 minutes on a normal
  node after a move off a slow one). Notebooks 07 and 09 run and interpreted: the sideband
  subtraction closes for the J/ψ probes above ΔR = 0.03 and, with the FSR selection, for the
  photons (0.06 high on average); the FSR selection removes QCD from the Z peak and raises the
  purity of converted photons to 0.65 to 0.82; the J/ψ passing fraction is flat in the production
  radius and the vertex displacement out to 5 cm (1.00 to 0.98); 81% of prompt muons have a
  selected DSA muon, both muons of a boosted J/ψ 44 to 52%, and the analysis triggers bias that
  up. Safety: all safe except the J/ψ vertex bin above 15 cm. `lj_reco_cr_data_v2` submitted.
  Deck: injection slide redrawn as one legible panel, `\pt` defined.
- (06:20) Part 1 of the review: `systematics_v3` and `systematics_data_v2` merged, notebooks 03,
  04 and 05 rerun and their interpretations rewritten, README and AN Sec. 7 (local) updated; the
  v3/v2 comparison and the axes-only test at three 5 GeV points (no change in any region) done.
  `lj_reco_cr_v3`: 9 failed signal chunks retried without their damaged files, slow QCD chunks
  moved, skipped files resubmitted.

### 2026-11-23

- (22:40) Review of PR #90 (two comments) and the feedback on step 2: fixed the ABCD axes
  (`adfa204`), moved the MET filters into the base selection on a separate branch (`28a34f9`),
  wrote the v3 control samples and the DSA study (`fd44627`), and submitted `systematics_v3`,
  `systematics_data_v2` and `lj_reco_cr_v3`. Notebooks 07 (section 6) and 09 written, not run.

### 2026-11-17

- (15:10) The limit breakdown figure was unreadable on its slide: a 4:1 strip of columns with
  the nuisance names, its scale set by the 132% point at the shortest lifetime.
  `plot_tools.breakdown_plot` now draws one row per left-out nuisance with readable names, 2Mu2E
  and 4Mu in one panel (a colour-blind-safe blue and orange) and the medians as black ticks;
  notebook 04 plots the limit grid only (the shortest lifetime stays in its table). Notebook 04
  rerun: every printed number unchanged. The deck no longer refers to the advisor (the
  sparse-bin rule left its questions for the group). AGENTS.md: agents do not list themselves
  as authors or contributors (the user's rule).
- (13:25) At the user's request the deck no longer covers the AN: the two AN Sec. 7 slides and
  the AN lines of the title, summary, what-changed and step-2 slides are gone (38 pages). The
  caveats of the removed "kept out of the AN" slide were already on the study slides; the
  AN Sec. 8 control-region counts moved to the background slide. The backup slides were brought
  up to date with the merge and notebook 08. Rule added to `an_systematics/WRITING_GUIDE.md`.
- (11:20) Upstream `main` had moved (15 commits, with its own campaign tool, reviewed in #85, and a
  new lepton-jet pair selection). Merged it: `main`'s campaign tool kept, `file_stride` re-applied
  with its test; `sidm_processor.py` keeps both `needs_probe_inputs` and `select_lepton_jets`.
  Tests pass (151). Regression check before and after the merge: control samples identical, signal
  region changed (see the current state).
- (11:10) Data campaign merged after the 10 extra chunks; notebook 08 written and executed (data
  read only through `lj_cr_data`, gated by the safety table): results above. The J/ψ figure for
  the AN shows the pT dependence from 30 GeV and the opening angle and |η| above 50 GeV, where the
  threshold no longer matters; the comparison figures now share their x axis between the panels
  (they did not at first). AN subsection, deck, README and proposal updated.
- (09:40) The data campaign finished overnight; 65 skipped files in 10 chunks resubmitted. The user
  allowed committing results from approved data uses: AGENTS.md now says so, and states the
  group's safety criteria for reading a data region as a general rule. Committed the work of
  2026-11-16 (campaign tool, AGENTS.md, the study).

### 2026-11-16

- (23:10) `lj_reco_cr_v2` complete at 22:35 (all 1,926 chunks, no failures; 72 moves). Its watcher
  had judged every job against the campaign-wide median (18 min, set by the fast signal chunks),
  so at 20:41 to 20:47 it restarted 72 DYJetsToLL_M10to50 chunks that were running normally for
  this campaign (52 min; the probe histograms make chunks 1.2 to 1.8 times slower than in
  `systematics_v2`) and excluded 30 nodes; fixed to per-sample limits and the exclusions reset
  (about 40 min lost). Notebook 07 executed: every region safe; the first Z → μμγ efficiencies
  were above one because the non-Z photons rise steeply under the peak, so the Z windows are now
  85 to 95 GeV with adjacent sidebands (`LJ_CR`), and section 4 shows the Z efficiency above 30 GeV
  with a Drell-Yan curve. Data campaign `lj_reco_cr_data_v1` submitted at 22:57.
- (20:05) The advisor's writing rule (from the review of `results.tex`) generalized in
  `WRITING_GUIDE.md` ("The AN describes the analysis as it is", with a search-word checklist) and
  applied to the parts of Sec. 7 written here: the selection caveat, the comparison with the
  Sec. 8 background (53.6 against 38.7), the "loosened" working point, the forward reference of
  the scale-factor paragraph to the unfinished lepton-jet section and the shortest-lifetime limit
  shift (4.7%) moved out of the AN into the deck; the shortest-lifetime values now justify quoting
  the sizes for L_xy >= 3 cm. Compiles. The trigger and lepton-jet placeholders are the authors'
  text and stay. Summary deck drafted (33 pages, no overfull frames).
- (19:50) The user agreed to the sparse-bin rule until the advisor rules (switch
  `STRICT_SPARSE_BINS`, question 6) and asked that the control samples we cannot use be a group
  question (question 5). Added the `_alone` versions of both control samples, so that no event of
  the signal region enters what data will read (a J/ψ event with a second lepton jet could sit in
  region A); the refactored v1 histograms reproduce the earlier local output bin for bin. Since
  the safety check must judge what data will read, `lj_reco_cr_v1` was stopped at 24% and
  `lj_reco_cr_v2` (both versions in one pass) submitted at 19:40. Notebook 07 written. The
  watcher crashed once on a job without a start date yet (fixed, restarted).
- (19:20) Lepton-jet efficiency, step 2 started. Scoped the four control samples against our
  inputs (two feasible, two not; `lj_reco_efficiency.md`). Simulation scan of a few skimmed files:
  in Drell-Yan about 0.1% of the Z-region events have an FSR photon probe; QCD and tt̄ events
  passing the skim often hold a J/ψ candidate (b-hadron decays), Drell-Yan none with a generator
  J/ψ. Wrote the two channels, probes, histograms and collection; local test on one file each of
  Drell-Yan, QCD and a 4Mu point (the DSA cross-cleaning warning is pre-existing: it also appears
  for `SR_2mu2e`). The user's guide for data reads is the 4mu working-point deck's criteria; the
  safety check implements them per probe-pT bin with the stress test and the union check, and adds
  a sparse-bin verdict because the J/ψ test put about 5 signal events in bins without simulated
  background while the whole histogram passed the decks' verdicts. Campaign `lj_reco_cr_v1`
  submitted (1,926 jobs); pylint: no E or F message in the changed files.
- (17:10) AN Sec. 7 finished and proofread against the current `results.tex`: the summary
  table lists median and largest values for L_xy >= 3 cm, re-derived from the EOS outputs
  (the pixel-veto maximum is 0.35%, so 0.3%; the electron and photon rows are below 0.1% in
  4mu); the signal statistics enter as in Sec. 8 (one parameter per region), not as one common
  parameter; the evaluation states that its selection is not that of Sec. 8 and gives the
  predicted backgrounds. Compiled with stub macros: no errors. The same imprecise shortest-
  lifetime wording ("22 to 38%" holds for five of the twelve points) fixed in the interpretation
  of notebook 04. README results of 04 and 05 rewritten for the data-driven run; open items 2
  and 3 updated.
- (16:50) Notebooks 03, 04 and 05 executed on the data-driven inputs, with interpretations: the
  limits with corrections and systematics are a median 5.2% (2Mu2E) and 1.4% (4Mu) higher, nearly
  all from the corrections; impacts at most 1%; every toy fit converges; in 4Mu a quarter of the
  toys at the expected limit fit r near zero, which a counting model of the four regions
  reproduces from the fluctuations of region D (5 events). Notebook 04 reports the limit
  breakdown over the AN's hypotheses (`card_name()` maps them to the existing cards).
- (15:20) Both data campaigns complete and merged (`npv_data_v1`: 172 chunks, 5 empty files
  skipped; `systematics_data_v1`: 2,580 chunks, 463 empty files skipped); 30 slow jobs moved in
  all. Notebook 01 section 6 executed: NPV in data against the simulation, and the signal
  reweighted by their ratio (median 0.2%, at most 1.0%).
- The advisor's comments (NPV data vs simulation, fix up Sec. 7, data-driven expected limits
  for the systematic results and Combine checks) and the user's approvals (above). Two data
  campaigns submitted after one-file local tests (deleted afterwards): the Z region gives about
  5000 events per data file, so every 100th file suffices for the NPV shape; one data file has
  no event in B, C or D of either plane, as expected for the tight selection.
  `abcd_workspace.py --sr-data-blinded` tested end to end with synthetic control counts (B, C, D
  = 21, 7, 10: transfer factor 0.7, prediction 14.7; check passed). The skim of the data
  (SkimNano V2) is the basic skim of `selections.yaml` (`trigger_muPtCut`: triggers and two
  muons with pT > 26 GeV), which both the signal-region channels and the Z region require.

### 2026-11-14

- Slides rebuilt with the v2 figures (21 replaced) and numbers, 40 pages, no overfull frames.
  The rerun committed as `adf894c`.
- Notebooks 03, 04 and 05 rerun on `systematics_v2` with the 4mu working point at 3 pixel hits
  (20:03 to 20:38), interpretations and README rewritten. 03: background unchanged from v1 (4mu
  B·C/D 0.38; region A 20.9 events, 19.3 Drell-Yan, which no control region sees); every limit
  is the v1 one divided by its filter efficiency (checked to three decimals at all 192 grid
  limits); exclusion 12 of 48 (2Mu2E) and 23 of 48 (4Mu), with and without the corrections.
  04: impacts and templates as before; the limit breakdown shows four 2Mu2E points at 200 GeV
  that move only without the jet energy (0.1 to 0.25%), where it is largest, besides jumps of
  the limit calculation; the 2Mu2E breakdown is identical in v1 and v2, as the scaling
  requires. 05 failed in its correlations: FitDiagnostics evaluates the likelihood at r = 0
  before any fit, which is undefined where the injected signal is a bin's only content (4mu C
  300 to 400 GeV, A 1000 to 1500 GeV); `run_combine_pulls.py` now starts from the injected r,
  and both fits converge with status 0 (2Mu2E had status 1 before). 4Mu injection: a third of
  the fits fail, the converged ones 2.5 to 4% low (13 to 15% at 2 pixel hits).
- `systematics_v2` complete at 20:01: all 3,158 chunks done, nothing to retry, all 200 samples
  merged (194 at 19:00, 3 at 19:15, the last 3 at 20:10, each round after the skipped-file
  check of its chunks). 10 jobs moved off slow nodes in all. 03 started on it.
- `systematics_v2` at 19:00: 3,147 of 3,158 chunks done, no failures. 8 slow jobs moved off
  cmswn2236, cmswn2176 and cmswn2254 (for example 4Mu_150GeV_1p2GeV_0p64mm chunk 1: 47 min on
  cmswn2176 and not finished, then 11 min on the new node, 10 min in v1). Two of the 18:51 moves
  swapped onto the other slow node through claim reuse, so the watcher now excludes every slow
  node seen so far. Skipped-file check: the same 4 files without events as v1, nothing to retry.
  Merge of the 194 fully checked samples started.
- Campaign `systematics_v2` submitted at 17:01 (3,158 jobs; same chunks as v1, checked) after a
  local test on one signal and one background file: the signal output records
  `gen_filter_eff` 0.7795, the background 1.0, and the fixed `read_coffea` reads both. Code
  tarball remade. The watcher moves slow jobs (Current state).
- Merged upstream main into the branch (`d49cb56`; 60 upstream commits, the user's request so
  the PR can merge). Conflicts in `hists.py` and `hist_collections.yaml` (both sides added;
  both kept) and in the `datacard_tools.py` docstring (rewritten to cover both conventions).
  Upstream now applies the generator-filter efficiency of the v10 signal samples in the
  normalization, which broke `production_xs_pb` for new outputs (the first cutflow row is no
  longer lumi * xs); fixed in `2a7d2e2` (the recorded efficiency is divided out before the
  match). Checked: no duplicate keys or names, every collection's hists defined, `tests/` and
  the campaign tests pass (120).
- The 4mu working point loosened to at most 3 pixel hits on both lepton jets (the user's
  correction). 03 rerun on v1 with it (4mu simulated background A 20.9, B 26.3, C 0.039, D
  2.75, B*C/D 0.38 instead of 0.003; 4Mu limits a median 11% lower; exclusion 24 to 27 of 48),
  superseded by v2.
- Summary deck in [`slides/`](slides/): `systematics.tex` (beamer, the style of the corrections
  deck), 40 pages: the four systematics, the limits with and without, what each systematic does,
  the fit checks, step 1 of the lepton-jet efficiency, the questions for the group, open items
  and backup. Build with `pdflatex -interaction=nonstopmode systematics.tex` (twice) in
  `slides/`. Its figures in `slides/figures/` are copies of the PDFs that 03 to 06 wrote to EOS
  and of PNG outputs of 01 and 02; like the deck PDF they are gitignored. The deck is not
  committed (made after the commits).
- Committed for a pull request, at the user's request, in four commits on `systematicsStudy`:
  the user's limit-tool changes of the local `limit_updates` branch (`6f04fbc`, until now
  applied uncommitted), the `campaign.py skipped` fix, AGENTS.md and CLAUDE.md, and the study.
  pylint: whole repository 8.76/10; no E or F message in the changed files apart from the
  ROOT `no-member` ones, which appear only where ROOT is importable (not in CI). The campaign
  tests pass.
- Lepton-jet reconstruction efficiency, step 1 done. Campaign `lj_reco_eff_v1` complete: 422
  jobs, no failures, nothing to retry (4 input files without events skipped), 180 samples
  merged. Its last job ran 82 minutes on a slow worker (cmswn2236: 22 minutes to preprocess
  25 files that read in under a second each from cmslpc, and 11 minutes for the pip install of
  its restart); it was excluded from that node with `condor_qedit` of `Requirements`, held and
  released, and finished in 11 minutes elsewhere. `06_lj_reco_efficiency.ipynb` executed (31 s)
  with interpretation cells for sections 2 to 4 and section 5 (what step 1 tells the plan, the
  four open questions for the group, a possible `lj_reco_eff_v2`); results added to
  `lj_reco_efficiency.md` (step 1 marked done, questions 3 and 4 added) and to the README.
  Fixed `systematics_study.summed`: it summed weighted histograms over signal points of
  different cross sections, whose effective counts can put more events in a numerator bin than
  in its denominator (Clopper-Pearson then fails); it now sums counts of simulated dark photons
  (new helper `counts`), exact since every event of a signal sample has the same weight
  (checked on all samples). The map titles were moved above the CMS label.
- Started this progress log; AGENTS.md now asks every study in progress to keep one.
- Lepton-jet reconstruction efficiency, step 1: the campaign `lj_reco_eff_v1` was tested
  locally on one file per final state and submitted (422 jobs). `06_lj_reco_efficiency.ipynb`
  and its helpers in `systematics_study.py` (`lj_efficiency_inputs`, `regime_fractions`,
  `plot_lj_efficiency`, `plot_lj_efficiency_map`, `plot_regimes`) were written; the notebook
  takes the opening angle from the per-dark-photon map, since the `genMu_genMu_dR_*`
  histograms are per event. In `lj_reco_efficiency.md`, the mention of the BoostedJPsi
  productions in the user's EOS area and the question about them were removed (they belong to
  a different analysis), and the step 1 go-ahead question was dropped (given by the user).
- Interpretation cells added to 03, 04 and 05 at the user's request (01 and 02 already had
  them); 05 rerun with a robust pull summary (median and central 68%), since a few 4Mu toys
  with broken uncertainties made the mean and width meaningless.
- 4Mu signal-injection failures traced with saved toys: 34 of the 35 toys with both C and D
  empty fail, against 19 of the 41 with only C empty (README open item 2).
- New notebooks `04_systematic_effects` (templates, size maps, impacts, limit breakdown) and
  `05_fit_checks` (signal injection, likelihood scans, correlations), rerun after 03 for every
  new systematic. New scripts `run_combine_impacts.py` (needs minimizer tolerances 100 times
  tighter than Combine's defaults), `run_combine_scan.py` and `run_combine_toys.py`;
  `run_combine_pulls.py` gained `--expect-signal` and correlation matrices;
  `run_combine_limits.add_release_options` is shared by the scripts; new `plot_tools` figure
  functions; `systematics_study.limits_outputs` stops 04 and 05 when 03 is out of date.
- 03 redesigned at the user's request: Brazil grids against the bound state mass and against
  L_xy with the model cross section, comparing "without corrections or systematics"
  (uncorrected weights) with "with corrections and systematics" (`plot_tools.brazil_grid`
  gained `against` and `overlay`; `load_limits` reads xrootd URLs; `upload` clears the
  fsspec-xrootd listing cache, which otherwise breaks reading back).
- AGENTS.md: section "Producing samples: always a Condor campaign".
- Answered which working point, plane and event cuts the limits use (README, "Limits with and
  without the corrections and systematics"); found the `mu_ljs` spread cuts that never reach
  the limits (open question 4).

### 2026-11-13

- Campaign `systematics_v1` (configs, job lists, tarball) run to completion: 3,158 jobs, no
  failures, 200 samples merged, 4 input files without events skipped. Fixed
  `condor/campaign.py skipped`, which could not unpickle chunk outputs (`sidm` not on the
  path).
- `03_limits` built and run: ABCD shape fit in m_LJLJ, with and without the four systematics
  (at most 0.3% apart), one pull plot; its inputs and outputs moved to EOS through xrootd so it
  runs on CoffeaCasa.
- Limit selection and inputs added: `SR_2mu2e`/`SR_4mu` in `selections.yaml`, the
  `abcd6d_*` histograms (with `_iso_up` copies for the jet energy), the `syst` and `variant`
  slicing in `shape_tools`, `abcd_workspace.py --signal-systematics`, `run_combine_pulls.py`,
  the `systematics_v1` Campaign in `datacard_tools`; `systematics.yaml` registry.
- Step 1 of the lepton-jet reconstruction efficiency prepared: `baseNoLj_A_ee`,
  `genA_toE_lxy_vs_daughters_dR`, the collection `lj_reco_effi_systematics`, the campaign
  config `lj_reco_eff_v1`, and the proposal `lj_reco_efficiency.md`.
- AGENTS.md and CLAUDE.md created: the rules for any coding agent in this repository.

### 2026-11-12

- Study started: `01_pileup` and `02_jet_energy` on the campaign `corrections_v1`, and the
  values for luminosity (0.83%), pileup (per point), L1 prefiring (1%) and jet energy (per
  point), with their reasoning in the README.
