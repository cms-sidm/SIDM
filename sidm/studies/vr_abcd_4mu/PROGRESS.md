# vr_abcd_4mu: progress log

Read this first when picking the study up again, then `README.md`. Update it with every piece of
work: the current state below, and a dated entry in the log (newest first).

## Current state (2026-11-30)

- **Where:** committed on `systematicsStudy` (2026-11-30, on top of b04a248), in the main checkout:
  this folder (code, notebooks with their outputs, README, this log and the decks' `.tex` sources;
  the decks' fragments, figures and PDFs are made by the notebooks and ignored by git) and `regions=`
  in `sidm/studies/limit_plotting/shape_tools.py:region_shapes_6d`. The study was developed in a
  detached worktree (`/uscms_data/d3/scampbel/sidm_worktrees/systematicsStudy_vr4mu`, bab7cf0), which
  is now obsolete; its files were copied here unchanged before the commit.
- **Ran:** `vr_abcd_4mu.ipynb` end to end on 2026-11-21 (simulation `systematics_v2`, data
  `systematics_data_v1`); every region read was safe in simulation first. Outputs on EOS
  (`vr_abcd_4mu_results/`) and the deck `slides/vr_abcd_4mu.tex` (local, untracked).
- **Data read (approved by the user 2026-11-21):** A to D of PP, PD, DP at 150 <= m_LJLJ < 400 GeV
  in all four configurations, and signal-plane region B at nominal displacement. Signal-plane
  region A never sliced; limits expected only.
- **Deck (2026-11-22):** restructured around the choice between the four-region ABCD and the A/B
  transfer factor (49 pages; at the user's request the "why the numbers moved" slide and the inputs open item are out): ABCD at nominal displacement, the transfer factor at nominal
  displacement, ABCD at relaxed displacement, where this leaves the two methods; backup. New numbers
  from notebook section 6 (`method_checks.json` on EOS); section 6 was run as a script on the stored
  results (same calls), so the notebook's saved outputs predate it. A copy of the PDF is in the
  main checkout at `sidm/studies/limit_plotting/slides/vr_abcd_4mu.pdf` (git-ignored folder, the
  user's request); copy it again after every rebuild.
- **Follow-up (2026-11-23):** `tf_followup.ipynb` (executed in full), `tf_followup.py`, deck
  `slides/tf_followup.tex` (20 pages, copied to the main checkout's
  `sidm/studies/limit_plotting/slides/tf_followup.pdf`); outputs on EOS
  `vr_abcd_4mu_results/followup/`. Not computed: limits of a transfer factor at relaxed displacement
  (would use the systematics study's relaxed region B for a new purpose: ask first); the region
  below 150 GeV in data (safe in simulation; ask first).
- **Isolation-displacement ABCD (2026-11-24):** `iso_disp.ipynb` (executed in full), `iso_disp.py`,
  deck `slides_iso_disp/iso_disp.tex` (copied to the main checkout's
  `sidm/studies/limit_plotting/slides/iso_disp.pdf`), outputs on EOS `vr_abcd_4mu_results/iso_disp_v3/`.
  Inputs `systematics_v3`/`systematics_data_v2`; the advisor then supported adopting it for 4mu.
- **Latest inputs, closure below 150 GeV, 2mu2e (2026-11-25):** `iso_disp_4mu.ipynb`,
  `iso_disp_2mu2e.ipynb`, `iso_disp_summary.ipynb` (all executed in full; run the two channel
  notebooks first), on systematicsStudy `bab7cf0` (`systematics_v4` signal, ten systematics,
  `systematics_v3` background, `systematics_data_v2`). Deck `slides_summary/summary.tex` (copied to the
  main checkout's `sidm/studies/limit_plotting/slides/iso_disp_summary.pdf`); outputs on EOS
  `vr_abcd_4mu_results/iso_disp_v4/SR_4mu/` and `.../SR_2mu2e/`. Read in data after the safety checks:
  the 4mu VRs, the 4mu signal plane below 150 GeV (A to D), the 2mu2e VRs at 150-400 GeV. Results in
  the README section "Latest inputs, the closure below 150 GeV, and 2mu2e": 4mu unchanged on the data
  side, limits x1.34 from the new signal; closure below 150 GeV 0.72 +- 0.18 (iso-disp), kappa 0.86 +-
  0.29, the three 4mu tests together chi2 5.4/3 (p 0.14); 2mu2e fails (PD 1.95 +- 0.12, A/B not flat),
  keeps the isolation-|dphi| ABCD, whose 20% per-bin shape uncertainty still covers its VRs (p >= 0.14).
- **Decisions and the 2mu2e closure (2026-11-25, evening):** no non-closure uncertainty for 4mu for
  now; 2mu2e keeps the isolation-|dphi| ABCD; the 2mu2e closure test below 150 GeV was run (approved
  by the user): kappa 1.78 +- 0.56, 1.2 sigma above one with the 20% shape uncertainty. Group deck
  `slides_summary/methods_closure.tex` (copied to the main checkout's
  `sidm/studies/limit_plotting/slides/abcd_methods_closure.pdf`).
- **Waits on the user:** whether the decks go to EOS; whether to remove the old worktree.
- **Inputs differ in their data skim (found 2026-11-22):** the data here (`systematics_data_v1`)
  are the SkimNano V2 skim (`/store/group/lpcmetx/SIDM/Data/2018data/SkimNano/`), while the
  simulation here (`systematics_v2`) and both data and simulation of the earlier inputs
  (`sixd_inclusive_v1`) are the older skims (`.../2018data/Skims/`, `.../Backgrounds/2018_v2/Skims/`);
  from each output's `.meta.yaml`. The deck does not say this yet.

How to resume: run the notebooks from this folder in the SIDM Python environment (Combine from the
PATH or the LPC release, `systematics_study.find_combine`), then `pdflatex` the deck in its folder
(`slides/`, `slides_iso_disp/`, `slides_summary/`).

## Log (newest first)

### 2026-11-30
- Committed on `systematicsStudy` with the user's "commit and push everything that has changed": the
  study moved from the detached worktree into the main checkout (files unchanged), with
  `shape_tools.region_shapes_6d(regions=)` and `.gitignore` rules for the decks' generated files.
  Lint fixes only (a pylint false positive in `results`, local names that shadowed `num` and
  `totals`, module defaults for the variables `iso_disp.use_inputs` sets); no result changes.

### 2026-11-25 (evening)
- The advisor's answers (via the user): 4mu fine; no non-closure uncertainty for now; 2mu2e sticks
  with the isolation-|dphi| ABCD; a closure test below 150 GeV in 2mu2e too. The user: run it, a deck
  for the group and a description for Mattermost. `iso_disp.LOW_MASS_APPROVAL` per channel, the 2mu2e
  read (A to D below 150 GeV, after its safety check) and closure added to `iso_disp_2mu2e.ipynb`;
  pulls against one in `low_mass_closure`; `plot_closure_summary` in `iso_disp_summary.ipynb`; deck
  `slides_summary/methods_closure.tex`. The session's scratchpad was cleared mid-session (the first
  launch of the reruns wrote nowhere and did not run; relaunched).

### 2026-11-25
- The advisor supported proceeding as the 2026-11-24 deck proposed; the user: proceed as the slides
  describe, with a summary deck, and take the latest changes of the systematics branch. Moved the
  worktree to `bab7cf0` (systematics_v4: DSA-muon scale factor, ten systematics) and generalised the
  code to both channels and to a signal campaign without its own background (`iso_disp.use_inputs`,
  `vr_abcd_4mu_study.simulation_files`, `has_weight`, per_lj terms in the cards). Ran 4mu on v4 with
  the closure test below 150 GeV (its A to D read after the safety check, the user's go-ahead through
  the slides and the advisor's 2026-11-24 note that the region is safe to unblind), and 2mu2e (its VRs
  approved 2026-11-04, read on the new data inside 150-400 GeV). Findings in the README. Two runs each
  (the second with the final fragment formatting; toys are seeded, so the numbers are the same).

### 2026-11-24
- The advisor's reply (via the user): ABCD language throughout; run the full set of tests for the
  relaxed isolation-displacement ABCD with PD and DP as validation regions, adopt it if they pass
  (else keep the relaxed isolation-|dphi|); 2mu2e later; closure below 150 GeV low priority. The
  user asked for the latest systematics inputs: moved the worktree to 5f5b708 and ran everything on
  `systematics_v3`/`systematics_data_v2`. Read in data: the relaxed VRs A to D at 150-400 GeV,
  |dphi| 2.0, after the safety check. Findings in the README section "ABCD in the isolation-
  displacement plane". `vr_abcd_4mu_study.simulation_inputs`, `write_json`, `read_json` take their
  inputs at call time now (defaults unchanged); the card headers name the campaigns they used;
  `tf_followup.tf_card_binned(empty="zero")`.

### 2026-11-23
- The user brought the advisor's comments on the posted deck: the physics difference between the
  inputs; using PP's A/B for the estimate and PD, DP as validation regions; whether region B gives
  more statistical power than region D; the transfer-factor version of the sr_mljlj m_LJLJ plots.
  Made `tf_followup.ipynb`/`tf_followup.py` and the deck `slides/tf_followup.tex`; findings in the
  README section "Follow-up". The scratchpad was cleared overnight (the earlier backups of the deck
  went with it; nothing in the study was lost).

### 2026-11-22
- Asked to make the deck tell the story of the user's meeting with Murtaza (ABCD against the
  transfer factor). Restructured the deck: (1) ABCD at nominal displacement: the signal plane (data
  C = D = 0, earlier inputs), the VR table as presented before and with the current inputs, why the
  numbers moved; (2) the transfer factor at nominal displacement: A/B one value in the VRs and in the
  simulation, C/D not (new figure `ratios_nominal`), simulation over data region by region, the
  factors at 2.0 and 2.4, the signal-plane prediction against the one-event simulated region A, the
  summing checks (two slides) and the three estimators; (3) ABCD at relaxed displacement: the tables,
  A/B and C/D (`ratios_relaxed`), bin by bin, kappa in every configuration (`kappa_data`), what the
  simulation can test, the relaxed signal plane (45/12/5 from the systematics study's stored inputs);
  (4) the comparison table and the decision criterion. The unreadable limits grid left the deck (its
  tables stay in the backup); the bin-by-bin figures were redrawn for slide size; the old A/B, C/D
  figure hid the simulated C/D below 0.1 and was replaced.
- Found while building it: A and B share the |dphi| side and differ in isolation (shape_tools quadrants:
  axis_a = iso0); in the meeting they were said to share isolation. The meeting's reading that A/B
  holds only at nominal displacement came from the simulated table (DP region B: 1.4 effective
  events); in data A/B is one value at relaxed displacement too (p 0.40, 0.38). Moving the boundary to
  2.4 cannot add events to B. Signal-plane C/D at relaxed displacement is 2.4 +- 1.3 (12/5), not ~1 as
  in the earlier inputs (5/4).
- Asked to justify summing PP+PD+DP for A/B. Checks on the VR data already read (scratch scripts,
  not in the study yet): the sum is the maximum-likelihood A/B if the VRs share one; PP holds 84%
  of the summed B at nominal displacement, 51-52% relaxed. One leg changed at a time: PD/PP 1.17 +-
  0.35 (nominal, 2.0; Fisher p 0.65), 1.27 +- 0.26 (relaxed, 2.0; p 0.30); DP/PP 1.35 +- 0.34 (p
  0.26), 0.94 +- 0.19 (p 0.77). Double ratio DP*PD/PP 1.73 +- 0.67, 1.59 +- 0.65, 1.32 +- 0.35,
  1.23 +- 0.34 (N20, N24, R20, R24). A/B flat in m_LJLJ (150-200-300-400, exact tests) in PP and in
  the sum everywhere (p >= 0.47) and in every VR relaxed (p >= 0.75); PD nominal p 0.021 and 0.030
  (A 5, B 0 at 300-400 GeV). One m_LJLJ shape across the VRs: p 0.28, 0.11, 0.97, 0.87. No physics
  law makes the VRs share A/B: the isolation (hadronic energy of the matched jet over the LJ
  energy) and the displacement (most pixel hits of a muon) share only the LJ energy, but prompt
  and displaced muon LJs come from different background sources.
- Asked why the summed A/B in data moved from 1.01 (earlier inputs) to 1.15 here. Where: PP region
  B lost 85 of 346 events and region A 45 of 332 at nominal displacement, |dphi| 2.0 (PD and DP
  hardly changed). Differences found, none yet tested as the cause: (1) the data skim (above);
  (2) the code: the earlier inputs ran at `sidm_commit` f3ab355 (2026-09-18 to 21, not in this
  repository), this study's campaigns at 8e337fc (simulation) and 298a412 (data), identical in the
  selection code, both with the PF-muon requirement DT + CSC hits > 3 at the lepton-jet source
  (65b46a8, 2026-10-23); (3) the earlier channel's cuts (`..._dxySpread_cosAlpha_mu_veto_eHEM`),
  of which the muon veto and the electron HEM veto are not defined here. The simulation cannot
  separate them (5 to 7 effective events per PP region). A decisive test needs a new data
  campaign (this code on the older skim, VRs only), which waits on the user's approval.

### 2026-11-21
- Asked (the user's next steps for 4mu): the relaxed-displacement ABCD in data in the three VRs
  against simulation, at |dphi| 2.0 then 2.4; the A/B transfer-factor study at nominal
  displacement with the boundary at 2.4; the 2mu2e plane's boundaries; slides with the earlier
  nominal VR closure table as it was, the new tables, and the effective-event label; with the
  systematics and corrections of `systematicsStudy`.
- Built the study, ran the safety check (all 50 regions safe), the guarded data read, the tables,
  the transfer-factor cards (18 sets; 2 undefined) and their blinded limits, and the deck.
