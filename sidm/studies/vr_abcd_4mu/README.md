# 4mu: the ABCD closure in the validation regions, and the A/B transfer factor

What the 4mu ABCD plane does in the validation regions, in data and in the corrected simulation,
when the displacement cut is relaxed and when the |dphi| boundary moves, one change at a time; and
the A/B transfer factor of those regions at nominal displacement, with blinded expected limits.
Since 2026-11-24 it also holds the tests of the ABCD in the isolation-displacement plane (the
transfer factor in ABCD language), adopted for 4mu, and since 2026-11-25 the same tests for 2mu2e;
the newest results are in the section "Latest inputs, the closure below 150 GeV, and 2mu2e".

## What it does

The plane: the leading muon-type lepton jet's isolation (0 <= iso < 0.3 for A and C, >= 0.3 for B
and D) crossed with |dphi(LJ, LJ)|; the subleading muon-type lepton jet at 0 <= iso < 0.5; m_LJLJ >=
150 GeV. The validation regions invert the displacement cut on both legs (PP), the leading leg (PD)
or the subleading leg (DP), at 150 <= m_LJLJ < 400 GeV. Four configurations:

| configuration | pixel hits on both muon-type LJs | \|dphi\| boundary |
|---|---|---|
| N20 (nominal, 2.0) | at most 2 | A, B >= 2.0; C, D < 2.0 |
| N24 (nominal, 2.4) | at most 2 | A, B >= 2.4; C, D < 2.4 |
| R20 (relaxed, 2.0) | at most 3 | A, B >= 2.0; C, D < 2.0 |
| R24 (relaxed, 2.4) | at most 3 | A, B >= 2.4; C, D < 2.4 |

For each: the counts of A, B, C, D in each VR in data, A/B, C/D, kappa = AD/BC and the Fisher exact
p of the 2x2 table; the same in the corrected simulation, with the effective number of simulated
events ((sum w)^2 / sum w^2) and the systematic shifts of the registry; the bin-by-bin closure of
region A against A_i = B_i sum C / sum D; and a test of one common A/B and C/D across the VRs. At
nominal displacement the transfer factors (A/B or C/D, of one VR, their sum, or the double ratio
DP x PD / PP) predict the signal-plane region A from its region B, and give blinded expected limits.

The deck argues the choice between the two methods: the four-region ABCD (A = B C/D in the signal
plane, needs kappa = 1) and the A/B transfer factor (A = B x (A/B) of the VRs, needs the VRs' A/B in
the signal plane). Note that A and B share the |dphi| side and differ in the leading LJ's isolation.
Section 6 of the notebook (`method_checks`, `write_method_fragments`, `method_figures`) adds what that
argument needs: the simulated over observed yields region by region and the mean simulated weight
(sum w^2 / sum w); A/B with one leg's displacement changed at a time (PD/PP, DP/PP, Fisher exact p)
and PP's share of the summed B; the exact test of a flat A/B in m_LJLJ and the permutation test of one
m_LJLJ shape of A+B; and the signal-plane B, C, D counts read by other studies (the systematics study's
data-driven limit inputs at relaxed displacement, the earlier inputs' stores), never region A.

Inputs are the campaigns of `sidm/studies/systematics`: the corrected simulation `systematics_v2`
(every weight variation on the syst axis) and the data in the same channel, `systematics_data_v1`.
The signal in the cards carries every entry of `sidm/studies/systematics/systematics.yaml`.

## Blinding

Every region a data step reads is checked in simulation first with the group's criteria
(`systematics_study._judge`: counting, shape and sparse-bin verdicts, each again without the
heaviest simulated event, and the union of the regions safe only through S < 1), worst case over the
96 grid points at their model cross sections. `data_regions` stops unless all of them pass. It reads
A to D of the three VRs inside 150-400 GeV and, at nominal displacement, region B of the signal
plane; region A of the signal plane is never sliced (`shape_tools.region_shapes_6d` leaves it out of
data, and the data step asks only for the regions it may read, through the new `regions` argument).
The limits are expected only (Combine `--run blind`). Approved by the user on 2026-11-21.

## How to run

Run `vr_abcd_4mu.ipynb` (it reads and writes EOS through xrootd, so it also runs on CoffeaCasa where
Combine is available), then build the deck: `cd slides && pdflatex vr_abcd_4mu.tex` (twice). The
deck's fragments and figures are written into `slides/` by the notebook; the tables of the earlier
transfer-factor deck (`asis_*.tex`) are copied from `sidm/studies/limit_plotting/slides` of the main
checkout, which holds the earlier campaign's outputs.

Outputs on EOS: `/store/user/scampbel/sidm_coffea_outputs/vr_abcd_4mu_results/` (the safety table,
the data reads, all results, the method checks, the transfer-factor cards and limits).

## Findings (run of 2026-11-21)

- **Safety:** all 50 regions read are safe in the corrected simulation (the largest signal, 0.94
  events, in VR PP A at nominal displacement and |dphi| 2.0); the union checks pass.
- **Data, A/B/C/D in PP, PD, DP:** N20 287/261/24/27, 27/21/10/6, 43/29/6/0; N24 261/236/50/52,
  24/18/13/9, 37/28/12/1; R20 155/140/11/11, 80/57/13/11, 79/76/10/6; R24 144/129/22/22, 71/51/22/17,
  69/70/20/12. Signal-plane B at nominal displacement: 5 events at both boundaries.
- **Summed A/B:** 1.148 +- 0.089 (N20), 1.142 +- 0.093 (N24), 1.150 +- 0.095 (R20), 1.136 +- 0.099
  (R24). One common A/B across the VRs: p = 0.47, 0.70, 0.40, 0.38. One common C/D: p = 0.04 and 0.01
  at nominal displacement (DP's C/D is 6/0 and 12/1), 0.75 and 0.56 relaxed.
- **Bin by bin:** every VR closes at relaxed displacement (p >= 0.75). At nominal displacement PD has
  p = 0.06 (2.0) and 0.04 (2.4): region A holds 5 events at 300-400 GeV where B holds none, and fewer
  than predicted at 200-300 GeV; DP is undefined at 2.0 (region D empty).
- **The boundary at 2.4:** events of 2.0 <= |dphi| < 2.4 move from A to C and from B to D, so B only
  loses events and C, D only gain (data PP at nominal displacement: C 24 -> 50, D 27 -> 52). The
  simulated C/D of PP goes from 0.011 to 0.52 at nominal displacement (data 0.89 and 0.96); its A/B
  stays 1.0.
- **Transfer factor A/B, PP+PD+DP:** prediction 5.7 +- 2.6 at both boundaries; 12/48 hypotheses
  expected excluded at both; limits at 2.4 over 2.0 a median 1.02 (0.95-1.10). The earlier inputs
  (`sixd_inclusive_v1`) had 18/48, with 3 events in signal-plane B against 5 here.
- **Systematics on the simulated VR yields** (median / largest over the 12 VR regions): pileup up to
  30% and jet energy up to 62% in single regions, which hold 1 to 15 effective events. Corrected over
  uncorrected yields: 0.93 to 1.07.
- **The 2mu2e plane** (`systematics_study.WORKING_POINTS`): A, B at |dphi| >= 2.6 and C, D at |dphi|
  < 2.4; the buffer is in |dphi|, the isolation boundary (0.3) has none.

## Latest inputs, the closure below 150 GeV, and 2mu2e (2026-11-25): `iso_disp_4mu.ipynb`, `iso_disp_2mu2e.ipynb`, `iso_disp_summary.ipynb`

The group adopted the isolation-displacement ABCD for 4mu and asked to proceed as the deck of
2026-11-24 proposed: the closure test below 150 GeV once the method is settled, and the same tests
for 2mu2e. The worktree moved to systematicsStudy `bab7cf0`: the signal of `systematics_v4` (the
default corrections now include the scale factor per DSA muon) with the ten systematics of
`systematics.yaml` (new: `CMS_eff_m_dsa`, and `CMS_ljreco_mu` 1.7% and `CMS_ljreco_egm` 4.4% per
lepton jet of their type, kind `per_lj`); the simulated background of `systematics_v3` (without the
DSA factor; the Campaign `systematics_v4` of `datacard_tools`); the data of `systematics_data_v2`.
`iso_disp.py` takes a channel and a round of inputs, `use_inputs(channel, inputs)` (defaults: those
of `iso_disp.ipynb`, 4mu on v3). Run `iso_disp_4mu.ipynb` and `iso_disp_2mu2e.ipynb` (about 12
minutes each, Combine included), then `iso_disp_summary.ipynb` (stored outputs only: the isolation
ratios per combination of prompt and displaced legs, the signal's and the limits' change from v3,
the joint test of the three 4mu tests); deck `slides_summary/summary.tex` (fragments `mu_*`, `em_*`);
outputs on EOS `vr_abcd_4mu_results/iso_disp_v4/SR_4mu/` and `.../SR_2mu2e/`.

Read in data, each after its safety check (all safe): the 4mu VRs as before (worst signal 0.38
events); A to D of the 4mu signal plane below 150 GeV, relaxed, |dphi| 2.0 (worst 0.019); A to D of
the 2mu2e VRs at 150-400 GeV, |dphi| >= 2.6 with the control side below 2.4 (worst 0.40). The data
read below 150 GeV stops at anything at or above 150 GeV; signal-plane region A at m_LJLJ >= 150 GeV
is never read; limits are expected only.

- **The new signal:** region A a median 0.75 of v3 in 4mu (0.93 at 3 cm, 0.83 at 30, 0.71 at 150,
  0.69 at 300 cm) and 0.86 in 2mu2e, on the limit grid.
- **4mu:** the data-side results do not change (C/D 0.99 +- 0.12; PD 1.37 +- 0.30, DP 0.95 +- 0.20;
  prediction 41.4 +- 8.1). Limits a median 1.34 times those on v3 in both planes; binned 17/48 for
  both (isolation-displacement a median 0.91 of isolation-|dphi|: 0.40 at 200 GeV, 0.80 at 500, 1.01
  at 800 and 1000); integrated 6/48 and 1/48. Toys (4Mu 500 GeV/1.2 GeV/30 cm): every
  isolation-displacement fit converges, mean r +5.3 +- 2.8% and +0.4 +- 1.3% (binned, 1x and 3x),
  within 1% integrated; isolation-|dphi| binned 253 and 189 of 504 converge, integrated 14% and 18%
  low. Largest systematic impact `CMS_ljreco_mu` (3.4% of r: 1.017 squared, two muon-type LJs).
- **Closure below 150 GeV (4mu):** data A, B, C, D = 37, 52, 28, 34. C/D of PP predicts 51.3 +- 9.4
  isolated events: 0.72 +- 0.18 observed over predicted (Fisher p 0.22); the isolation-|dphi| plane
  closes with kappa 0.86 +- 0.29 (p 0.74). The simulation has 1 to 5 effective events per region.
  The three tests of C/D of PP together (PD, DP, below 150 GeV; the factor's error common to all
  three): chi2 5.4/3, p 0.14.
- **2mu2e:** C/D (PP) = 779/1215 = 0.641 +- 0.029. DP 0.99 +- 0.20 of its prediction (per bin p
  0.49); PD 1.95 +- 0.12 (Fisher p 5e-26; 1.5 to 2.3 in each bin). A/B falls with m_LJLJ in PP and PD
  (p < 0.01). Isolation ratio over PP's: PD 1.95 +- 0.12 at large |dphi| and 1.56 +- 0.18 at small;
  DP 0.99 and 1.16; the signal plane's control side (both displaced) 0.91 +- 0.29: the excess comes
  with a prompt muon-type and a displaced egamma-type LJ together. Isolation-|dphi| closure in the
  VRs: kappa 1.03 +- 0.10 (PP), 1.29 +- 0.11 (PD, p 0.01), 0.88 +- 0.32 (DP); bin by bin chi2 14.6/3
  (PP) and 24.1/3 (PD), which 20% of the prediction per bin (the shape uncertainty of the
  isolation-|dphi| binned cards) brings to 2.3/3 (p 0.52) and 5.4/3 (p 0.14). Predictions 51.3 +- 6.2
  (isolation-displacement) and 45 +- 15 (isolation-|dphi|). Limits binned 13/48 against 14/48
  (median 1.04; the isolation-|dphi| binned cards carry the 20% per-bin shape uncertainty, these
  none), integrated 3/48 both. Toys: every isolation-displacement fit converges (+2.8 +- 2.7%,
  -2.7 +- 1.2%); isolation-|dphi| binned 504 and 441 of 504, within 4%. The plane fails its tests in
  2mu2e, which keeps the isolation-|dphi| ABCD.
- **Not read:** the VRs above 400 GeV (region A not safe in either channel: up to 8.4 and 48 signal
  events in 4mu, 11 and 61 in 2mu2e, from L_xy = 3 cm).
- **Decisions (2026-11-25):** 4mu uses the isolation-displacement ABCD with no non-closure
  uncertainty for now; 2mu2e keeps the isolation-|dphi| ABCD; a closure test below 150 GeV in 2mu2e
  too.
- **Closure below 150 GeV (2mu2e)**, read after its safety check (worst 0.13 signal events; approved
  by the user on 2026-11-25): data A, B, C, D = 45, 24, 57, 54. The isolation-|dphi| plane, the
  2mu2e method, predicts 25.3 +- 7.1: kappa 1.78 +- 0.56 (Fisher p 0.09), 1.4 sigma above one, 1.2
  sigma with the 20% shape uncertainty; above one like PD's kappa (1.29 +- 0.11). The isolation ratio
  is high on both sides of |dphi| there (A/B 45/24, C/D 57/54), so C/D of PP would predict 15.4 +- 3.2
  (observed over predicted 2.92 +- 0.75). The simulation has 1 to 9 effective events per region.
  Group deck `slides_summary/methods_closure.tex` (methods per channel and both closure tests;
  figure `closure_summary` from `iso_disp_summary.ipynb`).
- **Code:** `vr_abcd_4mu_study.simulation_files`/`simulation_inputs(background_directory=, configs=)`
  for a campaign that remade the signal alone; `has_weight` (a background campaign without a newer
  variation, as `dsa_muon_id` in v3, gives its nominal shapes for it); `per_lj` entries
  (`systematics_study.flat_factor`, `acts_in`) in the cards and the simulated yields; card bins and
  headers named after the channel; `selections` takes every key of a configuration. `tf_followup`:
  the same in the binned cards, `grid_point` and `_grid` by the channel's final state,
  `low_mass_simulation(selection=, background_directory=)`.

## ABCD in the isolation-displacement plane (2026-11-24): `iso_disp.ipynb`

The advisor asked to use the ABCD language (the transfer factor is the ABCD in the isolation-
displacement plane: A, B the signal plane's isolated and non-isolated regions, C, D PP's, at
|dphi| >= 2.0) and to run the full set of tests for the relaxed version with PD and DP as validation
regions, on the latest systematics inputs. Helpers in `iso_disp.py`, deck
`slides_iso_disp/iso_disp.tex`, outputs on EOS in `vr_abcd_4mu_results/iso_disp_v3/` (safety table,
the VR read, cards, limits, fit checks, summary). About 20 minutes, Combine included.

Inputs: `systematics_v3` and `systematics_data_v2` (the lepton-jet pair of PR #71, the corrections,
the seven systematics). Read here after the safety check: A to D of PP, PD, DP at 150-400 GeV,
relaxed, |dphi| 2.0 (approved 2026-11-21, read again on the new pair at the user's request of
2026-11-24). Signal-plane B, C, D from the systematics study's limit inputs; region A never read.

- **Safety:** all 12 VR regions safe (largest signal 0.43 events, VR PD A).
- **Data:** PP 137/139/11/11, PD 70/52/11/12, DP 69/74/8/5. C/D (PP, |dphi| >= 2.0) = 0.99 +- 0.12.
- **Validation:** PD 1.37 +- 0.30 of its prediction (Fisher p 0.16), DP 0.95 +- 0.20 (0.84); per
  m_LJLJ bin p 0.53 and 0.83; A/B flat in every VR (p 0.83, 1.00, 0.63), one shape (0.87). The
  isolation-|dphi| closure on the same VRs: kappa 0.99 +- 0.44, 1.47 +- 0.67, 0.58 +- 0.35.
- **Prediction:** 41.4 +- 8.1 events in A (20%; signal-plane B = 42: 20/17/2/3/0/0/0/0), against
  70 +- 52 (75%, C/D = 5/3) for the isolation-|dphi| ABCD; the AN's merging rule gives 150, 200,
  300, 400, 600, 2500 GeV for both.
- **Limits (blinded):** binned 19/48 for both planes, isolation-displacement a median 0.91 of
  isolation-|dphi| (0.40 at 200 GeV, 0.80 at 500, 1.01 at 800 and 1000); integrated 8/48 against 2/48.
- **Fit checks** (4Mu 500 GeV/1.2 GeV/30 cm, 504 toys at 1x and 3x the expected limit): the
  isolation-displacement cards converge in every toy, mean r +2.1% and +1.2% (binned), median pulls
  0.02 to 0.05, widths 1.02 to 1.07; systematics impacts at most 1.0% of r, region B's 400-600 GeV
  bin 33%. Isolation-|dphi|: integrated 14% and 17% low (as the systematics study found), binned
  only 194 and 61 of 504 fits converge (status 0).
- **Card details:** the counting cards need `combineCards.py -S` (fake shapes) for FitDiagnostics
  ("no category in dataset"); empty bins of B take a fixed 1e-4 background (Combine needs a
  background in every bin; free parameters starting on their bound made 8 of 40 test toys fail);
  limits unchanged by it.
- **Not testable:** the VRs above 400 GeV (region A not safe: up to 8.9 signal events at 400-600 GeV
  and 50 above, from L_xy = 3 cm); both legs displaced (no VR). The signal plane below 150 GeV at
  relaxed displacement is safe in simulation (worst 0.03 events); its data not read.

## Follow-up (2026-11-23): `tf_followup.ipynb`

Helpers in `tf_followup.py`, deck `slides/tf_followup.tex` (20 pages), outputs on EOS in
`vr_abcd_4mu_results/followup/` (binned cards, limits, logs, `followup_summary.json`). It takes about
3.5 minutes (Combine included). Data: this study's stored reads and the systematics study's
relaxed signal-plane B, C, D (never region A; each loader checks); limits expected only.

- **PP for the estimate, PD and DP as validation regions:** PP's A/B (1.100 +- 0.094) gives 5.5 +-
  2.5 events in signal-plane A (PP+PD+DP: 5.7 +- 2.6), 12/48 excluded integrated and 15/48 binned,
  as the sum. It predicts PD's and DP's region A within 1.1 sigma everywhere (Fisher p >= 0.26); bin
  by bin PD fails at nominal displacement (p 0.013, 0.017: A 5 at 300-400 GeV with B 0), every VR
  passes at relaxed (p >= 0.65).
- **Statistical power:** the transfer factor at nominal rests on B = 5 (45%), the ABCD at relaxed
  on D = 5 (55% with C 12 and B 45); predicted A 5.7 against 108 (52 for a transfer factor at
  relaxed, 17%). Relaxed keeps 6.3-6.5x the signal at L_xy 3 cm, 1.07-1.37x at 30-300 cm.
- **Predicted m_LJLJ with the transfer factor:** nominal 0/2.3/1.15/1.15/1.15/0/0/0 (5.7); relaxed
  half the ABCD's; the ABCD figure of sr_mljlj is reproduced exactly from the same inputs.
- **Binned limits:** transfer factor at nominal 15/48 (best 0.23 fb), ABCD at relaxed 18/48 (0.32
  fb), median ratio 0.97: 0.07 at 200 GeV, 0.53 at 500, 1.11 at 800, 1.31 at 1000; at 3 cm the ABCD
  is 3 to 7 times stronger from 500 GeV up. Binned over integrated: 0.47 (transfer factor), 0.092
  (ABCD). The binned cards need the A-bin totals in their header (`# signal_rate_A`) so that
  run_combine_limits.py sizes the r scan; with the first bin alone 18 of 48 fits failed (NaN).
- **Below 150 GeV** (both legs displaced; the abcd6d mass axis starts at 0): safe in simulation
  (worst signal 0.04 events) but nearly empty there (A 0.003, B 0.006, C 0, D 0.15 events); data not
  read.

## The two methods compared (2026-11-22)

- **Simulation against data, region by region:** its normalisation changes between region sets (0.16
  in signal-plane B, 0.25 to 1.5 in A and B of the VRs), but within each VR at |dphi| 2.0 A and B are
  off by the same factor (PP 1.41 and 1.50, PD 0.88 and 0.62, DP 0.29 and 0.25), so its A/B agrees
  with the data within its 70 to 80% uncertainty; its region C is about 55 (PP) and 90 (DP) times
  below the data. The simulated events of PP's A and B weigh 70 to 100 each; region C holds 0.44
  (nominal) and 0.011 (relaxed) in total, so the simulation cannot test the closure.
- **Closure in data:** at nominal displacement PP closes and PD, DP hold too few events in C and D
  (DP D = 0 at 2.0, kappa 0.11 +- 0.12 at 2.4). At relaxed displacement every VR closes (kappa 1.11
  +- 0.49, 1.19 +- 0.53, 0.62 +- 0.34 at 2.0; 1.12 +- 0.36, 1.08 +- 0.40, 0.59 +- 0.24 at 2.4), and
  A/B and C/D are each one value for the three VRs (p 0.40, 0.38 and 0.75, 0.56).
- **Summing the VRs:** PP holds 84% of the summed B at nominal displacement (51-52% relaxed). PD/PP
  1.17 +- 0.35, 1.21 +- 0.39, 1.27 +- 0.26, 1.25 +- 0.27; DP/PP 1.35 +- 0.34, 1.19 +- 0.32, 0.94 +-
  0.19, 0.88 +- 0.18 (N20, N24, R20, R24; Fisher p >= 0.26). A/B flat in m_LJLJ in PP and in the sum
  everywhere (p >= 0.47) and in every VR relaxed; PD nominal p 0.02 and 0.03. One m_LJLJ shape: p
  0.28, 0.11, 0.97, 0.87.
- **Signal plane:** at nominal displacement the simulated A (3.59) and C (0.003) are one event each;
  data B = 5 (earlier inputs B, C, D = 3, 0, 0). At relaxed displacement, |dphi| 2.0, data B, C, D = 45,
  12, 5 (systematics study), B C/D = 108 +- 60; earlier inputs 47, 5, 4.

Open: the campaigns predate upstream `main`'s choice of the leading lepton-jet pair; the selection
is not the one of the earlier inputs.
