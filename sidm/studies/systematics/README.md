# Systematic uncertainties in the signal yield

This study sets the systematic uncertainties of the signal yield that enter the limits
(AN Sec. 7, `systematics.tex`). The background is estimated from data, so none of them
apply to it. It covers the basic sources (the integrated luminosity, pileup, L1 prefiring and
the jet energy) and the efficiencies without a standard correction, which it measures: the DSA
muons, the lepton-jet reconstruction and the triggers. It builds on
[`../corrections/README.md`](../corrections/README.md).

**Data only for approved uses.** The analysis is blinded. Data are read for the uses the group
approved: the vertex count of the Z → μμ region, regions B, C and D of the signal channels (region
A is never read; in 4mu, C and D come from the validation region with both lepton jets prompt), the
lepton-jet control samples, and the Z → μμ and J/ψ → μμ samples of the trigger efficiency, each
region judged safe in simulation first.
Other checks that need collision data are listed under [open items](#open-items) for the group.

**Where things stand:** [`PROGRESS.md`](PROGRESS.md) has the current state, what is running,
the next steps and a dated log of the work. Read it first, and update it with every change.

## In short

| source | nuisance | value | why | notebook |
|---|---|---|---|---|
| integrated luminosity | `lumi_13TeV` | 0.83%, flat | 2018 legacy luminosity, CMS-LUM-20-001 | none, [below](#integrated-luminosity) |
| pileup | `CMS_pileup` | per point, asymmetric: 0.2 to 0.5% for a typical point, at most 1.7% on the limit grid | minimum-bias cross section varied by its 4.6% uncertainty | [`01_pileup.ipynb`](01_pileup.ipynb) |
| L1 prefiring | `CMS_l1_prefiring` | 1%, flat | NanoAOD variation (at most 0.3%) plus the DSA muons the weight leaves out (at most 0.7%) | none, [below](#l1-prefiring) |
| jet energy | `CMS_jet_energy` | per point, symmetric: 0.1 to 0.5% for a typical point, at most 2.2% on the limit grid | isolation scaled by 10%, the energy scale of the few-GeV hadronic part of the matched jets | [`02_jet_energy.ipynb`](02_jet_energy.ipynb) |
| muon identification | `CMS_eff_m_id` | per point, asymmetric: 0.06% (2Mu2E) and 0.3% (4Mu) for a typical point, at most 0.7% | the POG uncertainty of the PF-muon Loose ID SF | none, [lepton-jet constituents](#lepton-jet-constituent-scale-factors) |
| DSA muons | `CMS_eff_m_dsa` | per point, asymmetric: a median 1.4% (2Mu2E) and 3.1% (4Mu), at most 5.8% | the uncertainty of the DSA-muon SF measured here: statistical, and the largest change with another trigger or tight probes | [`10_dsa_prompt_data.ipynb`](10_dsa_prompt_data.ipynb), section 6 |
| electron reconstruction | `CMS_eff_e_reco` | per point, asymmetric: 0.2% for a typical 2Mu2E point, at most 1.2%; none in 4Mu | the POG uncertainty of the electron reconstruction SF | none, [lepton-jet constituents](#lepton-jet-constituent-scale-factors) |
| photon pixel-seed veto | `CMS_eff_g_pixelveto` | per point, asymmetric: 0.2% for a typical 2Mu2E point, at most 0.35%; none in 4Mu | the POG uncertainty of the pixel-veto SF | none, [lepton-jet constituents](#lepton-jet-constituent-scale-factors) |
| muon-type lepton jets | `CMS_ljreco_mu` | 1.7% per muon-type lepton jet: 1.7% in 2Mu2E, 3.4% in 4Mu | what the corrections per constituent leave, from the control samples with every scale factor applied: the precision of the J/ψ pairs with two DSA muons (1.008 ± 0.017), which covers the J/ψ lepton jets (1.012 ± 0.007, 1.017 at displaced vertices) | [`12_lj_corrected_closure.ipynb`](12_lj_corrected_closure.ipynb) |
| egamma-type lepton jets | `CMS_ljreco_egm` | 4.4% per egamma-type lepton jet: 4.4% in 2Mu2E, none in 4Mu | the same for FSR photons of Z → μμγ above 30 GeV (1.044 ± 0.041) | [`12_lj_corrected_closure.ipynb`](12_lj_corrected_closure.ipynb) |
| trigger, ΔR dependence | `CMS_trigger_dR` | per point: a median 14.1% in 2Mu2E, at most 14.7%; none in 4Mu | the 2Mu2E factor does not follow ΔR: half the range of the J/ψ data/simulation ratio over ΔR from 0.03 to 0.12 | [`14_trigger_corrections.ipynb`](14_trigger_corrections.ipynb), [trigger efficiency](#trigger-efficiency) |
| trigger, statistical | `CMS_trigger_stat` | per point: a median 3.8% (2Mu2E), at most 4.5%, and 0.07% (4Mu) | the statistical uncertainty of the trigger factor, every bin shifted together | [`14_trigger_corrections.ipynb`](14_trigger_corrections.ipynb) |
| trigger, reference | `CMS_trigger_ref` | per point: a median 2.9% (2Mu2E) and 3.0% (4Mu), at most 4.2% | the factors are measured given Mu37_TkMu27: max(\|1 − α\|, σ_α), α the efficiency with it over that without it in simulation | [`14_trigger_corrections.ipynb`](14_trigger_corrections.ipynb) |
| trigger, L1 stage | `CMS_trigger_l1` | per point: a median 3.6% (2Mu2E), at most 5.5%, and 0.07% (4Mu) | the factors measure the second L1 muon and the HLT: f/(1 − f), f the share of the selected signal with no L1 muon seed of either kind in simulation | [`13_trigger_efficiency.ipynb`](13_trigger_efficiency.ipynb), section 9 |
| trigger, displacement | `CMS_trigger_d0` | per point: a median 0.3% (2Mu2E) and 0.5% (4Mu), up to 9.6% and 16.3% at $m_{Z_d}$ = 5 GeV, $m_B$ = 200 GeV and long lifetimes | the EXO-21-006 uncertainty for displaced muons, both trigger muons at the event's largest generated \|d0\| (an upper estimate) | [`13_trigger_efficiency.ipynb`](13_trigger_efficiency.ipynb), section 8 |

* Each is one log-normal (`lnN`) nuisance on the signal only, with the same name in every
  card: fully correlated between 2mu2e and 4mu, across signal points, and across the ABCD
  regions and shape bins. For `CMS_trigger_stat` and `CMS_trigger_ref` that is a
  simplification: 2mu2e takes them from the J/ψ pairs and 4mu from the Z probes, independent
  measurements. No card combines the two final states, so no fit is affected; a combined fit
  would need a name per final state for these two.
* "Limit grid" means the 48 points per final state the limits use: $m_\Phi$ = 200 to 1000 GeV
  (the masses with a model cross section), without the shortest lifetime (median
  $L_{xy}$ about 0.2 cm), which the group no longer considers
  (`systematics_study.limit_grid`).
* In quadrature the fifteen come to 16.2% (2Mu2E) and 5.7% (4Mu) with the median values: in
  2Mu2E mostly the ΔR term of the trigger, in 4Mu the lepton-jet terms, the DSA muons and the
  reference trigger. Per point they range from 15.9 to 19.4% (2Mu2E) and 4.6 to 17.9% (4Mu), the
  largest at $m_{Z_d}$ = 5 GeV, $m_B$ = 200 GeV and long lifetimes, from the displacement term.
  Without the trigger terms they came to 5.2% and 4.8%.
* The per-point values are those of region A at the working points, from
  [`03_limits.ipynb`](03_limits.ipynb) on the `systematics_v5` campaign. The two notebooks
  that set the method gave slightly smaller extremes, 1.2% and 1.9%, from the corrections
  campaign's looser categories. Where flat values are wanted, 1.7% for pileup and 2.3% for
  the jet energy cover every point of the limit grid.

## From these numbers to the datacards

They enter the datacards as signal-only log-normal rows. The path is now in place and
runs end to end in [`03_limits.ipynb`](03_limits.ipynb):

1. **The nominal signal yields include the corrections.** Sec. 7 says the pileup,
   prefiring and lepton SFs are applied, and the uncertainties here are uncertainties of
   those corrections. `SidmProcessor` applies them by default (`corrections=True`). With the
   DSA-muon scale factor (default since 2026-11-24) and the trigger factors (since 2026-12-11)
   measured here, they lower the signal in region A by 18 to 36% for 2Mu2E and 10 to 39% for
   4Mu on the limit grid (medians 29% and 30%), most of it the DSA factor and, in 2Mu2E, the
   trigger factor (0.84 to 0.88; 0.94 to 0.95 in 4Mu). The earlier limit inputs
   (`sixd_inclusive_v1`) were made outside this repository with the plain genWeight.
2. **The limit selection is in this repository.**
   - `SR_2mu2e` and `SR_4mu` in `selections.yaml`: the `2mu2e` and `4mu` categories with
     the MET filters. Their event cuts select the lepton-jet pair of PR #71
     (`candidate_ljs`, the leading lepton jets that pass the cuts of their type).
   - The `abcd6d_*` histograms in `hists.py`: the 6D layout that
     `limit_plotting/shape_tools.py` slices into regions A to D. Their axes read the same pair,
     muon-type first. They carry the `syst` axis, plus `_iso_up` copies with the isolation
     scaled by 1.10 for the jet energy.
   - The campaign [`condor/campaign_configs/systematics_v3.yaml`](../../../condor/campaign_configs/systematics_v3.yaml)
     produces them for every signal point and background, and `systematics_data_v2` for the
     data in the same channels. They replace `systematics_v2` and `systematics_data_v1` (same
     samples and chunks), which took the two leading lepton jets.
     [`systematics_v4.yaml`](../../../condor/campaign_configs/systematics_v4.yaml) produces the
     signal again with the DSA-muon scale factor in the default corrections, and
     [`systematics_v5.yaml`](../../../condor/campaign_configs/systematics_v5.yaml) with the
     trigger factors too; the limits take the signal of `systematics_v5` and the simulated
     background of `systematics_v3`, which the data-driven limits do not use.
     `systematics_v2` itself replaced `systematics_v1`, whose signal lacks the
     generator-filter efficiency of the v10 samples: they store only the events that pass the
     generator filter, and the processor now scales their yields by that efficiency (0.36 to
     0.90 on the limit grid). The configs of these three earlier campaigns are not kept in the
     repository; their outputs stay on EOS.
   - Not reproduced: the HEM electron veto and the `mu_veto` of the `sixd_inclusive_v1`
     selection, because neither is defined in this repository.
3. **The shape cards take per-point values.** `abcd_workspace.py --signal-systematics`
   reads, for every point, one value per nuisance and ABCD region: a number, or
   `[down, up]`. It writes one log-normal row per nuisance on the signal. Values may move
   in opposite directions in different regions, as the jet energy moves signal from A to B.
   [`systematics.yaml`](systematics.yaml) lists the nuisances, and
   `systematics_study.abcd_inputs` computes the values from the campaign outputs.

The counting and plain ABCD writers in `datacard_tools.py` still have only the flat
`lumi_unc`, `signal_unc` and `bkg_norm_unc`. They would take the same table if those
methods are kept.

## Integrated luminosity

**Assign 0.83%, flat** (`lumi_13TeV`, $\kappa = 1.0083$), on the signal of every card.

* The CMS Run 2 legacy luminosity (CMS-LUM-20-001) gives
  $59.56 \pm 0.49\ \mathrm{fb^{-1}}$ for 2018 (0.83%), replacing the 2.5% of
  CMS-PAS-LUM-18-002. Sec. 7 already quotes it.
* No notebook: the luminosity scales every simulated yield by the same factor, so there is
  nothing analysis-specific to measure. It is one nuisance for the whole analysis (one year).
* The simulation is normalized to $59.83\ \mathrm{fb^{-1}}$
  (`sidm/configs/run_periods.yaml`), the pre-legacy value, while the 0.83% belongs to the
  legacy value. Moving to $59.56\ \mathrm{fb^{-1}}$ lowers every simulated yield by 0.45%; that
  choice is the group's, and Sec. 8 quotes $59.83\ \mathrm{fb^{-1}}$.

## Pileup

**Assign the up and down change of each point's yield** (`CMS_pileup`, asymmetric
`kappa_down/kappa_up`): 0.2 to 0.5% for a typical point and at most 1.7% on the limit grid
(region A at the working points, `03_limits.ipynb`).
Details in [`01_pileup.ipynb`](01_pileup.ipynb).

* The pileup weights (LUM POG, `Collisions18_UltraLegacy_goldenJSON`) reweight the simulated
  number of true interactions to the 2018 profile at a minimum-bias cross section of
  69.2 mb; the up and down variations use 72.4 and 66.0 mb, its 4.6% uncertainty. They move
  the mean number of interactions of the selected events by about $\pm 1.5$ (from about 32).
* The signal samples were generated with the profile the weights assume: their mean pileup
  weight before any selection is one to within 0.1% at every point, so the weights apply to
  them as they are and do not change their normalization.
* The selection hardly depends on pileup. The yields change by a few tenths of a percent,
  and for most points that is within twice its statistical precision (computed exactly from
  `pileup_nTrueInt`, since the weight depends on nothing else). The largest values, 2 to 3%,
  are at $m_\Phi$ = 100 GeV, which is not on the limit grid; on it only two 4Mu points at
  1000 GeV reach 1.0 and 1.2%.
* The isolation, the cut most exposed to pileup (neutral pileup energy in the matched jet),
  changes the efficiency of region A by a few hundredths of a percent for a typical point,
  since the signal lepton jets are far below the cuts, and by several tenths at a few points
  with few events. Including it leaves the largest values on the limit grid unchanged.
* **In data** (approved 2026-11-16): the number of good primary vertices in the Z → μμ control
  region, in every 100th file of the 2018 data (campaign `npv_data_v1`, 264k events), against
  the background of the corrections campaign with the pileup weight alone, both normalized to
  unit area (`01_pileup.ipynb`, section 6; figure in `.../npv_data_v1_results/figures/`). The
  means agree within the variations (24.8 in data, 24.4 weighted, 24.0 unweighted; 23.4 and
  25.4 with the down and up variations), but the data are wider: up to 10% below the simulation
  at 25 to 32 vertices and above it beyond 38. Weighting the simulated signal by the
  data/simulation ratio moves its yield by a median of 0.1% (2Mu2E) and 0.2% (4Mu), at most
  1.0%, the size of the pileup uncertainty itself.
* The values must come from the limit selection (item 2 above). They are in every cutflow
  row of a run with the corrections on, so no extra histogram is needed.

## L1 prefiring

**Assign 1%, flat** (`CMS_l1_prefiring`, $\kappa = 1.01$).

* In 2018 only the muon part of the prefiring is active (the ECAL part is one). The weight
  comes with NanoAOD (`L1PreFiringWeight_Nom`, `_Up`, `_Dn`), the product over the
  reconstructed muons of one minus their prefiring probability, and the variations carry the
  statistical and systematic uncertainty of the muon prefiring maps.
* On its own it lowers the SR signal yield by 0.14 to 0.71% (2Mu2E) and 0.37 to 1.22% (4Mu),
  and its up and down variations change the yield by at most 0.16% (2Mu2E) and 0.29% (4Mu)
  (`tables/sr_correction_nuisances.csv` of the corrections study).
* The weight is computed from loose PF muons only, so DSA muons without a PF match do not
  enter it, and at long lifetimes many lepton-jet muons are such DSA muons. The effect of
  the weight shrinks with the lifetime accordingly, from $-0.66$ to $-0.32$% (2Mu2E) and from
  $-1.15$ to $-0.52$% (4Mu) between the shortest and the longest lifetime (medians over the
  masses). If DSA muons prefire as often as PF muons, which is reasonable since the L1 muon
  is built from the same muon chambers, the difference from the shortest lifetime of the
  same mass point is what the weight misses: up to 0.40% (2Mu2E) and 0.72% (4Mu) on the limit
  grid.
* The variation and the missing DSA muons, added in quadrature, give at most 0.41% (2Mu2E)
  and 0.73% (4Mu) on the limit grid. A flat 1% covers both at every point; per-point values
  would claim more precision than the DSA estimate has.
* No notebook: the weight and its variation come with NanoAOD, the effect is well below 1%,
  and the one analysis-specific question, the DSA muons, is answered from the existing
  per-point table:

```python
import numpy as np, pandas as pd
t = pd.read_csv("sidm/studies/corrections/tables/sr_correction_nuisances.csv")
point = ["final_state", "m_phi_GeV", "m_zd_GeV"]
t["rank"] = t.groupby(point).median_lxy_cm.rank().astype(int)         # 1 = shortest lifetime
t["effect"] = 100 * t.l1_prefiring_shift                               # what the weight does (%)
t["half"] = 100 * (t.l1_prefiring_kappa_up - t.l1_prefiring_kappa_down).abs() / 2
shortest = t[t["rank"] == 1].set_index(point).effect
t["dsa"] = t.effect - shortest.reindex(pd.MultiIndex.from_frame(t[point])).to_numpy()
t["total"] = np.hypot(t.half, t.dsa)
grid = t[(t.m_phi_GeV >= 200) & (t["rank"] >= 2)]
print(grid.groupby("final_state")[["half", "dsa", "total"]].max())
```

## Jet energy

**Assign the loss of each point's yield when the isolation is scaled by 1.10, symmetric**
(`CMS_jet_energy`): 0.1 to 0.5% for a typical point and at most 2.2% on the limit grid
(region A at the working points, `03_limits.ipynb`).
Details in [`02_jet_energy.ipynb`](02_jet_energy.ipynb).

* Jets enter the signal selection only through the lepton-jet isolation,
  $I = (E_{\rm jet}/E_{\rm LJ})(1 - f_{\rm lep})$, with the AK4 CHS jet nearest the lepton
  jet; the `jets` and `bjets` cuts are used only in the $t\bar t$ control regions. The energy
  fractions are fractions of the uncorrected jet energy, so $I$ scales with the jet energy.
* The jet energy corrections (Summer19UL18_V5) are applied in NanoAODv9 as corrections of
  the jet momentum, not as weights. The JER smearing of simulated jets is not applied.
* The standard variations, the total JES uncertainty of the matched jet and the JER smearing,
  move the signal yield by about 0.1% for a typical point and by at most about 1%.
* But the matched jets are mostly the lepton jets themselves: about 92% of their energy is
  leptons. The energy the isolation measures is a hadronic remainder of a few GeV, below the
  lowest calibrated $p_T$ of the JES (10 GeV), where its uncertainty is 5% in the barrel and
  11% at $|\eta| = 2.4$. A scale of 1.10 on the isolation is a conservative envelope for it.
  It is larger than the standard JES and JER variations at every point of the limit grid (and
  at all but one of the other points), so one nuisance covers both.
* With the cuts at 0.3 and 0.5 and most signal lepton jets far below them, the envelope
  stays small: 0.51% (2Mu2E) and 0.26% (4Mu) for a typical point of the limit grid, at most
  1.9% and 0.85%.
* The values must come from the limit selection (item 2 above). The processor varies only
  weights, but the isolation can be scaled in a histogram's fill function, as the
  `lj_isolation_*` histograms of the corrections campaign do. A per-event histogram of the
  two region-A isolations, filled with the nominal and the scaled isolation, would give
  them exactly; the per-lepton-jet sum used in the notebook is exact to first order.
* Whether the isolation should use the uncorrected jet energy (the `raw` variant) is a
  question of the isolation's definition, not a systematic; it is open item 5 of the
  corrections study.

## Lepton-jet constituent scale factors

**Assign the up and down change of each point's yield** under the variations of the four scale
factors the corrections apply to the lepton-jet constituents (`CMS_eff_m_id`, `CMS_eff_m_dsa`,
`CMS_eff_e_reco`, `CMS_eff_g_pixelveto`; the DSA one added 2026-11-24, the others 2026-11-16). The
DSA-muon SF is measured in this study (step 3 of the lepton-jet efficiency, below): 0.76 to 0.89
per DSA muon, it lowers the signal in region A by a median 14% (2Mu2E) and 25% (4Mu), at most 20%
and 34% (500 GeV, 5 GeV, 80 mm), and its uncertainty is a median 1.4% (2Mu2E) and 3.1% (4Mu), at
most 5.9% (4Mu at long lifetimes). The `Up` and `Down` weight categories of the others were
already on the `syst` axis of `systematics_v2`, so each is one `syst` entry of `systematics.yaml`.
They are a few tenths of a percent for a typical point: the muon ID 0.06% (2Mu2E) and 0.3% (4Mu),
at most 0.7% (4Mu at 200 GeV); the electron reconstruction 0.2% and the pixel veto 0.2% in 2Mu2E,
at most 1.1% and 0.35%, and nothing in 4Mu. The SFs are measured on prompt, isolated objects; what
they leave for lepton jets is the additional lepton-jet systematic of step 3
([below](#step-3-corrections-per-constituent-2026-11-24-notebooks-10-and-12)).

## AN Sec. 7

The AN's Sec. 7 (`systematics.tex`) is rewritten from this study, at the advisor's suggestion
(2026-11-16), in [`an_systematics/`](an_systematics/), a git-ignored folder with the `.tex`, its
figures and new references for Overleaf, and `WRITING_GUIDE.md`, the writing rules for every
such task. It takes up these points of the earlier text:

* **Pileup**: the variation applied is 4.6% of the minimum-bias cross section (69.2 mb), the
  LUM POG recommendation, rather than 5%; and the data vs simulation comparison of the number of
  vertices (see [Pileup](#pileup)).
* **L1 prefiring**: the loss reaches 1.2% for 4mu at short lifetimes, so "below 1%" holds for
  2mu2e only. The weight leaves out DSA muons without a PF match; the uncertainty above covers it.
* **Jet energy**: the jet energy corrections are applied to the jet momenta in NanoAODv9,
  not as per-object weights, and the JER smearing is not applied. Jets enter only through the
  lepton-jet isolation.
* **Lepton-jet constituents**: the DSA-muon SF measured here and the photon pixel-veto SF are
  applied by default too, alongside the muon ID and electron reconstruction SFs, and the
  uncertainties of all four are in the limits.
* **Lepton-jet reconstruction and selection**: the control samples in data against the simulation
  with every scale factor applied, the DSA-muon SF measurement, and the additional uncertainty per
  lepton jet (1.7% muon-type, 4.4% egamma-type).
* **Effect on the expected limits**: a new subsection, from the data-driven results of
  notebooks 03 to 05. It says that the selection here is not the one of Sec. 8 (open item 3) and
  gives the background predicted from the data control regions.

## Limits with and without the corrections and systematics

[`03_limits.ipynb`](03_limits.ipynb) sets the expected limits with the ABCD method, the background
in region A predicted from regions B, C and D in data (campaign `systematics_data_v2`, region A
never read), at the advisor's request that the systematic results be based on data-driven expected
limits. Each channel uses the ABCD plane the group chose on 2026-11-25
(`systematics_study.LIMIT_PLANES`):

- **2mu2e, isolation against $|\Delta\phi|$:** the four regions of the working point (B, C and D
  in data approved 2026-11-16);
- **4mu, isolation against displacement:** regions A and B of the working point (both lepton jets
  displaced, $|\Delta\phi| \geq 2.0$; B in data approved 2026-11-16) and, as regions C and D, the
  isolated and non-isolated events with both lepton jets prompt (the displacement cut inverted on
  both) at $150 \leq m_{LJLJ} < 400$ GeV (`systematics_study.PROMPT_PROMPT`; these are regions A
  and B of the prompt-prompt validation region, approved 2026-11-21). No non-closure uncertainty is
  assigned for now. C and D stop at 400 GeV because above it their isolated region would hold
  signal from the points at 3 cm (up to 48 events at the model cross sections). The closure tests
  behind the choice (the validation regions with one lepton jet displaced, and the signal plane
  below 150 GeV) were done in a separate study, `sidm/studies/vr_abcd_4mu`, not included here.

It builds two estimates of the region-A background:

- **integrated:** one $m_{LJLJ}$ bin, $A = B\cdot C/D$, the likelihood of AN Sec. 8; notebooks
  04 and 05 check the fit on these cards (`systematics_study.LIMITS_METHOD`);
- **binned:** the 8 $m_{LJLJ}$ bins, $A_i = B_i \sum C / \sum D$, with the agreed 20% per-bin
  uncertainty of the prediction in 2mu2e. In 4mu, C and D are empty above 400 GeV by
  construction, so $\sum C / \sum D$ is that of 150 to 400 GeV;

and, for each, two sets of limits:

- **without corrections or systematics:** the signal weighted by the genWeight alone (the
  `uncorrected` category of the `syst` axis), with no systematic uncertainty on the signal;
- **with corrections and systematics:** the standard corrections applied (the `nominal`
  category) and one log-normal row on the signal for every entry of `systematics.yaml`.

Both keep the statistical uncertainty of the simulated signal and the free background
parameters of the ABCD model. The notebook works in five steps:

1. One pass over the `systematics_v5` signal (with the simulated background of `systematics_v3`,
   printed for comparison) gives the region shapes in the planes of the limits with both event
   weights (`systematics_study.limit_regions`), and each signal point's per-region values for
   every entry of `systematics.yaml`. A second pass judges the 4mu regions C and D with the
   group's safety criteria, at their worst over the 96 points of the limit grid at their model
   cross sections and with the heaviest simulated background event removed as a stress test
   (`systematics_study.prompt_prompt_safety`). One pass over the data, which stops unless both
   are safe, gives regions B, C and D (`systematics_study.data_control_regions`).
2. It builds the cards of every set and estimate (`abcd_workspace.py --sr-data-blinded` in the
   Combine release).
3. It runs blinded expected limits on them (`run_combine_limits.py`, at a relative precision of
   $10^{-4}$).
4. It draws the limits of both estimates as Brazil plots with the model cross section, against
   the bound state mass and against $L_{xy}$ (`plot_tools.brazil_grid`), the set with corrections
   and systematics as the band and the one without them in blue.
5. It shows the nuisance pulls of one point with corrections and systematics
   (`sidm/scripts/run_combine_pulls.py`: `FitDiagnostics` on the Asimov dataset,
   background-only and signal plus background).

**Blinding.** `shape_tools.region_shapes_6d` leaves region A out of anything that is not
simulation, `data_control_regions` stops if it gets it anyway, the payloads carry B, C and D
only, `abcd_workspace.py --sr-data-blinded` sets region A's observation to the prediction and
reopens every workspace to check it bin by bin, and Combine runs with `--run blind`. The 4mu
regions C and D are read only after `prompt_prompt_safety` marks them safe
(`systematics_study.require_safe`), and `limit_regions` refuses to read them unless both lepton
jets are prompt and the window stops at or below 400 GeV, as approved. The cards say where the
data of each region come from.

All of its inputs and outputs are on EOS, read and written through xrootd, so it runs at the
LPC and on CoffeaCasa alike (see [Notebooks](#notebooks)). The simulated background, kept for
comparison, uses `DYJetsToLL` for Drell-Yan (`systematics_study.EXCLUDED_BACKGROUNDS` leaves out
the overlapping `DYJetsToMuMu`).

**The notebook follows the registry.** To add a systematic, add an entry to
[`systematics.yaml`](systematics.yaml) and rerun the notebook, then notebooks 04 and 05
([below](#what-each-systematic-does-and-checks-of-the-fit)). An entry is one of:

- `flat`: a fixed relative value;
- `syst`: a correction whose `Up`/`Down` weight categories the campaign stored;
- `variant`: a histogram filled with a varied input, such as `abcd6d_*_iso_up`;
- `per_lj`: a relative value per lepton jet of one type (`lj_type` muon or egamma), compounded
  over the lepton jets of that type in each channel (`systematics_study.LJ_MULTIPLICITY`);
- `per_point`: a relative value per signal point, read from a table (the `column` of a CSV with
  one row per point). A point without a row takes the largest value of its final state and m_Zd
  at the nearest m_B.

New weight variations or histograms need a campaign rerun first.

**Results (data-driven, 2026-12-11; signal from `systematics_v5`, with the trigger factors, data
from `systematics_data_v2`, both on the lepton-jet pair of PR #71, 4mu at most 3 pixel hits;
fifteen systematics; 2mu2e in the isolation-$|\Delta\phi|$ plane, 4mu in the
isolation-displacement plane).** The campaigns ran in full (`systematics_v5`: 422 signal jobs, 4
empty files skipped; `systematics_data_v2`: 2,580 jobs, all 127,415 files of the 2018 SkimNano V2
DoubleMuon data, the only skipped files 463 empty ones). The simulated background, for comparison
only, is that of `systematics_v3`.

- **Safety of the 4mu regions C and D:** both safe at every point of the limit grid. Region C
  expects at most 0.30 signal events (4Mu, 200 GeV, $m_{Z_d}$ = 0.25 GeV, 3 cm; 0.32 without the
  trigger factors, when its data were first read), with $S/(S+B)$ = 0.1% and $Z$ = 0.02 (0.45 bin
  by bin), against 300 simulated background events from about 3 effective ones; region D at most
  0.003. Both stay safe with the heaviest simulated event (weights 131 and 124) removed. At 200 GeV
  and 3 cm the signal in C is 0.8 to 1.7 times that in region A, which the fit includes, since the
  signal enters all four regions.
- **Control regions in data** (the same as on 2026-12-10): B, C and D hold 80, 17 and 30 events in
  2mu2e, a prediction of 45.3 events in region A (statistical uncertainty about 32%), and 42, 137
  and 139 in 4mu, $C/D$ = 0.986 and a prediction of 41.4 (about 20%: 15% from B, 12% from $C/D$).
  The simulation predicts 480 and 34.
- **Corrections and systematics together:** the limits with them are higher by a median of 50%
  for 2Mu2E (29 to 67%) and 44% for 4Mu (12 to 69%) on the limit grid with the integrated
  estimate, 46% and 43% with the binned one. Most of it is the loss of signal from the
  corrections, which lower the signal in region A by a median 29% (2Mu2E) and 30% (4Mu), most of
  it the DSA-muon scale factor and, in 2Mu2E, the trigger factor; the background comes from data
  and does not move with them. The systematics alone raise the limits by a median 6.4% (2Mu2E) and
  0.6% (4Mu), at most 8.9% and 7.1%, in 2Mu2E most of it the ΔR term of the trigger factor
  (notebook 04). Two 4Mu points fewer are expected to be excluded
  with each estimate, and four 2Mu2E points fewer with the binned one.
- **What the trigger factors change** (against the run of 2026-12-10, the same inputs without
  them): the limits with corrections and systematics rise by a median 22% for 2Mu2E (21 to 28%)
  with the integrated estimate and 20% (18 to 27%) with the binned one, and by 6% for 4Mu (4 to
  14%) with both, the most at $m_B$ = 200 GeV, $m_{Z_d}$ = 5 GeV and long lifetimes, where the
  displacement term is largest. In 2Mu2E about 15% comes from the factor, which lowers the yield,
  and about 6% more from its uncertainties, most of it the ΔR term; in 4Mu nearly all of it is the
  factor, apart from the long-lived points at $m_{Z_d}$ = 5 GeV, where the displacement term adds up
  to 6%. With the binned estimate four 2Mu2E points are
  no longer expected to be excluded (500 GeV, 1.2 GeV, 30 cm, and 800 GeV at 300 cm for every
  $m_{Z_d}$); no other exclusion changes. The limits without corrections or systematics do not
  change.
- **Integrated estimate:** 3 of 48 points expected to be excluded for 2Mu2E (800 GeV, 30 cm) and
  6 of 48 for 4Mu (800 GeV, 3 and 30 cm); best limits 4.6 and 1.4 fb.
- **Binned estimate:** limits a median 5.6 (2Mu2E) and 5.0 (4Mu) times lower, 10 and 17 of 48
  points expected to be excluded, best limits 0.77 and 0.29 fb; the heavier points' signal lies
  above 600 GeV, where region B in data is nearly empty (2mu2e) or empty (4mu).
- **What the exclusions assume:** the model cross section is the bare σ of
  `cross_sections.yaml` (`plot_tools.theory_xs_fb`), with each forced final state taken as its
  own benchmark (branching fraction one). Scaled by the Z_d branching factors of
  `sidm/tools/dark_photon_br.py` (`final_state_factor`: 0.49, 0.23 and 0.048 for 2Mu2E and
  0.18, 0.12 and 0.024 for 4Mu at $m_{Z_d}$ = 0.25, 1.2 and 5 GeV), no point is expected to be
  excluded with the integrated estimate, and 3 (2Mu2E) and 4 (4Mu) with the binned one, all at
  800 GeV (4 and 5 without corrections and systematics). Which convention the limits quote is
  the group's decision.
- **4Mu against 2Mu2E:** the 4Mu limits are a median 0.37 times the 2Mu2E ones with the
  integrated estimate and 0.38 times with the binned one, lower at 46 of 48 points: region A
  holds a median 1.8 times more signal in 4Mu, and the 4mu prediction (41 events, 20%) is below
  the 2mu2e one (45 events, 32%).
- **4Mu against the isolation-$|\Delta\phi|$ plane** (the runs of 2026-11-24 and 2026-12-10, both
  without the trigger factors): the 4Mu limits were a median 0.31 times those (0.25 to 0.47) with
  the integrated estimate, with 6 points expected to be excluded instead of 1. With the binned
  estimate they were 0.40 times those at 200 GeV and 0.80 at 500 GeV, and the same within 3% at
  800 and 1000 GeV, whose signal lies above 600 GeV, where region B is empty in both planes; the
  binned exclusions did not change. The 2Mu2E limits were the same at every point. The 4Mu limits
  matched those of the separate study of the plane on the same inputs to 0.5%.
- **Pulls:** both fits converge, and every systematic stays at zero with its full pre-fit
  uncertainty, as it must for signal-only nuisances against a background-only dataset.

**Earlier, without the trigger factors** (2026-12-10, `systematics_v4`, ten systematics, the same
planes and data): the limits with corrections and systematics were a median 23% (2Mu2E) and 36%
(4Mu) above those without, with the integrated estimate (22% and 35% with the binned one), and the
systematics came to 5.2% and 4.8% in quadrature. 3 and 6 of 48 points were expected to be excluded
with the integrated estimate and 14 and 17 with the binned one, with best limits of 3.8 and 1.3 fb
(integrated) and 0.65 and 0.28 fb (binned). Region C of 4mu expected at most 0.32 signal events.

**Earlier, with 4mu in the isolation-$|\Delta\phi|$ plane** (2026-11-24, the signal of
`systematics_v4` and the same data): regions B, C and D held 42, 5 and 3 events in 4mu, a
prediction of 70 events with about 75%; 1 and 17 of 48 4Mu points were expected to be excluded
(integrated and binned), with best limits 4.5 and 0.28 fb. Against `systematics_v3` (the same
selection and data, without the
DSA-muon scale factor and the two lepton-jet terms), the expected limits were then a median 17%
(2Mu2E) and 35% (4Mu) higher with the integrated estimate, 17% and 34% with the binned one.

**Earlier, on the leading pair** (`systematics_v2` and `systematics_data_v1`, 2026-11-16): the
expected limits of `systematics_v3` were a median 11% (2Mu2E) and 15% (4Mu) lower than on the
leading pair with the integrated estimate, mostly from the background: the data in B, C and D then
held 79, 19, 28 (2mu2e) and 45, 12, 5 (4mu), predictions of 53.6 and 108. The pair selection of
PR #71 lowered the signal in region A by a median 1.7% (2Mu2E) and 4.9% (4Mu).

**Earlier, with the simulated background** (2026-11-14, `systematics_v2`): every limit was the
`systematics_v1` one divided by the point's generator-filter efficiency (a median 1.38 times for
2Mu2E and 1.32 for 4Mu, from 1.12 to 2.77), which `systematics_v1` lacked. The simulated 4mu
region A held 20.9 events, 19.3 of them Drell-Yan, which has no events in B, C or D.

## What each systematic does, and checks of the fit

Two notebooks study the systematics on the cards of `03_limits.ipynb`, for one signal point
per final state (2Mu2E and 4Mu at $m_B$ = 500 GeV, $m_{Z_d}$ = 1.2 GeV, $L_{xy}$ = 30 cm)
unless a plot covers the grid. They read the outputs of 03_limits from EOS and stop if those
are not from the current `systematics.yaml`, so the order after adding a systematic is
03, 04, 05. Their figures and fit outputs go to EOS, under `effects/` and `fit_checks/` in
the output directory of 03_limits.

[`04_systematic_effects.ipynb`](04_systematic_effects.ipynb), what each systematic does:

1. **Up and down templates.** The signal $m_{LJLJ}$ in regions A to D with each
   systematic's variations and their ratio to the nominal, against the statistical
   uncertainty of the nominal template. A flat ratio means one log-normal number per region
   (what the cards use) is enough; a sloped one is a shape effect.
2. **Size across the signal grid.** Maps of each per-point systematic, and of the
   statistical uncertainty of the simulated signal, in region A over $m_B$, $m_{Z_d}$ and
   $L_{xy}$.
3. **Impacts.** The shift of $r$ when each nuisance moves by one post-fit standard deviation
   (`sidm/scripts/run_combine_impacts.py`, `combineTool.py -M Impacts`), next to its pull.
   The fit is to the Asimov dataset with the signal injected at the point's expected limit:
   without a signal, a nuisance on the signal alone has no impact. The fits use minimizer
   tolerances 100 times tighter than Combine's defaults, which leave $r$ uncertain by about
   1% of its own uncertainty, as much as the impact of a 1% signal uncertainty.
4. **Limit breakdown.** The expected limits of the limit grid with each systematic fixed
   (`--freezeParameters`, the same as leaving it out of the cards), all of them fixed, and
   every constrained nuisance fixed ("statistics only", which also fixes the statistical
   uncertainty of the simulated signal), as the change each makes to the limit.

[`05_fit_checks.ipynb`](05_fit_checks.ipynb), checks that the fit behaves with the
systematics in:

5. **Signal injection.** Toys with the signal at the expected limit and at three times it,
   fitted back (`sidm/scripts/run_combine_toys.py`, frequentist toys from the pre-fit model,
   so the cards' data_obs is never used). The pull of $r$ should follow a unit Gaussian and
   each unconstrained nuisance should come back as $0 \pm 1$. The limits keep $r \geq 0$, so
   at the expected limit some toys stop at $r = 0$; the test at three times the expected
   limit is free of that.
6. **Likelihood scans.** $-2\Delta\ln L$ against $r$ with every nuisance and with statistics
   only, on the Asimov dataset without signal and with the signal at the expected limit,
   and against each systematic with $r$ floating, compared with $\theta^2$, what its
   constraint gives by itself (`sidm/scripts/run_combine_scan.py`).
7. **Correlations.** The correlation matrix of every parameter of the signal-plus-background
   fit, the free background parameters included (`sidm/scripts/run_combine_pulls.py
   --expect-signal`, which starts the fit from the injected $r$).

Each section of both notebooks ends with an interpretation of its results and what they mean for
the analysis.

**Results (2026-12-11: signal from `systematics_v5`, with the trigger factors, background from
regions B, C and D in data, integrated estimate, fifteen systematics; 2mu2e in the isolation-|Δφ|
plane, 4mu in the isolation-displacement plane).**

- **Templates:** all fifteen act on the normalisation of each region, flat in $m_{LJLJ}$, so one
  log-normal value per region is an adequate model. The jet energy moves signal from region A
  to region B: A loses about 0.5% (2Mu2E) and 0.1% (4Mu), and the small yield in B grows by 15%
  (2Mu2E) and 17% (4Mu). The DSA muons change regions A to C by about 1% (2Mu2E) and 1.6 to 2.7%
  (4Mu) at the two points. The trigger terms differ a little between regions, since the factors
  depend on the |η| of the lepton jets (the ΔR term changes the 2Mu2E regions by 14.0 to 14.8%).
  The 4mu regions C and D, with both lepton jets prompt below 400 GeV, hold 0.06% and none of the
  signal of region A.
- **Sizes:** the ΔR term of the 2Mu2E trigger factor is 13.6 to 14.7% at every point. The
  displacement term grows with $L_{xy}$ and $m_{Z_d}$ and falls with $m_B$, as the generated |d0|
  of the muons does: below 0.4% at $m_{Z_d}$ = 0.25 GeV, up to 9.6% (2Mu2E) and 16.3% (4Mu) at
  5 GeV, 200 GeV and 300 cm. The L1 term of 2Mu2E grows with $m_B$ (1.5 to 3.9% at 200 GeV, 4.0 to
  5.5% at 1000 GeV). The DSA muons grow with $L_{xy}$ (for 4Mu 0.6 to 1.5% at 3 cm, 3.6 to 5.8% at
  150 and 300 cm, largest at 200 GeV). Pileup shows no trend over the grid (up to 1.7% for 2Mu2E, at
  most 0.60% for 4Mu) and is largely statistical (notebook 01). The jet energy grows towards heavy
  dark photons and light bound states (up to 2.2%). The muon identification is largest for 4Mu at
  200 GeV (0.67%). In 2Mu2E the electron reconstruction is largest at 3 cm (up to 1.2%) and the
  pixel veto at 150 and 300 cm (up to 0.35%), since the egamma-type lepton jets of displaced decays
  are made of photons. The statistical uncertainty of the simulated signal is 0.35 to 5.4% in
  region A, largest at 300 cm. At the shortest lifetime it is 4 to 38% for 2Mu2E, and the pileup
  values there reach 23%.
- **Impacts:** each nuisance moves the fitted $r$ by about its own size: in 2Mu2E −12.4/+16.4% for
  the ΔR term of the trigger, then 4.4% (`CMS_ljreco_egm`), 3.7%, 2.9% and 2.8% (the statistical,
  reference and L1 terms of the trigger) and 1.7% (`CMS_ljreco_mu`); in 4Mu 3.4%
  (`CMS_ljreco_mu`), 3.0% (the reference trigger) and 2.1% (DSA muons). The uncertainty of $r$ at
  the expected limit is +62/−69% (2Mu2E) and +57/−58% (4Mu), almost all of it statistical.
- **Limit breakdown:** on the 48 points of the limit grid, leaving out all fifteen lowers the limits
  by a median 6.4% (2Mu2E) and 0.59% (4Mu), at most 8.9% and 7.1%; statistics only by at most 9.4%
  and 7.3%. In 2Mu2E the ΔR term alone lowers them by a median 4.9%; the displacement term by up to
  2.2% (2Mu2E) and 6.0% (4Mu) at 200 GeV, 5 GeV and long lifetimes; every other term by at most
  0.74%. The 4Mu limits move in steps of about 0.2%, the resolution of the limit calculation there.
  A signal-only uncertainty enters an expected limit at second order, roughly as its square. At the
  shortest lifetime, leaving out pileup moves one 2Mu2E limit by 4.2%, and statistics only moves one
  by 164%. Without the trigger factors (2026-12-10) all ten together lowered the limits by a median
  0.57% (2Mu2E) and 0.40% (4Mu).
- **Signal injection, 2Mu2E:** unbiased with the right uncertainty. At three times the expected
  limit the mean fitted $r$ is 1.1% low, the median pull −0.10 and the 68% half-width 1.01; at the
  expected limit 30 of 504 toys stop at $r = 0$, the mean fitted $r$ is 3.8 ± 2.8% low, the median
  pull −0.07 and the half-width 1.02. Every fit converges.
- **Signal injection, 4Mu:** unbiased with the right uncertainty too. At three times the expected
  limit the mean fitted $r$ is 0.6% high, the median pull +0.06 and the half-width 1.01; at the
  expected limit the mean fitted $r$ is 1.6% high, the median pull +0.02 and the half-width 1.01,
  and 6% of the toys land below 15% of the injected value (13% for 2Mu2E). Every fit converges.
  Without the trigger factors (2026-12-10) the results agreed within the statistics of the toys,
  and one 4Mu fit of 504 did not converge.
- **Scans and correlations:** in 2Mu2E the systematics, the ΔR term of the trigger above all, now
  widen the likelihood: the background-only scan crosses 3.84 at 6.5 fb, against 6.1 fb with
  statistics only, and with the signal at the expected limit the 68% interval is −4.5/+4.1 fb,
  against −4.5/+3.7 fb. In 4Mu they widen it by at most about 2% in $r$, as they did in both
  channels without the trigger factors. The scan of every systematic lies on $\theta^2$. The
  correlation of each with $r$ is about the ratio of its size to the uncertainty of $r$: −0.22 for
  the ΔR term (2Mu2E), then −0.07 (`CMS_ljreco_egm`, 2Mu2E) and −0.06 (`CMS_ljreco_mu`, 4Mu); with
  anything else it is at most 0.01. $r$ is anti-correlated with B and C and correlated with D, most
  strongly with the smallest control region: C in 2Mu2E (−0.69, 17 events) and B in 4Mu (−0.57, 42
  events; ±0.31 with C and D, which hold 137 and 139). The fit checks skip a term that cannot act in
  a channel (`CMS_ljreco_egm` in 4mu, which Combine leaves out of the workspace;
  `systematics_study.acts_in`); `CMS_trigger_dR` is in the 4mu model with rows of 1/1, which do
  nothing.

**Earlier, with 4mu in the isolation-|Δφ| plane** (2026-11-24, and the run of 2026-12-10
afternoon; regions C and D held 5 and 3 events in data): the 4Mu fit converged in every toy but
was biased. 29% of the toys at the expected limit, and 14% at three times it, landed below 15% of
the injected value, and the mean fitted $r$ was 14 to 18% low: when D fluctuated down to 0 or 1,
$B \cdot C/D$ tripled or more and took up the injected signal, helped by the signal that leaked
into C. A counting model of the four regions with the same expected counts reproduced the
fractions (30% and 16%). $r$ correlated with C and D at −0.74 and +0.74, its statistical
uncertainty at the expected limit was +70/−100%, and leaving out all ten systematics lowered the
4Mu limits by a median 0.78% (statistics only by up to 6.0%).

**Earlier, with the simulated background** (2026-11-14, four systematics): the same picture for
the templates, sizes, impacts and limit breakdown; the 4Mu injection test failed in a third of
the toys, because the simulated region C expected 0.04 background events and was empty in most
of them.

## Lepton-jet reconstruction efficiency

The next and probably largest signal uncertainty. A plan for measuring it, separately for
muon-type and egamma-type lepton jets, is in
[`lj_reco_efficiency.md`](lj_reco_efficiency.md). Its first step, in simulation only, is done:
[`06_lj_reco_efficiency.ipynb`](06_lj_reco_efficiency.ipynb) maps the efficiency against
$L_{xy}$, $p_T$ and the opening angle over all 180 signal points (campaign `lj_reco_eff_v1`),
and gives per point the fraction of its lepton jets from each decay-radius regime. Step 2 is
under way (2026-11-16): of the four control samples proposed, Z → μμγ (egamma-type) and boosted
J/ψ → μμ (muon-type, prompt) can be measured with our data and simulation, cosmics and J/ψ → ee
cannot; the channels `lj_cr_Z_to_mumugamma` and `lj_cr_JPsi_to_mumu`, and their `_alone`
versions without events of the signal region (the only ones data read), ran in the simulation
campaign `lj_reco_cr_v2`, whose signal side is the safety check (the group's criteria, bin by
bin): every region of both samples is safe, so the data campaign `lj_reco_cr_data_v1` read them
in full (`08_lj_reco_data.ipynb`). Version 3 (2026-11-24) adds converted photons, with a
selection of final-state radiation, and the J/ψ probes against the displacement of their vertex,
in simulation (`lj_reco_cr_v3`) and in data (`lj_reco_cr_data_v2`). Step 3 (2026-11-24) corrects
the lepton jets per constituent, with the DSA-muon scale factor measured here, checks the lepton-jet
modelling with the corrections applied in the control samples, and adds a lepton-jet systematic per
type ([below](#step-3-corrections-per-constituent-2026-11-24-notebooks-10-and-12)).

### Step 3: corrections per constituent (2026-11-24, notebooks 10 and 12)

Every PF muon, DSA muon, electron and photon of a selected lepton jet carries a scale factor with
its uncertainty ([lepton-jet constituents](#lepton-jet-constituent-scale-factors)); the DSA-muon one
is measured here ([`10_dsa_prompt_data.ipynb`](10_dsa_prompt_data.ipynb), section 6). Campaign
`lj_reco_cr_v4` (every background, 1,699 jobs, no file skipped) fills the probes of the control
samples with each passing probe weighted by the scale factors of its lepton jet's constituents, or
of its DSA muons, as the analysis weights its selected lepton jets, and with each factor shifted up
and down; the event weight holds only pileup and prefiring.
[`12_lj_corrected_closure.ipynb`](12_lj_corrected_closure.ipynb) compares the data already read with
this simulation. Outputs in `/store/user/scampbel/sidm_coffea_outputs/lj_reco_cr_v4_results/`.

- **Muon-type lepton jets, J/ψ above 50 GeV:** data/simulation **1.012 ± 0.007** with the scale
  factors (0.992 ± 0.007 without), between 1.00 and 1.027 in every pT bin from 50 to 150 GeV
  (1.13 ± 0.09 above), and 1.017 ± 0.003 at vertex displacements from 1 mm to 15 cm. The DSA factor makes the change: in a quarter of these
  lepton jets the second muon is a DSA muon (one PF and one DSA muon, in a check on a few simulated
  QCD files), so this sample also tests the DSA factor inside lepton jets.
- **Two collimated DSA muons, J/ψ pairs above 40 GeV:** **1.008 ± 0.017** with the product of the
  two factors (0.767 ± 0.013 without); 1.006 ± 0.083 for ΔR from 0.03 to 0.05 and 0.954 ± 0.038
  above 100 GeV. A factor per DSA muon describes the pairs.
- **The DSA factor on its own measurement** (Z → μμ, Mu37_TkMu27): 0.999, and 0.98 to 1.00 in
  every bin above 20 GeV, so it is applied as measured.
- **The DSA factor per run period** (notebook 10, section 7; campaign `dsa_prompt_data_v2`, the
  skimmed DoubleMuon ntuples of every period, compared with the analysis triggers, since only the
  skim holds periods A, B and D): data/Drell-Yan is 0.891, 0.886, 0.884 and 0.881 in periods A to D,
  0.884 for all of 2018. In common bins of pT and |η| every period agrees with the year within the
  uncertainty of the factor (at most 1.3% below |η| = 0.9 and 4.7% above 2.1, against 1.1 to 3.5%
  and 5.5 to 10.4%), and 2018C sits at the average, so the factor of 2018C applies to all of 2018.
- **Egamma-type lepton jets, FSR photons above 30 GeV:** **1.044 ± 0.041** (0.991 ± 0.039
  without): the photon pixel-seed veto factor (0.962 per barrel photon) lowers Drell-Yan by about
  5%. Unconverted photons 1.066 ± 0.037, converted 0.988 ± 0.105, above 60 GeV 0.894 ± 0.121.
- **The pixel-seed veto and a second Drell-Yan generator** (notebook 12, section 3.1; campaign
  `fsr_pixel_seed_v1`, Drell-Yan only, with the pixel seed and the make-up of the lepton jet of each
  FSR probe). 11.5% of the FSR photons above 30 GeV have a pixel seed; they fail the photon
  selection, yet 32% (MadGraph+Pythia) to 42% (MiNNLO+PHOTOS) of them still give a lepton jet, of
  electrons only. So the veto factor applied per photon over-corrects: it lowers Drell-Yan by 5.0%,
  where an efficiency reweighting of the veto gives 3.0% (data/Drell-Yan ×0.979). The generator
  matters more: without the factors `DYJetsToMuMu_M50` (MiNNLO+PHOTOS) passes 0.894 ± 0.010 against
  0.829 ± 0.024 for `DYJetsToLL_M50`, and with the low-mass sample and the factors data/Drell-Yan is
  0.973 ± 0.026 instead of 1.044 ± 0.041. The closure stays with MadGraph+Pythia, the most
  representative of the signal simulation, with the factor per photon (2026-11-26); the 4.4% covers
  both generators.
- **The additional systematic** (`CMS_ljreco_mu`, `CMS_ljreco_egm`, kind `per_lj`): max(|1 − r|,
  σ_r) over the measured range above the turn-on, unless a region nearest the signal differs from it
  by more than two standard deviations; none does (the largest difference is 1.4). **1.7% per
  muon-type lepton jet**, the larger of the PF-muon (1.2%) and DSA-muon (1.7%) regimes, which also
  covers the displaced J/ψ; **4.4% per egamma-type lepton jet**. Taken alone, the regions nearest
  the signal would give 13% above 150 GeV and 8.3% for ΔR from 0.03 to 0.05 (PF muons, 1.131 ± 0.089
  and 1.083 ± 0.051), 4.7% above 100 GeV and 8.3% for ΔR from 0.03 to 0.05 (DSA pairs), and 12%
  above 60 GeV (photons), each within 1.7 standard deviations of one.
- **In the limits** (notebooks 03 to 05 on `systematics_v4`): `CMS_ljreco_mu` is 1.7% in 2Mu2E and
  3.4% in 4Mu (two muon-type lepton jets that shift together), `CMS_ljreco_egm` 4.4% in 2Mu2E. The
  two terms raise the expected limits by about 0.5%; the corrections, most of all the DSA factor,
  by a median 23% (2Mu2E) and 37% (4Mu) ([limits](#limits-with-and-without-the-corrections-and-systematics)).
- **What the control samples do not reach:** lepton jets beyond 15 cm, above 300 GeV, muon pairs
  below ΔR = 0.03 and photons above 120 GeV ([coverage map](#the-coverage-map-of-the-control-samples-2026-11-24-11_lj_coverage_mapipynb));
  there the sizes of the measured regions apply. In the signal a DSA muon in a selected muon-type
  lepton jet is nearly always needed for its two muons: one besides two PF muons occurs in 0.4 to
  1.1% of them at 500 GeV and 1.2 GeV, at every lifetime (check on a few simulated files).

### Results of step 2 in simulation (2026-11-16, `07_lj_reco_control_samples.ipynb`)

- **Safety:** every region of both control samples is safe, with the sparse-bin rule and the
  stress test; the worst signal point puts 0.010 events into the whole Z → μμγ sample and 3.0
  events against 899 background events into the highest J/ψ bin (pair pT above 300 GeV).
- **Muon-type (J/ψ → μμ):** passing fraction 0.74 ± 0.11 from 30 to 40 GeV and 0.93 to 1.00
  from 40 to 150 GeV (0.89 ± 0.07 above); near one for ΔR(μμ) from 0.05 to 0.12 (0.94 ± 0.04 from
  0.03 to 0.05), falling to 0.83 ± 0.07 (0.02 to 0.03) and 0.29 ± 0.25 (0.01 to 0.02).
- **Egamma-type (Z → μμγ):** Drell-Yan photons above 30 GeV pass in 0.86 to 0.99 of the cases;
  the estimate is independent of the background mix only for unconverted photons (R9 ≥ 0.94),
  since photons that do not come from the Z make a steeply rising background under the peak
  (peak 85 to 95 GeV, adjacent sidebands). Converted photons need a purer probe.
- **The alone condition** does not change the passing fraction.

### Results of step 2, version 3, in simulation (2026-11-24, notebook 07 section 6 and `09_dsa_prompt_muons.ipynb`)

Campaign `lj_reco_cr_v3` (simulation): the generator truth of the probes, a purer Z → μμγ sample
for converted photons (both muons isolated, m(μμ) + m(μμγ) < 180 GeV), the J/ψ probes against the
displacement of their vertex, and the DSA muons of prompt muons. Ten signal files with damaged
baskets in muon-vertex branches, which only these histograms read, are left out.

- **Closure:** the sideband subtraction agrees with the generator truth for the J/ψ probes (to 0.02
  where the statistics are large) except below ΔR(μμ) = 0.03, and with the FSR selection for the
  photons (every bin within 2 standard deviations, 0.06 high on average, against 0.11 high with
  the selection of v2).
- **Converted photons:** the FSR selection removes QCD from the Z peak; with every background the
  fraction of FSR photons for R9 from 0.5 to 0.94 rises from 0.22 to 0.64 to 0.65 to 0.82.
- **Displacement:** the J/ψ passing fraction is 1.00 within 0.5 mm of the beam line and 0.98 to
  0.99 out to 5 cm, both against the generated production radius and against the fitted vertex.
- **Safety:** every region of both new histograms is safe except the J/ψ vertex bin above 15 cm
  (4.1 events of 4Mu at 800 GeV, 5 GeV, 5 mm against 9,300; binned Z 1.28, a caution for shape
  uses), which the data step never reads. The data campaign is `lj_reco_cr_data_v2`.
- **DSA muons:** 81% of prompt muons have a selected DSA muon, both muons of a boosted J/ψ only 44
  to 52% of the time above 40 GeV. The analysis triggers bias the measurement upward (by 3.3
  points for single muons), Mu37_TkMu27 by 0.6 points, so the measurement in data (below) uses
  Mu37_TkMu27 on the unskimmed DoubleMuon ntuples of 2018C. Both regions are safe (notebook 09,
  section 5): at most 3.3 signal events against 64 million Z → μμ probes, and 4.0 against 10,900
  J/ψ pairs above 300 GeV.

### Results of step 2 in data (2026-11-17, `08_lj_reco_data.ipynb`)

- **Muon-type (J/ψ → μμ):** above 50 GeV, data/simulation 0.992 ± 0.006 (endcaps 0.991 ± 0.010);
  the simulation describes the prompt muon-type lepton jets to about 1%. Near the 30 GeV threshold
  the data turn on more slowly, which the different J/ψ spectra of data and simulation inside a bin
  can cause.
- **Egamma-type (Z → μμγ, unconverted photons above 30 GeV):** data/Drell-Yan 1.01 ± 0.04 (1.04 ±
  0.04 from 30 to 60 GeV; 0.80 ± 0.08 above 60 GeV, from 112 probes).
- **Not measured:** displaced DSA muons, converted photons, prompt electron pairs, the most
  collimated muon pairs.

### Results of step 2, version 3, in data (2026-11-24, `08_lj_reco_data.ipynb` section 6)

Campaign `lj_reco_cr_data_v2`: all 2018 DoubleMuon files (2,580 jobs, the 463 empty files
skipped), the histograms of version 3 of the alone versions only, read through the safety table of
version 3. Every region is read except the J/ψ vertex bin above 15 cm, which `lj_cr_data` sets to
zero, and the comparison sets it to zero in the simulation too. Outputs in
`/store/user/scampbel/sidm_coffea_outputs/lj_reco_cr_data_v2_results/`.

- **Muon-type against the vertex displacement:** above 50 GeV the passing fraction in data is
  0.976 to 0.985 in every bin from 0 to 15 cm. For L_xy above 1 mm, where the simulation is precise,
  data/simulation is **0.996 ± 0.003** (0.989 to 1.000 per bin out to 5 cm, 1.02 ± 0.12 from 5 to
  15 cm). Below 0.5 mm the simulation, whose J/ψ come almost only from b-hadron decays (1.6% of its
  probes within 0.1 mm against 8.1% in data), gives passing fractions at or above one after the
  subtraction, so the ratio there (0.98) says nothing about the data. The integrated ratio of
  version 2 (0.992 ± 0.006) contains that region.
- **Converted photons (FSR selection, R9 < 0.94, above 30 GeV):** 0.908 ± 0.048 in data (512 probes)
  and 0.966 ± 0.094 in Drell-Yan, a ratio of **0.94 ± 0.10** (0.95 ± 0.11 from 30 to 60 GeV; 30 data
  probes above). The simulated statistics set the precision. The sidebands remove about half of the
  peak, in data (0.54) as in the simulation (0.58), where the closure test agrees within its
  uncertainties.
- **Unconverted photons (FSR selection, R9 ≥ 0.94, above 30 GeV):** 0.834 ± 0.013 in data and 0.816
  ± 0.026 in Drell-Yan, a ratio of **1.02 ± 0.04** (1.04 ± 0.04 from 30 to 60 GeV, 0.86 ± 0.09 above
  60 GeV), in line with version 2.
- **Still not measured:** displaced DSA muons, prompt electron pairs, muon pairs below ΔR = 0.03,
  converted photons above 60 GeV.

### DSA muons of prompt muons in data (2026-11-24, `10_dsa_prompt_data.ipynb`)

Campaign `dsa_prompt_data_v1`: the 636 files of the unskimmed DoubleMuon ntuples of 2018C
(`llpNanoAOD_v2` in `data.yaml`), the alone versions only, read through the safety table of
notebook 09; the simulation is `lj_reco_cr_v3`. The approved use is this measurement on 2018C
(2026-11-24). Outputs in `/store/user/scampbel/sidm_coffea_outputs/dsa_prompt_data_v1_results/`.

- **Single muons (Z → μμ tag and probe, Mu37_TkMu27):** 70.4% of the prompt muons have a selected
  DSA muon in data (5.6 million probes) and 81.7% in Drell-Yan, a ratio of **0.862** (statistical
  uncertainty 0.0003). It is 0.87 from 20 to 60 GeV and falls to 0.80 above 120 GeV; 0.87 in the
  barrel and in the endcaps up to |η| = 2.1, 0.83 in the overlap, 0.77 above |η| = 2.1. With the
  analysis triggers it is 0.88, with IsoMu24 0.87, for tight probes 0.87: the simulation
  overestimates the reconstruction and selection of DSA muons by about 14%.
- **Two collimated muons (J/ψ pairs above 40 GeV, analysis triggers, the only trigger their
  histogram carries):** both muons have a DSA muon in 50.3% of the pairs in data and 65.6% in the
  simulation, a ratio of **0.77 ± 0.01**, the square of the single-muon ratio with the same
  triggers (0.88² = 0.78); 0.72 to 0.78 for separations from 0.03 to 0.2.
- **For step 3:** a scale factor per DSA muon in bins of pT and |η|, which also describes the pairs
  within these uncertainties. Period C only (unskimmed ntuples are on EOS for period A and, in
  blocks, for period D); pairs
  closer than ΔR = 0.03 and DSA muons above 200 GeV are not reached.
- The jobs read whole unskimmed files and needed 6 GB (`request_memory` in the config).

### The coverage map of the control samples (2026-11-24, `11_lj_coverage_map.ipynb`)

Where the signal's lepton jets lie (step 1, `lj_reco_eff_v1`, the 48 points per final state of the
limit grid: the generator dark photons matched to a selected lepton jet) against what the control
samples measure (`systematics_study.LJ_COVERAGE`). Muon-type: 30 to 300 GeV, ΔR from 0.03 to 0.4
and L_xy out to 15 cm with the J/ψ probes, and the DSA muons with prompt muons at any L_xy.
Egamma-type: 30 to 120 GeV with the photons; their opening angle and displacement are not measured.
The table per point is in
`/store/user/scampbel/sidm_coffea_outputs/lj_reco_eff_v1_results/coverage/coverage.csv`.

- **Muon-type:** below ΔR = 0.03 in a median 99.7% (2Mu2E) and 97% (4Mu) of the lepton jets, all
  of them for 0.25 GeV dark photons and a median 10% for 5 GeV ones (ΔR ≈ 2m/pT); beyond 15 cm in
  65% and 68%; above 300 GeV in 28% and 29%, up to 89% at 1000 GeV.
- **Egamma-type:** above 120 GeV in a median 97% of the lepton jets, 3% at 200 GeV.
- Nearly every lepton jet of the signal lies outside the measured range in at least one variable,
  so the nearest-bin rule of step 3 applies to most of the signal; the table lists every case for
  the group.

### Results of step 1 (2026-11-14)

- **Regimes.** On the limit grid only the shortest lifetime of each mass pair decays mostly
  inside the pixel layers; the other three take 41 to 73% of their lepton jets from the strip
  tracker (10 to 100 cm), and the muon-type ones of the two longest lifetimes up to 53% from
  beyond 100 cm. The displaced control samples matter most.
- **Muon-type.** 0.91 below 10 cm, 0.82 from 10 to 100 cm and 0.33 from 300 to 500 cm in the 4Mu
  samples. In the 2Mu2E samples it is 0.97 to 0.99 out to 200 cm, because the base selection
  already requires both muons of the muon dark photon (a 2mu2e signal event has no other
  muons): there the dependence on the displacement sits in the event acceptance, so the scale
  factor has to be measured without that condition and applied per lepton jet in both channels.
- **Egamma-type.** 0.89 below 10 cm, 0.80 from 10 to 100 cm, zero beyond 140 cm, where the ECAL
  starts.
- **Collimated muon pairs.** $m_{Z_d}$ = 0.25 GeV at 800 and 1000 GeV (muons about 0.0006 apart
  in $\Delta R$) has the lowest prompt muon-type efficiency, 0.87 and 0.77 in 4Mu, and no
  dimuon resonance reaches that opening angle.

## Trigger efficiency

The analysis triggers (two L2 muons, `DoubleL2Mu23NoVtx_2Cha` and its versions) have no standard
correction. Since 2026-12-11 our own is applied to the simulation: `trigger_sf` and three factors
that carry its uncertainties (`trigger_dR`, `trigger_reference`, `trigger_displacement`), in the
default list of `corrections.yaml`, from `sidm/data/corrections/trigger_sf_2018.json`, which notebook
14 writes. Their uncertainties are five entries of `systematics.yaml` (`CMS_trigger_*`), in the
limits since the campaign `systematics_v5`. The plan, the reference measurement (EXO-21-006), the
results and the questions for the group are in [`trigger_efficiency.md`](trigger_efficiency.md). Two notebooks derive
the corrections: `13_trigger_efficiency.ipynb` (the simulation, the safety of the control samples,
the EXO-21-006 displacement correction, where the signal is lost) and `14_trigger_corrections.ipynb`
(the data against the simulation, the scale factors and their uncertainties, and their checks). The
data were approved on 2026-12-02, with the reference trigger Mu37_TkMu27 still to be discussed. The
corrections and uncertainties were proposed and adopted on 2026-12-08. A third notebook,
`15_trigger_egamma.ipynb`, cross-checks them with EGamma data (approved 2026-12-11, done 2026-12-12).

### Results in simulation (2026-12-01, `13_trigger_efficiency.ipynb`, campaigns `trigger_eff_v1` and `trigger_eff_v2`; section 9 on `trigger_eff_v4` since 2026-12-12)

- **The signal:** over the 96 points of the limit grid the triggers keep 0.93 to 0.99 of the 4Mu
  signal of the offline selection (median 0.964), and 0.51 to 0.78 of the 2Mu2E signal (median
  0.645). In 2Mu2E the efficiency falls with the bound-state mass (0.67 to 0.78 at 200 GeV, 0.51 to
  0.61 at 1000 GeV), following the muon pT, and hardly depends on L_xy.
- **Where 2Mu2E loses its muon pair:** 0.75 to 0.79 with the leading muon in the barrel, 0.20 to
  0.28 in the barrel-endcap overlap (13% of the events), 0.58 to 0.62 from |η| = 1.2 to 2.0, and
  0.21 to 0.35 above 2.0 (4%). The losses in the overlap and above 2.0 are losses of collimated
  pairs (larger at smaller ΔR); separated muons (Z → μμ) keep 0.84 in the overlap. In 4Mu the
  triggers can use one muon of each lepton jet: 0.89 to 0.98 in every region.
- **Displacement:** no loss where the signal lies. The largest muon |d0| is below 10 cm for
  98% or more of the signal, so the displacement loss that EXO-21-006 corrects concerns at most 2%
  of it.
- **Z → μμ (Drell-Yan):** 0.855 per event for probes above 30 GeV, on a plateau of 0.86 to 0.88
  above 40 GeV. The reference Mu37_TkMu27 raises it to 0.881: by 1 to 4% with both muons below
  |η| = 2.0, by up to 12% with one above.
- **J/ψ → μμ (QCD, 5,500 effective pairs):** with both muons above 26 GeV the pairs span ΔR = 0.02
  to 0.12 (pT 50 to 300 GeV). They show the overlap loss (0.91 at ΔR 0.08 to 0.12, 0.11 at 0.02 to
  0.03) and a barrel loss at small ΔR, that is at high pT (0.94 to 0.52). Mu37_TkMu27 fires for 84
  to 88% of the pairs from ΔR = 0.03 to 0.08. The simulated statistics limit the smallest
  separations.
- **Safety:** both samples are safe in every bin (at worst 6.9 signal events among 10 million J/ψ
  pairs, binned Z = 0.56), so the data step may read them in full once the group approves it.
- **Consequence:** the factor matters most for 2Mu2E and has to come from collimated pairs (J/ψ) in
  the same |η| regions; the Z tag and probe serves the separated muons of 4Mu.
- **The EXO-21-006 d0 correction on the signal** (notebook 13, section 8; a rule linear in d0, both
  trigger muons at the event's largest d0): it changes the yield by at most 1.2% (2Mu2E) and 2.2%
  (4Mu). Its uncertainty is below 0.7% at m_Zd = 0.25 GeV, at most 2.6% and 6.2% at 1.2 GeV, and up
  to 12% and 21% at 5 GeV (long-lived points at m_B = 200 GeV), so it matters there, through the rule
  below 10 cm that the paper does not give.
- **Where the signal is lost** (section 9, `trigger_eff_v4`, with the L1 seeds of the 2018 menu):
  2Mu2E mostly at L1. A seed of the analysis triggers fires for 74 to 76% of the events (20 to 22%
  have a single-muon seed alone, 3.7 to 3.9% no L1 muon seed), and the HLT keeps 0.83 to 0.87 of the
  seeded ones, so L1 holds 66 to 72% of the loss. The paths without the L2-L1 matching add at most
  0.1% given a seed of the analysis triggers. Given Mu37_TkMu27 the data measure the second L1 muon
  and the HLT; the events with no L1 muon seed are the L1 term. (Until 2026-12-12 this said that
  2Mu2E is lost at the HLT and that the reference's seeds are among those of the analysis triggers:
  the earlier seed list counted the single-muon seeds; "The L1 seeds of the analysis triggers"
  below.)

### Results in data (2026-12-02, `14_trigger_corrections.ipynb` sections 2 and 4, campaign `trigger_eff_data_v1`)

Given Mu37_TkMu27, against `trigger_eff_v1`:
- **Z → μμ:** data/simulation 0.939 above 30 GeV (5.43 million probes; statistical uncertainty
  0.0002), nearly flat in pT. Against the |η| of both muons from 0.971 (both in the barrel) to 0.835
  (both above 2.0), close to a product of factors per muon: 0.986 (barrel), 0.954 (overlap), 0.967
  (1.2 to 2.0), 0.914 (above 2.0). The scale factor of the separated muons of 4Mu.
- **J/ψ → μμ:** data/simulation 0.75 (39,400 pairs), depending on pT (0.70 at 60 to 80 GeV, 0.80 to
  0.83 up to 150 GeV, 1.13 above) or equivalently ΔR, and on |η| (0.82 barrel, 0.63 overlap, 0.71
  from 1.2 to 2.0, 0.44 above). With both muons above 26 GeV the data change less with ΔR than the
  simulation, which rises toward large ΔR: the ratio is 1.04 ± 0.05 at ΔR 0.03 to 0.05 in the
  barrel and 0.77 at 0.08 to 0.12. The
  background subtraction treats passing and failing pairs alike in both.
- **For the 2Mu2E factor:** pT and ΔR are tied in a J/ψ, not in the signal. The group (after the deck
  of 2026-12-04): the ΔR dependence of the J/ψ ratio goes into an uncertainty, so the factor follows
  |η| only.

### The corrections and uncertainties (2026-12-08, `14_trigger_corrections.ipynb` sections 3, 5 and 6)

The ΔR dependence of the J/ψ ratio concerns only 2Mu2E and goes into an uncertainty (the group, after
the deck of 2026-12-04). Proposed to the group (details, tables and questions in
[`trigger_efficiency.md`](trigger_efficiency.md)):
- **4Mu:** the Z data/simulation map at the |η| of the two lepton jets (0.835 to 0.971; per muon
  0.986, 0.954, 0.967 and 0.914). It lowers the yield by 5 to 7%.
- **2Mu2E:** the J/ψ factor at the |η| of the muon-type lepton jet, from pairs with both muons above
  26 GeV: the middle of the ratio's range over ΔR from 0.03 to 0.12, 0.90, 0.73, 0.77 and 0.39 in the
  |η| bins 0 to 0.9, 0.9 to 1.2, 1.2 to 2.0 and 2.0 to 2.4. It lowers the yield by 13 to 17%.
- **Uncertainties on the yield** (over the 48 points of each final state, 2Mu2E and 4Mu): the ΔR
  dependence (half the range) 13.5 to 14.5% and none; statistical 2.5 to 2.7% and below 0.1%; the
  reference trigger, max(|1 − α|, σ_α), 2.8 to 4.5% and 2.8 to 3.3%; the L1 stage, the events
  with no L1 muon seed, which the reference sample cannot contain, as large as their share in the
  signal simulation, 1.5 to 5.5% and below 0.2%; the displacement (EXO-21-006, upper estimate)
  below 0.7% at m_Zd = 0.25 GeV, up to 12% and 21% at 5 GeV. Without the displacement they total
  14.6 to 15.6% and 2.8 to 3.3%.
- **Run periods:** the factors measured in 2018C serve all of 2018 (decided 2026-12-08).
- **Adopted (2026-12-08)** as proposed:
  - below ΔR = 0.03, where the J/ψ pairs give no measurement, is a limitation we accept;
  - the L1 uncertainty stands, to be cross-checked in EGamma data if possible (this needs EGamma
    ntuples and the group's approval of that data campaign);
  - the linear EXO-21-006 rule below |d0| = 10 cm stands.

### Checks of the adopted factors (2026-12-08, `14_trigger_corrections.ipynb` sections 7 to 9)

Details in [`trigger_efficiency.md`](trigger_efficiency.md), "Checks of the adopted factors".
- **Flat in pT after the |η| factors?**
  - **4Mu, yes.** After the Z map the ratio is within 1.1% of 1 from 26 GeV to above 200 GeV. Per
    probe |η| from 30 to 200 GeV it is within 0.4% (barrel) and 1.3% (overlap), and it rises at high
    pT in the endcaps, by up to 2.5% and 5%. On the 4Mu signal that would raise the yield by at most
    1.1 to 2.5% (an upper estimate), below its 2.8 to 3.3% trigger uncertainty.
  - **2Mu2E, not in the pair pT.** After the factor the J/ψ ratio rises from 0.86 to 1.26 with the
    pair pT in the barrel. The pair pT sets the ΔR (mean 0.10 to 0.04), and at fixed ΔR the ratio
    is flat in the softer muon's pT, so this is the ΔR dependence that the uncertainty covers. All
    but two of 14 points lie within 1σ of their bands: the barrel's 150 to 300 GeV pairs at 1.7σ
    above, and the 60 to 80 GeV pairs above |η| = 2.0 at 2.5σ below.
- **The signal below ΔR = 0.03:**
  - The simulated efficiency changes smoothly through 0.03. Below it, it is at or above its level
    from 0.03 to 0.1 at every point but one (m_Zd = 5 GeV, m_Φ = 200 GeV, with 2% of its triggered
    events there).
  - In the barrel (72% of the triggered events) it stays between 0.68 and 0.82 down to ΔR = 0.
  - It is low in the overlap and above |η| = 2.0 (5 to 8% of the triggered events) at all ΔR.
- No change to the adopted factors and uncertainties follows.

### The L1 seeds of the analysis triggers (corrected 2026-12-12)

Details in [`trigger_efficiency.md`](trigger_efficiency.md), "The L1 seeds of the analysis
triggers". In the 2018 HLT menu the four analysis paths are seeded by L1_DoubleMu_12_5,
L1_DoubleMu_15_5_SQ, L1_DoubleMu_15_7 and L1_TripleMu_5_3_3, and Mu37_TkMu27 by L1_SingleMu22 and
L1_SingleMu25; they share no seed. The study had taken the seeds from simulation, counted the
single-muon seeds among those of the analysis triggers, and held L1_DoubleMu_15_7_SQ,
L1_DoubleMu_15_7_Mass_Min1 and L1_DoubleMu18er2p1, which seed none of the paths (Mass_Min1 fires in
simulation without the four). `hists.TRIGGER_L1_DIMU` now holds the four, and campaign
`trigger_eff_v4` reran the signal by trigger stage.
- **The factors** measure the second L1 muon and the HLT, given a first L1 muon above 22 GeV, not
  the HLT only; their values do not change.
- **`CMS_trigger_l1`** stands for the events with no L1 muon seed of either kind. With the four
  seeds, f/(1 − f) of 2Mu2E is 1.73 to 5.84% (median 3.87%) instead of 1.51 to 5.54% (median
  3.61%), 0.10 to 0.47 points more; 4Mu stays below 0.23%. The cards keep the adopted values until
  the group decides (notebook 14 is not rerun).
- **2Mu2E is lost mostly at L1** (above), not at the HLT.

### The EGamma cross-check (approved 2026-12-11, `15_trigger_egamma.ipynb`, done 2026-12-12)

Details in [`trigger_efficiency.md`](trigger_efficiency.md), "The EGamma cross-check". An OR of
electron and photon paths as the reference involves no muon, at L1 or at the HLT, so given it the
EGamma data measure both L1 muons and the HLT, free of the correlation of Mu37_TkMu27. It tests the
L1 and reference uncertainties of the adopted factors: the full factor against the adopted one, the
share of the probes with no L1 muon seed, and α in data, with Z → μμ probes and J/ψ pairs;
not the displacement term. The data are read in two channels that keep the signal region out twice
(an event veto on any 4mu or 2mu2e candidate pair at m_LJLJ ≥ 150 GeV, and probes only alone or in
events that cannot be in the signal region), only for the probes of events that fired the reference,
and only in the regions the safety check of the notebook marks safe (every Z bin, and the J/ψ pairs
up to 150 GeV). Campaigns `trigger_eff_v3` (simulation) and `trigger_eff_egamma_data_v1` (data).
- **The data** hold part of 2018D only (42 of the 71 blocks of the 2018D AOD, at most about 30% of
  the luminosity of 2018: the share of processed events is not known): 1,307 Z probes above 30 GeV
  and 98 J/ψ pairs after the sideband subtraction.
- **The 4mu factor holds given a reference without muons:** the data differ from the simulation with the
  adopted factor by −0.4 ± 2.5% above 30 GeV, and χ² = 5.3 for the 10 cells of the |η| map
  (the Z uncertainties count an event with two tags, two probes with one trigger decision, once).
- **`CMS_trigger_l1` agrees for separated muons:** the share of the Z probes with no L1 muon seed
  is 1.2 ± 1.5 times that of the simulation (0.23 against 0.19%): consistent, though too few probes
  lack a seed to tell the factor of two the uncertainty covers. The comparison of the seeds of the
  analysis triggers alone (1.50 ± 0.26 times) is withdrawn, since its seed list was wrong (above).
  The collimated pairs of 2mu2e, where the signal's share is larger, are not tested.
- **`CMS_trigger_ref` is conservative for 4mu:** α_data/α_simulation − 1 = +0.3 ± 1.1%, against an
  adopted uncertainty of 2.6% on average.
- **Not tested:** the 2mu2e factor, its ΔR dependence and the L1 term of collimated pairs (98
  J/ψ pairs: +6 ± 31%), the displacement term, and the run periods other than 2018D.
- No change to the adopted factors and uncertainties is made; a smaller 4mu reference uncertainty
  is for the group to decide.

## Open items

1. The 2mu2e simulated background in regions B and C (about 1.5 effective events each,
   from heavily weighted QCD events). With B, C and D from data, as in the approved
   expected limits, this simulation is not needed for the background.
2. The 4mu ABCD estimate: the group chose the isolation-displacement plane (2026-11-25), with
   regions C and D from the events with both lepton jets prompt (137 and 139 in data), and no
   non-closure uncertainty for now. With it the signal-injection test is unbiased
   (`05_fit_checks.ipynb`); in the isolation-|Δφ| plane, with 5 and 3 events in C and D, the fitted
   $r$ was 14 to 18% low. Open: $C/D$ is measured from 150 to 400 GeV and assumed to hold above, where
   the validation regions cannot be read (their isolated region would hold up to 8 signal events at
   400 to 600 GeV and 48 above, from the points at 3 cm); and a non-closure uncertainty, if the
   group asks for one. AN Sec. 8 still uses at most 2 pixel hits.
3. The HEM electron veto and the `mu_veto` of the earlier limit selection: define them in
   `cuts.py` and add them to `SR_2mu2e`/`SR_4mu`, if the group keeps them. Without them the
   selection here is not the one of AN Sec. 8: its 2mu2e control regions hold 80, 17 and 30
   events in data, against 66, 17 and 29 there. The spread cuts are no longer part of the
   difference: since `systematics_v3` the event cuts and the axes of the `abcd6d_*` histograms
   take the lepton-jet pair of PR #71, which passes them (on the two leading lepton jets, in
   `systematics_v2`, the spread cuts filtered only the `mu_ljs` view and never reached the
   histograms).
4. Pileup in data: done (2026-11-16, see [Pileup](#pileup)). The data are wider in the vertex
   count than the reweighted simulation; covering that explicitly (the larger of the pileup
   variation and the reweighting change per point) is the group's choice.
5. Prefiring of DSA muons: computing their prefiring probability from the muon prefiring
   maps would replace the estimate above.
6. The JER smearing: apply it to the matched jets in the nominal simulation or keep it as an
   uncertainty, together with the isolation definition (corrections open item 5).
7. The lepton-jet reconstruction efficiency: steps 1 to 3 are done. The lepton jets are corrected
   per constituent, with the DSA-muon scale factor measured here, and carry the additional
   systematic of notebook 12 (1.7% per muon-type, 4.4% per egamma-type lepton jet). Answered
   (2026-11-26, [`lj_reco_efficiency.md`](lj_reco_efficiency.md)): the whole measured range sets the
   size unless the regions nearest the signal show a dependence; the DSA factor's uncertainty keeps
   the analysis-trigger difference; the FSR closure stays with MadGraph+Pythia Drell-Yan, the most
   representative of the signal simulation (a second generator, MiNNLO+PHOTOS, gives 0.973 ± 0.026
   instead of 1.044 ± 0.041, within the 4.4%; notebook 12, section 3.1); the DSA factor is stable
   against the 2018 run period within its uncertainty (notebook 10, section 7). Open: the regions
   the control samples do not reach (coverage map).
8. The trigger efficiency (AN Sec. 7, "Trigger efficiency"):
   [`trigger_efficiency.md`](trigger_efficiency.md) and [results](#trigger-efficiency).
   - Done: the simulation (campaigns `trigger_eff_v1` and `trigger_eff_v2`, notebook 13), the data
     (approved 2026-12-02, campaign `trigger_eff_data_v1`, notebook 14), and the corrections and
     uncertainties, adopted on 2026-12-08 and checked against pT and below ΔR = 0.03 (notebook 14).
   - Done (2026-12-11): the correctionlib file, five entries in `systematics.yaml`, the signal
     campaign `systematics_v5`, and notebooks 03, 04 and 05 on it.
   - Done (2026-12-12): the EGamma cross-check (approved 2026-12-11, notebook 15). In 2018D the
     4mu factor holds, the share of Z probes with no L1 muon seed agrees with the simulation, and
     the 4mu reference uncertainty is conservative; the 2mu2e factor is not tested. Open for the group: a smaller 4mu reference uncertainty.
   - Open: the reference trigger is to be discussed. The displacement uncertainty
     takes both trigger muons at the event's largest generated |d0| (an upper estimate); the d0 of
     each trigger muon would tighten it, with a new signal histogram.

## Notebooks

| notebook | what it shows | input | runtime |
|---|---|---|---|
| [`01_pileup.ipynb`](01_pileup.ipynb) | the profile check, the yield change under the pileup variations with its statistical precision, the effect of the isolation, and the number of vertices in data against the simulation | `corrections_v1`, `npv_data_v1` (data, Z → μμ region) | 2 min |
| [`02_jet_energy.ipynb`](02_jet_energy.ipynb) | the matched jets, which JES uncertainty applies, the standard JES and JER variations, and the envelope | `corrections_v1` | 2 min |
| [`03_limits.ipynb`](03_limits.ipynb) | expected limits (ABCD, $m_{LJLJ}$ shape fit) in the planes the group chose (2mu2e isolation against \|Δφ\|, 4mu isolation against displacement, with the safety check of the 4mu regions C and D), with and without the corrections and every systematic of `systematics.yaml`, as Brazil grids against bound state mass and $L_{xy}$ for both estimates, and the nuisance pulls of one point | `systematics_v5` (signal), `systematics_v3` (simulated background, printed only), `systematics_data_v2` (data, regions B, C and D) | about 20 min |
| [`04_systematic_effects.ipynb`](04_systematic_effects.ipynb) | what each systematic does: up and down templates, sizes across the grid, impacts, limit breakdown | outputs of 03 | about 50 min |
| [`05_fit_checks.ipynb`](05_fit_checks.ipynb) | checks of the fit: signal injection with toys, likelihood scans, correlations | outputs of 03 | about 9 min |
| [`06_lj_reco_efficiency.ipynb`](06_lj_reco_efficiency.ipynb) | step 1 of the lepton-jet reconstruction efficiency: the efficiency against $L_{xy}$, $p_T$ and the opening angle, its maps, and the decay-radius regimes of every signal point | `lj_reco_eff_v1` | about 1 min |
| [`07_lj_reco_control_samples.ipynb`](07_lj_reco_control_samples.ipynb) | step 2 of the lepton-jet reconstruction efficiency, simulation part: the Z → μμγ and J/ψ → μμ probes, the safety check that decides which regions data may read (table written to EOS), the efficiencies the simulation expects; section 6, version 3: the closure test of the sideband subtraction, the efficiency against the J/ψ production radius, converted photons with the FSR selection, the J/ψ vertex displacement, and their safety check | `lj_reco_cr_v2`, `lj_reco_cr_v3` | about 1 min |
| [`08_lj_reco_data.ipynb`](08_lj_reco_data.ipynb) | step 2 of the lepton-jet reconstruction efficiency, data part: the passing fractions of the control samples in data against the simulation, read only through the safety tables of 07; section 6, version 3: converted and unconverted photons of the FSR selection, and the J/ψ probes against their vertex displacement | `lj_reco_cr_data_v1`, `lj_reco_cr_v2`, `lj_reco_cr_data_v2`, `lj_reco_cr_v3` | about 10 min |
| [`09_dsa_prompt_muons.ipynb`](09_dsa_prompt_muons.ipynb) | the DSA muons of prompt muons, in simulation: the displaced ID, Z → μμ tag and probe and J/ψ pairs, the bias of each trigger, the safety check of both regions (table written to EOS), and what the data measurement needs | `lj_reco_cr_v3` | about 2 min |
| [`10_dsa_prompt_data.ipynb`](10_dsa_prompt_data.ipynb) | the DSA muons of prompt muons in data against the simulation, read only through the safety table of 09: single muons (Z → μμ tag and probe, Mu37_TkMu27) and J/ψ pairs; section 6 writes the scale factor per DSA muon (`sidm/data/corrections/dsa_muon_sf_2018.json`); section 7 compares the run periods of 2018 with the analysis triggers | `dsa_prompt_data_v1` (data, unskimmed 2018C), `dsa_prompt_data_v2` (data, every period, skimmed), `lj_reco_cr_v3` | about 5 min |
| [`11_lj_coverage_map.ipynb`](11_lj_coverage_map.ipynb) | the coverage map of the control samples: where the signal's lepton jets lie against what each measurement reaches, and per point of the limit grid the fraction outside each range | `lj_reco_eff_v1` | about 1 min |
| [`12_lj_corrected_closure.ipynb`](12_lj_corrected_closure.ipynb) | step 3: the control samples in data against the simulation with the scale factors per constituent applied to each passing probe's lepton jet (J/ψ → μμ, J/ψ pairs with two DSA muons, FSR photons), the pixel-seed veto and a second Drell-Yan generator in the FSR closure (section 3.1), and the additional lepton-jet systematic per type | `lj_reco_cr_v4`, `fsr_pixel_seed_v1`, with the data of `lj_reco_cr_data_v1`, `lj_reco_cr_data_v2` and `dsa_prompt_data_v1` | about 5 min |
| [`13_trigger_efficiency.ipynb`](13_trigger_efficiency.ipynb) | the trigger efficiency in simulation ([`trigger_efficiency.md`](trigger_efficiency.md)): the signal without the trigger at each point of the limit grid and against its two leading lepton-jet muons (\|η\|, pT, ΔR) and its generated displacement (L_xy, d0); Z → μμ tag and probe and J/ψ pairs with and without the reference Mu37_TkMu27; the safety check of both samples (table written to EOS); section 8, the EXO-21-006 d0 correction on each signal point; section 9, where the signal is lost (L1 seed or HLT) | `trigger_eff_v1`, `trigger_eff_v2` | about 1 min |
| [`14_trigger_corrections.ipynb`](14_trigger_corrections.ipynb) | the trigger corrections: Z → μμ and J/ψ → μμ in data against the simulation, given Mu37_TkMu27, read through the safety table of 13 (with the purity of the J/ψ peak); the 4Mu factor from the Z map, the 2Mu2E factor from J/ψ pairs with both muons above 26 GeV with the ΔR dependence as an uncertainty, the reference-trigger, L1 and displacement uncertainties, and their size at each signal point (`trigger_sf_proposal.json`, `trigger_sf_signal.csv` on EOS); the checks of the adopted factors: the data/simulation ratio against pT after them, the residual's effect on the 4Mu yield, and the simulated 2Mu2E signal efficiency against ΔR below 0.03 (`trigger_sf_checks.json` on EOS) | `trigger_eff_data_v1` (data, unskimmed 2018C, through the safety table), `trigger_eff_v1`, `trigger_eff_v2` | about 1 min |
| [`15_trigger_egamma.ipynb`](15_trigger_egamma.ipynb) | the EGamma cross-check of the trigger corrections ([`trigger_efficiency.md`](trigger_efficiency.md)): the probes given the EGamma reference in simulation against no reference, the L1 seeds and α in simulation, the safety check (table written to EOS); then the EGamma data of 2018D through it: the full factor (L1 and HLT) against the adopted one for Z → μμ (and its |η| map) and J/ψ → μμ (against ΔR), the share of the probes with no L1 muon seed and α in data against simulation, checks by reference group, probe environment and distance of the EGamma trigger objects, and a summary (`egamma_results.json` on EOS) | `trigger_eff_v3`, `trigger_eff_egamma_data_v1` (data, EGamma 2018D, through the safety table) | about 1 min |

Notebooks 01 and 02 read the merged outputs of the corrections campaign
(`corrections_study.CAMPAIGN_DIR`) through `corrections_study.load`, which copies them once
into `sidm/studies/corrections/outputs/` (gitignored).

The campaigns `corrections_v1` (notebooks 01 and 02) and `lj_reco_eff_v1` (06 and 11) ran before
the MET filters entered the base selection (`main`, 2026-11-23), and their channels did not apply
them. The channels of the limits, of the control samples and of the trigger study applied them
already.

Notebook 03 keeps everything on EOS:
- It reads the signal of `systematics_v5` and the simulated background of `systematics_v3`
  (the Campaign `systematics_v5` in `datacard_tools.py`; the data-driven limits do not use the
  simulated background, which is printed for comparison), and writes its shapes, systematics,
  cards, workspaces, limits, pulls and logs next to the signal, in
  `.../systematics_v5_limits_data/`.
- Both go through xrootd (`systematics_study.eos_url`, `list_coffea` and `upload`), so it
  runs the same at the LPC and on CoffeaCasa, where EOS is not mounted.
- Combine works in a temporary directory that is removed at the end. Combine itself is
  taken from the `PATH` if it is there, otherwise from the CMSSW release in
  `COMBINE_CMSSW_BASE` or the LPC default of `run_combine_limits.py`. Where neither exists,
  the notebook stops after writing the shapes and systematics to EOS.

Notebooks 04 and 05 do the same: they read the cards, shapes, systematics and limits of
notebook 03 from EOS (`systematics_study.limits_outputs` checks that these come from the
current `systematics.yaml`), copy the cards into a temporary directory for Combine
(`download`), and write their figures and fit outputs to `effects/` and `fit_checks/` in
`.../systematics_v5_limits_data/`. Every Combine fit goes through a script in `sidm/scripts`,
which sets up the Combine release itself (`systematics_study.run_script`).

Use the `CMSSW_17_0_0_pre4 (SIDM)` kernel at the LPC. The shared helpers are in
[`systematics_study.py`](systematics_study.py).
