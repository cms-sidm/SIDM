# Trigger efficiency scale factors

This is the correction and uncertainty that AN Sec. 7 announces as "Trigger efficiency": how well the
simulation describes the efficiency of the analysis triggers for the signal. The group adopted the
factors and uncertainties below on 2026-12-08. Since 2026-12-11 they are applied to the simulation
(`trigger_sf`, `trigger_dR`, `trigger_reference` and `trigger_displacement` in the default list of
`corrections.yaml`, from `sidm/data/corrections/trigger_sf_2018.json`) and are in the limits (five
entries `CMS_trigger_*` of `systematics.yaml`, signal campaign `systematics_v5`; see "In the limits"
below).

Two notebooks derive them and a third checks them:
- [`13_trigger_efficiency.ipynb`](13_trigger_efficiency.ipynb): the efficiency in simulation
  (campaigns `trigger_eff_v1` and `trigger_eff_v2`), the safety of the control samples before any
  data, the EXO-21-006 displacement correction on the signal, and where the signal is lost (L1 or
  HLT). It writes its figures and the safety table to `trigger_efficiency_results` on EOS.
- [`14_trigger_corrections.ipynb`](14_trigger_corrections.ipynb): the data/simulation comparison
  (campaign `trigger_eff_data_v1`, read through the safety table), the scale factors and their
  uncertainties, what they do to each signal point, and the checks of the adopted factors. It writes
  to `trigger_corrections_results` on EOS.
- [`15_trigger_egamma.ipynb`](15_trigger_egamma.ipynb): the EGamma cross-check of the adopted factors
  (campaigns `trigger_eff_v3` and `trigger_eff_egamma_data_v1`; "The EGamma cross-check" below): in
  the EGamma data of 2018D, the 4mu factor holds within 2.5% (both L1 muons and the HLT), the share
  of Z probes with no L1 muon seed agrees with the simulation, and the 4mu reference uncertainty is
  conservative; the J/ψ pairs are too few to test the 2mu2e factor. It writes to
  `trigger_egamma_results` on EOS.

## The triggers

- **Paths** (`"pass triggers"` in `sidm/definitions/cuts.py`): the OR of
  - `HLT_DoubleL2Mu23NoVtx_2Cha` and `HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed`,
  - `HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4` and `HLT_DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4`.
- **What they require:** two muons reconstructed in the muon system alone (L2), with no beamspot
  constraint in the fit and segments in two or more stations, pT > 23 GeV and |η| < 2.0 (25 GeV and
  |η| < 2.4 for the `Eta2p4` paths). The `CosmicSeed` paths seed the muon trajectories in a way
  designed for muons that do not point to the beamspot. L1 dimuon triggers seed them; their
  thresholds rose to 15 and 7 GeV by the end of Run 2 (EXO-21-006). In the 2018 menu the seeds are
  L1_DoubleMu_12_5, L1_DoubleMu_15_5_SQ, L1_DoubleMu_15_7 and L1_TripleMu_5_3_3
  (`hists.TRIGGER_L1_DIMU`; "The L1 seeds of the analysis triggers" below).
- **Offline:** the selection asks for two muons, PF or DSA, above 26 GeV, the plateau found by the old
  study in `sidm/studies/Trigger/trigger_pt.ipynb`.

## What the ntuples allow

- **Trigger decisions:** every HLT and L1 decision is stored (651 HLT paths), including possible
  reference triggers (`Mu37_TkMu27`, `IsoMu24`, `Mu50`, the single-muon paths) and the L1 dimuon
  seeds.
- **No leg matching:** the trigger objects carry only the standard NanoAOD muon filter bits, and
  there is no object for the legs of the L2 paths. So the efficiency is measured per event, not
  per leg.
- **Data:** the unskimmed DoubleMuon ntuples exist for 2018C only (636 files, `llpNanoAOD_v2` in
  `data.yaml`). The skimmed data keep only events of the analysis triggers, so they cannot measure
  the triggers' efficiency. Unskimmed EGamma ntuples exist for part of 2018D (34,103 files,
  `llpNanoAOD_v2` in `data_egamma_nanoaod.yaml`; 42 of the 71 blocks of the 2018D AOD), used for the
  cross-check below.
- **Trigger objects:** the `TrigObj` collection is in the ntuples, with the electron and photon
  objects (ids 11 and 22) that tell where an EGamma path fired.
- **Simulation:** the background skims (`skimmed_llpNanoAOD_v2`) do not require the analysis
  triggers. Drell-Yan events that fail them are present, and the skim keeps events without any
  muon. Every simulated sample therefore gives an unbiased efficiency.

## How the efficiency is measured from event-level decisions

The ntuples hold the decision of the event, not of each leg (no trigger objects for the L2 muons).
So a pass or a fail cannot be attributed to the probe muon, and the measurement does not try to:
- **What is measured** is the efficiency of the event, which needs both legs, since the analysis
  triggers need two L2 muons.
  - **Z → μμ:** a tight, isolated tag above 30 GeV and a tracker-muon probe select a clean Z sample.
    Among the events that fire the reference trigger (Mu37_TkMu27, a path of the DoubleMuon
    dataset), the fraction that also fires the analysis triggers, after the sideband subtraction,
    as a function of both muons (the |η| of each, and the probe pT with the tag past the turn-on).
    "Tag" and "probe" only describe how the sample is selected.
  - **J/ψ → μμ:** the pair itself is the probe, two collimated muons as in the dark photon of 2mu2e,
    against its ΔR, pT and |η|.
- **How it is used:** the signal also needs both muons, so the scale factor applies per event, at
  the |η| of the lepton jets of its candidate pair (both for 4mu, the muon-type one for 2mu2e), which
  stands for that of their muons ("In the limits" below). No factor per leg is needed (the Z map
  does factorize into factors per muon within 0.01).
- **What could still bias it:**
  - another muon of the event firing the triggers instead of the probes, more likely for J/ψ from b
    jets. Checked on 2026-12-02 with histograms the repository no longer produces (`PROGRESS.md`,
    log of that day): 88% of the J/ψ pairs and 97% of the Z probes have no other muon, and the
    data/simulation ratio is the same with and without (J/ψ 0.77 and 0.80, Z 0.939 both);
  - the reference's correlation with the analysis triggers (1 to 4% in Drell-Yan below
    |η| = 2.0, up to 12% above), unbiased only if data and simulation share it: an uncertainty
    covers it;
  - the first L1 muon: the reference, Mu37_TkMu27, is seeded by L1_SingleMu22 or L1_SingleMu25, so
    every event of its sample holds an L1 muon above 22 GeV. These seeds do not seed the analysis
    triggers, so the data measure the second L1 muon and the HLT. The signal events with no L1 muon
    seed of either kind, which the sample cannot contain, become an uncertainty. (Until 2026-12-12
    this read that the single-muon seeds are among those of the analysis triggers and that the data
    measure the HLT only, which was wrong; "The L1 seeds of the analysis triggers" below.)

## The reference measurement: EXO-21-006

The CMS search for displaced dimuons (arXiv:2205.08582, JHEP 05 (2023) 228; 2016 and 2018 data)
triggered in 2018 on two muons reconstructed in the muon system alone, without the beamspot
constraint, with pT > 23 GeV and |η| < 2.0, complemented by a version whose seeding is designed for
muons not pointing to the beamspot. The paper does not name the paths; the description matches
`DoubleL2Mu23NoVtx_2Cha` and its `CosmicSeed` version, two of our four. Our OR adds the 25 GeV
`Eta2p4` versions, up to |η| = 2.4, which the paper does not describe.

- **Small displacements:** the STA muon identification and trigger efficiencies were measured
  against muon pT and η with tag and probe on J/ψ and Z decays. The data/simulation corrections range
  from 0.78 to 1.13 in its category of two standalone muons and from 0.74 to 1.08 in that of two
  tracker muons, depending on the signal sample; the latter "arise mostly from imperfect modeling of
  the HLT efficiencies at small displacements".
- **Displacement:** the L1 pT assignment assumes muons from the beamspot, so muons with a large d0
  lose efficiency. This was studied with cosmic muons recorded without beam, and the signal
  simulation reproduces it in the barrel. The correction is 0.99 (0.96) per muon at d0 = 10 (100) cm,
  with an uncertainty of about 10% (35%), correlated between categories.
- **What we can reuse:**
  - **Displacement part:** our ntuples hold no cosmic data, so it cannot be redone here. Its numbers
    can be applied per muon, against the generated d0 of the signal muons.
  - **Small-displacement part:** the paper quotes only the range of the corrections, not their
    tables, and they belong to its own muon selection. So it is measured here (step 2).
  - The commented plan in the AN draft meant to use the paper's scale factors directly and to
    check the signal's efficiency against muon pT, d0 and, in 2mu2e, the muon separation. Steps 1
    and 2 cover those checks.

## What the simulation says (notebook 13; campaign `trigger_eff_v1`, 2026-12-01)

Simulation only: the 96 signal points of the limit grid and every background.

**The signal.** The fraction of the signal of the offline selection (the channels of the limits less
the trigger) that fires the analysis triggers:

| | median | range over the points |
|---|---|---|
| 2Mu2E | 0.645 | 0.507 to 0.779 |
| 4Mu | 0.964 | 0.931 to 0.986 |

- **2Mu2E falls with the bound-state mass:** 0.67 to 0.78 at 200 GeV, 0.66 to 0.68 at 500 GeV, 0.57
  to 0.63 at 800 GeV and 0.51 to 0.61 at 1000 GeV. It hardly depends on L_xy (at most 0.06 from 3
  to 300 cm at fixed masses).
- **Against the |η| of the leading lepton-jet muon** (range over the three dark-photon masses; share
  of the events in brackets):

  | |η| of the leading muon | 2Mu2E | 4Mu |
  |---|---|---|
  | below 0.9 (barrel) | 0.75 to 0.79 (59%) | 0.97 to 0.98 (56%) |
  | 0.9 to 1.2 (overlap) | 0.20 to 0.28 (13%) | 0.94 to 0.96 (13%) |
  | 1.2 to 2.0 | 0.58 to 0.62 (24%) | 0.95 to 0.98 (26%) |
  | above 2.0 | 0.21 to 0.35 (4%) | 0.89 to 0.91 (5%) |

- **2Mu2E against its two muons:** the efficiency falls with the pT of the second muon (0.68 to 0.75
  at 30 to 40 GeV, 0.58 from 100 to 200 GeV), which makes the mass dependence. Summed over the
  points of a dark-photon mass it changes by up to 0.09 with ΔR below 0.2 (0.60 to 0.68); single
  points change more (notebook 14, section 9). The overlap and the region above |η| = 2.0 lose collimated pairs: the
  overlap keeps 0.15 to 0.25 of the pairs below ΔR = 0.05 and 0.34 to 0.45 from 0.05 to 0.2, while
  the summed barrel (0.73 to 0.79) and endcap up to 2.0 (0.58 to 0.62) change less with ΔR.
- **4Mu:** the triggers can use one muon of each lepton jet, which are back to back. The second muon
  is not yet on the plateau at the offline threshold: 0.80 to 0.83 from 26 to 30 GeV, 0.94 or more
  above 40 GeV.
- **Displacement:** no dependence where the signal lies: 2Mu2E 0.62 to 0.70 and 4Mu 0.93 to 0.98 up
  to L_xy = 250 cm; beyond, which holds at most 0.3% (2Mu2E) and 1% (4Mu) of the signal, it drops.
  The muons of a boosted dark photon point nearly back to the beam line, so their |d0| stays small:
  the largest |d0| is below 10 cm for 98% or more of the signal (nearly all of it for the lighter dark
  photons), and the efficiency falls only beyond 20 cm (at most 0.4% of the signal).

**Where the signal is lost** (section 9, campaign `trigger_eff_v4`, with the L1 seeds of the 2018
menu; every point at 1 fb, range over the three dark-photon masses):

| | no L1 muon seed | single-muon seed only | seed of the analysis triggers, HLT fails | of which kept without the L2-L1 matching | passes |
|---|---|---|---|---|---|
| 2mu2e | 3.7 to 3.9% | 20 to 22% | 9.9 to 12.6% | at most 0.1% | 63 to 64% |
| 4mu | 0.1% | 0.3 to 0.4% | 2.2 to 4.0% | below 0.05% | 95 to 97% |

- 2mu2e is lost mostly at L1: a seed of the analysis triggers fires for 74 to 76% of it, and the HLT
  keeps 0.83 to 0.87 of those, so L1 holds 66 to 72% of the loss. Most of the L1 loss has a
  single-muon seed alone, which does not seed the analysis triggers; that share changes little with
  the ΔR of the two leading muons (0.22 below 0.03, 0.15 from 0.10 to 0.15). 4mu, with one muon of
  each pair, has a seed for 99.5% and keeps 0.96 to 0.98 at the HLT.
- The paths without the L2-L1 matching add at most 0.1% given a seed of the analysis triggers. The
  3.9 to 4.4% they seemed to recover with `trigger_eff_v2` (and "an eighth of the HLT loss") came
  from their extra seed, L1_SingleMu22, not from the matching.
- Until 2026-12-12 this read that 2mu2e is lost at the HLT, with an L1 seed for 96%: the earlier
  seed list counted the single-muon seeds ("The L1 seeds of the analysis triggers" below).
- The data measure the second L1 muon and the HLT (see above), so the events with no L1 muon seed of
  either kind, a simulation number, become an uncertainty.

**Z → μμ in Drell-Yan** (per event, both legs):
- On a plateau above about 40 GeV: 0.86 to 0.88 with no reference, after 0.72 from 26 to 30 GeV and
  0.83 from 30 to 40 GeV.
- Probes above 30 GeV: 0.855 with no reference, 0.855 given IsoMu24, 0.881 given Mu37_TkMu27 (as
  from `lj_reco_cr_v3`).
- Against the probe's |η|: 0.83 to 0.86 below 2.0, 0.62 above. Separated muons keep 0.84 in the
  overlap: its loss in 2Mu2E belongs to collimated pairs.
- **The effect of the reference** (given Mu37_TkMu27 over no reference, against the |η| of both
  muons): 1.01 to 1.04 with both below 2.0, up to 1.12 with one above 2.0 and the other in the
  barrel. IsoMu24 has no effect, but in DoubleMuon data an event fires it only together with one of
  the dataset's own paths.

**J/ψ → μμ in QCD** (per pair):
- 5,500 effective simulated pairs (7.2 million at the luminosity of 2018, from the muon-enriched QCD
  samples): the simulation limits the precision.
- With both muons above 26 GeV the pairs span ΔR from 0.02 to 0.12, that is pT from 50 to 300 GeV.
  The efficiency falls toward small ΔR, or high pT: in the barrel from 0.94 to 0.52, in the overlap
  from 0.91 to 0.11 (no reference); 0.73 to 0.78 from |η| 1.2 to 2.0 where measured. Given
  Mu37_TkMu27 the pattern is the same, and the reference fires for 84 to 88% of the pairs from
  ΔR = 0.03 to 0.08.
- Below ΔR = 0.03, and above |η| = 1.2 below 0.05, most bins hold too few simulated pairs.

**Safety.** Both control samples are safe in every bin of the new histograms, under every criterion
and in the stress tests. Worst points: in the Z sample 3.3 signal events among 64 million (binned
Z = 0.13); in the J/ψ sample 6.9 among 10 million (binned Z = 0.56), of which 3.8 above a pair pT of
300 GeV against 10,800 pairs (S/(S+B) = 3.5 × 10⁻⁴). The table is on EOS (`trigger_efficiency_results`),
where the data step reads it back.

**What it means:**
- The scale factor matters most for 2Mu2E, which loses about a third of its signal, much of it in
  the overlap and above |η| = 2.0, where collimated pairs fail. Separated muons (Z) do not show this
  loss, so the 2Mu2E factor has to come from collimated pairs (J/ψ), in the same |η| regions.
- 4Mu loses 4%; the Z tag and probe, in the |η| of both muons and the probe pT, describes its
  separated muons.
- The displacement part (EXO-21-006) concerns at most 2% of the signal.

## What the data say (notebook 14, sections 2 and 4; campaign `trigger_eff_data_v1`, 2026-12-02)

The unskimmed DoubleMuon ntuples of 2018C, read through the safety table, against `trigger_eff_v1`;
the efficiency given Mu37_TkMu27 (the reference is not settled: proceed and discuss).

**Z → μμ, separated muons:**
- Above 30 GeV the analysis triggers fire for 0.827 of the 5.43 million probes in data and 0.881 in
  the simulation: data/simulation 0.939 (statistical uncertainty 0.0002), nearly flat in pT (0.94 to
  0.95 above 26 GeV).
- Against the |η| of both muons (probes above 30 GeV), with a factor per muon from the diagonal that
  reproduces the other cells within 0.01:

  | tag \|η\| \\ probe \|η\| | below 0.9 | 0.9 to 1.2 | 1.2 to 2.0 | above 2.0 | per muon |
  |---|---|---|---|---|---|
  | below 0.9 | 0.971 | 0.939 | 0.951 | 0.903 | 0.986 |
  | 0.9 to 1.2 | 0.943 | 0.911 | 0.924 | 0.868 | 0.954 |
  | 1.2 to 2.0 | 0.952 | 0.922 | 0.935 | 0.874 | 0.967 |
  | above 2.0 | 0.908 | 0.873 | 0.881 | 0.835 | 0.914 |

  The statistical uncertainties are 0.0003 to 0.004. This is the scale factor of the separated
  muons of 4mu.

**J/ψ → μμ, collimated muons:**
- 39,400 pairs in data after the subtraction; the analysis triggers fire for 0.578 of them against
  0.772 in the simulation, a ratio of 0.75.
- The ratio depends on the pairs: against their pT, where Mu37_TkMu27 can fire on the pair alone
  (above 64 GeV), 0.70 at 60 to 80 GeV, 0.80 and 0.83 up to 150 GeV, 1.13 above; against ΔR 0.99 at
  0.03 to 0.05, 0.79 and 0.71 from 0.05 to 0.12 (in a J/ψ, ΔR ≈ 2m/pT); against |η| 0.82 in the
  barrel, 0.63 in the overlap, 0.71 from 1.2 to 2.0, 0.44 above.
- With both muons above 26 GeV the efficiency in data changes less with ΔR (barrel 0.64 to 0.75,
  overlap 0.34 to 0.43, 1.2 to 2.0 0.50 to 0.54, above 2.0 0.24), while the simulation's rises toward
  large ΔR. The ratio is 1.04 ± 0.05 at ΔR = 0.03 to 0.05 in the barrel and 0.77 at 0.08 to 0.12,
  0.56 to 0.89 in the overlap; the simulation sets most of the uncertainty (0.01 to 0.16 per bin).
- Not an artefact of the subtraction: the background under the peak is the same fraction in data and
  simulation for passing and failing pairs. At ΔR = 0.08 to 0.12, with both muons above 26 GeV, 39%
  of the data pairs fail the analysis triggers against 14% in the simulation.

**What it means:**
- 4mu: a precise per-event factor from the Z, about 0.94, in the |η| of both muons.
- 2mu2e: the J/ψ pairs say the simulation overestimates the efficiency of collimated pairs by up to
  25 to 30% from 60 to 150 GeV, and little above 150 GeV. In a J/ψ the pT and the ΔR of the pair are
  tied, which they are not in the signal. The factor therefore uses the pairs with both muons above
  26 GeV, the offline threshold of the signal's muons, and follows only |η|, with the dependence on
  ΔR as an uncertainty (the group, after the deck of 2026-12-04; next section).

## The corrections and uncertainties (notebook 14, sections 3, 5 and 6; adopted 2026-12-08)

The group's answer to the deck of 2026-12-04: the ΔR dependence of the J/ψ ratio concerns only
2mu2e and goes into a systematic uncertainty; propose the corrections and uncertainties explicitly.
Notebook 14 does so from the histograms of `trigger_eff_v1`, `trigger_eff_data_v1` (through the
safety table) and `trigger_eff_v2` (the L1 seeds of the signal). It writes `trigger_sf_proposal.json`
(factors and uncertainties per |η| bin), `trigger_sf_signal.csv` (per signal point) and the figures
`trigger_sf_2mu2e` and `trigger_sf_signal` to `trigger_corrections_results` on EOS. Efficiencies per
event, given Mu37_TkMu27, after the sideband subtraction, 2018C.

- **4mu:** the Z data/simulation map against the |η| of both muons (probes above 30 GeV), averaged
  with its transpose, at the |η| of the two lepton jets: 0.971 with both in the barrel to 0.835 with
  both above 2.0. The product of the per-muon factors 0.986, 0.954, 0.967 and 0.914 reproduces every
  cell within 0.007. Statistical uncertainty 0.0003 to 0.004. A Z event with two tags fills the
  map twice, once per (tag, probe) order, with one trigger decision, and this uncertainty takes the
  two entries as independent, so it is too small by about √2: on the 4mu yield about 0.10% instead
  of 0.07% (`systematics_study.Z_PAIR_VARIANCE_FACTOR`; the cards keep the adopted value).
  Reference uncertainty max(|1 − α|, σ_α), α the efficiency given Mu37_TkMu27 over that without it
  in Drell-Yan: 0.9 to 3.3% with both muons below |η| = 2.0, up to 12% with one above 2.0 and the
  other in the barrel.
- **2mu2e:** J/ψ pairs with both muons above 26 GeV, against the pair's |η| and ΔR. In each |η| bin
  the ΔR bins from 0.03 to 0.12 whose ratio is known to better than 0.2 enter: the factor is the
  middle of their range, the ΔR uncertainty half the range, and the statistical uncertainty half the
  quadrature sum of the uncertainties of the two bins at the ends of the range. The factor does not
  follow ΔR.

  | \|η\| of the pair | below 0.9 | 0.9 to 1.2 | 1.2 to 2.0 | 2.0 to 2.4 |
  |---|---|---|---|---|
  | factor | 0.902 | 0.728 | 0.771 | 0.393 |
  | ΔR uncertainty | 0.133 (15%) | 0.166 (23%) | 0.074 (10%) | 0.055 (14%) |
  | statistical | 0.025 (3%) | 0.080 (11%) | 0.054 (7%) | 0.060 (15%) |
  | reference (α in simulation) | 2.0% (0.980) | 17% (0.830 ± 0.063) | 4.9% (0.978) | 24% (1.045 ± 0.238) |
  | ratio of all pairs, ΔR 0.03 to 0.12 | 0.849 | 0.638 | 0.724 | 0.433 |
  | triggered 2mu2e signal (median) | 72% | 3% | 22% | 1% |

  Below ΔR = 0.03 the simulated pairs are too few (the barrel bin from 0.02 to 0.03, 1.08 ± 0.16,
  agrees with the top of its band), but 85% (median) of the triggered 2mu2e signal at m_Zd = 0.25 GeV
  is reconstructed there, 78% at 1.2 GeV and 23% at 5 GeV. The factor is applied there under the
  assumption that the ratio stays within the measured range.
- **L1 stage:** given Mu37_TkMu27 a single-muon seed (L1_SingleMu22 or L1_SingleMu25) always
  fires. These do not seed the analysis triggers, so the factors measure the second L1 muon and the
  HLT. Uncertainty f/(1 − f), f the share of the selected signal with no L1 muon seed of either kind,
  which the reference sample cannot contain (notebook 13, section 9). f was counted with an earlier
  seed list; with the seeds of the menu it is 0.10 to 0.47 points larger for 2mu2e ("The L1 seeds of
  the analysis triggers" below).
- **Displacement:** the EXO-21-006 correction and uncertainty, notebook 13's upper estimate (both
  trigger muons at the event's largest generated |d0|).
- **On the signal** (smallest to largest over the 48 points of each final state; the sources add in
  quadrature):

  | | 2mu2e | 4mu |
  |---|---|---|
  | correction of the yield (factor and EXO-21-006) | 0.833 to 0.867 | 0.930 to 0.949 |
  | ΔR dependence | 13.5 to 14.5% | none |
  | statistical | 2.5 to 2.7% | below 0.1% |
  | reference trigger | 2.8 to 4.5% | 2.8 to 3.3% |
  | L1 stage | 1.5 to 5.5% | below 0.2% |
  | displacement (upper estimate) | at most 0.4, 2.6 and 12% at m_Zd = 0.25, 1.2 and 5 GeV | at most 0.7, 6.2 and 21% |
  | total without the displacement | 14.6 to 15.6% | 2.8 to 3.3% |

- **Run periods:** the factors measured in 2018C serve all of 2018 (decided 2026-12-08, question 2).
- **Adopted (2026-12-08):** the factors and uncertainties above, with the linear EXO-21-006 rule
  (answers to questions 6 to 8 below).

## Checks of the adopted factors (notebook 14, sections 7 to 9, 2026-12-08)

Two questions on the adopted factors: after them, is the data/simulation ratio flat in pT, and what
does the simulated signal efficiency do below ΔR = 0.03? Notebook 14 answers them from the same
histograms and `trigger_sr_dR_fine` and `trigger_sr_gen_dR` of `trigger_eff_v2`. It writes
`trigger_sf_checks.json` and five figures (`trigger_sf_check_*`, `trigger_signal_dR_*`) to
`trigger_corrections_results`. The simulation is corrected by weighting each passing probe with its
factor.

- **Z → μμ after the 4mu map:**
  - Over all |η| the ratio is within 1.1% of 1 from 26 GeV to above 200 GeV.
  - Per probe |η| from 30 to 200 GeV it is within 0.4% in the barrel (0.993 ± 0.012 above 200 GeV)
    and 1.3% in the overlap. In the endcaps it rises at high pT, to 1.025 ± 0.007 (1.2 to 2.0) and
    1.050 ± 0.024 (2.0 to 2.4) at 120 to 200 GeV.
  - Applied to the two leading lepton-jet muons of the triggered 4mu signal, with the leading one at
    the largest residual of its |η| bin above 30 GeV (an upper estimate), the residual would raise
    the yield by 1.1 to 2.5% (median 1.7%). That is below the 4mu trigger uncertainty (2.8 to 3.3%),
    and in the conservative direction.
- **J/ψ → μμ after the 2mu2e factor:**
  - The ratio rises with the pair pT, in the barrel from 0.856 ± 0.017 (60 to 80 GeV) to
    1.262 ± 0.068 (150 to 300 GeV). The data efficiency is flat (0.72 to 0.75), while the simulated
    one falls from 0.94 to 0.63.
  - The pair pT sets the ΔR: the mean ΔR falls from 0.10 to 0.04 across these bins, in every |η|
    bin.
  - At fixed ΔR the barrel ratio does not depend on the softer muon's pT within the uncertainties:
    0.848 and 0.858 from 0.08 to 0.12; 0.955, 0.995 and 0.955 from 0.05 to 0.08; 0.976 ± 0.092 and
    1.157 ± 0.057 from 0.03 to 0.05. So the rise is the ΔR dependence that the uncertainty covers.
  - Of the 14 points (pT bins known to better than 0.5 in the four |η| bins), 9 lie inside their
    band and 3 within 1σ of it. The other two:
    - the barrel's 150 to 300 GeV pairs, 1.7σ above the band (the conservative direction);
    - the 60 to 80 GeV pairs above |η| = 2.0, 2.5σ below it, in a bin with 1% of the triggered
      2mu2e signal.

    Given all the uncertainties of their |η| bins, these two are 1.6σ and 1.2σ from 1.
- **The signal below ΔR = 0.03** (`trigger_sr_dR_fine`, each mass point summed over cτ):
  - The efficiency changes smoothly through 0.03. Below it, it is equal to or higher than from 0.03
    to 0.1 at every point except m_Zd = 5 GeV, m_Φ = 200 GeV: 0.49 against 0.73, with 2% of its
    triggered events below 0.03.
  - Below 0.03 lie 84 to 94% of the triggered events at m_Zd = 0.25 GeV, 65 to 93% at 1.2 GeV and
    2 to 49% at 5 GeV. At 0.25 GeV the generated ΔR is below 0.005 in 99% of the events.
  - Per |η| of the leading muon, the efficiency stays between:
    - 0.68 and 0.82 down to ΔR = 0 in the barrel (71 to 74% of the triggered events);
    - 0.48 and 0.64 from 1.2 to 2.0 (21 to 24%).

    The overlap and above 2.0 (5 to 8%) are low at all ΔR, 0.08 to 0.43 below 0.03.
- **Conclusion:** no change to the adopted factors and uncertainties.

## In the limits (2026-12-11, campaign `systematics_v5`, notebooks 03 to 05)

**How they are applied.** Notebook 14 writes the adopted factors as a correctionlib file,
`sidm/data/corrections/trigger_sf_2018.json` (`systematics_study.write_trigger_correction`), with
four corrections, one per factor of the event weight:
- `trigger_sf`: the factor; up and down its statistical uncertainty, every bin shifted together;
- `trigger_dR`: one, with up and down (factor ± ΔR uncertainty) / factor, for 2mu2e only;
- `trigger_reference`: one, with up and down 1 ± the reference uncertainty;
- `trigger_displacement`: the EXO-21-006 rule at the event's largest generated |d0|, c², with up
  and down c² (1 ± 2u).

They are corrections of kind `trigger` in `sidm/configs/corrections.yaml`, in the default list, tied
to the event cut `pass triggers`. `SidmProcessor` evaluates them at the lepton jets of the candidate
pair (`hists.trigger_sf_inputs`): the Z map at the |η| of the two lepton jets of a 4mu pair, the
J/ψ factor at the |η| of the muon-type lepton jet of a 2mu2e pair, and for an event without a pair
one (`trigger_sf`, `trigger_dR` and `trigger_reference`). `trigger_displacement` depends only on the
largest generated |d0| of the dark-photon muons, so a signal event gets it with or without a pair (an
event without generated dark photons, as in the background, gets one); the channels of the limits
require the pair. The uncertainties are five entries of `systematics.yaml`: `CMS_trigger_stat`,
`CMS_trigger_dR`, `CMS_trigger_ref` and `CMS_trigger_d0` read the weight variations, and
`CMS_trigger_l1` reads f/(1 − f) per point from `trigger_sf_signal.csv` (kind `per_point`). Like
every entry, each has one name in the 2mu2e and the 4mu cards. For `CMS_trigger_stat` and
`CMS_trigger_ref` that is a simplification: 2mu2e takes them from the J/ψ pairs and 4mu from the Z
probes, independent measurements. No card combines the two final states, so no fit is affected; a
combined fit would need a name per final state for these two.

**Differences from notebook 14's estimate**, which used the two leading lepton-jet muons:
- Here the |η| is that of the lepton jets, and the displacement rule takes each event's exact d0
  rather than the upper edge of its bin.
- The statistical uncertainty shifts every bin together, where notebook 14 added the bins in
  quadrature; this is the conservative choice.
- The per-muon match for the displacement estimate, which the plan mentioned, is not done: the
  displacement keeps the adopted upper estimate.
- The L1 term is measured on the 96 points of the limit grid only. The other 84 samples (shorter
  lifetimes, and m_B = 100 and 150 GeV) take the largest value of their final state and m_Zd at the
  nearest m_B: it varies by at most 1.5 percentage points with the lifetime, and grows with m_B.

**On the signal in region A** (the 48 points of the limit grid per final state; the yield of
`systematics_v5` over that of `systematics_v4`, the same signal without the trigger factors):

| | 2Mu2E | 4Mu |
|---|---|---|
| correction of the yield | 0.842 to 0.875 | 0.935 to 0.954 |
| against notebook 14's correction | +0.3 to +2.2% (median +0.8%) | +0.05 to +0.9% (median +0.3%) |
| statistical | 3.8% (at most 4.5%) | 0.07% (0.09%) |
| ΔR dependence | 14.1% (14.7%) | none |
| reference trigger | 2.9% (4.2%) | 3.0% (3.3%) |
| displacement | 0.3% (9.6%) | 0.5% (16.3%) |
| L1 stage | 3.6% (5.5%) | 0.07% (0.19%) |

The uncertainties are medians, with the largest value in brackets. Notebook 14 gives 2.5% for the
statistical term of 2Mu2E (quadrature) and at most 11.9% and 20.9% for the displacement (upper bin
edges); the other terms agree within 0.3 percentage points.

**On the expected limits** (notebook 03, with every correction and systematic; `systematics_v5` over
`systematics_v4`): the 2Mu2E limits rise by a median 22% (21 to 28%) with the integrated estimate
and 20% (18 to 27%) with the binned one, the 4Mu limits by 6% (4 to 14%) with both. The largest
rises are at m_B = 200 GeV, m_Zd = 5 GeV and the longest lifetimes, where the displacement term is
largest. In 2Mu2E about 15% comes from the factor and about 6% from its uncertainties, most of it
the ΔR term, which alone raises the limits by a median 4.9% (notebook 04); in 4Mu nearly all of it
is the factor, apart from the long-lived points at m_Zd = 5 GeV, where the displacement term adds up
to 6%. With the binned estimate four 2Mu2E points are no longer expected to be excluded (10 of 48
instead of 14: 500 GeV, 1.2 GeV, 30 cm, and the three at 800 GeV and 300 cm); no other exclusion
changes. Details in the [README](README.md#limits-with-and-without-the-corrections-and-systematics).

## The L1 seeds of the analysis triggers (corrected 2026-12-12)

Until 2026-12-12 this study took the L1 seeds of the analysis triggers from simulation and counted
the single-muon seeds L1_SingleMu22 and L1_SingleMu25, those of Mu37_TkMu27, among them. The 2018
HLT menu says otherwise (CMSSW_10_2_16_UL: `HLT_2018v32_cff.py`, the menu of the 2018 simulation,
/frozen/2018/2e34/v3.2/HLT/V1, and `HLT_GRun_cff.py`, /dev/CMSSW_10_1_0/GRun/V83):
- the four analysis paths are seeded by L1_DoubleMu_12_5 OR L1_DoubleMu_15_5_SQ OR L1_DoubleMu_15_7
  OR L1_TripleMu_5_3_3;
- Mu37_TkMu27 is seeded by L1_SingleMu22 OR L1_SingleMu25;
- they share no seed (only the `_NoL2Matched` variants of the analysis paths add L1_SingleMu22).

In simulation (a few files of two 2mu2e points, one 4mu point and Drell-Yan), no event fires an
analysis path without one of the four seeds, and a single-muon seed without the four never comes
with an analysis path. Of the three other seeds of the earlier list, L1_DoubleMu_15_7_SQ and
L1_DoubleMu18er2p1 never fire without the four; L1_DoubleMu_15_7_Mass_Min1 does (6.0% of the 2mu2e
point at 500 GeV, 0.25 GeV and 0.4 mm; 2.4% of the Drell-Yan events with two muons above 30 GeV),
without ever firing a path. `hists.TRIGGER_L1_DIMU` now holds the four, and the signal campaign
`trigger_eff_v4` reruns the trigger stages with them.

What changes:
- **The factors** measure the second L1 muon and the HLT, given a first L1 muon above 22 GeV, not
  the HLT only. Their values do not change.
- **`CMS_trigger_l1`** stands for the events with no L1 muon seed of either kind (the first L1
  muon), which the reference sample cannot contain and the factors do not measure. Its form
  f/(1 − f) stays, but f as adopted counted L1_DoubleMu_15_7_Mass_Min1 as a seed (f too small) and
  lacked L1_TripleMu_5_3_3 (f slightly too large). With the four seeds (`trigger_eff_v4`, notebook
  13, section 9; `signal_l1_menu_seeds.csv` in `trigger_efficiency_results` on EOS), f/(1 − f) of
  2mu2e is 1.73 to 5.84% at the 48 points (median 3.87%), against 1.51 to 5.54% (median 3.61%)
  adopted: 0.10 to 0.47 points more (median 0.28). For 4mu it stays below 0.23% (adopted: below
  0.19%). Whether the cards take the new values is for the group; until then they keep the adopted
  ones (`trigger_sf_signal.csv` of notebook 14, which is not rerun).
- **Where the signal is lost:** 2mu2e mostly at L1 (66 to 72% of the loss), not at the HLT ("What
  the simulation says" above).
- **The EGamma cross-check:** the share of the Z probes with no L1 muon seed hardly depends on the
  list; the comparison of the seeds of the analysis triggers alone is withdrawn ("The EGamma
  cross-check" below).

## The EGamma cross-check (approved 2026-12-11; notebook 15, done 2026-12-12)

**Why.** Two uncertainties of the adopted factors stand for what the muon reference cannot measure.
Mu37_TkMu27 is seeded by L1_SingleMu22 and L1_SingleMu25, so its events always hold an L1 muon
above 22 GeV, and the signal events with no L1 muon seed are out of its reach (`CMS_trigger_l1`, as
large as their share in the signal simulation). It also fires on the same muons, and its effect α is
known only from simulation (`CMS_trigger_ref`). A reference of electron and photon paths involves no
muon, at L1 or at the HLT, so given it the data measure both L1 muons and the HLT, without that
correlation. The group asked for this check when it accepted the L1 uncertainty (question 7) and
approved the use of the EGamma data on 2026-12-11.

**The reference** (`hists.TRIGGER_EGAMMA_REFERENCE`), an OR of three groups, each also a reference
of its own (`egamma_ref`: the first group that fired, in this order):
- single electron: Ele32_WPTight_Gsf, Ele35_WPTight_Gsf, Ele115_CaloIdVT_GsfTrkIdT;
- double electron: DoubleEle25_CaloIdL_MW, Ele23_Ele12_CaloIdL_TrackIdL_IsoVL;
- photon: Photon200, DoublePhoton70.

The paths are in the EGamma dataset, unprescaled in 2018 and free of any muon in an HLT leg or an
L1 seed; paths such as Mu37_Ele27, Mu8_DiEle12 or DoubleMu20_7_Mass0to30_Photon23 stay out. The OR
gives the statistics: in the simulation of 2018 (notebook 15, section 1), about 8,200 Z candidates
in the mass peak fire it, 5,600 probes above 30 GeV after the sideband subtraction, about two thirds
of them Drell-Yan and most of the rest diboson. It fires rarely in Drell-Yan events: on five
Drell-Yan files, for 0.06% of the Z candidates, against 88.7% for Mu37_TkMu27.

**What it tests:**
- the full factor, L1 and HLT: the data/simulation ratio given the EGamma reference against the
  adopted factor (the Z map for separated muons, the J/ψ factor for collimated pairs). The adopted
  factor applied to the simulation should describe the data within the reference and L1
  uncertainties;
- the L1 uncertainty: the share of the probes with no L1 muon seed of either kind, in data and
  simulation (`l1_seeds`);
- α in data: among the events of the EGamma reference, the efficiency given Mu37_TkMu27 over that
  without it. If it equals α in simulation, the correlation cancels in the adopted ratio;
- the ΔR dependence of the J/ψ ratio, as far as the pairs allow.

It cannot test the displacement term (EXO-21-006), since the probes are prompt.

**What could bias it:** an EGamma trigger fired by a probe muon or its radiation, which would tie
the reference to the probe. The histograms record where the electron and photon trigger objects lie
(`egamma_dR`: none found, within 0.1 of a probe muon, 0.1 to 0.4, beyond), and the efficiency is
compared across these classes, across the three groups of the reference, and between probes alone
and probes with an egamma-type lepton jet. In simulation the efficiency given the EGamma reference is
compared with the efficiency with no reference, which only the simulation knows.

**What the data are compared with.** The Z data are compared with the simulation given the EGamma
reference, so that a bias of the reference cancels in the ratio, and also with the simulation without
a reference, corrected by the adopted factor: that is what the adopted factor claims for the data,
and the two comparisons agree if the reference is unbiased. The J/ψ pairs that fire the reference in
simulation are QCD multijet events of large weight, about 70 effective events, too few to compare
with; the J/ψ data are compared with the simulation without a reference, which is what the adopted
2mu2e factor and its α refer to, on the assumption that the Z probes test.

**The signal region stays blind** in the EGamma data, through two independent protections in the
channels `trigger_cr_Z_to_mumu_egamma` and `trigger_cr_JPsi_to_mumu_egamma`:
- the event cut `no signal-region LJ pair` (`cuts.py`) drops every event whose candidate lepton-jet
  pair is 4mu or 2mu2e with m_LJLJ ≥ 150 GeV, which every ABCD region, A to D, requires;
- a probe is kept only if it is alone (no lepton jet farther than ΔR = 0.4 from it), or if its event
  cannot be in the signal region (`objects.egamma_environment`): for Z → μμ, no lepton jet of two or
  more muons; for J/ψ → μμ, no other muon-type lepton jet and every pair of lepton jets below
  150 GeV. The second case is needed because the electron that fires the reference is usually an
  egamma-type lepton jet.

The data step also reads only the probes of events that fired the reference, and only the regions
that the safety check marks safe (notebook 15, section 2). It marks every bin of the Z probes safe
(the worst signal point expects 0.03 events) and the J/ψ pairs from 20 to 150 GeV. The J/ψ pairs
above 150 GeV are not read: 2Mu2E_800GeV_5p0GeV_5p0mm would put 2.1 events there, 0.18% of the
pairs, but with a binned Asimov significance of 1.04, above the limit of 1 for a safe region. The
simulation compared with the data leaves out the same bin.

**Histograms** (collection `trigger_efficiency_egamma`): `trigger_z_probes_egamma` and
`trigger_jpsi_probes_egamma`, the probes of notebook 13 in coarser bins of pT, |η| and ΔR, with the
analysis triggers, Mu37_TkMu27, `egamma_ref`, `l1_seeds` (none, a seed of the analysis triggers
only, a single-muon seed only, both, or a menu without one of the seeds; in these campaigns with the
earlier seed list), `egamma_dR`, the probe's environment and, for Z, the run period
(2018A to D) as axes. The run period was meant to compare 2018C, where the adopted factors were
measured, with the other periods; the ntuples turned out to hold 2018D only (below).

**Campaigns:** `trigger_eff_v3` (simulation: the 96 signal points of the limit grid and every
background) and `trigger_eff_egamma_data_v1` (the EGamma data, after the safety check). Notebook 15
reads both. The trigger-object branch `TrigObj_pt` of some signal ntuples (v10) cannot be
decompressed (lzma data error; the other branches read), and no campaign before this one read it.
`retry` dropped those 29 files (`condor/campaigns/trigger_eff_v3/bad_files.txt`), 10 of the 50
files of 4Mu_800GeV_0p25GeV_0p025mm among them; the merge normalizes each sample by the files it
processed, so the signal yields are not biased.

**The data.** The EGamma ntuples hold part of 2018D only: every Z probe of the data lies in 2018D,
and the 42 blocks of the ntuple list are 42 of the 71 blocks of
`/EGamma/Run2018D-12Nov2019_UL2018-v8/AOD` (DAS, 2026-12-12; 57% of its files, 56% of its events).
If the ntuples hold every event of these blocks, that is about 18 fb⁻¹, 30% of the luminosity of
2018. They may hold less: in 18 of the blocks the numbering of the ntuple files has gaps (243 missing
job numbers), and the file list cannot tell how many events were processed, so the data hold at most
about 30% of 2018. The campaign (1,137 jobs, 2026-12-12) processed all 34,103 files. Through the
safety table and after the sideband subtraction, they hold 1,307 Z probes above 30 GeV and 98 J/ψ
pairs (both muons above 26 GeV, ΔR from 0.03 to 0.12). The mass distributions of data and
simulation have the same shape; the rates are not compared, since the luminosity of the ntuples is
not known.

**Results** (notebook 15, sections 5 to 9). A Z event with two tags gives two probes with one
trigger decision (98% of the Z probes above 30 GeV in Drell-Yan simulation), so the uncertainties of
the Z probes, in data and simulation, count it once: their variances are doubled
(`systematics_study.Z_PAIR_VARIANCE_FACTOR`), which is right for totals, for the |η| map averaged with
its transpose and for subsets of whole events, and conservative for single bins of the probe's pT or
|η|. (Until 2026-12-13 they counted it twice, and the Z uncertainties quoted here were about 1.4
times smaller.) A J/ψ pair is one probe.
- **The full factor for separated muons:** above 30 GeV the efficiency given the EGamma reference
  is 0.817 ± 0.018 in data and 0.872 ± 0.012 in simulation, a full factor (L1 and HLT) of
  0.937 ± 0.024. The simulation with the adopted 4mu factor gives 0.820 ± 0.011, and the data
  differ from it by −0.4 ± 2.5% (+1.6 ± 2.2% against the corrected simulation without a
  reference). Over the |η| map, the full factor over the adopted one gives χ² = 5.3 for the 10
  cells (largest pull −1.1) with the statistical uncertainties alone; against the simulation
  without a reference, χ² = 7.6 (largest pull −1.7, both muons below |η| 0.9).
- **No L1 muon seed:** no L1 muon seed of either kind fires for 0.23 ± 0.24% of the Z probes in data
  and 0.19 ± 0.14% in simulation, so the data lose 1.2 ± 1.5 times what the simulation loses. No
  probe fires the analysis triggers without an L1 muon seed, and almost none with a single-muon seed
  alone (−0.19 ± 0.19% of the passing probes in data after the subtraction, 0.016 ± 0.011% in
  simulation), although 6.1 ± 1.2% of the probes in data have a single-muon seed alone. The share
  without a seed of the analysis triggers, first reported as 6.4 ± 0.8% in data and 4.2 ± 0.5% in
  simulation (1.50 ± 0.26 times), is withdrawn: the histograms used the earlier seed list, whose
  L1_DoubleMu_15_7_Mass_Min1 fires in simulation without the four seeds of the menu (2.4% of the
  Drell-Yan events with two muons above 30 GeV, about the difference), so the simulation's share is
  biased low. Whether it fires in these data is not known here. The second L1 muon is part of the
  full factor above.
- **α in data:** for Z, 1.034 ± 0.010 in data and 1.031 ± 0.006 in the simulation given the
  reference (1.029 without a reference): α_data/α_simulation − 1 = +0.3 ± 1.1%, and within its
  uncertainty in every |η| bin.
- **Collimated pairs:** the 98 J/ψ pairs give data/(simulation × factor) − 1 = +5.6 ± 31%, and 32%
  or more per |η| bin, where the adopted 2mu2e factor carries 13 to 32%. The J/ψ peak stands little
  above its background in the EGamma data.
- **Checks:** the data agree with the corrected simulation for each group of the reference (single
  electron −0.2 ± 3.3%, double electron −6.4 ± 11.4%, photon +0.1 ± 4.2%) and for probes alone
  (−1.3 ± 4.3%) or with an egamma-type lepton jet (+0.4 ± 3.0%). The reference fires on an object
  beyond 0.4 from the probe's muons for 1,093 of the 1,307 probes (0.0 ± 2.5%), on no electron or
  photon object found for 233 (−3.5 ± 5.3%), and within 0.4 for a number consistent with none.

**What it means for the adopted factors** (for the group to decide; the limits are unchanged):
- the 4mu factor, measured in 2018C given Mu37_TkMu27 (the second L1 muon and the HLT), describes
  the 2018D data given a reference without muons (both L1 muons and the HLT), within the 2.5%
  precision of the test;
- `CMS_trigger_l1` covers a share of events with no L1 muon seed in data up to about twice that of
  the simulation. For separated muons the data lose 1.2 ± 1.5 times what the simulation loses:
  consistent, but too few probes lack a seed to tell a factor of two. For the collimated pairs of
  2mu2e, where the signal's share is larger (an uncertainty of 1.5 to 5.5%), it is not tested;
- `CMS_trigger_ref` is conservative for 4mu: the correlation of the muon reference cancels to
  within 1.1%, against an adopted 2.6% on average over the probes, which could be reduced to about
  the precision of this test;
- the 2mu2e factor and its ΔR and reference uncertainties are not tested, since the J/ψ pairs of
  the EGamma data are too few;
- the displacement term and the run periods other than 2018D are not tested either.

## Plan

**Step 1: simulation (done, campaign `trigger_eff_v1`, 2026-12-01; results above).**
- **Histograms** (in `hists.py`, collections in `hist_collections.yaml`):
  - `trigger_efficiency_signal`, the signal without the trigger, in channels `SR_2mu2e_noTrigger`
    and `SR_4mu_noTrigger` (the channels of the limits less the trigger; simulation only). It holds
    the efficiency against the two leading lepton-jet muons (their |η|, the pT of the softer one,
    their ΔR, the number of lepton-jet muons) and against the generated displacement (the largest
    L_xy of the dark photons to muons, and the largest d0 of their muons).
  - `trigger_efficiency_control`:
    - Z → μμ tag and probe, against the probe's pT and |η| and the tag's |η|;
    - J/ψ → μμ pairs, against their ΔR, pT and |η| and the pT of the softer muon.

    Both have the reference triggers as axes and use channels `dsa_cr_*` (no trigger, no other
    lepton jet).
- **Samples:** the 96 signal points of the limit grid and every background (the samples of
  `lj_reco_cr_v3`).
- **What it gives:**
  - where and how much the triggers lose the signal;
  - the simulation side of the data comparison;
  - the signal in the control regions, for the safety check that comes before any data.
- **Analysis:** notebook 13, with its helpers in
  `systematics_study.py` (`trigger_signal_inputs`, `trigger_efficiency`, `trigger_map`, and the
  `lj_cr_safety` of the other control samples with `TRIGGER_CR`).

**Step 2: data (approved 2026-12-02; done, campaign `trigger_eff_data_v1`; notebook 14, sections 2
and 4; results above).**
- **2a. Separated muons:** Z → μμ tag and probe in the unskimmed 2018C DoubleMuon ntuples, with
  Mu37_TkMu27 as the reference. It gives the per-event efficiency in data and Drell-Yan against the
  |η| of both muons and the probe's pT, and the scale factor as their ratio.
- **2b. Collimated muons:** J/ψ → μμ pairs (QCD and tt̄ simulation, 2018C data), with Mu37_TkMu27
  as the reference. It gives the efficiency against ΔR and |η|, and the scale factor of 2mu2e. The
  pairs with both muons above 26 GeV reach ΔR of about 0.02 (pT around 300 GeV); in them ΔR and pT
  are tied, and the simulated pairs are few below ΔR = 0.03, so the simulation side limits the
  factor there.
- **Both:** one data campaign (`trigger_eff_data_v1`, the collection `trigger_efficiency_control`,
  channels `dsa_cr_Z_to_mumu_alone` and `dsa_cr_JPsi_to_mumu_alone`, `allow_data: true`), after
  the safety check: both samples are safe in every bin of the new histograms, judged with the signal
  of `trigger_eff_v1` (notebook 13, section 7; the table on EOS gates the data step). Done 2026-12-02
  (636 jobs, none failed).

**Step 2c: the signal by trigger stage and in fine ΔR bins (done, campaign `trigger_eff_v2`,
simulation only).** The signal of the limit grid with the collection `trigger_efficiency_signal_v2`:
- the trigger stages: L1 dimuon seeds (`L1_DoubleMu_12_5`, `_15_7`, `_15_5_SQ`, `_15_7_SQ`,
  `_15_7_Mass_Min1`, `L1_DoubleMu18er2p1`) and the single-muon seeds (`L1_SingleMu22`, `_25`), taken
  from simulation as the seeds of the analysis triggers (every event that fires a path fires one of
  them), and the variants of the 23 GeV paths without the matching of the L2 muons to the L1
  candidates. The menu seeds the paths with four other seeds and not with the single-muon seeds
  (corrected 2026-12-12 and rerun as `trigger_eff_v4`; "The L1 seeds of the analysis triggers");
- the reconstructed ΔR of the two leading lepton-jet muons in steps of 0.005 below 0.1, and their
  generated ΔR.

Notebook 13 (section 9) and notebook 14 (sections 6 and 9) read it.

**Step 3: corrections and uncertainty (proposed and adopted 2026-12-08; notebook 14; results
above).**
- **Correction:** a scale factor per event, as a correctionlib file registered in
  `corrections.yaml`:
  - from Z → μμ (|η| of both muons) for separated muons, as in 4mu, at the |η| of the two lepton
    jets;
  - from J/ψ → μμ (|η| of the pair) for the collimated pair of 2mu2e, at the |η| of the muon-type
    lepton jet. The ΔR dependence is an uncertainty (the group, after the deck of 2026-12-04).
- **Displacement:** the per-muon correction and uncertainty of EXO-21-006 against the generated d0,
  used directly or argued not to matter (the group, 2026-12-02). Notebook 13, section 8, applies
  them to each signal point, with a rule linear in d0 (from none at d0 = 0 to 0.99 and 10% at 10 cm
  and 0.96 and 35% at 100 cm), both trigger muons at the event's largest d0 (an upper estimate):
  - the correction changes the yield by at most 1.2% (2mu2e) and 2.2% (4mu);
  - its uncertainty is below 0.7% at every point with m_Zd = 0.25 GeV, where it does not matter;
    at most 2.6% (2mu2e) and 6.2% (4mu) at 1.2 GeV; at 5 GeV a median of 3.3% and 6.8% and at most
    12% and 21%, at the long-lived points with m_B = 200 GeV (7% and 13% with the lower bin edges);
  - so it matters at 1.2 and 5 GeV, where the rule between d0 = 0 and 10 cm, which the paper does
    not give, decides its size. The d0 of each of the two trigger muons, rather than the largest of
    the event, would tighten the estimate (a new signal histogram).
- **Uncertainties:** each a variation of the weight on the `syst` axis and one entry in
  `systematics.yaml`:
  - the ΔR dependence (2mu2e);
  - the statistical uncertainty of the scale factors;
  - the effect of the reference trigger's correlation;
  - the L1 stage, to be cross-checked in EGamma data if possible (question 7);
  - the displacement part.

  Then a new signal campaign with the weight, which would also match each trigger muon to its
  generated muon within ΔR < 0.2 for the per-muon displacement estimate, and rerun notebooks 03, 04
  and 05. Done on 2026-12-11 (campaign `systematics_v5`; "In the limits" above), without the
  per-muon match: the displacement keeps the adopted upper estimate.

**Step 4: the EGamma cross-check (approved 2026-12-11; done 2026-12-12).** The section above:
campaigns `trigger_eff_v3` and `trigger_eff_egamma_data_v1`, notebook 15. In the EGamma data of
2018D the adopted 4mu factor holds within 2.5% (both L1 muons and the HLT), the share of Z probes
with no L1 muon seed agrees with the simulation (too few to tell a factor of two), and the 4mu
reference uncertainty is conservative; the J/ψ pairs are too few to test the 2mu2e factor or the
events of collimated pairs with no L1 muon seed. A change to the factors or the uncertainties goes to
the group first.

## Questions for the group

1. **Data:** approve the two uses of the unskimmed 2018C DoubleMuon ntuples above:
   - reading the analysis-trigger axis of the Z probes of `dsa_prompt_data_v1`;
   - a new data campaign with the Z → μμ and J/ψ → μμ histograms of
     `trigger_efficiency_control`.

   **Answered (2026-12-02):** approved, as a first look at the data/simulation comparison with the
   method proposed.
2. **Run periods:** only 2018C is unskimmed. Should a 2018C measurement serve all of 2018, as for
   the DSA factor? The menu (paths, L1 seed thresholds) may have changed during 2018. A comparison
   across periods needs unskimmed ntuples of the other periods (some exist on EOS for A and D, not
   listed in `data.yaml`).

   **Answered (2026-12-08):** yes, the 2018C scale factors serve all of 2018.
3. **Reference trigger:** Mu37_TkMu27, as in the DSA study.
   - It has to be a path of the DoubleMuon dataset itself. Otherwise an event is in the dataset only
     through another of its paths, which include the analysis triggers. To be confirmed in the 2018
     menu.
   - Its correlation with the analysis triggers raises the efficiency in Drell-Yan by 2.5 points
     (1 to 4% with both muons below |η| = 2.0, up to 12% above); the uncertainty covers it.
     IsoMu24 leaves the efficiency unchanged, but cannot serve in DoubleMuon data.

   **Answered (2026-12-02):** not settled; proceed with Mu37_TkMu27 and discuss in upcoming
   meetings. **New (2026-12-02):** its L1 seeds are among those of the analysis triggers, so it
   cannot measure their L1 stage; is there a reference in the DoubleMuon dataset seeded otherwise?
   (For now the L1 stage is an uncertainty, question 7.) **Corrected (2026-12-12):** its seeds,
   L1_SingleMu22 and L1_SingleMu25, do not seed the analysis triggers. Given it, the data measure
   the second L1 muon and the HLT; only the events with no L1 muon seed are out of its reach
   (question 7; "The L1 seeds of the analysis triggers").
4. **Displacement:** can the EXO-21-006 corrections and uncertainties be used for the d0
   dependence? In our signal the largest muon |d0| is below 10 cm for 98% or more of the events,
   where EXO-21-006 finds 0.99 per muon.

   **Answered (2026-12-02):** yes: refer to them, and use them directly or argue they do not matter
   in our signal. Step 3 above gives the numbers: they do not matter at m_Zd = 0.25 GeV; at 1.2 and
   5 GeV their uncertainty does, through the rule below 10 cm.
5. **Applying the 2mu2e factor:** should the J/ψ ratio follow the signal's ΔR, generated or
   reconstructed (the reconstructed ΔR of displaced signal pairs is often not their opening), or
   only its |η|?

   **Answered (after the deck of 2026-12-04):** the ΔR dependence goes into a systematic
   uncertainty, so the factor is applied in |η| only.
6. **Below ΔR = 0.03** (deck of 2026-12-08): most of the 2mu2e signal at m_Zd = 0.25 and 1.2 GeV is
   reconstructed there, where the J/ψ pairs give no measurement. Is it enough to assume that the
   ratio stays within the measured range, or should the uncertainty be larger there?

   **Answered (2026-12-08):** a limitation of the measurement that we accept, neither hidden nor
   emphasised in the review; the factor and uncertainties are adopted as proposed. Notebook 14,
   section 9, shows the simulated signal efficiency below 0.03 (results above).
7. **L1 stage:** is an uncertainty as large as the L1 loss in the signal simulation acceptable?

   **Answered (2026-12-08):** yes, for now. Cross-check it with EGamma data if possible: the triggers
   of the EGamma dataset do not involve the muons, so its events would measure the L1 stage too. The
   SIDM ntuples on EOS hold DoubleMuon data only, so this needs EGamma ntuples, a new data campaign
   that needs the group's approval first.

   **Approved (2026-12-11):** the EGamma ntuples of 2018 for this cross-check ("The EGamma
   cross-check" above; notebook 15). **Done (2026-12-12):** in the EGamma data of 2018D (the only
   period the ntuples hold), the share of Z probes with no L1 muon seed is 1.2 ± 1.5 times that of
   the simulation: consistent, though too few probes lack a seed to tell the factor of two the
   uncertainty covers. The collimated pairs of 2mu2e are not tested (too few J/ψ pairs). The
   comparison of the seeds of the analysis triggers alone (1.50 ± 0.26 times) is withdrawn (biased
   seed list). **Corrected (2026-12-12):** the uncertainty stands for the events with no L1 muon seed
   of either kind, the first L1 muon; the factors measure the second L1 muon and the HLT ("The L1
   seeds of the analysis triggers").
8. **Displacement rule:** is the linear interpolation of the EXO-21-006 factor below |d0| = 10 cm
   acceptable until the per-muon estimate is available?

   **Answered (2026-12-08):** yes.
9. **Flat in pT?** (2026-12-08) After the |η| factors, is the data/simulation ratio flat in pT, and
   what does the simulated signal efficiency look like below ΔR = 0.03?

   **Answered (notebook 14, sections 7 to 9):** see "Checks of the adopted factors" above. No
   change to the factors follows.
