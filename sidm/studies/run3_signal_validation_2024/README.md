# 2024 Run 3 signal validation figures (AN-23-107, Run 3 sections)

Builders of the 2024 validation figures of the analysis note's Run 3 sections (Secs. 2.4-2.5, App. A.6-A.7),
which cover 2024 only. Every figure is "CMS Simulation", 2024 only or 2024 against the 2018 signal, and is
drawn for the note's text width (160 mm = 6.3 in), or for the fraction of it the note uses: in-figure text is
sized with `style2024.min_fs` to print at 8 pt or more. `style2024.py` adds the text width, the two-year label and a PNG copy to the AN conventions of
`../truth_kinematics_forAN/an_style.py`.

Samples. 2024: the signal grid produced from MiniAOD, `/store/user/murtazas/SIDM/run3_signal_miniaod/2024/`
(120 samples: M = 200, 500, 800, 1000 GeV, m_Zd = 0.25, 1.2, 5 GeV, five lifetimes with mean transverse decay
lengths 0.3, 3, 30, 150, 300 cm in the lab, both final states; 96 samples of 2,000 events and the 24 at 30 cm of
100,000; three files per job: MiniAOD, EXONanoAOD, and the `_SIDMNANO.root` ntuple the analysis reads). Events
are numbered from 1 in every job, so files are only ever joined within a job. 2018: the v10 signal
(`sidm/configs/ntuples/signal_{4mu,2mu2e}_v10.yaml`).

Outputs go to `figures/` (PDF for the note, PNG for review; not committed). The numbers a caption needs are
written to `figN_numbers.json` beside the builders. All runs are on the LPC in the notebook environment
(`sidm_venv`) with a VOMS proxy; the drawing steps need only the committed inputs.

| figure | builder(s) | input | caption numbers |
|---|---|---|---|
| `fig1_beamspot_2024_vs_2018` | `gen_read_2024_vs_2018.py`, `count_distinct_vertices.py`, `fig1_beamspot_2024_vs_2018.py` | `inputs/gen_2024_vs_2018.npz`, `inputs/distinct_vertices.json` | `fig1_numbers.json` |
| `fig2a_lepton_pt_2024_vs_2018`, `fig2b_pair_dr_2024_vs_2018` | `gen_read_2024_vs_2018.py`, `fig2_kinematics_2024_vs_2018.py` | `inputs/gen_2024_vs_2018.npz` | `fig2_numbers.json` |
| `fig3_sr_eff_vs_lxy_2024` | `fig3_make_lists.py`, `fig3_run.sh`, `fig3_run_proc_variants.py`, `fig3_submit.sh`, `fig3_condor_job.sh`, `fig3_summarise.py`, `fig3_draw.py` | `fig3_points_2024.txt`, `fig3_yields_2024.csv`, `fig3_pkg_patch.diff` | `fig3_numbers.json` |
| `fig4_xclean_decision_2024` | `fig4_xclean_rows.py`, `fig4_counts.py`, `fig4_xclean_decision.py` | `fig4_counts.json` | `fig4_numbers.json` |
| `fig5_trigger_eff_2024` | `fig5_trigger_collect.py`, `fig5_trigger_draw.py` | `trig_grid_2024.json` | `fig5_numbers.json` |

## Figure 1: generated primary vertex, 2024 against 2018

x, y, z of `GenVtx` for all events of six points (m_Zd = 1.2 GeV, M = 200, 500, 800 GeV at 30 cm, both final
states; 2024: 600,000 events, 2018: 976,442). The 2024 production reads the beam spot from the conditions
database; 2018 used fixed smearing parameters. The 2018 jobs repeated one sequence of smeared vertices:
the 976,442 2018 events hold only 263 distinct vertices (170-263 per sample), the number quoted in the z panel.
The 2018 z spread therefore has the precision of 263 values: 3.19 +- 0.14 cm over the distinct vertices
(3.17 cm over all events), against 3.606 +- 0.003 cm in 2024. The generated events themselves do not repeat:
`count_distinct_vertices.py` also counts distinct (pT, eta, phi) of the two dark photons of each event and stops
if a sample has fewer than its events; all 976,442 2018 and 600,000 2024 events are distinct.

## Figure 2: lepton pT and dR within a dark photon, 2024 against 2018, with the 2018 generator filter

The 2018 production kept only events with at least four prompt final-state electrons or muons with pT > 4 GeV,
|eta| < 2.4, produced within rho < 740 cm and |z| < 960 cm. The filter is emulated on the GenPart record
(status 1, statusFlags isPrompt, fromHardProcess, isLastCopy) and applied to both years; it keeps 99.94-99.99%
of the 2018 events (the emulation) and 57-84% of the 2024 events. Leptons are the two direct daughters of each
dark photon. The generator record stores eta, phi and pT with 8-bit mantissas in both years, so dR below about
0.02 is shaped by that rounding (the same in both years); the dR axis uses 10 bins per decade.

Statistical uncertainties come from 100 event-level bootstrap replicas stored by the reader. At this binning the
per-bin errors are those of independent entries (0.90-1.00 of per-entry Poisson errors, the deficit being the
unit-area normalisation); the replicas matter for the correlations, between bins (an event fills two dark photons
and four leptons) and between pT and dR of the same events. Ratio points are drawn in bins with at least 200
entries in both years.

With the filter, 2024 against 2018 the mean lepton pT differs by -0.11 to +0.15% and the mean dR by -0.25 to
-0.01% over the six points, each within 1.5 times its bootstrap uncertainty (0.08-0.11% in pT, 0.15-0.20% in dR).
Means are over the stored ranges, pT < 500 GeV and 0.001 < dR < 2. Outside them are at most 0.12% of the leptons
(pT > 500 GeV, M = 800 GeV) and 0.41% of the dark photons (M = 800 GeV: pairs whose rounded eta and phi give
dR < 0.001, most of them dR = 0), alike in both years.

Shapes: the chi2 of the 2024 and 2018 fractions over the drawn bins, with the replica variance of their difference
(`fig2_numbers.json`), is 7-37 for 10-12 bins in dR and 12-63 for 14-40 in pT. Its probability takes the bin
correlations of the replicas into account (`shape_p_corr`, a chi2 scaled to the mean and variance it has for equal
shapes). One comparison differs clearly: dR at 4mu, M = 200 GeV, 36.9 for 10 bins, p = 1.5e-4 (2024 higher by 18% at
dR 0.013-0.016 and lower by 3% at 0.040-0.050, the bin that gives half of the chi2), while 2mu2e at the same mass
agrees (7.2 for 10, p = 0.68). pT at 4mu, M = 800 GeV gives p = 0.013; the other ten have p = 0.07-0.84. The twelve
together, with the pT-dR correlations of each sample: 306 for 234 bins, against 234 +- 23.5 for equal shapes,
p = 0.002. The change of centre-of-mass energy (13 to 13.6 TeV) and of generator versions are possible causes of
the 4mu, M = 200 GeV difference; neither has been tested.
Without the filter, 2024 has 6.0-8.0% lower mean lepton pT and 23-54% larger mean dR than 2018 (the larger
shifts at lower M; 4mu: 40, 27, 23% at M = 200, 500, 800 GeV; 2mu2e: 54, 39, 34%).

## Figure 3: signal-region efficiency against the decay length, displacement cut on the filled pixel-hit column

On Run 3 files the stored `Muon_trkNumPixelHits` is -1 for every muon, so the muon-type lepton-jet displacement
cut (at most 2 pixel hits on every muon) passes every event and prompt decays fill the signal regions. With
`Muon_numberOfValidPixelHits` in its place the cut rejects prompt decays and keeps displaced ones.

All 120 samples of the 2024 grid, our SIDMNano ntuples: 2,000 events per sample, 10,000 of the 100,000 of the
30 cm samples (their first 20 of 120 files). The AN places this figure at 0.9 text width (App. A.6.6), so its
in-figure text is sized with `style2024.min_fs(W, placed=0.9)`. Its caption there:

> Signal-region efficiency of the 2024 signal samples against the nominal mean transverse decay length of the
> dark photon, for 4mu (top) and 2mu2e (bottom), with the displacement requirement of the mu-type LJs reading the
> pixel-hit column of the analysis, -1 for every muon in Run 3 (open markers), or the number of valid pixel hits
> (filled markers). Right: fraction of the events kept by the requirement. The three values of m_Zd of each
> m_chichibar are summed. The photon identification reads the bit positions of 2018 (Appendix A.6.7), and only a
> tenth of the events of the samples at 30 cm was read. The 4mu signal region on the 4Mu samples, the 2mu2e signal region on the 2Mu2E
samples; 12 samples per channel and decay length, the three m_Zd of an M summed in the figure.

| ⟨L_xy⟩ | events per channel | 4mu SR, stored → filled column | kept | 2mu2e SR, stored → filled column | kept |
|---|---|---|---|---|---|
| 0.3 cm | 24,000 | 7,686 → 4 | 0.0005 | 428 → 13 | 0.030 |
| 3 cm | 24,000 | 7,293 → 248 | 0.034 | 1,766 → 359 | 0.203 |
| 30 cm | 120,000 | 21,015 → 11,881 | 0.565 | 12,984 → 9,955 | 0.767 |
| 150 cm | 24,000 | 1,169 → 920 | 0.787 | 791 → 699 | 0.884 |
| 300 cm | 24,000 | 457 → 383 | 0.838 | 308 → 286 | 0.929 |

Selection. The analysis at main 727bca88 with `fig3_pkg_patch.diff` (placeholder Run 3 luminosities, which no
count depends on, and guards for two columns Run 3 NanoAOD lacks). It includes the MET filters of the base
selection, which remove 1% of the 4mu samples at 0.3 cm and up to 11% at 30 cm, almost all through
BadPFMuonDzFilter; both columns share that loss. The 2mu2e region requires `Electron_mvaFall17V2noIso_WPL`, which
our ntuples carry and EXONanoAOD does not. The photon ID reads `Photon_vidNestedWPBitmap` with the 2018 bit
positions; with the Run 3 positions the 2mu2e signal-region count of two 2Mu2E samples at 300 cm (EXONanoAOD
inputs) goes from 65 to 64, and the effect at short decay lengths is not measured.

Checks. The same scripts on the EXONanoAOD inputs of the earlier probe reproduce its counts exactly (8 samples,
4mu 611 → 382 and 2mu2e 71 → 62; the 30-row lifetime scan), in the condor and the login-node environment
(`fig3_xcheck_2024.txt`); condor job 13 of this run was removed while running and its 9 samples processed on the
login node. Our ntuples have no same-event reference: at the 15 grid points of the lifetime scan (different
events) the stored-column signal-region efficiencies agree with the EXONanoAOD ones on average (mean per-sample
ratio 0.99 in both channels; chi2 14.9 for 10 4Mu samples, 14.8 for 5 2Mu2E samples). The filled-column count
never exceeds the stored one in the plotted regions; the cut drops lepton jets before the leading pair is chosen,
so nesting is checked on counts only (in the 2mu2e region on 4Mu samples, not drawn, the count rises in 6
samples, by 7 events in all).

Open. At fixed decay length the kept fraction falls with M (4mu at 30 cm: 0.61 at 200 GeV to 0.52 at 1000 GeV;
2mu2e: 0.80 to 0.74); the cause is not tested.

## Figure 4: DSA-PF cross-cleaning decision, inputs rebuilt from MiniAOD tracks against the AOD-level inputs

48 samples at 0.3 and 3 cm, 192 jobs, 96,000 events, 156,632 selected DSA muons. Per DSA muon the decision of
cut `all` with the columns rebuilt from MiniAOD tracks (the SIDMNano ntuple) and with the AOD-level columns of
the EXONanoAOD the same job wrote (segment count N_DT + ceil(N_CSC hits / 6)), joined job by job. Step 1 imports
`frozen_test/tools/g_vs_ref.py` of the MiniAOD-ntuple study (`sidm/studies/run3_miniaod_ntuples/`, branch
`lpcagent/miniaod-shortlxy` at a3a2f388), which this branch does not carry.

The two decay-length groups are summed. Against Lxy their kept fractions agree (binomial chi2 7.5 for 8 bins,
p = 0.48); against dR they do not (82.4 for 10 bins; the 3 cm group keeps 0.7-2.4 points more in every bin from
dR 0.001 to 0.4), so the dR panel's kept fractions are those of the sum, 48-51% from each group. The chi2 treats
the muons of one event as independent (`groups_0p3_vs_3cm` in `fig4_numbers.json`). The disagreement shares compare the two sides on the same muons: 0.19% (0.3 cm) and 0.22%
(3 cm) overall. The Lxy panel leaves out the 1,496 DSA muons (1.0%) with no generated muon within dR < 0.3; 49 of
them (3.3%) have different decisions, against 0.20% for matched muons.

## Figure 5: trigger efficiency over the 2024 grid

OR of the four paths of the `pass triggers` cut, per sample, over all generated events and over events
passing the emulated 2018 generator filter; Clopper-Pearson 68% intervals; no reconstruction requirement.
120 samples, 3,264 files, 2,592,000 events. The x value is the grid's nominal mean lab Lxy, ctau times the
`labframe_factor` of `sidm/configs/signal_grid.yaml` ((M / 2 m_Zd) x 0.075 cm/mm, a bound state at rest), not a
measured mean. The 68% intervals are at most 1.7 points wide and hide under the markers. The share of OR-firing
events that each path fires is given per decay length in `fig5_numbers.json`.

## Commands

```bash
# Figures 1 and 2 (LPC; each read takes about 10 min with 16 processes)
python -I gen_read_2024_vs_2018.py inputs/gen_2024_vs_2018.npz 16
python -I count_distinct_vertices.py inputs/distinct_vertices.json 16
python -I fig1_beamspot_2024_vs_2018.py inputs/gen_2024_vs_2018.npz inputs/distinct_vertices.json figures
python -I fig2_kinematics_2024_vs_2018.py inputs/gen_2024_vs_2018.npz figures

# Figure 3 (the package, list and condor steps are in the header of fig3_draw.py; W = their work directory)
python -I fig3_summarise.py $W/condor_mini/unpacked/out fig3_yields_2024.csv
python -I fig3_draw.py fig3_points_2024.txt fig3_yields_2024.csv figures fig3_numbers.json

# Figure 4 (T = sidm/studies/run3_miniaod_ntuples of branch lpcagent/miniaod-shortlxy)
python -I fig4_xclean_rows.py $T/frozen_test/tools out $T/short_lxy/jobs_2024.txt 6
python -I fig4_counts.py out/rows $T/short_lxy/jobs_2024.txt .
python -I fig4_xclean_decision.py fig4_counts.json figures

# Figure 5 (the collection takes about 15 min with 12 processes)
python -I fig5_trigger_collect.py trig_grid_2024.json 12
python -I fig5_trigger_draw.py trig_grid_2024.json figures
```

## AN v3 figures (`an_v3/`)

Builders of the 2024 figures already in AN v3, copied from the AN update of 2026-12-18: `figs_2024.py`
(era conditions: sqrt(s), pileup, detector maps; input `run3_signal_validation/era_fingerprint_v2.npz`),
`fig_ctau_pull_2024.py` (proper-decay-length pulls; input `run3_signal_validation/v2_census/results/ctau_v2.csv`),
`make_fig_an.py --ratio` (LJ efficiency and muon content against 2018), `maps_2024_numbers.py` (the map numbers of
App. A.6.4). Their inputs are on branch `run3-signal-validation` of the fork. Usage:
`python fig_ctau_pull_2024.py <ctau_v2.csv> <outdir>`; `python make_fig_an.py <outdir> <run3_tables dir> --ratio`
(the 2018 tables are read with `git show` from commit e6b37ee0 of the checkout that holds the script).
