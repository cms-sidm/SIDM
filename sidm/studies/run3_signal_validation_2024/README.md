# 2024 Run 3 signal validation figures (AN-23-107, Run 3 sections)

Builders of the 2024 validation figures of the analysis note's Run 3 sections (Secs. 2.4-2.5, App. A.6-A.7), which
cover 2024 only. Every figure is "CMS Simulation", 2024 only or 2024 against the 2018 signal, and is drawn for the
note's text width (160 mm = 6.3 in), or for the fraction of it the note uses: in-figure text is sized with
`style2024.min_fs` to print at 8 pt or more. `style2024.py` adds the text width, the two-year label and a PNG copy
to the AN conventions of `../truth_kinematics_forAN/an_style.py`.

Samples. 2024: the signal grid produced from MiniAOD, `/store/user/murtazas/SIDM/run3_signal_miniaod/2024/` (120
samples: M = 200, 500, 800, 1000 GeV, m_Zd = 0.25, 1.2, 5 GeV, five lifetimes with mean transverse decay lengths
0.3, 3, 30, 150, 300 cm in the lab, both final states; 96 samples of 2,000 events and the 24 at 30 cm of 100,000;
three files per job: MiniAOD, EXONanoAOD, and the SIDMNano ntuple `_SIDMNANO.root` the analysis reads). Events are
numbered from 1 in every job, so files are only ever joined within a job. 2018: the v10 signal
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
if a sample has fewer than its events; all 976,442 2018 and 600,000 2024 events are distinct. In x and y the
two years differ as their beam spots do: means 285 and -166 um in 2024 against 108 and 417 um in 2018, widths 9.3
against 4.6-4.7 um (`fig1_numbers.json`).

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
-0.01% over the six points, each within 1.6 times its bootstrap uncertainty (0.08-0.11% in pT, 0.15-0.20% in dR).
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

## Figure 3: signal-region efficiency against the decay length, displacement cut on the valid pixel-hit column

On Run 3 files the stored `Muon_trkNumPixelHits` is -1 for every muon, so the muon-type lepton-jet displacement
cut (at most 2 pixel hits on every muon) passes every event and prompt decays fill the signal regions. With
`Muon_numberOfValidPixelHits` in its place the cut rejects prompt decays and keeps displaced ones.

All 120 samples of the 2024 grid, our SIDMNano ntuples: 2,000 events per sample, 10,000 of the 100,000 of the
30 cm samples (their first 20 of 120 files). The AN places this figure at 0.9 text width (App. A.6.6), so its
in-figure text is sized with `style2024.min_fs(W, placed=0.9)`. The 4mu signal region on the 4Mu samples, the
2mu2e signal region on the 2Mu2E samples; 12 samples per channel and decay length, the three m_Zd of an M summed
in the figure. "Stored" is `Muon_trkNumPixelHits`, "valid" `Muon_numberOfValidPixelHits`.

| ⟨L_xy⟩ | events per channel | 4mu SR, stored → valid | kept | 2mu2e SR, stored → valid | kept |
|---|---|---|---|---|---|
| 0.3 cm | 24,000 | 7,686 → 4 | 0.0005 | 429 → 13 | 0.030 |
| 3 cm | 24,000 | 7,293 → 248 | 0.034 | 1,809 → 368 | 0.203 |
| 30 cm | 120,000 | 21,015 → 11,881 | 0.565 | 13,691 → 10,504 | 0.767 |
| 150 cm | 24,000 | 1,169 → 920 | 0.787 | 825 → 726 | 0.880 |
| 300 cm | 24,000 | 457 → 383 | 0.838 | 315 → 293 | 0.930 |

Selection. The analysis at main 727bca88 with `fig3_pkg_patch.diff` (placeholder Run 3 luminosities, which no count
depends on, and guards for two columns Run 3 NanoAOD lacks). It includes the MET filters of the base selection,
whose loss both columns share. The 2mu2e region requires `Electron_mvaFall17V2noIso_WPL`, which our ntuples carry
and EXONanoAOD does not (on EXONanoAOD the selection skips that cut with a warning). The photon ID reads
`Photon_vidNestedWPBitmap` with the Run 3 bit positions in the 2mu2e region and with the 2018 positions in the 4mu
region.

Photon bit positions. The 2mu2e counts come from a second run of the same 16 condor jobs (same files and events)
with `--phomap run3` of `fig3_run_proc_variants.py`: the RunIIIWinter22V1 layout with sigma_ietaieta and the
ECAL-cluster isolation left out, slots 2 and 5 of `photon_vid_cuts["Run3"]`, which is how PR 94
(`sidm/tools/utilities.py` and `sidm/definitions/cuts.py` at 15cae22f) reads the bitmap. The 2018 positions on a
Run 3 bitmap apply those two cuts and leave out H/E and the HCAL-cluster isolation. The 2018-position counts stay in
`fig3_yields_2024.csv` (`2mu2e_pho2018`, `2mu2e_sr_pho2018`) and `fig3_numbers.json`:

| ⟨L_xy⟩ | 2mu2e SR stored, 2018 → Run 3 positions | valid | kept |
|---|---|---|---|
| 0.3 cm | 428 → 429 | 13 → 13 | 0.030 → 0.030 |
| 3 cm | 1,766 → 1,809 (+2.4%) | 359 → 368 (+2.5%) | 0.203 → 0.203 |
| 30 cm | 12,984 → 13,691 (+5.4%) | 9,955 → 10,504 (+5.5%) | 0.767 → 0.767 |
| 150 cm | 791 → 825 (+4.3%) | 699 → 726 (+3.9%) | 0.884 → 0.880 |
| 300 cm | 308 → 315 (+2.3%) | 286 → 293 (+2.4%) | 0.929 → 0.930 |

Ten of the 40 efficiency points of the 2mu2e row move by more than their error bar: the eight at 30 cm (every M,
+3.8 to +6.8%, 1.9 to 4.0 error bars) and M = 500 GeV at 150 cm (+10%). Why the gain is largest at 30 cm was not
checked. No kept fraction moves by as much as half its uncertainty. With the Run 3 positions the 4mu
signal-region counts of the 4Mu samples change by one event in 6 of their 120 rows, so the 4mu row keeps the 2018
positions.

Checks. On the EXONanoAOD inputs of the selection check of the MiniAOD-ntuple study
(`sidm/studies/run3_miniaod_ntuples/probes/selection_inputs_run3`, branch `run3-miniaod-ntuples` of
murtaza-safdari/SIDM), the same scripts reproduce its counts exactly (8 samples, 4mu 611 → 382 and 2mu2e 71 → 62;
its lifetime scan of 15 samples), in the condor and the login-node environment (`fig3_xcheck_2024.txt`). Against
that lifetime scan (different events, stored column; `fig3_xcheck_compare.py`, `fig3_xcheck_numbers.json`), our
signal-region efficiency is 0.97 +- 0.01 times the scan's in 4mu (10 samples, chi2 10.4 for 9 about that scale) and
0.90 +- 0.03 times in 2mu2e (5 samples, chi2 3.1 for 4; 2018 photon positions on both sides), where only our
ntuples apply the electron ID. The
valid-column count never exceeds the stored one in the plotted regions; the cut drops lepton jets before the
leading pair is chosen, so nesting is checked on counts only (in the 2mu2e region on 4Mu samples, not drawn, the
count rises in 6 samples, by 7 events in all).

Open, not tested:
- At fixed decay length the kept fraction falls with M (4mu at 30 cm: 0.61 at 200 GeV to 0.52 at 1000 GeV;
  2mu2e: 0.80 to 0.74).
- Our ntuples have not been compared with the EXONanoAOD the same jobs wrote (same events), which would show
  whether the 4mu scale of 0.97 comes from the ntuples or from the two productions.
- Prompt muons crossing the pixel-barrel sector with lost layers have fewer pixel hits and can pass the
  requirement. That would let prompt decays through, more often in 2mu2e (one muon-type lepton jet) than in 4mu
  (two), as the counts kept at 0.3 cm (13 of 429 against 4 of 7,686) would fit; the events kept have not been
  located.

## Figure 4: DSA-PF cross-cleaning decision, inputs rebuilt from MiniAOD tracks against the AOD-level inputs

48 samples at 0.3 and 3 cm, 192 jobs, 96,000 events, 156,632 selected DSA muons. Per DSA muon, the DSA-PF
cross-cleaning decision (cut `all` of `sidm/definitions/cuts.py`: kept or removed as a duplicate of a PF muon)
with the columns rebuilt from MiniAOD tracks (the SIDMNano ntuple) and with the AOD-level columns of the
EXONanoAOD the same job wrote (segment count N_DT + ceil(N_CSC hits / 6)), joined job by job; against the
generated Lxy of the DSA muon and its dR to the nearest PF muon that passes the cross-cleaning's PF cuts. Step 1
imports `frozen_test/tools/g_vs_ref.py` of the MiniAOD-ntuple study (`sidm/studies/run3_miniaod_ntuples/`, branch
`run3-miniaod-ntuples` of murtaza-safdari/SIDM at 06a844dc), not part of this PR.

The decisions agree for 156,266 of the 156,632 DSA muons (99.77%); 221 are removed only with the rebuilt inputs,
145 only with the AOD-level ones. Per group, 0.19% (0.3 cm) and 0.22% (3 cm) of the DSA muons with a generated
match have different decisions (0.21 and 0.26% of all). The Lxy panel leaves out the 1,496 DSA muons (1.0%) with
no generated muon within dR < 0.3; 49 of them (3.3%) have different decisions.

The two decay-length groups are summed. Against Lxy their kept fractions agree (binomial chi2 7.5 for 8 bins, p =
0.48, AOD-level side; 8.2 with the rebuilt inputs); against dR they do not (82.4 for 10 bins; 83.6): the 3 cm group
keeps 0.7-2.4 points more (AOD-level side; 0.7-3.0 rebuilt) in every bin from dR 0.001 to 0.4, so the dR panel
shows the sum, to which each group gives 49-52% of the muons in those bins. The chi2 treats the muons of one event
as independent (`groups_0p3_vs_3cm` in `fig4_numbers.json`).

## Figure 5: trigger efficiency over the 2024 grid

OR of the four paths of the `pass triggers` cut, per sample, over all generated events and over events passing the
emulated 2018 generator filter; Clopper-Pearson 68% intervals; no reconstruction requirement. 120 samples, 3,264
files, 2,592,000 events. The x value is the grid's nominal mean lab Lxy, ctau times the `labframe_factor` of
`sidm/configs/signal_grid.yaml` ((M / 2 m_Zd) x 0.075 cm/mm, a bound state at rest), not a measured mean. The paths
are HLT_DoubleL2Mu23NoVtx_2Cha, HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4 and their CosmicSeed versions. The OR efficiency
is 41.2-91.0% (4mu) and 13.2-54.7% (2mu2e) over all events, 68.5-97.6% and 22.6-60.6% after the filter, which keeps
35.1-88.7% of the events. The 68% intervals reach at most 1.8 percentage points to one side of a point and 3.5 in
full width after the filter (the 721 events of 4Mu, M = 200 GeV, m_Zd = 1.2 GeV, ctau = 48 mm), 1.1 and 2.3 over
all events (`interval_max_pct`). The share of OR-firing events that each path fires is given per decay length in
`fig5_numbers.json`.

## Commands

```bash
# Figures 1 and 2 (LPC; each read takes about 10 min with 16 processes)
python -I gen_read_2024_vs_2018.py inputs/gen_2024_vs_2018.npz 16
python -I count_distinct_vertices.py inputs/distinct_vertices.json 16
python -I fig1_beamspot_2024_vs_2018.py inputs/gen_2024_vs_2018.npz inputs/distinct_vertices.json figures
python -I fig2_kinematics_2024_vs_2018.py inputs/gen_2024_vs_2018.npz figures

# Figure 3 (the package, list and condor steps are in the header of fig3_draw.py; W = their work directory)
python -I fig3_summarise.py $W/condor_mini/unpacked/out fig3_yields_2024.csv --run3 $W/condor_run3/unpacked/out
python -I fig3_draw.py fig3_points_2024.txt fig3_yields_2024.csv figures fig3_numbers.json
python -I fig3_xcheck_compare.py fig3_xcheck_ref_lifetime_summary.txt fig3_yields_2024.csv fig3_xcheck_numbers.json

# Figure 4 (T = sidm/studies/run3_miniaod_ntuples of branch run3-miniaod-ntuples of murtaza-safdari/SIDM)
python -I fig4_xclean_rows.py $T/frozen_test/tools out $T/short_lxy/jobs_2024.txt 6
python -I fig4_counts.py out/rows $T/short_lxy/jobs_2024.txt .
python -I fig4_xclean_decision.py fig4_counts.json figures

# Figure 5 (the collection takes about 15 min with 12 processes)
python -I fig5_trigger_collect.py trig_grid_2024.json 12
python -I fig5_trigger_draw.py trig_grid_2024.json figures
```

## AN v3 figures (`an_v3/`)

Builders of the 2024 figures already in AN v3, copied from the AN update of 2026-12-18, with their input paths as
arguments. Their inputs under `run3_signal_validation/` (`sidm/studies/run3_signal_validation/`) are on branch
`run3-signal-validation` of murtaza-safdari/SIDM.

```bash
# era conditions (sqrt(s), pileup, detector maps) and the map numbers of App. A.6.4
python -I an_v3/figs_2024.py <run3_signal_validation/era_fingerprint_v2.npz> <outdir>
python -I an_v3/maps_2024_numbers.py <run3_signal_validation/era_fingerprint_v2.npz>
# proper-decay-length pulls
python -I an_v3/fig_ctau_pull_2024.py <run3_signal_validation/v2_census/results/ctau_v2.csv> <outdir>
# lepton-jet (LJ) efficiency and muon content of the LJs, 2024 against 2018
python -I an_v3/make_fig_an.py <outdir> an_v3/inputs <counts_2018.csv.gz> --ratio
```

`an_v3/inputs/` holds the 2024 and 2018 LJ tables of `make_fig_an.py`, made by `an_v3/lj_tables/` (below). The
2018 denominators,
`<counts_2018.csv.gz>`, are `sidm/studies/vertexChi2/lj_vtx_eff/counts.csv.gz` of the vertexChi2 study (PR 91,
commit e6b37ee0).

### How `an_v3/inputs/` were made (`an_v3/lj_tables/`)

The analysis at e2c983a6 (PR 94, branch `run3-input-fixes` of murtaza-safdari/SIDM) with `pkg_patch.diff`, which
adds the LJ-efficiency and LJ muon-content histograms (vertexChi2 study), the 2024 SIDMNano sample list, guards for
columns the Run 3 ntuples lack, and the generator filter as the selection `baseNoLj_noTrigger_genFilter`. Two
condor runs, unweighted, no corrections: 2018 v10, the 120 samples with M >= 200 GeV (644 jobs); 2024,
the 24 middle-lifetime samples with the generator filter (576 jobs). `jobs_*.txt.gz` list the files of every job;
`run_job_local.sh` is `condor/run_job.sh` without the EOS copy. Rerun on 2026-12-19, the merge and table steps on
the chunk outputs of 2026-12-15 give the three tables identical to `an_v3/inputs/`, and one chunk of each run
through `run_job_local.sh` gives identical histograms and cutflows (the code that ran differs from the patched
tree in seven comments only).

```bash
S=<this checkout>/sidm/studies/run3_signal_validation_2024/an_v3/lj_tables
git worktree add <pkg> e2c983a6 && cd <pkg> && git apply $S/pkg_patch.diff
# tarball: the tar command of condor/README.md section 8 (sidm, condor/run_sidm_chunk.py) -> condor/sidm_code.tar.gz
for y in 2018 2024_genfilt; do
  python $S/write_jobs.py $S/jobs_$y.txt.gz <run>_$y && mkdir -p <run>_$y/out <run>_$y/logs
  cp condor/sidm_code.tar.gz condor/requirements.txt condor/constraints.txt $S/run_job_local.sh $S/submit.sub <run>_$y/
done
# condor_submit needs X509_USER_PROXY (condor/README.md)
(cd <run>_2018 && condor_submit CHANNEL=baseNoLj_noTrigger COLLECTION=lj_vtx_eff_lxy_dr submit.sub)
(cd <run>_2024_genfilt && condor_submit CHANNEL=baseNoLj_noTrigger_genFilter COLLECTION=lj_eff_lxy_dr_noVtx submit.sub)
# after the jobs, in the analysis venv from <pkg>
export SIDM_REPO=$PWD PYTHONPATH=$PWD
python $S/merge_local.py <run>_2018/out <run>_2018/job_args.txt merged_2018
python $S/merge_local.py <run>_2024_genfilt/out <run>_2024_genfilt/job_args.txt merged_2024_genfilt
git show e6b37ee0:sidm/studies/vertexChi2/lj_vtx_eff/checks_denominator.csv > ref_denom_2018.csv
python $S/tables.py merged_2018 tables 2018 ref_denom_2018.csv                            # lj_muons_2018
CHANNEL=baseNoLj_noTrigger_genFilter python $S/tables.py merged_2024_genfilt tables 2024_genfilt
# generator filter in 2018: first five files of each of the 24 samples of jobs_2024_genfilt
python $S/genfilt_scan.py sidm/configs/ntuples/signal_<4mu|2mu2e>_v10.yaml llpNanoAOD_v2 <sample> 5 scan/<sample>_2018.npz
python $S/genfilt_summary.py scan/*_2018.npz                                              # 0 of 421,888 fail
```
