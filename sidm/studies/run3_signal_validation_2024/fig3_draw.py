"""Fig. 3: signal-region efficiency of the 2024 signal samples against the nominal mean lab-frame transverse decay length
of the dark photon, with the muon-type lepton-jet displacement cut (at most 2 pixel hits on every muon) reading the
pixel-hit column as stored (Muon_trkNumPixelHits, -1 for every muon of every Run 3 file, so the cut passes everything)
and with Muon_numberOfValidPixelHits in its place.

Rows: the 4mu signal region on the 4Mu samples, the 2mu2e signal region on the 2Mu2E samples. Left: efficiency =
events in the signal region / events read, per M, the three m(Zd) of an M and decay length summed. The x value is
the decay-length class of the samples (ctau x labframe_factor of sidm/configs/signal_grid.yaml rounded to 0.3, 3,
30, 150, 300 cm; the nominal values of a class differ from it by at most 4%). Right: the ratio of the valid-column
to the stored-column signal-region counts, drawn where the stored count is >= 20. The script stops if that ratio
exceeds 1 for any sample (a count check: the cut drops lepton jets before the leading pair is chosen, so an event
can in principle enter the valid-column region; no plotted sample shows it, while in the 2mu2e region on 4Mu
samples, which is not drawn, the count rises in 6 samples, by 7 events in all). Clopper-Pearson 68% intervals; a cell with no event is drawn as
a downward triangle at its one-sided 68% CL upper limit, with no line through it.

The selection is the analysis's at the commit of the package used (main 727bca88 with fig3_pkg_patch.diff: placeholder
Run 3 luminosities, which no count depends on, and two guards for columns that Run 3 NanoAOD lacks). It includes
the MET filters of the base selection, whose loss both columns share; the 2mu2e signal region requires
Electron_mvaFall17V2noIso_WPL, which our ntuples carry and EXONanoAOD does not (there the cut is skipped). The photon
ID reads Photon_vidNestedWPBitmap with the Run 3 bit positions in the 2mu2e row (RunIIIWinter22V1, sigma_ietaieta and
the ECAL-cluster isolation left out; the 2018-position counts are kept in the yields table and the numbers) and with
the 2018 positions in the 4mu row. Events read: 2,000 per sample
(500 per file), 10,000 for the 30 cm samples (their first 20 of 120 files).

usage: python fig3_draw.py POINTS CSV OUTDIR NUMBERS_JSON
  POINTS  fig3_points_2024.txt (fig3_make_lists.py), CSV  fig3_yields_2024.csv (fig3_summarise.py)
Writes OUTDIR/fig3_sr_eff_vs_lxy_2024.{pdf,png} and the caption numbers to NUMBERS_JSON.

The chain, on cmslpc (W a work directory, S this directory, R the repository, PY the notebook venv's python,
X509_USER_PROXY readable by the schedd):
  mkdir -p $W/pkg && git -C $R archive 727bca88 sidm | tar -C $W/pkg -xf -
  (cd $W/pkg && patch -p0 < $S/fig3_pkg_patch.diff)
  $PY -I $S/fig3_make_lists.py $R/sidm/configs/signal_grid.yaml $W --max-jobs 20     # 120 samples, 864 files
  cp $W/fig3_points_2024.txt $S/
  mkdir -p $W/condor_mini/unpacked && git -C $R show 727bca88:condor/requirements.txt > $W/condor_mini/requirements.txt
  git -C $R show 727bca88:condor/constraints.txt > $W/condor_mini/constraints.txt
  PKG=$W/pkg bash $S/fig3_submit.sh $W/fig3_list_2024.txt 0 16 $W/condor_mini            # 16 condor jobs
  for t in $W/condor_mini/results/*.tgz; do tar -xzf $t -C $W/condor_mini/unpacked; done
  # the same 16 jobs with the Run 3 photon bit positions (first: mkdir -p $W/condor_run3/unpacked and copy
  # requirements.txt, constraints.txt of condor_mini there)
  PHOMAP=run3 PKG=$W/pkg bash $S/fig3_submit.sh $W/fig3_list_2024.txt 0 16 $W/condor_run3
  for t in $W/condor_run3/results/*.tgz; do tar -xzf $t -C $W/condor_run3/unpacked; done
  $PY -I $S/fig3_summarise.py $W/condor_mini/unpacked/out $S/fig3_yields_2024.csv --run3 $W/condor_run3/unpacked/out
  $PY -I $S/fig3_draw.py $S/fig3_points_2024.txt $S/fig3_yields_2024.csv $S/figures $S/fig3_numbers.json
In the run behind the committed tables, condor job 13 (9 samples) was removed while still running and its list
was processed on the login node instead (PKG=$W/pkg OUT=$W/login_job13 PY=$PY bash $S/fig3_run.sh
$W/condor_mini/lists/job_13.txt, outputs copied into unpacked/out); the cross-check below gives the same counts in
both environments.
Cross-check (EXONanoAOD lists of the selection check of the MiniAOD-ntuple study, NSEG=1): fig3_run.sh on the eight samples of
frozen_test/out_of_sample/oos_follow_{1,2}.txt and fig3_submit.sh on probes/selection_inputs_run3/lifetime_scan_files.txt
of run3_miniaod_ntuples (branch run3-miniaod-ntuples of murtaza-safdari/SIDM), then fig3_summarise.py --ref fig3_xcheck_ref_summary.txt fig3_xcheck_ref_lifetime_summary.txt
(fig3_xcheck_2024.txt): every count of that check is reproduced, so the scripts and both environments are checked.
fig3_xcheck_compare.py compares our yields with that lifetime scan (different events); a same-event comparison with
the EXONanoAOD the same jobs wrote was not run."""
import collections
import csv
import json
import os
import sys

import numpy as np
from scipy.stats import beta

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import style2024 as st  # noqa: E402  # pylint: disable=wrong-import-position
import matplotlib.pyplot as plt  # noqa: E402  # pylint: disable=wrong-import-position
from matplotlib.lines import Line2D  # noqa: E402  # pylint: disable=wrong-import-position
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter  # noqa: E402  # pylint: disable=wrong-import-position

POINTS, CSV, OUTDIR, NUMBERS = sys.argv[1:5]
CLASSES = [0.3, 3.0, 30.0, 150.0, 300.0]
MCOL = {200: "#1f77b4", 500: "#2ca02c", 800: "#d62728", 1000: "#9467bd"}
XOFF = {200: 0.76, 500: 0.91, 800: 1.10, 1000: 1.32}      # multiplicative x offsets, about one marker apart
CHAN = {"4mu": ("4mu_sr", "4$\\mu$ signal region,\n4$\\mu$ samples"),
        "2mu2e": ("2mu2e_sr", "2$\\mu$2e signal region,\n2$\\mu$2e samples")}
MINDEN = 20


def upper_limit_zero(n, cl=0.6827):
    """One-sided upper limit on a binomial fraction with no event in n."""
    return 1 - (1 - cl) ** (1 / n)


def cp(k, n, cl=0.6827):
    a = (1 - cl) / 2
    lo = beta.ppf(a, k, n - k + 1) if k > 0 else 0.0
    hi = beta.ppf(1 - a, k + 1, n - k) if k < n else 1.0
    return lo, hi


pts = {}
for line in open(POINTS):
    if line.startswith("#"):
        continue
    f = line.split()
    pts[f[1]] = dict(channel=f[2], mbs=int(f[3]), mzd=float(f[4]), ctau=float(f[5]), lxy=float(f[8]),
                     jobs_eos=int(f[9]), jobs_used=int(f[10]))
yields = collections.defaultdict(dict)
for r in csv.DictReader(open(CSV)):
    yields[r["sample"]][r["column"]] = {k: (v if k == "photon_bits" else int(v)) for k, v in r.items()
                                        if k not in ("sample", "column")}
missing = [s for s in pts if set(yields.get(s, {})) != {"stored", "valid"}]
if missing:
    raise SystemExit(f"no processor result for {len(missing)} samples, e.g. {missing[:3]}")
MBS = sorted({p["mbs"] for p in pts.values()})
# photon bit positions per channel: the 2mu2e region reads the Run 3 positions, the 4mu region the 2018 ones (its
# counts were not rerun); one reading per channel, or the sums below would mix them
PHO = {ch: sorted({yields[s][c]["photon_bits"] for s, p in pts.items() if p["channel"] == ch for c in ("stored", "valid")})
       for ch in CHAN}
if PHO != {"4mu": ["2018"], "2mu2e": ["run3"]}:
    raise SystemExit(f"photon bit positions per channel {PHO}, expected 4mu 2018 and 2mu2e run3")

# sums per (channel, mbs, lxy) and per (channel, lxy); count check per sample
S = collections.defaultdict(collections.Counter)
not_subset = []
for s, p in pts.items():
    ch, sr = p["channel"], CHAN[p["channel"]][0]
    ys, yv = yields[s]["stored"], yields[s]["valid"]
    if ys["events"] != yv["events"]:
        raise SystemExit(f"{s}: the two runs read different numbers of events")
    if yv[sr] > ys[sr]:
        not_subset.append(s)
    for key in ((ch, p["mbs"], p["lxy"]), (ch, "all", p["lxy"])):
        S[key]["events"] += ys["events"]
        S[key]["stored"] += ys[sr]
        S[key]["valid"] += yv[sr]
        S[key]["samples"] += 1
        if ch == "2mu2e":
            S[key]["stored_pho2018"] += ys["2mu2e_sr_pho2018"]
            S[key]["valid_pho2018"] += yv["2mu2e_sr_pho2018"]
if not_subset:
    raise SystemExit(f"valid-column signal-region count above the stored one for {not_subset}: the ratio is not binomial")

st.set_style()
W, H = 13.0, 11.0
FS = st.min_fs(W, placed=0.9)        # the AN places this figure at 0.9 text width
fig, axes = plt.subplots(2, 2, figsize=(W, H), layout="constrained", sharex=True)


def log_x(ax):
    ax.set_xscale("log")
    ax.set_xlim(0.15, 600)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.xaxis.set_minor_locator(LogLocator(subs=np.arange(2, 10)))
    ax.xaxis.set_minor_formatter(NullFormatter())


ymin = 1.0          # smallest lower error-bar end or upper bound drawn in the efficiency panels
for row, ch in enumerate(("4mu", "2mu2e")):
    ae, ar = axes[row]
    for m in MBS:
        have = np.array([S[(ch, m, c)]["events"] > 0 for c in CLASSES])   # decay lengths with samples of this mass
        if not have.any():
            continue
        cls = np.array(CLASSES)[have]
        x = cls * XOFF[m]
        for col, ls, mfc in (("stored", "--", "white"), ("valid", "-", MCOL[m])):
            k = np.array([S[(ch, m, c)][col] for c in cls])
            n = np.array([S[(ch, m, c)]["events"] for c in cls])
            eff = k / n
            lo, hi = np.array([cp(kk, nn) for kk, nn in zip(k, n)]).T
            nz = k > 0
            ul = np.array([upper_limit_zero(nn) for nn in n])
            ymin = min([ymin] + list(lo[nz & (lo > 0)]) + list(ul[~nz]))
            ae.plot(x, np.where(nz, eff, np.nan), ls=ls, color=MCOL[m], lw=2)
            ae.errorbar(x[nz], eff[nz], yerr=[eff[nz] - lo[nz], hi[nz] - eff[nz]], fmt="o", ms=8, color=MCOL[m],
                        mfc=mfc, mew=2, lw=2, capsize=0)
            if (~nz).any():
                ae.plot(x[~nz], ul[~nz], "v", ms=10, color=MCOL[m], mfc=mfc, mew=2)
        ks = np.array([S[(ch, m, c)]["stored"] for c in cls])
        kv = np.array([S[(ch, m, c)]["valid"] for c in cls])
        ok = ks >= MINDEN
        if not ok.any():
            continue
        fr = kv[ok] / ks[ok]
        lo, hi = np.array([cp(a, b) for a, b in zip(kv[ok], ks[ok])]).T
        ar.errorbar(x[ok], fr, yerr=[fr - lo, hi - fr], fmt="o-", ms=8, color=MCOL[m], lw=2, capsize=0)
    ae.set_yscale("log")
    ae.yaxis.set_minor_locator(LogLocator(subs=np.arange(2, 10)))
    ae.yaxis.set_minor_formatter(NullFormatter())
    ae.set_ylabel("Signal-region efficiency")
    ar.set_ylim(-0.05, 1.15)      # a fraction of 0 and its bar inside; the channel label in the empty upper left
    ar.set_ylabel("Fraction kept by the\npixel-hit requirement")
    for ax in (ae, ar):
        log_x(ax)
    if row == 1:
        for ax in (ae, ar):
            ax.set_xlabel(r"nominal $\langle L_{xy}\rangle$ of $Z_d$  [cm]")
    ar.text(0.04, 0.95, CHAN[ch][1], transform=ar.transAxes, ha="left", va="top", fontsize=FS)
    # legends, one each for both rows: the two columns (line style) in the first panel's empty lower right, the
    # masses (color) in the second row's
    hl = [Line2D([], [], color="0.3", ls="-", marker="o", lw=2, ms=8),
          Line2D([], [], color="0.3", ls="--", marker="o", mfc="white", mew=2, lw=2, ms=8),
          Line2D([], [], color="0.3", ls="none", marker="v", ms=10)]
    if row == 0:
        ae.legend(hl, [r"$\leq$2 valid pixel hits per muon", "pixel-hit column as stored\n(the cut passes all)",
                       "no event: 68% CL upper limit"], loc="lower right", fontsize=FS, **st.LEG)
    else:
        hm = [Line2D([], [], color=MCOL[m], marker="o", lw=2, ms=8) for m in MBS]
        ae.legend(hm, [f"{m} GeV" for m in MBS], title="M", ncol=2, loc="lower right", fontsize=FS,
                  title_fontsize=FS, **st.LEG)
for ae in axes[:, 0]:          # every point and bar inside; the decade below the lowest holds the legends
    ae.set_ylim(10 ** (np.floor(np.log10(ymin * 0.8)) - 1), 3)
st.labels([axes[0, 0], axes[0, 1]], st.RLABEL_2024, every_panel=False)
st.save(fig, OUTDIR, "fig3_sr_eff_vs_lxy_2024")

num = {"input": "SIDMNANO ntuples made from MiniAOD, 2024 signal grid (run3_signal_miniaod/2024)",
       "samples": len(pts),
       "photon_bits": {CHAN[ch][0]: PHO[ch][0] for ch in CHAN},
       "events_read_per_sample": {f"{c:g} cm": sorted({yields[s]["stored"]["events"] for s in pts if pts[s]["lxy"] == c})
                                 for c in CLASSES},
       "per_channel_and_lxy": {}}
for ch in ("4mu", "2mu2e"):
    for c in CLASSES:
        t = S[(ch, "all", c)]
        lo, hi = cp(t["valid"], t["stored"]) if t["stored"] else (None, None)
        num["per_channel_and_lxy"][f"{CHAN[ch][0]} {c:g} cm"] = dict(
            samples=t["samples"], events=t["events"], sr_stored=t["stored"], sr_valid=t["valid"],
            eff_stored=round(t["stored"] / t["events"], 5), eff_valid=round(t["valid"] / t["events"], 5),
            kept=round(t["valid"] / t["stored"], 4) if t["stored"] else None,
            kept_cp68=[round(lo, 4), round(hi, 4)] if t["stored"] else None)
        if ch == "2mu2e":
            num["per_channel_and_lxy"][f"{CHAN[ch][0]} {c:g} cm"].update(
                sr_stored_pho2018=t["stored_pho2018"], sr_valid_pho2018=t["valid_pho2018"])
json.dump(num, open(NUMBERS, "w"), indent=1)
print("wrote", NUMBERS)
for k, v in num["per_channel_and_lxy"].items():
    print(f"{k:22s} events {v['events']:6d}  SR stored {v['sr_stored']:5d}  valid {v['sr_valid']:5d}  kept {v['kept']}")
