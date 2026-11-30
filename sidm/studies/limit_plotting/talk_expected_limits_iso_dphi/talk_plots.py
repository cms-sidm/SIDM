"""Simple tools for the expected-limit plots of a talk: the four-region ABCD in the isolation vs
|dphi| plane, 2mu2e and 4mu, from the systematics study's limits on EOS (systematics_v4).

They run at the LPC and on coffea.casa. The inputs are read over xrootd: through root://xcache/ on
coffea.casa (the EOS door needs a grid proxy, which a coffea.casa session does not have) and through
root://cmseos.fnal.gov/ elsewhere. Only plot_tools.py (next door) and the usual Python stack are
needed, not the analysis code.

    import talk_plots as tp
    tp.brazil("4Mu", against="mass", mzd=1.2, lxy=30)      # one Brazil plot
    tp.brazil("2Mu2E", against="lxy", mzd=1.2, m_b=500)
    tp.channels(against="mass", mzd=1.2, lxy=30)           # 2mu2e and 4mu on one plot
    tp.predicted_mljlj("4Mu", mzd=1.2, lxy=30)             # predicted background and the signal
    tp.grid("4Mu", against="lxy")                          # every panel at once
    tp.make_all()                                          # every plot, the tables, the systematics table

Each plot function takes method="binned" (the 8 m_LJLJ bins of the limits, the default) or
"integrated" (one m_LJLJ bin), saves a PDF and a PNG under plots/ and returns the PDF's path.
The limits are blinded (expected only); signal-plane region A of data is never read or stored.
"""

import csv
import json
import math
import shutil
import socket
import subprocess
import sys
from functools import lru_cache
from pathlib import Path

import fsspec
import matplotlib.pyplot as plt
import numpy as np
import yaml
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))   # plot_tools, in limit_plotting
import plot_tools as pt  # noqa: E402  pylint: disable=wrong-import-position,import-error

LIMITS = "/store/user/scampbel/sidm_coffea_outputs/systematics_v4_limits_data"
CAMPAIGN = "systematics_v4"
OUT = HERE / "plots"
CHANNEL = {"2Mu2E": "SR_2mu2e", "4Mu": "SR_4mu"}
METHOD = {"binned": r"8 $m_{LJLJ}$ bins", "integrated": r"one $m_{LJLJ}$ bin"}
SHAPE_SYS = {"2Mu2E": 0.2}   # the per-bin shape uncertainty of the binned 2mu2e cards
MZDS, MASSES, LXYS = (0.25, 1.2, 5.0), (200, 500, 800, 1000), (3, 30, 150, 300)
TEXT = "Work in progress"
COLOURS = {"2Mu2E": "#2a78d6", "4Mu": "#c67b00"}
MASS_STYLES = {200: ("#2a78d6", "-"), 500: ("#eb6834", "--"), 800: ("#1baf7a", "-."), 1000: ("#eda100", ":")}
SLIDE_RC = {**pt.GRID_RC, "font.size": 15, "axes.labelsize": 16, "axes.titlesize": 13,
            "xtick.labelsize": 14, "ytick.labelsize": 14, "legend.fontsize": 11}


def redirector():
    """root://xcache/ on coffea.casa (where that host resolves), the EOS door elsewhere"""
    try:
        socket.gethostbyname("xcache")
        return "root://xcache/"
    except OSError:
        return "root://cmseos.fnal.gov/"


# where the inputs are read from; set it to the path of a local copy of the LIMITS folder to work offline
INPUTS = redirector() + LIMITS
XS, THEORY = pt.theory_xs_fb(), pt.theory_by_mass()


def use_inputs(path):
    """Read the inputs from path from now on: another xrootd location of the LIMITS folder, or a local
    copy of it (for example after an xrdcp -r)"""
    global INPUTS  # pylint: disable=global-statement
    INPUTS = str(path)
    limits.cache_clear()
    payload.cache_clear()


def tag(x):
    """A number in a file name: 0.25 -> 0p25, 30.0 -> 30"""
    return f"{x:g}".replace(".", "p")


def show(path):
    """Display the PNG of a saved plot in a notebook"""
    from IPython.display import Image, display  # pylint: disable=import-outside-toplevel
    display(Image(filename=str(Path(path).with_suffix(".png"))))


# --- inputs ----------------------------------------------------------------------------------------
@lru_cache(maxsize=None)
def limits(method="binned", variant="with", every_mass=False):
    """The limit rows (plot_tools.as_rows) of one set: method "binned" or "integrated", variant
    "with" (the corrections and the ten systematics) or "without" (neither). The limit grid (48 points
    per channel), or every_mass for m_B = 100 and 150 GeV too; L_xy >= 3 cm. Stops unless the run was
    blinded, with expected limits only."""
    base = f"{INPUTS}/limits_{variant}_{method}"
    with fsspec.open(f"{base}/limits.meta.yaml", "rt") as handle:
        meta = yaml.safe_load(handle)["combine"]
    if meta.get("blinded") is not True or meta.get("observed_limits_present"):
        raise RuntimeError(f"{base}: not a blinded, expected-only run")
    rows = [r for r in pt.as_rows(f"{base}/limits.csv", XS) if r["lxy"] >= 3.0]
    if any("obs" in r for r in rows):
        raise RuntimeError(f"{base}: an observed limit is present")
    return rows if every_mass else [r for r in rows if r["signal"] in XS]


@lru_cache(maxsize=None)
def payload(fs, variant="with"):
    """The signal-plane inputs of the limits for one channel: data in regions B, C and D per m_LJLJ
    bin (region A is not stored) and the signal in every region at 1 fb"""
    with fsspec.open(f"{INPUTS}/inputs/{variant}/shapes_{CHANNEL[fs]}.json", "rt") as handle:
        out = json.load(handle)
    if not isinstance(out["data"].get("A"), str) or "A" in out["data"]["channels"][CHANNEL[fs]]:
        raise RuntimeError(f"{fs}: region A of data is stored: BLINDING")
    return out


def _pick(rows, fs=None, **fixed):
    """The rows of one channel (or both) at fixed values of mzd, lxy, m_bound"""
    return [r for r in rows if (fs is None or r["fs"] == fs)
            and all(math.isclose(r[k], v) for k, v in fixed.items())]


# --- single plots ----------------------------------------------------------------------------------
def _single(draw, rows, x, theory, title, outdir, name):
    """A figure of one panel at slide size: draw(ax), axis labels, a range with room for the legend"""
    with plt.rc_context(SLIDE_RC):
        fig, ax = plt.subplots(figsize=(6.4, 4.6), constrained_layout=True)
        draw(ax)
        values = [r[k] for r in rows for k in ("exp", "exp_m2", "exp_p2") if k in r]
        values += list(theory.values()) if isinstance(theory, dict) else [theory]
        values = [v for v in values if v == v]
        ax.set_ylim(min(values) / 3, max(values) * 60)
        ax.set_xscale("log" if x == "lxy" else "linear")
        ax.set_yscale("log")
        if x == "m_bound":
            ax.set_xticks(MASSES)
        ax.set_xlabel(r"$L_{xy}$ [cm]" if x == "lxy" else r"$m_B$ [GeV]")
        ax.set_ylabel(r"95% CL limit on $\sigma$ [fb]")
        ax.set_title(title)
        ax.grid(alpha=0.25, which="both")
        ax.legend(frameon=False, loc="upper right", ncol=2 if len(ax.get_legend_handles_labels()[1]) > 3 else 1)
        pt.cms_label(ax, data=True, text=TEXT, fontsize=14)
        return pt.save(fig, outdir, name, CAMPAIGN)


def _point(against, mzd, lxy, m_b):
    """(x field, fixed values, model cross section, label, file name) of a single plot"""
    if against == "mass":
        return ("m_bound", {"mzd": mzd, "lxy": lxy}, THEORY,
                rf"$m_{{Z_d}}$ = {mzd:g} GeV, $L_{{xy}}$ = {lxy:g} cm", f"vs_mass_mzd{tag(mzd)}GeV_lxy{tag(lxy)}cm")
    return ("lxy", {"mzd": mzd, "m_bound": m_b}, THEORY.get(m_b, float("nan")),
            rf"$m_B$ = {m_b:g} GeV, $m_{{Z_d}}$ = {mzd:g} GeV", f"vs_lxy_mzd{tag(mzd)}GeV_mB{tag(m_b)}GeV")


def brazil(fs, against="mass", mzd=1.2, lxy=30, m_b=500, method="binned"):
    """One Brazil plot of one channel: against m_B at (mzd, lxy), or against L_xy at (mzd, m_b)"""
    x, fixed, theory, label, name = _point(against, mzd, lxy, m_b)
    rows = _pick(limits(method), fs, **fixed)
    if not rows:
        raise ValueError(f"no {fs} points at {fixed}")
    return _single(lambda ax: pt.draw_brazil(ax, rows, theory, x=x), rows, x, theory,
                   f"{fs}, {METHOD[method]}: {label}", OUT / "single" / f"{fs}_{method}", name)


def channels(against="mass", mzd=1.2, lxy=30, m_b=500, method="binned"):
    """2mu2e and 4mu on one plot: the median expected limit of each with its +-1 sigma band"""
    x, fixed, theory, label, name = _point(against, mzd, lxy, m_b)
    rows = _pick(limits(method), **fixed)

    def draw(ax):
        for fs, colour in COLOURS.items():
            pts = sorted(_pick(rows, fs), key=lambda r: r[x])
            xs_ = [r[x] for r in pts]
            ax.fill_between(xs_, [r["exp_m1"] for r in pts], [r["exp_p1"] for r in pts], color=colour,
                            alpha=0.25, lw=0)
            ax.plot(xs_, [r["exp"] for r in pts], color=colour, ls="--", lw=2, marker="o", ms=5,
                    label=rf"{fs}: median expected ($\pm1\sigma$ band)")
        if isinstance(theory, dict):
            ax.plot(sorted(theory), [theory[m] for m in sorted(theory)], color=pt.THEORY_COLOUR, lw=1.8,
                    marker="s", ms=3.5, label=r"$\sigma_\mathrm{theory}$")
        else:
            ax.axhline(theory, color=pt.THEORY_COLOUR, lw=1.8, label=r"$\sigma_\mathrm{theory}$")
    return _single(draw, rows, x, theory, f"{METHOD[method]}: {label}", OUT / "channels" / method, name)


def prediction(fs):
    """The predicted region-A background of the binned limits per m_LJLJ bin, B_i x sum C / sum D,
    with its uncertainty: the central 68% Poisson interval of B_i, the statistics of sum C / sum D,
    and the per-bin shape uncertainty of the channel (2mu2e: 20%), in quadrature"""
    data = payload(fs)["data"]["channels"][CHANNEL[fs]]
    edges = np.asarray(data["B"]["edges"], float)
    b, c, d = (np.asarray(data[r]["sumw"], float) for r in "BCD")
    factor = c.sum() / d.sum()
    lower = np.where(b > 0, stats.chi2.ppf(0.1587, 2 * np.maximum(b, 1e-9)) / 2, 0.0)
    upper = stats.chi2.ppf(0.8413, 2 * (b + 1)) / 2
    a = b * factor
    common = a * math.hypot(math.sqrt(1 / c.sum() + 1 / d.sum()), SHAPE_SYS.get(fs, 0.0))
    return {"edges": edges, "A": a, "down": np.hypot((b - lower) * factor, common),
            "up": np.hypot((upper - b) * factor, common), "C": c.sum(), "D": d.sum()}


def predicted_mljlj(fs, mzd=1.2, lxy=30):
    """The predicted region-A background per m_LJLJ bin (grey, its uncertainty hatched) with the
    signal of the four bound state masses at their model cross sections (the figure of
    sidm/studies/sr_mljlj)"""
    pred, signal = prediction(fs), payload(fs)["signal"]
    edges, a, floor = pred["edges"], pred["A"], 3e-3
    with plt.rc_context(SLIDE_RC):
        fig, ax = plt.subplots(figsize=(7.6, 4.1), constrained_layout=True)
        ax.stairs(np.where(a > 0, a, floor), edges, baseline=floor, fill=True, color="#c8c8c8",
                  label=r"predicted background, $B_i\,\Sigma C/\Sigma D$")
        ax.stairs(a + pred["up"], edges, baseline=np.maximum(a - pred["down"], floor), fill=True,
                  facecolor="none", edgecolor="0.35", hatch="////", lw=0, label="its uncertainty")
        for sample in sorted(signal, key=lambda s: pt.parse_point(s)["m_bound"] if pt.parse_point(s) else 0):
            q = pt.parse_point(sample)
            if not q or q["fs"] != fs or not math.isclose(q["mzd"], mzd) or not math.isclose(q["lxy"], lxy):
                continue
            if int(q["m_bound"]) not in MASS_STYLES or sample not in XS:
                continue
            events = np.asarray(signal[sample][CHANNEL[fs]]["0"]["sumw"], float) * XS[sample]
            colour, style = MASS_STYLES[int(q["m_bound"])]
            ax.stairs(np.maximum(events, floor), edges, baseline=floor, color=colour, ls=style, lw=2.2,
                      label=rf"$m_B$ = {q['m_bound']:g} GeV ({events.sum():.3g} events)")
        ax.set_xscale("log")
        ax.set_xlim(edges[0], edges[-1])
        ax.set_xticks(list(edges), [f"{e:g}" for e in edges])
        ax.minorticks_off()
        ax.set_xlabel(r"$m_{LJLJ}$ [GeV]")
        ax.set_yscale("log")
        ax.set_ylim(1e-2, 1e5)
        ax.set_ylabel("events per bin")
        ax.legend(loc="upper right", frameon=False, ncol=2, columnspacing=1.2,
                  title=rf"{fs}, $m_{{Z_d}}$ = {mzd:g} GeV, $L_{{xy}}$ = {lxy:g} cm")
        pt.cms_label(ax, data=True, text=TEXT, fontsize=13)
        return pt.save(fig, OUT / "predicted_mljlj", f"{fs}_mzd{tag(mzd)}GeV_lxy{tag(lxy)}cm", CAMPAIGN)


# --- grids and summaries (plot_tools) --------------------------------------------------------------
def _title(fs, method, what="expected 95% CL limits"):
    return rf"{fs}, ABCD isolation vs $|\Delta\phi|$, {METHOD[method]}: {what} (blinded)"


def grid(fs, against="lxy", method="binned", every_mass=False):
    """Brazil bands in every panel: against L_xy (one panel per m_B and m_Zd) or against m_B (one
    panel per L_xy and m_Zd); every_mass adds m_B = 100 and 150 GeV (no model cross section)"""
    name = f"{fs}_{method}_brazil_vs_{'lxy' if against == 'lxy' else 'mass'}_grid" + ("_all_masses" if every_mass else "")
    return pt.brazil_grid(limits(method, every_mass=every_mass), fs, OUT / ("extra_all_masses" if every_mass else "overview"),
                          CAMPAIGN, THEORY, name=name, title=_title(fs, method), data=True, data_text=TEXT,
                          against="lxy" if against == "lxy" else "m_bound")


def limits_vs_mass(fs, method="binned"):
    """Every median expected limit against m_B on one axis, with the model cross section"""
    return pt.limit_vs_mass(limits(method), fs, OUT / "overview", CAMPAIGN, THEORY, name=f"{fs}_{method}_limits_vs_mass_all",
                            title=_title(fs, method), data=True, data_text=TEXT)


def exclusion_map(fs, method="binned"):
    """sigma_limit / sigma_theory over the grid, the cells below 1 outlined"""
    n = sum(r["r_theory"] < 1 for r in _pick(limits(method), fs))
    what = rf"$\sigma_\mathrm{{limit}}/\sigma_\mathrm{{theory}}$ ({n} of 48 below 1, outlined)"
    return pt.exclusion_map(limits(method), fs, OUT / "overview", CAMPAIGN, name=f"{fs}_{method}_exclusion_map",
                            title=_title(fs, method, what), data=True, data_text=TEXT)


def kinetic_mixing(fs, method="binned"):
    """The limits in the epsilon^2 vs m_Zd plane"""
    return pt.kinetic_mixing(_pick(limits(method), fs), OUT / "overview", CAMPAIGN, name=f"{fs}_{method}_kinetic_mixing",
                             title=_title(fs, method, r"limits in the $\epsilon^2$ vs $m_{Z_d}$ plane"),
                             data=True, data_text=TEXT)


def compare(fs, what="binned_vs_integrated", against="mass"):
    """Two sets on the Brazil grid: "binned_vs_integrated" (binned as bands) or "with_vs_without"
    (binned, with the corrections and systematics as bands, without them overlaid)"""
    other, labels = {"binned_vs_integrated": (limits("integrated"), ("8 bins", "one bin")),
                     "with_vs_without": (limits("binned", "without"), ("with", "without"))}[what]
    title = {"binned_vs_integrated": rf"{fs}, ABCD isolation vs $|\Delta\phi|$: 8 $m_{{LJLJ}}$ bins (bands) and one bin",
             "with_vs_without": rf"{fs}, 8 $m_{{LJLJ}}$ bins: with (bands) and without the corrections and systematics"}[what]
    word = "mass" if against == "mass" else "lxy"
    return pt.brazil_grid(limits("binned"), fs, OUT / "comparisons", CAMPAIGN, THEORY,
                          name=f"{fs}_{what}{'_syst' if what == 'with_vs_without' else ''}_vs_{word}_grid", title=title,
                          data=True, data_text=TEXT, against="m_bound" if against == "mass" else "lxy",
                          label_median=f"median expected, {labels[0]}", overlay=other, overlay_label=labels[1])


def ratios(against="mass"):
    """The binned limits over the integrated ones, and with over without the corrections and
    systematics, hypothesis by hypothesis (medians per x), both channels"""
    x, word = ("m_bound", "mass") if against == "mass" else ("lxy", "lxy")
    return [pt.compare_ratio({"8 bins": limits("binned"), "one bin": limits("integrated")}, "one bin", OUT / "comparisons",
                             CAMPAIGN, against=x, name=f"ratio_binned_over_integrated_vs_{word}", data=True, data_text=TEXT,
                             title="Expected limit with 8 $m_{LJLJ}$ bins over one bin (median per point; below 1 = stronger)"),
            pt.compare_ratio({"with": limits("binned"), "without": limits("binned", "without")}, "without",
                             OUT / "comparisons", CAMPAIGN, against=x, name=f"ratio_with_over_without_syst_vs_{word}",
                             title="Expected limit with over without the corrections and systematics (8 bins)",
                             data=True, data_text=TEXT)]


def excluded_per_mass():
    """The points expected to be excluded, per channel, version and bound state mass"""
    sets = {f"{fs}, {label}": _pick(limits(method), fs) for fs in CHANNEL
            for method, label in (("binned", "8 bins"), ("integrated", "one bin"))}
    return pt.compare_exclusion(sets, OUT / "comparisons", CAMPAIGN, name="excluded_points_per_mass", per_mass=True,
                                title="Points expected to be excluded (of 12 per mass)", data=True, data_text=TEXT)


# --- tables ----------------------------------------------------------------------------------------
def limit_tables(outdir=HERE / "tables"):
    """tables/expected_limits.csv (every point, channel, version and set) and
    tables/excluded_points.csv (the points expected to be excluded, with the best limit)"""
    outdir.mkdir(parents=True, exist_ok=True)
    keys = ("exp", "exp_m2", "exp_m1", "exp_p1", "exp_p2", "theory_fb", "r_theory")
    sets = [(v, m) for v in ("with", "without") for m in METHOD]
    with open(outdir / "expected_limits.csv", "w", newline="", encoding="utf-8") as handle:
        out = csv.writer(handle)
        out.writerow(["final_state", "method", "corrections_and_systematics", "m_B_GeV", "m_Zd_GeV", "Lxy_cm",
                      "ctau_mm", "eps2", "exp_fb", "exp_minus2sigma_fb", "exp_minus1sigma_fb", "exp_plus1sigma_fb",
                      "exp_plus2sigma_fb", "theory_fb", "exp_over_theory", "excluded"])
        for variant, method in sets:
            for r in sorted(limits(method, variant), key=lambda r: (r["fs"], r["m_bound"], r["mzd"], r["lxy"])):
                out.writerow([r["fs"], method, variant, f"{r['m_bound']:g}", f"{r['mzd']:g}", f"{r['lxy']:g}",
                              f"{r['ctau']:.4g}", f"{r['eps2']:.4g}"] + [f"{r[k]:.4g}" for k in keys]
                             + [int(r["r_theory"] < 1)])
    summary = []
    with open(outdir / "excluded_points.csv", "w", newline="", encoding="utf-8") as handle:
        out = csv.writer(handle)
        out.writerow(["final_state", "method", "corrections_and_systematics", "excluded_of_48", "m_B_200",
                      "m_B_500", "m_B_800", "m_B_1000", "best_limit_fb"])
        for variant, method in sets:
            for fs in CHANNEL:
                rows = _pick(limits(method, variant), fs)
                per = [sum(r["r_theory"] < 1 for r in rows if r["m_bound"] == m) for m in MASSES]
                summary.append([fs, method, variant, sum(per)] + per + [f"{min(r['exp'] for r in rows):.3g}"])
                out.writerow(summary[-1])
    return summary


SYSTEMATICS = [   # (card name, what, source, how it varies)
    ("lumi_13TeV", "Integrated luminosity", "2018 legacy luminosity, CMS-LUM-20-001", "flat"),
    ("CMS_pileup", "Pileup", r"minimum-bias cross section $\pm$4.6\% in the pileup weights", "per point, asym."),
    ("CMS_l1_prefiring", "L1 prefiring",
     r"NanoAOD variation ($\leq$0.3\%) plus the DSA muons the weight leaves out ($\leq$0.7\%)", "flat"),
    ("CMS_jet_energy", "Jet energy", r"lepton-jet isolation scaled by 10\%", "per point"),
    ("CMS_eff_m_id", "PF-muon identification", "uncertainty of the Loose-ID scale factor (MUO POG)", "per point, asym."),
    ("CMS_eff_m_dsa", "DSA muons", "uncertainty of the DSA-muon scale factor: statistics, and the largest change "
     "with another trigger or tight probes", "per point, asym."),
    ("CMS_eff_e_reco", "Electron reconstruction", "uncertainty of the reconstruction scale factor (EGM POG)",
     "per point, asym."),
    ("CMS_eff_g_pixelveto", "Photon pixel-seed veto", "uncertainty of the pixel-veto scale factor (EGM POG)",
     "per point, asym."),
    ("CMS_ljreco_mu", "Muon-type lepton jets", r"control samples with every scale factor: 1.7\% per muon-type "
     r"lepton jet", "per lepton jet"),
    ("CMS_ljreco_egm", "Egamma-type lepton jets", r"FSR photons of $Z \to \mu\mu\gamma$ with every scale factor: "
     r"4.4\% per egamma-type lepton jet", "per lepton jet"),
]
CORRECTIONS = [   # (what, applied to, source)
    ("Pileup", "every simulated event", "number of true interactions reweighted to the 2018 profile (69.2 mb; "
     "LUM POG, UL 2018)"),
    ("L1 prefiring", "every simulated event", "NanoAOD prefiring weight (in 2018 only the muon part)"),
    ("PF-muon identification", r"each PF muon, $|\eta| < 2.4$", r"Loose-ID scale factor (MUO POG, UL 2018; J/$\psi$ "
     r"below 20 GeV, $Z$ above)"),
    ("DSA-muon reconstruction and identification", r"each DSA muon, $|\eta| < 2.4$",
     r"this analysis: $Z \to \mu\mu$ tag and probe in 2018C, data/simulation 0.76 to 0.89 in $p_T$ and $|\eta|$; "
     r"the same within its uncertainty in 2018A, B and D, so applied to all of 2018"),
    ("Electron reconstruction", "each electron", r"reconstruction scale factor (EGM POG, UL 2018; below and above "
     r"20 GeV), at the supercluster $\eta$"),
    ("Photon pixel-seed veto", "each photon", "pixel-veto scale factor (EGM POG, UL 2018, Loose), about 0.96"),
]


def _size(kappa):
    """The size of a log-normal value: |kappa - 1|, or half the difference of [down, up]"""
    return abs(kappa[1] - kappa[0]) / 2 if isinstance(kappa, list) else abs(kappa - 1)


def _pct(value):
    """A size in percent for the table: a dash where it is zero, "<0.01" below 0.005%"""
    if value < 1e-9:
        return "--"
    if value < 5e-5:
        return "$<$0.01"
    return f"{100 * value:.2f}" if value < 0.01 else f"{100 * value:.1f}"


def _cell(values):
    """median [max] of a list of sizes, the median alone where they are all equal"""
    med, top = float(np.median(values)), float(np.max(values))
    return "--" if top < 1e-9 else _pct(med) if abs(top - med) < 5e-5 else f"{_pct(med)} [{_pct(top)}]"


def systematics_numbers():
    """Per channel, on the limit grid, in region A: the size of each systematic, of all ten in
    quadrature and of the signal simulation statistics per point; the corrections' effect on the
    signal (with over without); and the data in B, C and D with the predicted background"""
    with fsspec.open(f"{INPUTS}/inputs/with/systematics.json", "rt") as handle:
        kappas = json.load(handle)["kappas"]
    out = {}
    for fs, channel in CHANNEL.items():
        points = sorted({r["signal"] for r in _pick(limits("binned"), fs)})
        sizes = {name: [_size(kappas[p][name]["A"]) for p in points] for name, *_ in SYSTEMATICS}
        stat, effect = [], []
        for p in points:
            shape = payload(fs)["signal"][p][channel]["0"]
            stat.append(math.sqrt(sum(shape["sumw2"])) / sum(shape["sumw"]))
            effect.append(sum(shape["sumw"]) / sum(payload(fs, "without")["signal"][p][channel]["0"]["sumw"]))
        data = {r: float(np.sum(payload(fs)["data"]["channels"][channel][r]["sumw"])) for r in "BCD"}
        pred = data["B"] * data["C"] / data["D"]
        out[fs] = {"sizes": sizes, "total": [math.sqrt(sum(sizes[n][i] ** 2 for n in sizes)) for i in range(len(points))],
                   "stat": stat, "effect": effect, "data": data, "pred": pred,
                   "pred_err": pred * math.sqrt(sum(1 / data[r] for r in "BCD"))}
    return out


def systematics_table(path=HERE / "systematics_table.tex"):
    """systematics_table.tex: the corrections, the systematic uncertainties with their sizes on the limit
    grid, and the background, one landscape page; compiled to a PDF where pdflatex exists"""
    num = systematics_numbers()
    excl = {(r[0], r[1]): r[3] for r in limit_tables() if r[2] == "with"}
    syst = "\n".join(rf"    {what} & \texttt{{{name.replace('_', chr(92) + '_')}}} & {source} & {how} & "
                     rf"{_cell(num['2Mu2E']['sizes'][name])} & {_cell(num['4Mu']['sizes'][name])} \\"
                     for name, what, source, how in SYSTEMATICS)
    corr = "\n".join(rf"    {what} & {to} & {source} \\" for what, to, source in CORRECTIONS)
    e2, e4 = (num[fs]["effect"] for fs in ("2Mu2E", "4Mu"))
    d2, d4 = num["2Mu2E"], num["4Mu"]
    text = rf"""% The corrections and systematic uncertainties of the expected limits of the ABCD in the isolation-|dphi|
% plane (sidm/studies/systematics, systematics_v4). Written by talk_plots.systematics_table.
\documentclass[10pt]{{article}}
\usepackage[a4paper,landscape,hmargin=1.1cm,vmargin=0.8cm]{{geometry}}
\usepackage{{booktabs}}
\usepackage{{array}}
\usepackage{{amsmath}}
\usepackage[T1]{{fontenc}}
\newcolumntype{{L}}[1]{{>{{\raggedright\arraybackslash}}p{{#1}}}}
\usepackage{{titlesec}}
\titlespacing*{{\subsection}}{{0pt}}{{1.0ex}}{{0.5ex}}
\pagestyle{{empty}}
\setlength{{\parindent}}{{0pt}}
\begin{{document}}

{{\large\bfseries Corrections and systematic uncertainties of the expected limits}}\par\smallskip
Four-region ABCD in the isolation vs $|\Delta\phi|$ plane, 2018 data and simulation (59.83~fb$^{{-1}}$); signal
simulation of \texttt{{systematics\_v4}}. The limits are blinded and expected only: signal-plane region A is never
read in data.

\subsection*{{Corrections applied to the simulation}}
Event weights, applied by default to every simulated sample; each has the up and down variations behind its
systematic uncertainty below.
\begin{{center}}\footnotesize\vspace{{-0.6ex}}
\begin{{tabular}}{{@{{}}L{{5.2cm}}L{{4.0cm}}L{{14.6cm}}@{{}}}}
  \toprule
  correction & applied to & source \\
  \midrule
{corr}
  \bottomrule
\end{{tabular}}
\end{{center}}
The signal is normalised to $\sigma = 1$~fb at 59.83~fb$^{{-1}}$ (the production cross section divided out), with
the generator-filter efficiency of each sample. On the limit grid the corrections change the signal in region A by a
factor {np.median(e2):.2f} (median; {min(e2):.2f} to {max(e2):.2f}) in $2\mu2e$ and {np.median(e4):.2f}
({min(e4):.2f} to {max(e4):.2f}) in $4\mu$, most of it the DSA-muon scale factor.

\subsection*{{Systematic uncertainties of the signal}}
One log-normal nuisance each, on the signal only, with the same name in every card: correlated between the
channels, across the signal points, and across the ABCD regions and $m_{{LJLJ}}$ bins. Sizes in region A on the
limit grid (48 points per channel): the median, and in brackets the largest.
\begin{{center}}\footnotesize\vspace{{-0.6ex}}
\begin{{tabular}}{{@{{}}L{{4.0cm}}L{{3.7cm}}L{{9.4cm}}L{{2.4cm}}cc@{{}}}}
  \toprule
  & & & & \multicolumn{{2}}{{c}}{{size [\%]: median [max]}} \\
  \cmidrule(l){{5-6}}
  systematic & nuisance & source & varies & $2\mu2e$ & $4\mu$ \\
  \midrule
{syst}
  \midrule
  all ten in quadrature & & & & {_cell(d2['total'])} & {_cell(d4['total'])} \\
  \midrule
  signal simulation statistics & \texttt{{mcstat\_*}} & statistical uncertainty of the simulated signal, one
  nuisance per bin (here region A, integrated) & per point & {_cell(d2['stat'])} & {_cell(d4['stat'])} \\
  \bottomrule
\end{{tabular}}
\end{{center}}
The lepton-jet terms apply per lepton jet of their type: a $2\mu2e$ event has one of each type ($1.017$ and
$1.044$), a $4\mu$ event two muon-type ones ($1.017^2$).

\subsection*{{Background}}
The background in region A comes from data: $A_i = B_i \times \Sigma C / \Sigma D$ in the signal plane
($m_{{LJLJ}} \geq 150$~GeV), with B, C and D free in the fit (their Poisson statistics).
\begin{{center}}\footnotesize\vspace{{-0.6ex}}
\begin{{tabular}}{{@{{}}lccccL{{9.6cm}}@{{}}}}
  \toprule
  channel & B & C & D & predicted A & further uncertainty \\
  \midrule
  $2\mu2e$ & {d2['data']['B']:.0f} & {d2['data']['C']:.0f} & {d2['data']['D']:.0f} &
  ${d2['pred']:.1f} \pm {d2['pred_err']:.1f}$ & 20\% per $m_{{LJLJ}}$ bin, log-normal, uncorrelated between bins
  (8-bin cards only), which covers the closure of the validation regions \\
  $4\mu$ & {d4['data']['B']:.0f} & {d4['data']['C']:.0f} & {d4['data']['D']:.0f} &
  ${d4['pred']:.0f} \pm {d4['pred_err']:.0f}$ & none \\
  \bottomrule
\end{{tabular}}
\end{{center}}
Expected exclusion with the corrections and systematics (of 48 points): $2\mu2e$ {excl[('2Mu2E', 'binned')]} (8 bins)
and {excl[('2Mu2E', 'integrated')]} (one bin); $4\mu$ {excl[('4Mu', 'binned')]} and {excl[('4Mu', 'integrated')]}.
\end{{document}}
"""
    path.write_text(text)
    if shutil.which("pdflatex"):
        for _ in range(2):
            subprocess.run(["pdflatex", "-interaction=nonstopmode", path.name], cwd=path.parent, check=False,
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        for suffix in (".aux", ".log"):
            path.with_suffix(suffix).unlink(missing_ok=True)
    return path


# --- everything ------------------------------------------------------------------------------------
def make_all():
    """Every plot (about 200, PDF and PNG, under plots/), the tables and systematics_table.tex"""
    made = []
    for method in METHOD:
        for fs in CHANNEL:
            made += [grid(fs, "lxy", method), grid(fs, "mass", method), limits_vs_mass(fs, method),
                     exclusion_map(fs, method), kinetic_mixing(fs, method), grid(fs, "lxy", method, every_mass=True)]
            for mzd in MZDS:
                made += [brazil(fs, "mass", mzd, lxy, method=method) for lxy in LXYS]
                made += [brazil(fs, "lxy", mzd, m_b=m_b, method=method) for m_b in MASSES]
        for mzd in MZDS:
            made += [channels("mass", mzd, lxy, method=method) for lxy in LXYS]
            made += [channels("lxy", mzd, m_b=m_b, method=method) for m_b in MASSES]
    for fs in CHANNEL:
        made += [compare(fs, what, against) for what in ("binned_vs_integrated", "with_vs_without")
                 for against in ("mass", "lxy")]
        made += [predicted_mljlj(fs, mzd, lxy) for mzd in MZDS for lxy in LXYS]
    made += ratios("mass") + ratios("lxy") + [excluded_per_mass()]
    print(f"{len(made)} plots under {OUT}; inputs from {INPUTS}")
    print("tables and", systematics_table())
    return made


if __name__ == "__main__":
    make_all()
