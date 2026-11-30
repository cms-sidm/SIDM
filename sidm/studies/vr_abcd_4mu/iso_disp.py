"""ABCD in the isolation-displacement plane: the full set of tests (iso_disp.ipynb for 4mu on
systematics_v3; iso_disp_4mu.ipynb and iso_disp_2mu2e.ipynb on systematics_v4).

The plane, at the signal side of |dphi| (4mu >= 2.0, 2mu2e >= 2.6) and the channel's displacement
cuts (4mu relaxed: at most 3 pixel hits on a displaced muon LJ; 2mu2e: at most 2 pixel hits on the
muon LJ, at least one missing hit on the egamma LJ):
    A  muon LJ isolated (0 <= iso < 0.3; 4mu: the leading one), both legs displaced (signal region)
    B  the same muon LJ not isolated (iso >= 0.3), both legs displaced
    C  isolated, both legs prompt (region A of the VR PP)
    D  not isolated, both legs prompt (region B of the VR PP)
with the other LJ at 0 <= iso < 0.5 throughout. The prediction is A_i = B_i x C/D in the m_LJLJ
bins of the limits, C and D integrated over 150 <= m_LJLJ < 400 GeV. The two VRs with one leg
prompt validate it: PD (4mu: leading leg prompt; 2mu2e: muon LJ prompt) and DP (4mu: subleading
leg prompt; 2mu2e: egamma LJ prompt). The comparison is the four-region ABCD in the isolation-|dphi|
plane of the systematics study.

The tests: the safety check in simulation of every data region read; the validation in data and in
the corrected simulation, integrated and per m_LJLJ bin; the predicted m_LJLJ distribution and the
binning; blinded expected limits (integrated and binned) with the corrections and the systematics
registry; fit checks (signal injection, Asimov fit and correlations, impacts); in simulation only,
the VRs above 400 GeV. For 4mu on systematics_v4, the closure test of both planes in the signal
plane below 150 GeV (both legs displaced), after its safety check.

Data, never signal-plane region A at m_LJLJ >= 150 GeV: the VRs A to D at 150-400 GeV, read here
after the safety check; 4mu, the signal plane below 150 GeV (A to D), read here after its safety
check; signal-plane B (and C, D for the comparison) from the systematics study's data-driven limit
inputs, read there. Limits are expected only (Combine --run blind).
"""

import json
import math
from pathlib import Path

import fsspec
import numpy as np

from sidm.studies.vr_abcd_4mu import vr_abcd_4mu_study as vs4
from sidm.studies.vr_abcd_4mu import tf_followup as fu

ss, dt, st, pt = vs4.ss, vs4.dt, vs4.st, vs4.pt
REGIONS = vs4.REGIONS
VR_KEYS = vs4.VR_KEYS
EDGES = fu.EDGES
NTOYS = 500
HERE = Path(__file__).resolve().parent
EOS = "/store/user/scampbel/sidm_coffea_outputs"

# Each round of inputs: the systematics study's campaigns (signal, simulated background when not
# with the signal, data), its data-driven limits, and where this study writes. v3: the tests of
# 2026-11-24 (iso_disp.ipynb, deck slides_iso_disp). v4: the signal with the scale factor per DSA
# muon and the ten systematics of systematicsStudy bab7cf0 (the simulated background and the data
# are those of v3; the Campaign systematics_v4 of datacard_tools), deck slides_summary.
INPUTS = {
    "v3": dict(campaign="systematics_v3", signal=f"{EOS}/systematics_v3", background=None,
               data=f"{EOS}/systematics_data_v2", limits=f"{EOS}/systematics_v3_limits_data",
               results=f"{EOS}/vr_abcd_4mu_results/iso_disp_v3", slides=HERE / "slides_iso_disp"),
    "v4": dict(campaign="systematics_v4", signal=f"{EOS}/systematics_v4",
               background=f"{EOS}/systematics_v3", data=f"{EOS}/systematics_data_v2",
               limits=f"{EOS}/systematics_v4_limits_data",
               results=f"{EOS}/vr_abcd_4mu_results/iso_disp_v4", slides=HERE / "slides_summary"),
}
# Each channel's plane at its working point (systematics_study.WORKING_POINTS), with what its data
# reads were approved as. The prefix names its deck fragments and macros, per round of inputs.
CHANNELS = {
    "SR_4mu": dict(
        config="R20", configs=dict(vs4.CONFIGS), prefix={"v3": "id", "v4": "mu"},
        fit_point="4Mu_500GeV_1p2GeV_1p9mm", card_approval="approved 2026-11-21",
        what=r"4Mu, relaxed displacement, $|\Delta\phi| \geq 2.0$",
        approval=("2026-11-21, the user: A, B, C, D of the validation regions PP, PD, DP at "
                  "150 <= m_LJLJ < 400 GeV, relaxed displacement, |dphi| boundary 2.0; read again in "
                  "systematics_data_v2 (the pair of PR #71) for the tests of the isolation-displacement "
                  "plane (the user, 2026-11-24); signal-plane region A never read")),
    "SR_2mu2e": dict(
        config="WP",
        configs={"WP": dict(label=r"working point, $|\Delta\phi|$ 2.6", pixel_hit_max=2.5,
                            lost_hit_min=0.5, dphi_cut=2.6, dphi_cr=2.4)},
        prefix={"v4": "em"}, fit_point="2Mu2E_500GeV_1p2GeV_1p9mm",
        card_approval="approved 2026-11-04, read 2026-11-25",
        what=r"2Mu2E, working point, $|\Delta\phi| \geq 2.6$",
        approval=("2026-11-04, the user: A to D of the 2mu2e validation regions (VR1 = PP and VR2 = PD "
                  "at 150-600 GeV, the auxiliary VR = DP at 150-400 GeV, inverted displacement); read in "
                  "systematics_data_v2 at 150-400 GeV for the test of the isolation-displacement plane "
                  "in 2mu2e (the user, 2026-11-25: proceed as the slides describe, which the advisor "
                  "supported); signal-plane region A never read")),
}
# The signal plane below 150 GeV (both legs displaced), A to D, for the closure tests: what each
# channel's read was approved as
LOW_MASS_APPROVAL = {
    "SR_4mu": ("2026-11-25, the user: proceed as the slides describe (the advisor supported them; on "
               "2026-11-24 he wrote that the both-displaced region below 150 GeV is safe to unblind and "
               "asked for closure tests there): A to D of the 4mu signal plane at m_LJLJ < 150 GeV, "
               "relaxed displacement, |dphi| 2.0, after the simulation safety check on systematics_v4; "
               "the signal region (m_LJLJ >= 150 GeV) never read"),
    "SR_2mu2e": ("2026-11-25, the user: \"go ahead with the 2mu2e closure test\" (after the advisor "
                 "suggested closure tests below 150 GeV in 2mu2e too): A to D of the 2mu2e signal plane "
                 "at m_LJLJ < 150 GeV at the working point (|dphi| >= 2.6, control side below 2.4), "
                 "after the simulation safety check on systematics_v4; the signal region (m_LJLJ >= "
                 "150 GeV) never read"),
}
LOW_MASS_CEILING = 150.0
SHAPE_SYS = 0.2   # the per-bin shape uncertainty of the isolation-|dphi| binned cards (2mu2e)


# set by use_inputs (below) for one channel and round of inputs
CHANNEL = ROUND = CONFIG = CAMPAIGN = MC_DIR = BKG_DIR = DATA_DIR = RESULTS_DIR = None
SYST_LIMITS = SR_STORE = SLIDES = FIGURES = PREFIX = FIT_POINT = DATA_APPROVAL = None


def use_inputs(channel="SR_4mu", inputs="v3"):
    """Point this module and the helpers of vr_abcd_4mu at one channel and one round of inputs
    (CHANNELS, INPUTS); the defaults are those of iso_disp.ipynb. One channel at a time: the
    helpers keep it in module variables."""
    global CHANNEL, ROUND, CONFIG, CAMPAIGN, MC_DIR, BKG_DIR, DATA_DIR, RESULTS_DIR  # pylint: disable=global-statement
    global SYST_LIMITS, SR_STORE, SLIDES, FIGURES, PREFIX, FIT_POINT, DATA_APPROVAL  # pylint: disable=global-statement
    spec, inp = CHANNELS[channel], INPUTS[inputs]
    if inputs not in spec["prefix"]:
        raise ValueError(f"{channel} has no tests on the {inputs} inputs")
    CHANNEL, ROUND, CONFIG = channel, inputs, spec["config"]
    CAMPAIGN, MC_DIR, BKG_DIR, DATA_DIR = inp["campaign"], inp["signal"], inp["background"], inp["data"]
    RESULTS_DIR = inp["results"] if inputs == "v3" else f"{inp['results']}/{channel}"
    SYST_LIMITS = inp["limits"]
    SR_STORE = f"{SYST_LIMITS}/inputs/with/shapes_{channel}.json"
    SLIDES, PREFIX = inp["slides"], spec["prefix"][inputs]
    FIGURES = SLIDES / "figures"
    FIT_POINT, DATA_APPROVAL = spec["fit_point"], spec["approval"]
    vs4.CHANNEL, vs4.CONFIGS = channel, spec["configs"]
    vs4.CAMPAIGN, vs4.MC_DIR, vs4.BKG_DIR, vs4.DATA_DIR = CAMPAIGN, MC_DIR, BKG_DIR, DATA_DIR
    vs4.RESULTS_DIR, vs4.DATA_APPROVAL, vs4.CARD_APPROVAL = RESULTS_DIR, DATA_APPROVAL, spec["card_approval"]


use_inputs()


def what():
    """The channel and plane, for figure titles"""
    return CHANNELS[CHANNEL]["what"]


def working_point():
    """The keyword arguments of the channel's Selection at its working point (BASE and CONFIG)"""
    return dict(vs4.BASE, **{k: v for k, v in vs4.CONFIGS[CONFIG].items() if k != "label"})


# --- safety and the data read ------------------------------------------------------------------
def data_reads():
    """The (set, region) pairs read in data: A to D of the three VRs at the working point"""
    return [(key, r) for key in VR_KEYS for r in range(4)]


def safety_rows(mc, xs=None):
    """The safety rows of every region read, with the union of the regions safe only through the
    S < 1 rule (vr_abcd_4mu_study.safety_row: the group's criteria, worst case over the 96 grid
    points, with the stress test)"""
    xs = xs or pt.theory_xs_fb()
    points = vs4.grid_points(mc[CONFIG]["SR"]["nominal"]["signal"], xs)
    if len(points) != 96:
        raise ValueError(f"{len(points)} grid points, not the 96 of the limit grid")
    rows = [vs4.safety_row(mc, CONFIG, vs4.member_label(k, r), [(k, r)], xs, points)
            for k, r in data_reads()]
    by_events = [row["members"][0] for row in rows if ss.passes(row)
                 and "events" in (row["counting branch"], row["shape branch"])]
    if len(by_events) > 1:
        rows.append(vs4.safety_row(mc, CONFIG, "union of the S < 1 regions",
                                   [tuple(m) for m in by_events], xs, points))
    return rows


def read_vrs(rows):
    """{VR: {region: Shape}} of the data, A to D of PP, PD and DP inside 150-400 GeV, summed over
    the data samples, after every read passed the safety check; never the signal plane"""
    vs4.require_safe(rows, CONFIG, data_reads())
    dt.use_campaign(CAMPAIGN)
    sels = vs4.selections(CONFIG)
    total = {}
    files = ss.list_coffea(DATA_DIR)
    if not files:
        raise FileNotFoundError(f"no .coffea files in {DATA_DIR}")
    for url in files:
        for sample, out in dt.read_coffea(url).items():
            if dt.is_simulation(sample, out):
                raise ValueError(f"{url}: {sample} is simulation, not data")
            for key in VR_KEYS:
                sel = sels[key]
                if not sel.invert_disp or sel.mass_ceiling is None or sel.mass_ceiling > vs4.VR_CEILING:
                    raise RuntimeError(f"{key}: not an approved VR and window")
                got = st.region_shapes_6d(out, vs4.CHANNEL, vs4.PLANE, sample, selection=sel,
                                          allow_data_sr=True, regions=[0, 1, 2, 3])
                if not got:
                    continue
                for r, shape in got.items():
                    if shape.edges[0] < vs4.VR_FLOOR - 1e-9 or shape.edges[-1] > vs4.VR_CEILING + 1e-9:
                        raise RuntimeError(f"{key}: outside the approved window")
                    slot = total.setdefault(key, {})
                    slot[r] = slot[r] + shape if r in slot else shape
    for key, regs in total.items():
        for r, shape in regs.items():
            if not np.allclose(shape.sumw, shape.sumw2):
                raise ValueError(f"{key} {REGIONS[r]}: data with non-unit weights")
    return total


def vr_payload(vrs):
    """The VR read as JSON (the approval recorded, no signal plane)"""
    return {"approved": DATA_APPROVAL, "config": CONFIG,
            "regions": {k: {REGIONS[r]: s.to_dict() for r, s in regs.items()} for k, regs in vrs.items()}}


def vrs_from_payload(payload):
    """Inverse of vr_payload"""
    if "SR" in payload["regions"]:
        raise RuntimeError("signal-plane regions in the VR store")
    return {k: {REGIONS.index(R): st.Shape.from_dict(s) for R, s in regs.items()}
            for k, regs in payload["regions"].items()}


def signal_plane():
    """The systematics study's stored signal plane: data B, C, D per m_LJLJ bin, and the signal in
    every region at 1 fb; stops unless region A of data is marked as never read"""
    with fsspec.open(ss.eos_url(SR_STORE), "rt") as handle:
        store = json.load(handle)
    expected = vs4.selections(CONFIG)["SR"].describe()
    if store["meta"]["selection"] != expected:
        raise RuntimeError(f"{SR_STORE}: selection {store['meta']['selection']!r}, not {expected!r}")
    data = store["data"]
    if not isinstance(data.get("A"), str) or set(data["channels"][vs4.CHANNEL]) != {"B", "C", "D"}:
        raise RuntimeError(f"{SR_STORE}: region A of data is stored: BLINDING")
    if store.get("campaign") != CAMPAIGN:
        raise RuntimeError(f"{SR_STORE}: campaign {store.get('campaign')}, not {CAMPAIGN}")
    for r in "BCD":
        if tuple(data["channels"][vs4.CHANNEL][r]["edges"]) != EDGES:
            raise RuntimeError("the stored signal-plane bins are not the bins of the limits")
    return store


def counts(vrs):
    """{VR: [A, B, C, D]} of the data (iso-|dphi| regions of each VR), with their sum"""
    out = {k: [float(vrs[k][r].sumw.sum()) for r in range(4)] for k in VR_KEYS}
    out["sum"] = [sum(out[k][r] for k in VR_KEYS) for r in range(4)]
    return out


# --- the validation regions --------------------------------------------------------------------
def validation(vrs, mc, registry):
    """The isolation-displacement plane's own factor C/D (PP's isolated over non-isolated count at
    |dphi| >= 2.0) predicting PD and DP: integrated (with the Fisher exact p of the VR's and PP's A
    and B) and per m_LJLJ bin (fu.transfer_closure); A/B flat in m_LJLJ in each VR (exact test);
    one m_LJLJ shape of A+B; the same ratios in the corrected simulation; and, for the comparison,
    the isolation-|dphi| closure (kappa) of each VR"""
    from scipy.stats import fisher_exact  # pylint: disable=import-outside-toplevel
    cnt = counts(vrs)
    a_pp, b_pp = cnt["PP"][0], cnt["PP"][1]
    tf, tf_rel = a_pp / b_pp, math.sqrt(1 / a_pp + 1 / b_pp)
    out = {"counts": cnt, "C": a_pp, "D": b_pp, "factor": tf, "factor_err": tf * tf_rel, "vrs": {}}
    bins = {}
    for key in VR_KEYS:
        a = vrs[key][0].sumw[(np.asarray(vrs[key][0].edges[:-1]) >= vs4.VR_FLOOR)]
        b = vrs[key][1].sumw[(np.asarray(vrs[key][1].edges[:-1]) >= vs4.VR_FLOOR)]
        bins[key] = (np.asarray(a, float), np.asarray(b, float))
    for key in ("PD", "DP"):
        a, b = cnt[key][0], cnt[key][1]
        pred = b * tf
        ratio = (a / b) / tf
        p = float(fisher_exact([[int(a), int(b)], [int(a_pp), int(b_pp)]])[1])
        out["vrs"][key] = {"A": a, "B": b, "pred": pred, "pred_err": pred * math.sqrt(1 / b + tf_rel ** 2),
                           "ratio": ratio, "ratio_err": ratio * math.sqrt(1 / a + 1 / b + tf_rel ** 2),
                           "fisher_p": p,
                           "binned": fu.transfer_closure(bins[key][0], bins[key][1], a_pp, b_pp)}
    out["flat_ab_p"] = {k: vs4.flat_ratio_p(*bins[k]) for k in VR_KEYS}
    out["ab_bins"] = {k: [bins[k][0].tolist(), bins[k][1].tolist()] for k in VR_KEYS}
    out["same_shape_p"] = vs4.same_shape_p([bins[k][0] + bins[k][1] for k in VR_KEYS],
                                           np.random.default_rng(20261124))
    out["kappa"] = {k: vs4.closure(*cnt[k]) for k in VR_KEYS + ("sum",)}
    out["iso_dphi_binned"] = {k: vs4.binned_closure(vrs[k]) for k in VR_KEYS
                              if all(vrs[k][r].sumw.sum() > 0 for r in range(4))}
    sim = {key: vs4.mc_yields(mc, CONFIG, key, registry) for key in ("SR",) + VR_KEYS}
    out["simulation"] = {key: [{"y": sim[key][r]["y"], "neff": sim[key][r]["neff"],
                                "stat": sim[key][r]["stat"]} for r in range(4)] for key in sim}
    out["sim_ratios"] = {key: {name: vs4.mc_ratio(mc, CONFIG, key, registry, *vs4.RATIOS[name])
                               for name in ("A/B", "C/D", "kappa")} for key in ("SR",) + VR_KEYS}
    return out


# --- the predictions ---------------------------------------------------------------------------
def predictions(val, store):
    """The predicted region A per m_LJLJ bin: the isolation-displacement plane (B_i x C/D, C and D
    from PP) and the isolation-|dphi| plane of the systematics study (B_i x sum C / sum D of the
    signal plane), as tf_followup.prediction (the 68% Poisson interval of B_i and the factor's
    uncertainty in quadrature)"""
    b, c, d = (np.asarray(store["data"]["channels"][vs4.CHANNEL][r]["sumw"], float) for r in "BCD")
    return {"iso_disp": fu.prediction(b, val["factor"], val["factor_err"] / val["factor"],
                                      r"ABCD, isolation-displacement, $B_i\,C/D$",
                                      {"B": b.sum(), "C": val["C"], "D": val["D"]}),
            "iso_dphi": fu.prediction(b, c.sum() / d.sum(), math.sqrt(1 / c.sum() + 1 / d.sum()),
                                      r"four-region ABCD, $B_i\,\Sigma C/\Sigma D$",
                                      {"B": b.sum(), "C": c.sum(), "D": d.sum()})}


def merged_edges(pred):
    """The AN's merging of the m_LJLJ bins (from the top, while the merged bin predicts under 0.1
    events) applied to a prediction"""
    edges, a = list(EDGES), list(pred["A"])
    j, total = len(a), 0.0
    while j > 0 and total + a[j - 1] < 0.1:
        total += a[j - 1]
        j -= 1
    if j >= len(a) - 1:
        return [float(e) for e in edges]
    return [float(e) for e in edges[:j + 1]] + [float(edges[-1])]


def signals(store, xs, lxy=fu.REFERENCE_LXY):
    """{bound state mass: region-A signal per bin at the model cross section} at the working point,
    from the systematics study's inputs (CAMPAIGN)"""
    return fu.signals_relaxed(store, xs, lxy)


# --- the cards and the limits ------------------------------------------------------------------
def write_cards(mc, val, store, outdir, registry):
    """The isolation-displacement cards, binned (the 8 m_LJLJ bins) and integrated, for the 48
    hypotheses of the limit grid; C and D from PP (tf_followup.tf_card_binned and
    vr_abcd_4mu_study.tf_card with the PP transfer factor at relaxed displacement)"""
    cnt = {k: val["counts"][k] for k in VR_KEYS}
    b_bins = np.asarray(store["data"]["channels"][vs4.CHANNEL]["B"]["sumw"], float)
    summary = {}
    points = vs4.limit_points(mc)
    for name in ("isodisp_binned", "isodisp_integrated"):
        written, pred = 0, float("nan")
        for point in points:
            if name.endswith("binned"):
                text, pred = fu.tf_card_binned(mc, CONFIG, point, "PP", cnt, b_bins, registry,
                                               empty="zero")
            else:
                text, pred = vs4.tf_card(mc, CONFIG, point, "A/B", "PP", cnt, float(b_bins.sum()), registry)
            text = text.replace("transfer-factor datacard", "isolation-displacement ABCD datacard")
            path = Path(outdir) / name / f"datacard_{CHANNEL}_{point}.txt"
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text)
            written += 1
        summary[name] = (written, pred)
    return summary


def limit_sets(limits_root, xs=None):
    """{set: rows} of the limits compared: the isolation-displacement plane (this run, blinded runs
    only) and the isolation-|dphi| plane of the systematics study (systematics_v3, on EOS)"""
    xs = xs or pt.theory_xs_fb()
    sets = {}
    for d in sorted(Path(limits_root).iterdir()):
        if (d / "limits.csv").exists():
            sets[d.name] = fu._grid(vs4.tf_limit_rows(d, xs), xs)  # pylint: disable=protected-access
    for name in ("integrated", "binned"):
        sets[f"isodphi_{name}"] = fu._grid(  # pylint: disable=protected-access
            pt.as_rows(f"{ss.eos_url(SYST_LIMITS)}/limits_with_{name}/limits.csv", xs), xs)
    return sets


def limit_summary(sets, reference="isodphi_binned"):
    """Exclusions, best limit, and the median ratio to the reference set and to the integrated
    version of the same plane (tf_followup.limit_summary with this study's set names)"""
    ref = {r["signal"]: r["exp"] for r in sets[reference]}
    integrated = {"isodisp_binned": "isodisp_integrated", "isodphi_binned": "isodphi_integrated"}
    out = {}
    for name, rows in sets.items():
        ratio = [r["exp"] / ref[r["signal"]] for r in rows if r["signal"] in ref]
        to_int = float("nan")
        if integrated.get(name) in sets:
            base = {r["signal"]: r["exp"] for r in sets[integrated[name]]}
            to_int = float(np.median([r["exp"] / base[r["signal"]] for r in rows if r["signal"] in base]))
        out[name] = {"n": len(rows), "excluded": int(sum(r["r_theory"] < 1 for r in rows)),
                     "by_mass": {int(m): int(sum(r["r_theory"] < 1 for r in rows if r["m_bound"] == m))
                                 for m in (200.0, 500.0, 800.0, 1000.0)},
                     "best": float(min(r["exp"] for r in rows)),
                     "to_reference": float(np.median(ratio)) if ratio else float("nan"),
                     "to_integrated": to_int,
                     "by_mass_ratio": {int(m): float(np.median([r["exp"] / ref[r["signal"]] for r in rows
                                                                if r["m_bound"] == m and r["signal"] in ref]))
                                       for m in (200.0, 500.0, 800.0, 1000.0)}}
    return out


# --- fit checks ---------------------------------------------------------------------------------
def shape_card(card, outdir, combine):
    """The card as Combine's fake-shape datacard (combineCards.py -S), which FitDiagnostics needs
    for a counting card with several bins ("no category in dataset" otherwise); a card that already
    names its shapes is returned as it is"""
    card = Path(card)
    if any(line.startswith("shapes") for line in card.read_text(encoding="utf-8").splitlines()):
        return card
    out = Path(outdir) / f"{card.stem}_shape.txt"
    out.parent.mkdir(parents=True, exist_ok=True)
    ss.run_logged(ss.rcl.in_combine_release(
        f"cd {out.parent} && combineCards.py {CHANNEL.replace('_', '')}={card.resolve()} -S > {out}",
        combine),
        out.with_suffix(".log"))
    return out


def fit_checks(card, outdir, expected, log_dir=None, ntoys=NTOYS):
    """The checks of the systematics study's notebooks 04 and 05 on one card: signal injection at
    the expected limit and three times it (run_combine_toys.py), the Asimov fit with the signal at
    the expected limit and its correlations (run_combine_pulls.py), and the impacts
    (run_combine_impacts.py)"""
    combine = ss.find_combine()
    if combine is None:
        raise RuntimeError("Combine not found: not on the PATH and no LPC release")
    log_dir = Path(log_dir or outdir)
    log_dir.mkdir(parents=True, exist_ok=True)
    card = shape_card(card, outdir, combine)
    out = {}
    for factor in (1, 3):
        d = Path(outdir) / f"toys_x{factor}"
        ss.run_script("run_combine_toys.py", card, "--outdir", d, "--expect-signal",
                      f"{factor * expected:.6g}", "--toys", ntoys, "-j", "8", combine=combine,
                      log=log_dir / f"toys_x{factor}.log")
        out[f"toys_x{factor}"] = json.loads((d / "toys.json").read_text())
    d = Path(outdir) / "fit"
    ss.run_script("run_combine_pulls.py", card, "--outdir", d, "--expect-signal", f"{expected:.6g}",
                  combine=combine, log=log_dir / "fit.log")
    out["fit"] = json.loads((d / "pulls.json").read_text())
    d = Path(outdir) / "impacts"
    ss.run_script("run_combine_impacts.py", card, "--outdir", d, "--expect-signal", f"{expected:.6g}",
                  "-j", "8", combine=combine, log=log_dir / "impacts.log")
    out["impacts"] = json.loads((d / "impacts.json").read_text())
    return out


def impact_summary(impacts, registry):
    """Impacts relative to the fitted r: the largest of the systematics registry, and the four
    largest of the other parameters (the background's statistics), from run_combine_impacts.py"""
    r = impacts["POIs"][0]["fit"][1]
    rel = {p["name"]: abs(p["impact_r"]) / r for p in impacts["params"]}
    syst = {k: v for k, v in rel.items() if k in registry}
    other = sorted(((k, v) for k, v in rel.items() if k not in registry), key=lambda kv: -kv[1])[:4]
    top = max(syst, key=syst.get) if syst else None
    return {"r": r, "largest_systematic": [top, syst[top]] if top else None, "largest_other": other}


def toy_summary(toys):
    """The numbers of plot_tools.bias_plot for a run_combine_toys.py result: converged fits, mean
    fitted r with its error, the fits stopped at r = 0, the median pull and the half-width of the
    central 68% of the pulls ((r - injected) over the uncertainty on the side of the injected r)"""
    injected = toys["injected"]
    r, lo, hi, status = (np.asarray(toys[k], dtype=float) for k in ("r", "r_lo", "r_hi", "status"))
    ok = status == 0
    with np.errstate(divide="ignore", invalid="ignore"):
        pull = np.where(r < injected, (r - injected) / hi, (r - injected) / lo)
    pull = pull[ok & np.isfinite(pull)]
    q16, q50, q84 = np.percentile(pull, [16, 50, 84]) if pull.size else (float("nan"),) * 3
    n = int(ok.sum())
    return {"injected": injected, "n": n, "n_total": int(len(r)),
            "mean_r": float(r[ok].mean()) if n else float("nan"),
            "mean_r_err": float(r[ok].std() / math.sqrt(max(n, 1))),
            "at_zero": int(np.sum(r[ok] <= 1e-6 * max(injected, 1.0))),
            "median_pull": float(q50), "pull_halfwidth": float((q84 - q16) / 2),
            "beyond4": int(np.sum(np.abs(pull) > 4))}


# --- extending the VRs above 400 GeV, simulation only --------------------------------------------
def high_mass_safety(directory=None, xs=None, floor=400.0, ceiling=600.0):
    """The group's safety verdicts for A to D of PP, PD and DP at floor <= m_LJLJ < ceiling (the
    working point) in the corrected simulation, nominal weights: whether the VRs could be extended
    (the safety review's convention puts PP and PD up to 600 GeV)"""
    xs = xs or pt.theory_xs_fb()
    dt.use_campaign(CAMPAIGN)
    sels = {k: st.Selection(f"{k} {floor:g}-{ceiling:g}", **working_point(), invert_disp=vs4.INVERTED[k],
                            mass_floor=floor, mass_ceiling=ceiling) for k in VR_KEYS}
    sim = {k: {"background": {}, "signal": {}} for k in VR_KEYS}
    for url in vs4.simulation_files(directory or MC_DIR, BKG_DIR):
        name = url.rsplit("/", 1)[-1][:-len(".coffea")]
        info = dt.parse_signal_name(name)
        if info is not None and not vs4.grid_points([name], xs):
            continue
        for sample, o in dt.read_coffea(url).items():
            if not dt.is_simulation(sample, o):
                raise ValueError(f"{url}: {sample} is data; this reads simulation only")
            for k, sel in sels.items():
                regions = vs4._slice(o, sample, sel, "nominal")  # pylint: disable=protected-access
                if regions:
                    sim[k]["background" if info is None else "signal"][sample] = regions
    mc = {"HM": {k: {"nominal": v} for k, v in sim.items()}}
    points = vs4.grid_points(sim["PP"]["signal"], xs)
    rows = [vs4.safety_row(mc, "HM", f"VR {k} {REGIONS[r]}", [(k, r)], xs, points)
            for k in VR_KEYS for r in range(4)]
    by_events = [row["members"][0] for row in rows if ss.passes(row)
                 and "events" in (row["counting branch"], row["shape branch"])]
    if len(by_events) > 1:
        rows.append(vs4.safety_row(mc, "HM", "union of the S < 1 regions",
                                   [tuple(m) for m in by_events], xs, points))
    return rows


# --- figures ---------------------------------------------------------------------------------------
COLOURS = {"iso_disp": "#c67b00", "iso_dphi": "#555555"}
LABELS = {"iso_disp": "isolation-displacement", "iso_dphi": "isolation-$|\\Delta\\phi|$"}


def plot_validation(val, name="id_validation"):
    """Region A of PD and DP in data against B_i x C/D of the isolation-displacement plane, in the
    VRs' m_LJLJ bins, with the ratio below (vr_abcd_4mu_study.fig_binned's layout)"""
    import matplotlib.pyplot as plt  # pylint: disable=import-outside-toplevel
    rc = dict(pt.GRID_RC, **{"font.size": 13, "axes.labelsize": 13, "xtick.labelsize": 11.5,
                             "ytick.labelsize": 11.5})
    edges = np.asarray([150.0, 200.0, 300.0, 400.0])
    centres = 0.5 * (edges[:-1] + edges[1:])
    width = np.diff(edges) / 100.0
    with plt.rc_context(rc):
        fig = plt.figure(figsize=(9.0, 4.5), constrained_layout=True)
        gs = fig.add_gridspec(2, 2, height_ratios=[2.2, 1])
        tops = []
        for col, key in enumerate(("PD", "DP")):
            b = val["vrs"][key]["binned"]
            ax = fig.add_subplot(gs[0, col])
            rax = fig.add_subplot(gs[1, col], sharex=ax)
            tops.append(ax)
            a, pred, err = (np.asarray(b[k]) for k in ("a", "pred", "pred_err"))
            ax.fill_between(np.repeat(edges, 2)[1:-1], np.repeat((pred - err) / width, 2),
                            np.repeat((pred + err) / width, 2), color=COLOURS["iso_disp"], alpha=0.25, lw=0)
            ax.stairs(pred / width, edges, color=COLOURS["iso_disp"], lw=1.8,
                      label=r"prediction $B_i \times C/D$ (C, D from PP)")
            ax.errorbar(centres, a / width, yerr=np.sqrt(a) / width, fmt="o", color="black", ms=5,
                        capsize=2, label="region A, data")
            ax.set_yscale("log")
            ax.set_ylabel("events / 100 GeV" if col == 0 else "")
            ax.set_title(f"VR {key}: " + rf"$\chi^2$/ndf = {b['chi2']:.1f}/{b['ndf']}, p = {b['p_toy']:.2f}",
                         fontsize=12)
            with np.errstate(divide="ignore", invalid="ignore"):
                ratio = np.where(pred > 0, a / pred, np.nan)
                rerr = np.where(pred > 0, np.sqrt(a) / pred, np.nan)
            rax.axhline(1.0, color=COLOURS["iso_disp"], lw=1.4)
            rax.fill_between(np.repeat(edges, 2)[1:-1], np.repeat(1 - err / pred, 2),
                             np.repeat(1 + err / pred, 2), color=COLOURS["iso_disp"], alpha=0.25, lw=0)
            rax.errorbar(centres, ratio, yerr=rerr, fmt="o", color="black", ms=5, capsize=2)
            rax.set_ylim(0, 3.0)
            rax.set_ylabel("A / pred." if col == 0 else "")
            rax.set_xlabel(r"$m_{LJLJ}$ [GeV]")
        handles, labels = tops[0].get_legend_handles_labels()
        fig.legend(handles, labels, frameon=False, fontsize=11.5, ncol=2, loc="upper center",
                   bbox_to_anchor=(0.5, 0.0))
        fig.suptitle(what(), fontsize=13)
        pt.cms_label(tops, fontsize=13, data=True, text="Work in progress")
        return pt.save(fig, FIGURES, name, CAMPAIGN)


def plot_two_backgrounds(preds, name="id_backgrounds"):
    """The two predicted region-A backgrounds on one axis, each with its uncertainty as a bar at the
    bin centre (to the triangle where nothing is predicted)"""
    import matplotlib.pyplot as plt  # pylint: disable=import-outside-toplevel
    floor = 1.5e-2
    markers = {"iso_disp": ("D", 1.04, "-"), "iso_dphi": ("o", 0.96, "--")}
    with plt.rc_context(fu.SLIDE_RC):
        fig, ax = plt.subplots(figsize=(7.6, 4.1), constrained_layout=True)
        for key in ("iso_dphi", "iso_disp"):
            p = preds[key]
            edges, a = np.asarray(p["edges"]), np.asarray(p["A"])
            up, down = np.asarray(p["up"]), np.asarray(p["down"])
            marker, shift, style = markers[key]
            centres = np.sqrt(edges[:-1] * edges[1:]) * shift
            ax.stairs(np.maximum(a, floor), edges, baseline=None, color=COLOURS[key], ls=style, lw=2.4,
                      label=f"ABCD, {LABELS[key]}: {p['total']:.3g} $\\pm$ {p['total_err']:.2g}")
            ax.vlines(centres, np.maximum(a - down, floor), a + up, color=COLOURS[key], lw=2.0)
            ax.plot(centres[a > 0], a[a > 0], marker, color=COLOURS[key], ms=5, ls="")
            ax.plot(centres[a <= 0], (a + up)[a <= 0], "v", color=COLOURS[key], ms=6, ls="")
        fu._mass_axis(ax, edges)  # pylint: disable=protected-access
        ax.set_yscale("log")
        ax.set_ylim(floor, 1e3)
        ax.set_ylabel("predicted events per bin")
        ax.legend(loc="upper right", frameon=False, title=f"predicted region A, {what()}")
        pt.cms_label(ax, data=True, text="Work in progress", fontsize=13)
        return pt.save(fig, FIGURES, name, CAMPAIGN)


def figures(val, preds, sig, sets):
    """Every figure of the deck"""
    title = what().split(",")[0] + r", $m_{Z_d}$ = 1.2 GeV, $L_{xy}$ = 30 cm"
    saved = fu.FIGURES, fu.CAMPAIGN
    fu.FIGURES, fu.CAMPAIGN = FIGURES, CAMPAIGN
    try:
        made = [plot_validation(val, f"{PREFIX}_validation"),
                plot_two_backgrounds(preds, f"{PREFIX}_backgrounds"),
                fu.plot_prediction(preds["iso_disp"], sig, title, f"{PREFIX}_pred_iso_disp"),
                fu.plot_prediction(preds["iso_dphi"], sig, title, f"{PREFIX}_pred_iso_dphi"),
                fu.plot_limit_ratio(sets, f"{PREFIX}_limit_ratio", numerator="isodisp_binned",
                                    reference="isodphi_binned")]
    finally:
        fu.FIGURES, fu.CAMPAIGN = saved
    return made


# --- fragments for the deck ------------------------------------------------------------------------
def _verdict(row):
    return r"\vsafe" if ss.passes(row) else r"\vnotsafe"


def _p(p, sci=False):
    """A p-value for the deck: two decimals, or below 0.005 "<0.01" (sci: its value as m x 10^e)"""
    if p != p or p >= 0.005:
        return f"{p:.2f}"
    if not sci:
        return "$<0.01$"
    mantissa, exponent = f"{p:.0e}".split("e")
    return f"${mantissa}\\times10^{{{int(exponent)}}}$"


def low_mass_selection():
    """The signal plane below 150 GeV at the working point: both legs displaced, the four regions of
    the isolation-|dphi| plane, 0 <= m_LJLJ < 150 GeV (one bin of the abcd6d mass axis)"""
    return st.Selection(f"SR below {LOW_MASS_CEILING:g} GeV {CONFIG}", **working_point(),
                        mass_floor=0.0, mass_ceiling=LOW_MASS_CEILING)


def low_mass_simulation():
    """{"background": ..., "signal": ...} of low_mass_selection in the corrected simulation, nominal
    weights (tf_followup.low_mass_simulation)"""
    return fu.low_mass_simulation(directory=MC_DIR, campaign=CAMPAIGN, selection=low_mass_selection(),
                                  background_directory=BKG_DIR)


def low_mass_safety(xs=None, sim=None):
    """The group's safety verdicts for A to D of the signal plane below 150 GeV (low_mass_selection)
    in the corrected simulation, worst case over the 96 grid points, with the stress test, and the
    union of the regions safe only through S < 1 (vr_abcd_4mu_study.safety_row)"""
    xs = xs or pt.theory_xs_fb()
    sim = sim or low_mass_simulation()
    points = vs4.grid_points(sim["signal"], xs)
    if len(points) != 96:
        raise ValueError(f"{len(points)} grid points, not the 96 of the limit grid")
    mc = {"LM": {"LM": {"nominal": sim}}}
    rows = [vs4.safety_row(mc, "LM", f"below 150 GeV {REGIONS[r]}", [("LM", r)], xs, points)
            for r in range(4)]
    by_events = [row["members"][0] for row in rows if ss.passes(row)
                 and "events" in (row["counting branch"], row["shape branch"])]
    if len(by_events) > 1:
        rows.append(vs4.safety_row(mc, "LM", "union of the S < 1 regions",
                                   [tuple(m) for m in by_events], xs, points))
    return rows


def read_low_mass(rows):
    """{region: Shape} of the data in A to D of the channel's signal plane below 150 GeV
    (low_mass_selection), summed over the data samples, after every region passed the safety check
    (rows of low_mass_safety); stops at anything at or above 150 GeV, and in a channel or round
    without an approved read (LOW_MASS_APPROVAL)"""
    if CHANNEL not in LOW_MASS_APPROVAL or ROUND != "v4":
        raise RuntimeError(f"the signal plane below 150 GeV is not approved for {CHANNEL} on {ROUND}")
    reads = [("LM", r) for r in range(4)]
    refused = [vs4.member_label(*m) for m in reads if m not in set(vs4.readable(rows, "LM"))]
    if refused:
        raise RuntimeError(f"not safe to read in data: {refused}")
    sel = low_mass_selection()
    if sel.invert_disp or sel.mass_floor != 0.0 or sel.mass_ceiling != LOW_MASS_CEILING:
        raise RuntimeError("not the approved region below 150 GeV: BLINDING")
    dt.use_campaign(CAMPAIGN)
    total = {}
    files = ss.list_coffea(DATA_DIR)
    if not files:
        raise FileNotFoundError(f"no .coffea files in {DATA_DIR}")
    for url in files:
        for sample, out in dt.read_coffea(url).items():
            if dt.is_simulation(sample, out):
                raise ValueError(f"{url}: {sample} is simulation, not data")
            got = st.region_shapes_6d(out, CHANNEL, vs4.PLANE, sample, selection=sel,
                                      allow_data_sr=True, regions=[0, 1, 2, 3])
            for r, shape in (got or {}).items():
                if shape.edges[0] < -1e-9 or shape.edges[-1] > LOW_MASS_CEILING + 1e-9:
                    raise RuntimeError("m_LJLJ at or above 150 GeV sliced: BLINDING")
                total[r] = total[r] + shape if r in total else shape
    for r, shape in total.items():
        if not np.allclose(shape.sumw, shape.sumw2):
            raise ValueError(f"below 150 GeV {REGIONS[r]}: data with non-unit weights")
    return total


def low_mass_payload(low):
    """The read below 150 GeV as JSON, with its approval"""
    return {"approved": LOW_MASS_APPROVAL[CHANNEL], "selection": low_mass_selection().describe(),
            "regions": {REGIONS[r]: s.to_dict() for r, s in low.items()}}


def low_mass_closure(low, val, sim):
    """The closure of both planes in the signal plane below 150 GeV (both legs displaced, as region
    A): the isolation-displacement plane predicts A from B with C/D of PP at 150-400 GeV, the factor
    of its prediction (and the Fisher exact p of the 2x2 table of A, B against C, D); the
    isolation-|dphi| plane predicts A from B x C/D of the same low-mass plane (kappa = AD/BC,
    vr_abcd_4mu_study.closure); and the same ratios in the corrected simulation"""
    from scipy.stats import fisher_exact  # pylint: disable=import-outside-toplevel
    a, b, c, d = (float(low[r].sumw.sum()) for r in range(4))
    tf, tf_rel = val["factor"], val["factor_err"] / val["factor"]
    pred = b * tf
    out = {"counts": [a, b, c, d],
           "iso_disp": {"A": a, "B": b, "factor": tf, "factor_err": val["factor_err"], "pred": pred,
                        "pred_err": pred * math.sqrt(1 / b + tf_rel ** 2) if b > 0 else float("nan"),
                        "ratio": a / pred if pred > 0 else float("nan"),
                        "ratio_err": (a / pred) * math.sqrt(1 / a + 1 / b + tf_rel ** 2)
                        if a > 0 and pred > 0 else float("nan"),
                        "fisher_p": float(fisher_exact([[int(a), int(b)], [int(val["C"]), int(val["D"])]])[1])},
           "iso_dphi": vs4.closure(a, b, c, d)}
    out["iso_dphi"]["pred"] = b * c / d if d > 0 else float("nan")
    out["iso_dphi"]["pred_err"] = (out["iso_dphi"]["pred"] * math.sqrt(1 / b + 1 / c + 1 / d)
                                   if min(b, c, d) > 0 else float("nan"))
    kappa, kappa_err = (vs4._value(t) for t in out["iso_dphi"]["kappa"])  # pylint: disable=protected-access
    out["iso_dphi"]["pull"] = (kappa - 1) / kappa_err
    # with the 20% per-bin shape uncertainty of the isolation-|dphi| binned cards on the prediction
    out["iso_dphi"]["pull_shape"] = (kappa - 1) / math.hypot(kappa_err, SHAPE_SYS * kappa)
    y, w2 = zip(*[(float(w.sum()), float(v.sum())) for w, v in (vs4.totals(sim["background"], r) for r in range(4))])
    out["simulation"] = {"y": list(y), "neff": [yy * yy / vv if vv > 0 else 0.0 for yy, vv in zip(y, w2)],
                         "A/B": y[0] / y[1] if y[1] > 0 else float("nan"),
                         "kappa": y[0] * y[3] / (y[1] * y[2]) if y[1] * y[2] > 0 else float("nan")}
    return out


def write_fragments(rows, val, preds, lim, fits, high, sig, low=None):
    """The fragments of slides_iso_disp/iso_disp.tex (prefix id_) and its numbers (id_numbers.tex)"""
    SLIDES.mkdir(parents=True, exist_ok=True)
    pm, num, num2 = vs4.pm, vs4.num, vs4.num2
    frag, macros = {}, {}
    if low:
        frag["id_low_mass.tex"] = [
            f"    {r['region'].replace('below 150 GeV ', '')} & {num(r['B'])} ({r['neff']:.1f}) & {num(r['S'])} & "
            f"{100 * r['contam']:.1f} & {r['worst point'].replace('_', ' ')} & {_verdict(r)} \\\\" for r in low]
        macros["idLowMaxS"] = num(max(r["S"] for r in low))
    # the safety check of the reads
    frag["id_safety.tex"] = [
        f"    {r['region']} & {num(r['B'])} ({r['neff']:.1f}) & {num(r['S'])} & {100 * r['contam']:.1f} & "
        f"{r['z']:.2f} & {r['z_binned_all']:.2f} & {_verdict(r)} \\\\" for r in rows]
    regions = [r for r in rows if r["region"] != "union of the S < 1 regions"]
    top = max(regions, key=lambda r: r["S"])
    macros.update({"idSafeN": str(len(regions)), "idSafeMaxS": num(top["S"]), "idSafeMaxWhere": top["region"],
                   "idSafeAll": "yes" if all(ss.passes(r) for r in rows) else "no"})
    # the VR counts in data and simulation
    cnt, sim = val["counts"], val["simulation"]
    lines = []
    for key in VR_KEYS:
        d = cnt[key]
        lines.append(f"    {key} & " + " & ".join(f"{x:.0f}" for x in d) + " & "
                     + " & ".join(f"{num(m['y'])} ({m['neff']:.1f})" for m in sim[key]) + " \\\\")
    frag["id_counts.tex"] = lines
    # the validation: C/D predicting PD and DP
    lines = []
    for key in ("PD", "DP"):
        e = val["vrs"][key]
        b = e["binned"]
        lines.append(f"    {key} & {e['B']:.0f} & {pm(e['pred'], e['pred_err'])} & {e['A']:.0f} & "
                     f"{pm(e['ratio'], e['ratio_err'])} & {_p(e['fisher_p'])} & "
                     + "/".join(f"{x:.0f}" for x in b["a"]) + " & " + "/".join(f"{x:.1f}" for x in b["pred"])
                     + f" & {b['chi2']:.1f}/{b['ndf']} & {_p(b['p_toy'])} \\\\")
        macros[f"idRatio{key}"] = pm(e["ratio"], e["ratio_err"])
        macros[f"idFisher{key}"] = _p(e["fisher_p"], sci=True)
        macros[f"idBinP{key}"] = _p(b["p_toy"])
    frag["id_validation.tex"] = lines
    macros["idFactor"] = pm(val["factor"], val["factor_err"])
    macros["idC"], macros["idD"] = f"{val['C']:.0f}", f"{val['D']:.0f}"
    # A/B per bin in each VR, and the flatness tests
    lines = []
    for key in VR_KEYS:
        a, b = val["ab_bins"][key]
        lines.append(f"    {key} & " + " & ".join(f"{x:.0f}/{y:.0f}" for x, y in zip(a, b))
                     + f" & {pm(*[vs4._value(t) for t in val['kappa'][key]['A/B']])} & {_p(val['flat_ab_p'][key])} \\\\")  # pylint: disable=protected-access
    frag["id_flat.tex"] = lines
    macros["idShapeP"] = _p(val["same_shape_p"])
    for key in VR_KEYS:
        macros[f"idFlatP{key}"] = _p(val["flat_ab_p"][key])
    # the isolation-|dphi| closure on the same VRs
    lines = []
    for key in VR_KEYS + ("sum",):
        c = val["kappa"][key]
        b = val["iso_dphi_binned"].get(key)
        lines.append(f"    {vs4.NAMES[key]} & " + " & ".join(f"{x:.0f}" for x in cnt[key]) + " & "
                     f"{pm(*[vs4._value(t) for t in c['A/B']])} & {pm(*[vs4._value(t) for t in c['C/D']])} & "  # pylint: disable=protected-access
                     f"{pm(*[vs4._value(t) for t in c['kappa']])} & {_p(c['fisher_p'])} & "  # pylint: disable=protected-access
                     + (f"{b['chi2']:.1f}/{b['ndf']}, {_p(b['p_toy'])}" if b else "--") + " \\\\")
        macros[f"idKappa{key}"] = pm(*[vs4._value(t) for t in c["kappa"]])  # pylint: disable=protected-access
    frag["id_isodphi_closure.tex"] = lines
    # the simulation's ratios against the data's
    lines = []
    for key in VR_KEYS:
        rat = val["sim_ratios"][key]
        cells = []
        for name in ("A/B", "C/D"):
            v, s, sy = (vs4._value(t) for t in rat[name])  # pylint: disable=protected-access
            cells.append(f"{pm(*[vs4._value(t) for t in val['kappa'][key][name]])} & "  # pylint: disable=protected-access
                         + (f"{num2(v)} $\\pm$ {num2(math.hypot(s, sy))}" if v == v else "--"))
        lines.append(f"    {key} & " + " & ".join(cells) + " \\\\")
    frag["id_sim.tex"] = lines
    # the predictions per bin
    def per_bin(p):
        out = []
        for a, lo, hi, b in zip(p["A"], p["down"], p["up"], p["B"]):
            out.append(f"${num(a)}^{{+{num2(hi)}}}_{{-{num2(lo)}}}$" if b > 0 else f"$0^{{+{num2(hi)}}}$")
        return out
    p0 = preds["iso_disp"]
    frag["id_pred.tex"] = [
        "    B (data) & " + " & ".join(f"{b:.0f}" for b in p0["B"]) + f" & {sum(p0['B']):.0f} \\\\",
        "    A, isolation-displacement & " + " & ".join(per_bin(p0)) + f" & {num(p0['total'])} \\\\",
        "    A, isolation-$|\\Delta\\phi|$ & " + " & ".join(per_bin(preds["iso_dphi"]))
        + f" & {num(preds['iso_dphi']['total'])} \\\\"]
    for key, p in preds.items():
        k = key.replace("_", "")
        macros[f"idPred{k}"] = pm(p["total"], p["total_err"])
        macros[f"idRel{k}"] = f"{100 * p['total_rel']:.0f}\\%"
        macros[f"idFactor{k}"] = pm(p["factor"], p["factor"] * p["factor_rel"])
        macros[f"idMerged{k}"] = ", ".join(f"{e:g}" for e in merged_edges(p))
    # signal per bin at the reference point (m_Zd 1.2 GeV, 30 cm)
    frag["id_signal.tex"] = [f"    signal, {m} GeV & " + " & ".join(f"{x:.2f}" for x in sig[m])
                             + f" & {sig[m].sum():.3g} \\\\" for m in (500, 800) if m in sig]
    # limits
    names = {"isodisp_integrated": "isolation-displacement, integrated",
             "isodisp_binned": "isolation-displacement, 8 bins",
             "isodphi_integrated": "isolation-$|\\Delta\\phi|$, integrated",
             "isodphi_binned": "isolation-$|\\Delta\\phi|$, 8 bins"}
    lines = []
    for key, label in names.items():
        e = lim[key]
        lines.append(f"    {label} & {e['excluded']}/{e['n']} & "
                     + " & ".join(str(e["by_mass"][m]) for m in (200, 500, 800, 1000))
                     + f" & {num(e['best'])} & {e['to_reference']:.2f} \\\\")
        k = key.replace("_", "")
        macros[f"idExcl{k}"] = f"{e['excluded']}/{e['n']}"
        macros[f"idBest{k}"] = num(e["best"])
        macros[f"idToRef{k}"] = f"{e['to_reference']:.2f}"
        for m in (200, 500, 800, 1000):
            macros[f"idMass{k}{['two', 'five', 'eight', 'thousand'][(200, 500, 800, 1000).index(m)]}"] = \
                f"{e['by_mass_ratio'][m]:.2f}"
    frag["id_limits.tex"] = lines
    # fit checks
    labels = {"isodisp_binned": ("displacement", "8 bins"),
              "isodisp_integrated": ("displacement", "integrated"),
              "isodphi_binned": ("$|\\Delta\\phi|$", "8 bins"),
              "isodphi_integrated": ("$|\\Delta\\phi|$", "integrated")}
    lines = []
    for key, (plane, card) in labels.items():
        e = fits.get(key)
        if not e:
            continue
        for factor in (1, 3):
            t = e[f"toys_x{factor}"]
            first = (f"\\multirow{{2}}{{*}}{{{plane}}} & \\multirow{{2}}{{*}}{{{card}}}" if factor == 1
                     else " & ")
            lines.append(f"    {first} & {num(t['injected'])} ({factor}$\\times$) & {t['n']}/{t['n_total']} & "
                         f"{pm(t['mean_r'], t['mean_r_err'])} & {t['at_zero']} & {t['median_pull']:.2f} & "
                         f"{t['pull_halfwidth']:.2f} \\\\")
            k = key.replace("_", "") + ("one" if factor == 1 else "three")
            macros[f"idFitConv{k}"] = f"{t['n']}/{t['n_total']}"
            macros[f"idFitBias{k}"] = (f"${100 * (t['mean_r'] / t['injected'] - 1):+.1f} \\pm "
                                       f"{100 * t['mean_r_err'] / t['injected']:.1f}\\%$")
        lines.append("    \\midrule")
    frag["id_fit.tex"] = lines[:-1]
    # the VRs above 400 GeV, simulation only: region A in full, B, C, D as verdicts
    lines = []
    for window, wrows in high.items():
        by = {r["region"]: r for r in wrows}
        for key in VR_KEYS:
            a = by[f"VR {key} A"]
            point = pt.parse_point(a["worst point"]) or {}
            where = (f"{int(point.get('m_bound', 0))} GeV, {point.get('mzd', 0):g} GeV, "
                     f"{int(point.get('lxy', 0))} cm") if point else a["worst point"]
            rest = ", ".join(_verdict(by[f"VR {key} {R}"]) for R in "BCD")
            lines.append(f"    {window} & {key} & {num(a['B'])} ({a['neff']:.1f}) & {num(a['S'])} & {where} & "
                         f"{_verdict(a)} & {rest} \\\\")
        lines.append("    \\midrule")
    frag["id_high_mass.tex"] = lines[:-1]
    worst = {w: max((r for r in wrows if r["region"].endswith(" A")), key=lambda r: r["S"])
             for w, wrows in high.items()}
    for w, r in worst.items():
        macros[f"idHighS{'low' if w.startswith('400') else 'high'}"] = num(r["S"])
    # impacts
    for key, e in fits.items():
        imp = e.get("impacts")
        if not imp:
            continue
        k = key.replace("_", "")
        if imp["largest_systematic"]:
            macros[f"idImpSyst{k}"] = f"{100 * imp['largest_systematic'][1]:.1f}\\%"
        if imp["largest_other"]:
            macros[f"idImpTop{k}"] = f"{100 * imp['largest_other'][0][1]:.0f}\\%"
    return _write(frag, macros)


def _write(frag, macros):
    """Write the fragments and the macros (built with the names of iso_disp.tex, prefix id) under the
    prefix of this channel and round (PREFIX); the macros go into <PREFIX>_numbers.tex, replacing
    those of the same name and keeping the others (write_fragments and write_closure_fragments
    share the file)"""
    SLIDES.mkdir(parents=True, exist_ok=True)
    names = []
    for name, lines in frag.items():
        names.append(name.replace("id_", f"{PREFIX}_", 1))
        (SLIDES / names[-1]).write_text("\n".join(lines) + "\n")
    path = SLIDES / f"{PREFIX}_numbers.tex"
    lines = {}   # {"\newcommand{\<name>": line}
    if path.exists():
        for line in path.read_text().splitlines():
            lines[line.split("}", 1)[0]] = line
    for key, value in macros.items():
        line = f"\\newcommand{{\\{PREFIX}{key[2:]}}}{{{value}}}"
        lines[line.split("}", 1)[0]] = line
    path.write_text("".join(f"{line}\n" for line in lines.values()))
    return sorted(names)


def write_closure_fragments(low_rows, closure):
    """The fragments of the closure test below 150 GeV (<PREFIX>_low_mass_read.tex: the safety rows;
    <PREFIX>_closure.tex: both planes in data and simulation) and their macros"""
    pm, num = vs4.pm, vs4.num
    frag = {"id_low_mass_read.tex": [
        f"    {r['region'].replace('below 150 GeV ', '')} & {num(r['B'])} ({r['neff']:.1f}) & {num(r['S'])} & "
        f"{100 * r['contam']:.2f} & {r['z']:.2f} & {_verdict(r)} \\\\" for r in low_rows]}
    a, b, c, d = closure["counts"]
    e, f, sim = closure["iso_disp"], closure["iso_dphi"], closure["simulation"]
    frag["id_closure.tex"] = [
        f"    isolation-displacement & {b:.0f} & C/D of PP = {pm(e['factor'], e['factor_err'])} & "
        f"{pm(e['pred'], e['pred_err'])} & {a:.0f} & {pm(e['ratio'], e['ratio_err'])} & {_p(e['fisher_p'])} \\\\",
        f"    isolation-$|\\Delta\\phi|$ & {b:.0f} & C/D = {c:.0f}/{d:.0f} & {pm(f['pred'], f['pred_err'])} & "
        f"{a:.0f} & {pm(*[vs4._value(t) for t in f['kappa']])} & {_p(f['fisher_p'])} \\\\"]  # pylint: disable=protected-access
    frag["id_closure_counts.tex"] = [
        "    data & " + " & ".join(f"{x:.0f}" for x in closure["counts"]) + " \\\\",
        "    simulation & " + " & ".join(f"{num(y)} ({n:.1f})" for y, n in zip(sim["y"], sim["neff"])) + " \\\\"]
    macros = {"idLowReadMaxS": num(max(r["S"] for r in low_rows)),
              "idLowReadSafe": "yes" if all(ss.passes(r) for r in low_rows) else "no",
              "idLowA": f"{a:.0f}", "idLowB": f"{b:.0f}", "idLowC": f"{c:.0f}", "idLowD": f"{d:.0f}",
              "idLowPredDisp": pm(e["pred"], e["pred_err"]), "idLowRatioDisp": pm(e["ratio"], e["ratio_err"]),
              "idLowFisherDisp": _p(e["fisher_p"], sci=True),
              "idLowPredDphi": pm(f["pred"], f["pred_err"]),
              "idLowKappa": pm(*[vs4._value(t) for t in f["kappa"]]),  # pylint: disable=protected-access
              "idLowFisherDphi": _p(f["fisher_p"], sci=True),
              "idLowPullDphi": f"{f['pull']:+.1f}", "idLowPullDphiShape": f"{f['pull_shape']:+.1f}",
              "idLowPullDisp": f"{(e['ratio'] - 1) / e['ratio_err']:+.1f}"}
    return _write(frag, macros)


# --- the isolation-|dphi| cards of the systematics study, and the outputs on EOS ------------------
def fetch_isodphi_card(method, dest, point=None):
    """Copy the systematics study's isolation-|dphi| card of one point (FIT_POINT by default;
    method "binned" or "integrated", with corrections and systematics) and its workspace into dest;
    returns the card"""
    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    point = point or FIT_POINT
    source = f"{ss.eos_url(SYST_LIMITS)}/cards_with_{method}"
    for name in (f"datacard_shape_{CHANNEL}_{point}.txt", f"param_ws_{CHANNEL}.root"):
        with fsspec.open(f"{source}/{name}", "rb") as src, open(dest / name, "wb") as out:
            out.write(src.read())
    return dest / f"datacard_shape_{CHANNEL}_{point}.txt"


def store_outputs(work, summary):
    """Upload the work directory (cards, limits, fit checks, logs) and the summary to EOS"""
    path = Path(work) / "iso_disp_summary.json"
    path.write_text(json.dumps(vs4.jsonable(summary), indent=1))
    ss.upload(str(work), RESULTS_DIR)
    return ss.eos_url(RESULTS_DIR)


# --- across the channels and rounds: the summary deck (iso_disp_summary.ipynb) --------------------
# which legs are prompt in each set, as the deck names them
LEGS = {"SR_4mu": {"PP": "both prompt", "PD": "leading prompt", "DP": "subleading prompt",
                   "SR": "both displaced"},
        "SR_2mu2e": {"PP": "both prompt", "PD": "muon-type prompt", "DP": "egamma-type prompt",
                     "SR": "both displaced"}}


def stored_vrs():
    """The VR data this channel's run read (data_vrs.json of RESULTS_DIR)"""
    return vrs_from_payload(vs4.read_json("data_vrs.json", RESULTS_DIR))


def _ratio_entry(iso, non, ref):
    """The isolation ratio iso/non with its Poisson error, and, against a reference (iso, non),
    the ratio of the two with its error and the Fisher exact p of the 2x2 table"""
    from scipy.stats import fisher_exact  # pylint: disable=import-outside-toplevel
    nan = float("nan")
    ratio = iso / non if non > 0 else nan
    entry = {"iso": iso, "non": non, "ratio": ratio,
             "err": ratio * math.sqrt(1 / iso + 1 / non) if iso > 0 and non > 0 else nan}
    if ref is not None:
        r_iso, r_non = ref
        to_ref = ratio / (r_iso / r_non)
        entry.update(to_pp=to_ref,
                     to_pp_err=to_ref * math.sqrt(1 / iso + 1 / non + 1 / r_iso + 1 / r_non)
                     if min(iso, non, r_iso, r_non) > 0 else nan,
                     fisher_p=float(fisher_exact([[int(iso), int(non)], [int(r_iso), int(r_non)]])[1]))
    return entry


def isolation_ratios(vrs, store):
    """The isolation ratio of the plane's muon-type LJ (isolated over non-isolated count) in each
    combination of prompt and displaced legs, in data: at the signal side of |dphi| (A/B of PP, PD
    and DP; the signal plane's is its region A, never read) and at the control side (C/D of PP, PD,
    DP and of the signal plane, from the systematics study's inputs), each against PP's on the
    same side (_ratio_entry)"""
    cnt = counts(vrs)
    plane = store["data"]["channels"][CHANNEL]
    sides = {k: {"high": (cnt[k][0], cnt[k][1]), "low": (cnt[k][2], cnt[k][3])} for k in VR_KEYS}
    sides["SR"] = {"low": tuple(float(np.sum(plane[r]["sumw"])) for r in "CD")}
    return {k: {side: _ratio_entry(*n, None if k == "PP" else sides["PP"][side])
                for side, n in s.items()} for k, s in sides.items()}


def signal_change(xs=None):
    """The region-A signal of this round's inputs over that of v3, on the channel's limit grid
    (the systematics study's inputs, signal at 1 fb): median, range, and median per L_xy"""
    xs = xs or pt.theory_xs_fb()

    def load(path):
        with fsspec.open(ss.eos_url(path), "rt") as handle:
            return json.load(handle)
    new, old = load(SR_STORE), load(f"{INPUTS['v3']['limits']}/inputs/with/shapes_{CHANNEL}.json")
    ratio = {}
    for s, regs in new["signal"].items():
        q = pt.parse_point(s)
        if (not q or q["fs"] != vs4.FINAL_STATE[CHANNEL] or q["lxy"] < 3.0 or s not in xs
                or s not in old["signal"]):
            continue
        before = sum(old["signal"][s][CHANNEL]["0"]["sumw"])
        if before > 0:
            ratio[s] = sum(regs[CHANNEL]["0"]["sumw"]) / before
    values = np.array(list(ratio.values()))
    by_lxy = {}
    for s, x in ratio.items():
        by_lxy.setdefault(int(pt.parse_point(s)["lxy"]), []).append(x)
    return {"n": len(values), "median": float(np.median(values)), "min": float(values.min()),
            "max": float(values.max()), "by_lxy": {k: float(np.median(x)) for k, x in sorted(by_lxy.items())}}


def limit_rows(inputs, name, xs):
    """The blinded expected-limit rows of one set (isodisp_binned, isodisp_integrated: this study;
    isodphi_binned, isodphi_integrated: the systematics study) of one round of inputs, from EOS"""
    inp = INPUTS[inputs]
    if name.startswith("isodisp"):
        base = inp["results"] if inputs == "v3" else f"{inp['results']}/{CHANNEL}"
        path = f"{base}/limits/{name}/limits.csv"
    else:
        path = f"{inp['limits']}/limits_with_{name.split('_', 1)[1]}/limits.csv"
    return fu._grid(pt.as_rows(ss.eos_url(path), xs), xs)  # pylint: disable=protected-access


def limit_change(xs=None):
    """4mu: the expected limits of this round over those of v3, hypothesis by hypothesis (median,
    range), for both planes, binned and integrated"""
    if CHANNEL != "SR_4mu":
        raise RuntimeError("only 4mu was run on the v3 inputs")
    xs = xs or pt.theory_xs_fb()
    out = {}
    for name in ("isodisp_binned", "isodisp_integrated", "isodphi_binned", "isodphi_integrated"):
        new = {r["signal"]: r["exp"] for r in limit_rows(ROUND, name, xs)}
        old = {r["signal"]: r["exp"] for r in limit_rows("v3", name, xs)}
        q = np.array([new[s] / old[s] for s in new if s in old])
        out[name] = {"n": len(q), "median": float(np.median(q)), "min": float(q.min()), "max": float(q.max())}
    return out


def write_summary_fragments(ratios, sig, lim=None):
    """The fragments of the summary deck built across rounds: <PREFIX>_iso_ratios.tex (the isolation
    ratio per combination of prompt and displaced legs) and the macros of the signal's and the
    limits' change from v3"""
    pm = vs4.pm
    lines = []
    for key in ("PP", "PD", "DP", "SR"):
        cells = []
        for side in ("high", "low"):
            e = ratios[key].get(side)
            if e is None:
                cells.append("\\multicolumn{3}{c}{region A: never read}")
            elif key == "PP":
                cells.append(f"{pm(e['ratio'], e['err'])} ({e['iso']:.0f}/{e['non']:.0f}) & -- & --")
            else:
                cells.append(f"{pm(e['ratio'], e['err'])} ({e['iso']:.0f}/{e['non']:.0f}) & "
                             f"{pm(e['to_pp'], e['to_pp_err'])} & {_p(e['fisher_p'], sci=True)}")
        name = "signal plane" if key == "SR" else key
        lines.append(f"    {name} ({LEGS[CHANNEL][key]}) & " + " & ".join(cells) + " \\\\")
    macros = {"idSigChange": f"{sig['median']:.2f}", "idSigChangeMin": f"{sig['min']:.2f}",
              "idSigChangeMax": f"{sig['max']:.2f}"}
    for lxy, value in sig["by_lxy"].items():
        macros[f"idSigChangeL{['three', 'thirty', 'onefifty', 'threehundred'][(3, 30, 150, 300).index(lxy)]}"] = f"{value:.2f}"
    for key, side in (("PD", "high"), ("DP", "high"), ("PD", "low"), ("DP", "low"), ("SR", "low")):
        e = ratios[key][side]
        tag = f"{key}{'' if side == 'high' else 'low'}"
        macros[f"idIsoRatio{tag}"] = pm(e["to_pp"], e["to_pp_err"])
        macros[f"idIsoFisher{tag}"] = _p(e["fisher_p"], sci=True)
        macros[f"idIso{tag}"] = pm(e["ratio"], e["err"])
    for side in ("high", "low"):
        e = ratios["PP"][side]
        macros[f"idIsoPP{'' if side == 'high' else 'low'}"] = pm(e["ratio"], e["err"])
    for name, e in (lim or {}).items():
        k = name.replace("_", "")
        macros[f"idLimChange{k}"] = f"{e['median']:.2f}"
        macros[f"idLimChangeMin{k}"] = f"{e['min']:.2f}"
        macros[f"idLimChangeMax{k}"] = f"{e['max']:.2f}"
    return _write({"id_iso_ratios.tex": lines}, macros)


def plot_isolation_ratios(by_channel, name="isolation_ratios"):
    """The isolation ratio per combination of prompt and displaced legs (isolation_ratios), one
    panel per channel: at the signal side of |dphi| (filled) and at its control side (open), each
    as a point with its Poisson error; PP's value on each side as a dashed line"""
    import matplotlib.pyplot as plt  # pylint: disable=import-outside-toplevel
    keys = ("PP", "PD", "DP", "SR")
    titles = {"SR_4mu": r"4Mu, relaxed, $|\Delta\phi|$ 2.0", "SR_2mu2e": r"2Mu2E, $|\Delta\phi|$ 2.6 (control 2.4)"}
    with plt.rc_context(fu.SLIDE_RC):
        fig, axes = plt.subplots(1, len(by_channel), figsize=(9.0, 4.6), constrained_layout=True,
                                 squeeze=False)
        for ax, (channel, ratios) in zip(axes[0], by_channel.items()):
            for side, style, shift, label in (("high", "o", -0.08, r"signal side of $|\Delta\phi|$ (A/B)"),
                                              ("low", "s", 0.08, r"control side of $|\Delta\phi|$ (C/D)")):
                points = [(i + shift, ratios[k][side]["ratio"], ratios[k][side]["err"])
                          for i, k in enumerate(keys) if side in ratios[k]]
                colour = COLOURS["iso_disp"] if side == "high" else COLOURS["iso_dphi"]
                ax.errorbar(*zip(*points), fmt=style, color=colour, ms=7, capsize=3, lw=1.6,
                            mfc=colour if side == "high" else "white", label=label)
                ax.axhline(ratios["PP"][side]["ratio"], color=colour, lw=1.0, ls="--")
            ax.set_ylim(0, None)
            ax.text(3 - 0.08, 0.04 * ax.get_ylim()[1], "A: never read", ha="center", fontsize=10,
                    color=COLOURS["iso_disp"])
            ax.set_xticks(range(len(keys)), [f"{'signal plane' if k == 'SR' else k}\n"
                                             + LEGS[channel][k].replace(" ", "\n") for k in keys], fontsize=10)
            ax.set_xlim(-0.5, len(keys) - 0.5)
            ax.set_ylabel("isolated / non-isolated")
            ax.set_title(titles[channel])
        handles, labels = axes[0][0].get_legend_handles_labels()
        fig.legend(handles, labels, loc="outside lower center", ncol=2, frameon=False, fontsize=12)
        pt.cms_label(list(axes[0]), data=True, text="Work in progress", fontsize=13)
        return pt.save(fig, FIGURES, name, CAMPAIGN)


def closure_tests(summary):
    """4mu: the three tests of C/D of PP (PD, DP, and the signal plane below 150 GeV), each the
    observed over the predicted isolated count, taken together: chi2 of the ratios against one with
    their covariance (independent counts, and the common factor's relative variance on every pair)
    and its p; summary is the channel run's iso_disp_summary.json"""
    from scipy.stats import chi2 as chi2_dist  # pylint: disable=import-outside-toplevel
    val, low = summary["validation"], summary["closure"]["iso_disp"]
    names = ["PD", "DP", "below 150 GeV"]
    entries = [val["vrs"]["PD"], val["vrs"]["DP"], low]
    ratio = np.array([e["ratio"] for e in entries])
    common = (val["factor_err"] / val["factor"]) ** 2
    own = np.array([e["ratio_err"] ** 2 for e in entries]) - ratio ** 2 * common
    cov = np.outer(ratio, ratio) * common + np.diag(own)
    resid = ratio - 1.0
    chi2 = float(resid @ np.linalg.solve(cov, resid))
    return {"names": names, "ratio": ratio.tolist(), "err": np.sqrt(np.diag(cov)).tolist(),
            "chi2": chi2, "ndf": len(names), "p": float(chi2_dist.sf(chi2, len(names)))}


def shape_uncertainty_closure(vrs, rel=0.2):
    """The isolation-|dphi| closure of each VR bin by bin (vr_abcd_4mu_study.binned_closure: region A
    against B_i sum C / sum D) with an uncorrelated relative uncertainty rel of the prediction added
    in every bin (the size of the per-bin shape uncertainty of the isolation-|dphi| cards): chi2,
    bins and the chi2-distribution p, with and without it"""
    from scipy.stats import chi2 as chi2_dist  # pylint: disable=import-outside-toplevel
    out = {}
    for key in VR_KEYS:
        shapes = vrs[key]
        if not all(shapes[r].sumw.sum() > 0 for r in range(4)):
            continue
        a, b, c, d = (shapes[r] for r in range(4))
        tf = c.sumw.sum() / d.sumw.sum()
        pred = b.sumw * tf
        stat = (np.diag(b.sumw2 * tf ** 2) + np.outer(pred, pred) * (1 / c.sumw.sum() + 1 / d.sumw.sum())
                + np.diag(a.sumw2))
        row = {}
        for label, extra in (("without", 0.0), ("with", rel)):
            v = stat + np.diag((extra * pred) ** 2)
            keep = np.diag(v) > 0
            res = (a.sumw - pred)[keep]
            chi2 = float(res @ np.linalg.solve(v[np.ix_(keep, keep)], res))
            row[label] = {"chi2": chi2, "ndf": int(keep.sum()), "p": float(chi2_dist.sf(chi2, int(keep.sum())))}
        out[key] = row
    return out


def plot_closure_summary(summaries, name="closure_summary"):
    """The tests of each channel's ABCD method as observed over predicted region A, one panel per
    channel (summaries: {channel: its run's iso_disp_summary.json}): 4mu, the isolation-
    displacement plane (C/D of PP against PD, DP and the signal plane below 150 GeV); 2mu2e, the
    isolation-|dphi| plane (kappa = AD/BC in PP, PD, DP and below 150 GeV). The other plane's result
    below 150 GeV is drawn open, for comparison."""
    import matplotlib.pyplot as plt  # pylint: disable=import-outside-toplevel
    value = vs4._value  # pylint: disable=protected-access
    panels = {}
    if "SR_4mu" in summaries:
        s = summaries["SR_4mu"]
        v, c = s["validation"]["vrs"], s["closure"]
        panels["SR_4mu"] = ("4Mu: isolation-displacement ABCD",
                            [("PD", v["PD"]["ratio"], v["PD"]["ratio_err"]),
                             ("DP", v["DP"]["ratio"], v["DP"]["ratio_err"]),
                             ("below\n150 GeV", c["iso_disp"]["ratio"], c["iso_disp"]["ratio_err"])],
                            (r"isolation-$|\Delta\phi|$, $\kappa$", *[value(t) for t in c["iso_dphi"]["kappa"]]))
    if "SR_2mu2e" in summaries:
        s = summaries["SR_2mu2e"]
        k, c = s["validation"]["kappa"], s["closure"]
        panels["SR_2mu2e"] = (r"2Mu2E: isolation-$|\Delta\phi|$ ABCD ($\kappa$)",
                              [(key, *[value(t) for t in k[key]["kappa"]]) for key in VR_KEYS]
                              + [("below\n150 GeV", *[value(t) for t in c["iso_dphi"]["kappa"]])],
                              ("isolation-displacement", c["iso_disp"]["ratio"], c["iso_disp"]["ratio_err"]))
    with plt.rc_context(fu.SLIDE_RC):
        fig, axes = plt.subplots(1, len(panels), figsize=(9.0, 4.4), constrained_layout=True,
                                 squeeze=False)
        for ax, (title, tests, other) in zip(axes[0], panels.values()):
            x = np.arange(len(tests))
            ax.errorbar(x, [t[1] for t in tests], yerr=[t[2] for t in tests], fmt="o", color=COLOURS["iso_disp"],
                        ms=7, capsize=3, lw=1.6, label="the channel's method")
            ax.errorbar(x[-1] + 0.18, other[1], yerr=other[2], fmt="s", color=COLOURS["iso_dphi"], mfc="white",
                        ms=7, capsize=3, lw=1.4, label="the other plane, below 150 GeV")
            ax.annotate(other[0], (x[-1] + 0.18, other[1] + other[2]), xytext=(0, 4), textcoords="offset points",
                        ha="center", va="bottom", fontsize=9, color=COLOURS["iso_dphi"])
            ax.axhline(1.0, color="0.4", lw=1.0, ls="--")
            ax.set_xticks(x, [t[0] for t in tests], fontsize=12)
            ax.set_xlim(-0.5, len(tests) - 0.4)
            top = max([t[1] + t[2] for t in tests] + [other[1] + other[2]])
            ax.set_ylim(0, max(2.0, 1.2 * top))
            ax.set_ylabel("observed / predicted A")
            ax.set_title(title, fontsize=13)
        handles, labels = axes[0][0].get_legend_handles_labels()
        fig.legend(handles, labels, loc="outside lower center", ncol=2, frameon=False, fontsize=12)
        pt.cms_label(list(axes[0]), data=True, text="Work in progress", fontsize=13)
        return pt.save(fig, FIGURES, name, CAMPAIGN)
