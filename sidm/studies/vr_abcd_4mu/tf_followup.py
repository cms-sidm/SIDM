"""Follow-up of the 4mu method comparison of vr_abcd_4mu (tf_followup.ipynb).

Four pieces, each from inputs read before:

1. The A/B transfer factor measured in PP alone, with PD and DP kept as validation regions: PP's
   A/B predicts their region A from their region B, integrated and in the m_LJLJ bins of the VRs.
2. The statistical power of the four-region ABCD and the transfer factor, at nominal and relaxed
   displacement: what each prediction of signal-plane region A rests on.
3. The predicted m_LJLJ distribution of signal-plane region A with the transfer factor, in the bins
   and the style of the data-driven ABCD prediction of sidm/studies/sr_mljlj, with the signal.
4. Binned blinded expected limits with the transfer factor at nominal displacement, against the
   binned data-driven ABCD of the systematics study.

Plus, in simulation only, the signal plane below 150 GeV (both legs displaced), a region the VRs
do not cover, judged with the group's safety criteria.

Data, never signal-plane region A: this study's VR data and signal-plane B at nominal displacement
(data_regions.json, approved 2026-11-21), and signal-plane B, C, D at relaxed displacement,
|dphi| 2.0, from the systematics study's data-driven limit inputs (approved 2026-11-16). Limits are
expected only (Combine --run blind).
"""

import json
import math
import os
from pathlib import Path

import fsspec
import numpy as np
from scipy import stats

from sidm.studies.vr_abcd_4mu import vr_abcd_4mu_study as vs4

ss, dt, st, pt = vs4.ss, vs4.dt, vs4.st, vs4.pt
CAMPAIGN = vs4.CAMPAIGN
SLIDES = vs4.SLIDES
FIGURES = SLIDES / "figures"
RESULTS_DIR = vs4.RESULTS_DIR
REGIONS = vs4.REGIONS
VR_KEYS = vs4.VR_KEYS
# the m_LJLJ bins of the limits above 150 GeV: the ljlj_mass axis of the abcd6d histograms
EDGES = (150.0, 200.0, 300.0, 400.0, 600.0, 800.0, 1000.0, 1500.0, 2500.0)
# the binned data-driven ABCD of the systematics study (03_limits.ipynb), for comparison
SYST_LIMITS = "/store/user/scampbel/sidm_coffea_outputs/systematics_v2_limits_data"
# the plots of sr_mljlj, reproduced here so the two sets can be laid side by side
MASSES = (200, 500, 800, 1000)
M_ZD = 1.2
REFERENCE_LXY = 30
MASS_STYLES = {200: ("#2a78d6", "-"), 500: ("#eb6834", "--"), 800: ("#1baf7a", "-."),
               1000: ("#eda100", ":")}
BACKGROUND_COLOUR = "#c8c8c8"
SLIDE_RC = {**pt.GRID_RC, "font.size": 14, "axes.labelsize": 15, "axes.titlesize": 14,
            "xtick.labelsize": 13, "ytick.labelsize": 13, "legend.fontsize": 11.5}
# the signal plane below 150 GeV, both legs displaced, at nominal displacement and |dphi| 2.0
LOW_MASS = dict(iso_cut=0.3, iso_floor=0.0, other_iso_cut=0.5, pixel_hit_max=2.5, dphi_cut=2.0,
                mass_floor=0.0, mass_ceiling=150.0)


# --- inputs ----------------------------------------------------------------------------------
def relaxed_store():
    """The systematics study's data-driven limit inputs for SR_4mu at relaxed displacement,
    |dphi| 2.0: data in signal-plane B, C, D per m_LJLJ bin, and the signal in every region at
    1 fb; stops unless region A of data is marked as never read"""
    with fsspec.open(ss.eos_url(vs4.SR_STORE_CURRENT), "rt") as handle:
        store = json.load(handle)
    vs4._check_store_selection(  # pylint: disable=protected-access
        store["meta"]["selection"], "R20", vs4.SR_STORE_CURRENT)
    data = store["data"]
    if not isinstance(data.get("A"), str) or set(data["channels"][vs4.CHANNEL]) != {"B", "C", "D"}:
        raise RuntimeError(f"{vs4.SR_STORE_CURRENT}: region A of data is stored: BLINDING")
    for r in "BCD":
        if tuple(data["channels"][vs4.CHANNEL][r]["edges"]) != EDGES:
            raise RuntimeError("the stored signal-plane bins are not the bins of the limits")
    return store


def counts(store):
    """[B, C, D] of the stored relaxed signal plane, per m_LJLJ bin"""
    return [np.asarray(store["data"]["channels"][vs4.CHANNEL][r]["sumw"], float) for r in "BCD"]


def nominal_b(res, config="N20"):
    """Signal-plane region B in data per m_LJLJ bin at nominal displacement (this study's read)"""
    sr_b = res["sr_b"][config]
    if tuple(sr_b["edges"]) != EDGES:
        raise RuntimeError("signal-plane region B is not in the bins of the limits")
    return np.asarray(sr_b["bins"], float)


def vr_counts(res, config):
    """{VR: [A, B, C, D]} of the data in one configuration"""
    return {k: [float(x) for x in res["data"][config][k]] for k in VR_KEYS + ("sum",)}


# --- 1. PP for the estimate, PD and DP as validation regions -----------------------------------
def transfer_closure(a, b, a_ref, b_ref, toys=200000, seed=20261123):
    """Region A of a VR against A_i = B_i x A/B of a reference VR, bin by bin: the prediction, its
    covariance (B_i Poisson; the reference A/B, from its A and B totals, correlates the bins), chi2
    over the bins with a nonzero variance, and its p from Poisson toys of A_i at the prediction, of
    B_i, and of the reference's A and B (as vr_abcd_4mu_study.binned_closure)"""
    a, b = np.asarray(a, float), np.asarray(b, float)
    tf = a_ref / b_ref
    pred = b * tf
    cov = np.diag(b * tf ** 2) + np.outer(pred, pred) * (1 / a_ref + 1 / b_ref)
    v = cov + np.diag(a)
    keep = np.diag(v) > 0
    resid = (a - pred)[keep]
    chi2 = float(resid @ np.linalg.solve(v[np.ix_(keep, keep)], resid))
    rng = np.random.default_rng(seed)
    n = len(a)
    toy_a = rng.poisson(pred, size=(toys, n)).astype(float)
    toy_b = rng.poisson(b, size=(toys, n)).astype(float)
    toy_ar = rng.poisson(a_ref, size=toys).astype(float)
    toy_br = rng.poisson(b_ref, size=toys).astype(float)
    ok = (toy_ar > 0) & (toy_br > 0)
    toy_a, toy_b, toy_ar, toy_br = toy_a[ok], toy_b[ok], toy_ar[ok], toy_br[ok]
    t = toy_ar / toy_br
    p_toy = toy_b * t[:, None]
    eye = np.eye(n)
    vv = ((toy_b * t[:, None] ** 2 + toy_a)[:, :, None] * eye
          + p_toy[:, :, None] * p_toy[:, None, :] * (1 / toy_ar + 1 / toy_br)[:, None, None]
          + 1e-12 * eye)
    r_t = toy_a - p_toy
    chi2_t = np.einsum("ij,ij->i", r_t, np.linalg.solve(vv, r_t[..., None])[..., 0])
    return {"a": a.tolist(), "b": b.tolist(), "pred": pred.tolist(),
            "pred_err": np.sqrt(np.diag(cov)).tolist(), "chi2": chi2, "ndf": int(keep.sum()),
            "p_toy": float(np.mean(chi2_t >= chi2 - 1e-9))}


def pp_validation(res, data, checks):
    """Per configuration: PP's A/B with its Poisson error; for PD and DP, region A predicted from
    region B with PP's A/B, against the observed region A (integrated, with the ratio and the
    Fisher exact p of the two VRs' A and B), and bin by bin in the VR's m_LJLJ bins"""
    out = {}
    for c in vs4.CONFIGS:
        cnt = vr_counts(res, c)
        a_pp, b_pp = cnt["PP"][0], cnt["PP"][1]
        tf = a_pp / b_pp
        tf_rel = math.sqrt(1 / a_pp + 1 / b_pp)
        row = {"tf": tf, "tf_err": tf * tf_rel}
        for key in ("PD", "DP"):
            a, b = cnt[key][0], cnt[key][1]
            pred = b * tf
            pred_err = pred * math.sqrt(1 / b + tf_rel ** 2)
            ratio, ratio_err, p = checks["configs"][c]["legs"][key][:3]
            bins_a = vs4.vr_mass_bins(data, c, key, 0)[0]
            bins_b = vs4.vr_mass_bins(data, c, key, 1)[0]
            row[key] = {"B": b, "pred": pred, "pred_err": pred_err, "A": a, "ratio": ratio,
                        "ratio_err": ratio_err, "fisher_p": p,
                        "binned": transfer_closure(bins_a, bins_b, a_pp, b_pp)}
        out[c] = row
    return out


# --- 2. and 3. the predictions of signal-plane region A ----------------------------------------
def garwood(n):
    """Central 68% Poisson interval (lower, upper) on n observed events (as sr_mljlj)"""
    n = np.asarray(n, dtype=float)
    lower = np.where(n > 0, stats.chi2.ppf(0.1587, 2 * np.maximum(n, 1e-9)) / 2, 0.0)
    upper = stats.chi2.ppf(0.8413, 2 * (n + 1)) / 2
    return lower, upper


def prediction(b, factor, factor_rel, label, inputs):
    """A_i = B_i x factor per m_LJLJ bin, with the uncertainty of sr_mljlj: the 68% Poisson interval
    of B_i and the factor's relative uncertainty, in quadrature (the bins correlated through the
    factor); and the integrated prediction with its Poisson error"""
    b = np.asarray(b, float)
    a = b * factor
    lower, upper = garwood(b)
    common = a * factor_rel
    total = float(b.sum()) * factor
    total_rel = math.sqrt(1 / b.sum() + factor_rel ** 2) if b.sum() > 0 else float("nan")
    return {"label": label, "inputs": inputs, "edges": list(EDGES), "B": b.tolist(),
            "factor": factor, "factor_rel": factor_rel, "A": a.tolist(),
            "down": np.hypot((b - lower) * factor, common).tolist(),
            "up": np.hypot((upper - b) * factor, common).tolist(),
            "total": total, "total_err": total * total_rel, "total_rel": total_rel}


def predictions(res, store):
    """The predictions of signal-plane region A compared here: the four-region ABCD and the
    transfer factor (PP+PD+DP) at relaxed displacement, |dphi| 2.0, on the systematics study's
    signal-plane counts; the transfer factor (PP+PD+DP and PP alone) at nominal displacement on
    this study's region B. The VRs' A/B is measured at 150-400 GeV and applied to every bin."""
    b_rel, c_rel, d_rel = counts(store)
    out = {"abcd_rel": prediction(b_rel, c_rel.sum() / d_rel.sum(),
                                  math.sqrt(1 / c_rel.sum() + 1 / d_rel.sum()),
                                  r"four-region ABCD, $B_i\,\Sigma C/\Sigma D$",
                                  {"B": b_rel.sum(), "C": c_rel.sum(), "D": d_rel.sum()})}
    for key, combo, config, b, what in (("tf_rel", "sum", "R20", b_rel, "PP+PD+DP"),
                                        ("tf_rel_pp", "PP", "R20", b_rel, "PP"),
                                        ("tf_nom", "sum", "N20", nominal_b(res), "PP+PD+DP"),
                                        ("tf_nom_pp", "PP", "N20", nominal_b(res), "PP")):
        cnt = vr_counts(res, config)
        tf, rel = vs4.transfer_factor(cnt, "A/B", combo)
        out[key] = prediction(b, tf, rel, rf"transfer factor, $B_i \times$ A/B ({what})",
                              {"B": float(np.sum(b)), "A_VR": sum(cnt[k][0] for k in
                                                                (VR_KEYS if combo == "sum" else (combo,))),
                               "B_VR": sum(cnt[k][1] for k in (VR_KEYS if combo == "sum" else (combo,)))})
    return out


def grid_point(samples, m_b, lxy=REFERENCE_LXY, m_zd=M_ZD):
    """The sample of the channel's final state on the limit grid at (m_b, m_zd, lxy) among samples,
    or None"""
    for s in samples:
        q = pt.parse_point(s)
        if (q and q["fs"] == vs4.FINAL_STATE[vs4.CHANNEL] and q["mzd"] == m_zd and int(q["m_bound"]) == m_b
                and int(q["lxy"]) == lxy):
            return s
    return None


def signals_relaxed(store, xs, lxy=REFERENCE_LXY):
    """{bound state mass: events per bin in region A at the model cross section}, relaxed
    displacement, from the systematics study's inputs (signal at 1 fb there)"""
    out = {}
    for m_b in MASSES:
        s = grid_point(store["signal"], m_b, lxy)
        if s is not None:
            out[m_b] = np.asarray(store["signal"][s][vs4.CHANNEL]["0"]["sumw"], float) * xs[s]
    return out


def signals_nominal(mc, xs, lxy=REFERENCE_LXY, config="N20"):
    """The same at nominal displacement, from this study's slicing of the corrected simulation"""
    nominal = mc[config]["SR"]["nominal"]["signal"]
    out = {}
    for m_b in MASSES:
        s = grid_point(nominal, m_b, lxy)
        if s is not None and 0 in nominal[s]:
            shape = nominal[s][0]
            if tuple(float(e) for e in shape.edges) != EDGES:
                raise RuntimeError("the simulated region A is not in the bins of the limits")
            out[m_b] = np.asarray(shape.sumw, float) * xs[s]
    return out


def signal_gain(mc, store, xs, lifetimes=(3, 30, 150, 300)):
    """{L_xy: {bound state mass: (relaxed, nominal)}}: region-A signal at the model cross section
    at relaxed and at nominal displacement, m_Zd = M_ZD"""
    out = {}
    for lxy in lifetimes:
        rel, nom = signals_relaxed(store, xs, lxy), signals_nominal(mc, xs, lxy)
        out[lxy] = {m: (float(rel[m].sum()), float(nom[m].sum())) for m in MASSES if m in rel and m in nom}
    return out


def _mass_axis(ax, edges):
    """Logarithmic m_LJLJ axis labelled at the bin edges of the limits (as sr_mljlj)"""
    ax.set_xscale("log")
    ax.set_xlim(edges[0], edges[-1])
    ax.set_xticks(list(edges), [f"{e:g}" for e in edges])
    ax.minorticks_off()
    ax.tick_params(axis="y", which="minor", left=True, right=True)
    ax.set_xlabel(r"$m_{LJLJ}$ [GeV]")


def plot_prediction(pred, signals, title, name):
    """The predicted region-A background per m_LJLJ bin (grey, its uncertainty hatched) and the
    signal at the model cross section, one line per bound state mass: the figure of sr_mljlj"""
    import matplotlib.pyplot as plt  # pylint: disable=import-outside-toplevel
    edges, a = np.asarray(pred["edges"]), np.asarray(pred["A"])
    up, down = np.asarray(pred["up"]), np.asarray(pred["down"])
    floor = 3e-3
    with plt.rc_context(SLIDE_RC):
        fig, ax = plt.subplots(figsize=(7.6, 4.1), constrained_layout=True)
        short = (r"$B_i\,\Sigma C/\Sigma D$" if pred["label"].startswith("four-region")
                 else r"$B_i\,C/D$" if "isolation-displacement" in pred["label"]
                 else r"$B_i \times$ A/B")
        ax.stairs(np.where(a > 0, a, floor), edges, baseline=floor, fill=True,
                  color=BACKGROUND_COLOUR, label=f"predicted background, {short}")
        ax.stairs(a + up, edges, baseline=np.maximum(a - down, floor), fill=True,
                  facecolor="none", edgecolor="0.35", hatch="////", lw=0, label="its uncertainty")
        for m_b, events in signals.items():
            colour, style = MASS_STYLES[m_b]
            ax.stairs(np.maximum(events, floor), edges, baseline=floor, color=colour, ls=style,
                      lw=2.2, label=rf"$m_B$ = {m_b} GeV ({events.sum():.3g} events)")
        _mass_axis(ax, edges)
        ax.set_yscale("log")
        ax.set_ylim(1e-2, 1e5)
        ax.set_ylabel("events per bin")
        ax.legend(loc="upper right", frameon=False, ncol=2, columnspacing=1.2, title=title)
        pt.cms_label(ax, data=True, text="Work in progress", fontsize=13)
        return pt.save(fig, FIGURES, name, CAMPAIGN)


def plot_backgrounds(preds, name):
    """The predicted region-A backgrounds of the three options on one axis: a step per option and
    its uncertainty as a bar at the bin centre (from the floor where the prediction is zero)"""
    import matplotlib.pyplot as plt  # pylint: disable=import-outside-toplevel
    styles = {"abcd_rel": ("#555555", "-", "o", 0.9), "tf_rel": ("#2a78d6", "--", "s", 1.0),
              "tf_nom": ("#c67b00", "-", "D", 1.1)}
    labels = {"abcd_rel": "four-region ABCD, relaxed", "tf_rel": "transfer factor, relaxed",
              "tf_nom": "transfer factor, nominal"}
    floor = 1.5e-2
    with plt.rc_context(SLIDE_RC):
        fig, ax = plt.subplots(figsize=(7.6, 4.1), constrained_layout=True)
        for key in ("abcd_rel", "tf_rel", "tf_nom"):
            p = preds[key]
            edges, a = np.asarray(p["edges"]), np.asarray(p["A"])
            up, down = np.asarray(p["up"]), np.asarray(p["down"])
            colour, style, marker, shift = styles[key]
            centres = np.sqrt(edges[:-1] * edges[1:]) * shift
            ax.stairs(np.maximum(a, floor), edges, baseline=None, color=colour, ls=style, lw=2.4,
                      label=f"{labels[key]}: {p['total']:.3g} $\\pm$ {p['total_err']:.2g}")
            lo = np.maximum(a - down, floor)
            ax.vlines(centres, lo, a + up, color=colour, lw=2.0)
            ax.plot(centres[a > 0], a[a > 0], marker, color=colour, ms=5, ls="")
            ax.plot(centres[a <= 0], (a + up)[a <= 0], "v", color=colour, ms=6, ls="")
        _mass_axis(ax, edges)
        ax.set_yscale("log")
        ax.set_ylim(floor, 1e3)
        ax.set_ylabel("predicted events per bin")
        ax.legend(loc="upper right", frameon=False, title="predicted region A")
        pt.cms_label(ax, data=True, text="Work in progress", fontsize=13)
        return pt.save(fig, FIGURES, name, CAMPAIGN)


# --- 4. binned transfer-factor limits at nominal displacement --------------------------------
def _signal_cells(mc, config, point, cells, weight):
    """(sumw, sumw2) of a point's signal in each card bin; a bin is a list of (set, region, mass
    bin index or None for the whole window)"""
    out = []
    for members in cells:
        w = w2 = 0.0
        for key, r, i in members:
            regs = mc[config][key][weight]["signal"].get(point, {})
            if r in regs:
                sw, sw2 = regs[r].sumw, regs[r].sumw2
                w += float(sw.sum() if i is None else sw[i])
                w2 += float(sw2.sum() if i is None else sw2[i])
        out.append((w, w2))
    return out


EMPTY_BIN = 1e-4   # the fixed background of an empty bin of B (and of its A) with empty="zero"


def tf_card_binned(mc, config, point, combo, cnt, b_bins, registry, empty="free"):
    """One binned transfer-factor datacard: signal-plane A and B in the m_LJLJ bins of EDGES, then
    the numerator and denominator regions of every VR term (integrated, as the counting cards of
    vr_abcd_4mu_study.tf_card); background a free rateParam per bin of B and per VR region, and in
    A_i the formula b_i x TF; signal at 1 fb in every bin, with every registry entry as a nuisance
    and its simulation statistics. A rateParam spans 50 times its start. An empty bin of B: with
    empty="free" a free parameter up to the mean of the nonzero bins (as abcd_workspace.py's free
    bins); with empty="zero" a fixed background of EMPTY_BIN events in it and in A_i instead of a
    parameter (where region B holds no event the prediction is zero either way, and a parameter
    starting on its bound of zero leaves the fits of FitDiagnostics without a minimum; Combine
    needs some background in every bin), and such a bin without signal is left out. Region
    A's observations are the prediction b_i x TF, never data. Returns (text, total prediction)."""
    (num,), (den,) = vs4.RATIOS["A/B"]
    tf, _ = vs4.transfer_factor(cnt, "A/B", combo)
    b_bins = [float(x) for x in b_bins]
    nb = len(b_bins)
    floor = float(np.mean([x for x in b_bins if x > 0]))
    zero = empty == "zero"
    ch = vs4.CHANNEL
    names = [f"{ch}_A_m{i}" for i in range(nb)] + [f"{ch}_B_m{i}" for i in range(nb)]
    cells = [[("SR", 0, i)] for i in range(nb)] + [[("SR", 1, i)] for i in range(nb)]
    obs = [x * tf for x in b_bins] + b_bins
    bkg = [EMPTY_BIN if zero and x <= 0 else 1.0 for x in b_bins] * 2
    params = [(f"b_m{i}", f"{ch}_B_m{i}", b_bins[i], max(50 * b_bins[i], floor)) for i in range(nb)
              if not (zero and b_bins[i] <= 0)]
    tf_args, tf_expr = [], ""
    for keys, power in vs4.COMBOS[combo]:
        tag = keys[0] if len(keys) == 1 else "VRsum"
        for r in (num, den):
            b = f"{tag}_vr{REGIONS[r]}"
            names.append(b)
            cells.append([(k, r, None) for k in keys])
            n = sum(cnt[k][r] for k in keys)
            obs.append(n)
            bkg.append(1.0)
            params.append((f"n_{tag}_{REGIONS[r]}", b, n, max(50 * n, 1.0)))
            tf_args.append(f"n_{tag}_{REGIONS[r]}")
        i_num, i_den = len(tf_args) - 1, len(tf_args)   # @0 is b_i
        tf_expr += f"*@{i_num}/@{i_den}" if power > 0 else f"*@{i_den}/@{i_num}"
    nominal = _signal_cells(mc, config, point, cells, "nominal")
    keep = [j for j in range(len(names)) if bkg[j] == 1.0 or nominal[j][0] > 0]
    signal_a = sum(w for w, _ in nominal[:nb])
    variations = {}
    for name, entry in registry.items():
        if "syst" in entry:
            variations[name] = (_signal_cells(mc, config, point, cells, f"{entry['syst']}Up"),
                                _signal_cells(mc, config, point, cells, f"{entry['syst']}Down"))
        elif "variant" in entry:
            variations[name] = (_signal_cells(mc, config, point, cells, f"variant{entry['variant']}"),)
    names, cells, obs, bkg, nominal = ([seq[j] for j in keep] for seq in (names, cells, obs, bkg, nominal))
    variations = {k: tuple([v[j] for j in keep] for v in vs) for k, vs in variations.items()}
    rows = []
    for name, entry in registry.items():
        if not ss.acts_in(entry, ch):
            continue   # a per_lj term of a lepton-jet type the channel lacks: a row of ones
        if "flat" in entry or "per_lj" in entry:
            factor = ss.flat_factor(entry, ch)
            kap = [f"{factor:.6g}" if w > 0 else "-" for w, _ in nominal]
        elif "syst" in entry:
            up, down = variations[name]
            kap = [f"{d[0] / w:.5g}/{u[0] / w:.5g}" if w > 0 and d[0] > 0 and u[0] > 0 else "-"
                   for (w, _), u, d in zip(nominal, up, down)]
        else:
            (var,) = variations[name]
            kap = [f"{v[0] / w:.5g}" if w > 0 and v[0] > 0 else "-" for (w, _), v in zip(nominal, var)]
        rows.append((name, "lnN", [c for k in kap for c in (k, "-")]))
    for i, (w, w2) in enumerate(nominal):
        if w <= 0 or w2 <= 0:
            continue
        rel = min(math.sqrt(w2) / w, vs4.MC_STAT_CAP)
        rows.append((f"mcstat_{names[i]}_signal", "lnN",
                     [c for j in range(len(names)) for c in ((f"{1 + rel:.6g}" if j == i else "-"), "-")]))
    pad = 30
    every = names + [f"{o:.6g}" for o in obs] + [f"{w:.6g}" for w, _ in nominal]
    every += [c for _, _, row in rows for c in row]
    width = max(len(c) for c in every) + 2
    col = lambda vals: "".join(f"{v:<{width}}" for v in vals)  # noqa: E731
    pred = sum(b_bins) * tf
    sel = vs4.selections(config)["SR"]
    lines = [
        f"# SIDM binned transfer-factor datacard -- {point}, {ch}, {config}",
        f"# selection: {sel.describe()}; m_LJLJ bins {', '.join(f'{e:g}' for e in EDGES)} GeV; "
        f"VRs invert the displacement cut, {vs4.VR_FLOOR:g} <= m_LJLJ < {vs4.VR_CEILING:g}",
        f"# background in A_i is b_i x TF, TF = A/B {combo} = {tf:.4g}, the same in every bin"
        + ("; empty bins of B: no background" if zero else ""),
        "# signal normalised to 1 fb at 59.83 /fb (production cross section divided out), "
        f"corrected simulation ({vs4.CAMPAIGN}), so r = sigma / 1 fb",
        f"# DATA in signal-plane B (per bin) and in the VR regions of the TF ({os.path.basename(vs4.DATA_DIR)}, "
        f"{vs4.CARD_APPROVAL}); signal-plane region A BLINDED, never read: its observations are the "
        f"prediction b_i x TF, {pred:.4g} in total",
        # totals over the A bins, which run_combine_limits.py reads to size the scan in r
        f"# signal_rate_A = {signal_a:.6g}",
        f"# background_rate_A = {pred:.6g}",
        f"imax {len(names)}  number of bins", "jmax 1  number of background processes",
        "kmax *  number of nuisance parameters", "-" * 96,
        "bin".ljust(pad) + col(names),
        "observation".ljust(pad) + col([f"{o:.6g}" for o in obs]), "-" * 96,
        "bin".ljust(pad) + col([b for b in names for _ in (0, 1)]),
        "process".ljust(pad) + col(["signal", "bkg"] * len(names)),
        "process".ljust(pad) + col(["0", "1"] * len(names)),
        "rate".ljust(pad) + col([v for (w, _), k in zip(nominal, bkg) for v in (f"{w:.6g}", f"{k:g}")]),
        "-" * 96]
    name_w = max(len(n) for n, _, _ in rows) + 2
    lines += [f"{n:<{name_w}}{k:<7}" + col(c) for n, k, c in rows]
    lines.append("-" * 96)
    for name, b, start, hi in params:
        if b in names:
            lines.append(f"{name:<24}rateParam  {b:<16} bkg  {start:.6g}  [0,{hi:.6g}]")
    a_bins = {}
    for i in range(nb):
        a_name = f"{ch}_A_m{i}"
        if a_name in names and not (zero and b_bins[i] <= 0):
            lines.append(f"{f'a_m{i}':<24}rateParam  {a_name:<16} bkg  (@0{tf_expr})  "
                         + ",".join([f"b_m{i}"] + tf_args))
        if a_name in names:
            a_bins[names.index(a_name)] = b_bins[i] * tf
    text = "\n".join(lines) + "\n"
    observed = [float(x) for x in text.split("\nobservation")[1].split("\n")[0].split()]
    if not all(math.isclose(observed[j], v, rel_tol=1e-5, abs_tol=1e-9) for j, v in a_bins.items()):
        raise RuntimeError(f"{point}: region-A observations are not the prediction: BLINDING")
    return text, pred


def write_binned_cards(mc, res, outdir, registry=None, config="N20", combos=("sum", "PP")):
    """The binned transfer-factor card sets at nominal displacement, one directory per estimator
    (tfABbinned_<combo>_<config>); returns {set: (cards, prediction)}"""
    registry = registry or ss.load_registry()
    cnt = vr_counts(res, config)
    b_bins = nominal_b(res, config)
    summary = {}
    for combo in combos:
        name = f"tfABbinned_{combo}_{config}"
        written, pred = 0, float("nan")
        for point in vs4.limit_points(mc):
            text, pred = tf_card_binned(mc, config, point, combo, cnt, b_bins, registry)
            path = Path(outdir) / name / f"datacard_SR_4mu_{point}.txt"
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text)
            written += 1
        summary[name] = (written, pred)
    return summary


def run_limits(card_root, limits_root, log_dir):
    """Combine's blinded expected limits for every card set under card_root, with the accuracy
    options of the binned data-driven ABCD limits (03_limits.ipynb)"""
    combine = ss.find_combine()
    if combine is None:
        raise RuntimeError("Combine not found: not on the PATH and no LPC release")
    os.makedirs(log_dir, exist_ok=True)
    for d in sorted(Path(card_root).iterdir()):
        ss.run_script("run_combine_limits.py", "--datacards", str(d),
                      "--outdir", str(Path(limits_root) / d.name), "-j", "8", "--force",
                      "--extra=--rRelAcc 0.0001 --rAbsAcc 0.00001",
                      combine=combine, log=os.path.join(log_dir, f"{d.name}.log"))


def _grid(rows, xs):
    """The rows of the channel's final state on the limit grid (model cross section, L_xy >= 3 cm),
    blinded rows only"""
    out = [r for r in rows if r["fs"] == vs4.FINAL_STATE[vs4.CHANNEL] and r["lxy"] >= 3.0
           and r["signal"] in xs]
    if any(r.get("obs") == r.get("obs") and r.get("obs") not in (None, "") for r in out):
        raise RuntimeError("an observed limit is present")
    return out


def limit_sets(limits_root, xs=None):
    """{set: rows} of the limits compared: the binned transfer factor (this run, blinded runs
    only), the counting transfer factor at nominal displacement (vr_abcd_4mu, on EOS), and the
    integrated and binned data-driven ABCD at relaxed displacement (the systematics study, on EOS)"""
    xs = xs or pt.theory_xs_fb()
    sets = {}
    for d in sorted(Path(limits_root).iterdir()):
        if (d / "limits.csv").exists():
            sets[d.name] = _grid(vs4.tf_limit_rows(d, xs), xs)
    for name in ("tfAB_sum_N20", "tfAB_PP_N20"):
        sets[name] = _grid(pt.as_rows(f"{ss.eos_url(RESULTS_DIR)}/tf_limits/{name}/limits.csv", xs), xs)
    for name in ("integrated", "binned"):
        sets[f"abcd_relaxed_{name}"] = _grid(
            pt.as_rows(f"{ss.eos_url(SYST_LIMITS)}/limits_with_{name}/limits.csv", xs), xs)
    return sets


def limit_summary(sets, reference="abcd_relaxed_binned"):
    """{set: {...}}: expected exclusions in all and per bound state mass, the best limit, and the
    median ratio, hypothesis by hypothesis, to the reference set"""
    ref = {r["signal"]: r["exp"] for r in sets[reference]}
    integrated = {"tfABbinned_sum_N20": "tfAB_sum_N20", "tfABbinned_PP_N20": "tfAB_PP_N20",
                  "abcd_relaxed_binned": "abcd_relaxed_integrated"}
    out = {}
    for name, rows in sets.items():
        ratio = [r["exp"] / ref[r["signal"]] for r in rows if r["signal"] in ref]
        to_int = float("nan")
        if integrated.get(name) in sets:
            base = {r["signal"]: r["exp"] for r in sets[integrated[name]]}
            to_int = float(np.median([r["exp"] / base[r["signal"]] for r in rows if r["signal"] in base]))
        out[name] = {"n": len(rows), "excluded": int(sum(r["r_theory"] < 1 for r in rows)),
                     "to_integrated": to_int,
                     "by_mass": {int(m): int(sum(r["r_theory"] < 1 for r in rows if r["m_bound"] == m))
                                 for m in (200.0, 500.0, 800.0, 1000.0)},
                     "best": float(min(r["exp"] for r in rows)),
                     "to_reference": float(np.median(ratio)) if ratio else float("nan"),
                     "to_reference_range": [float(min(ratio)), float(max(ratio))] if ratio else None}
    return out


FOLLOWUP_DIR = f"{RESULTS_DIR}/followup"


def store_outputs(work, summary):
    """Upload the local work directory (cards, limits, logs) and the summary JSON to EOS"""
    path = Path(work) / "followup_summary.json"
    path.write_text(json.dumps(vs4.jsonable(summary), indent=1))
    ss.upload(str(work), FOLLOWUP_DIR)
    return f"{ss.eos_url(FOLLOWUP_DIR)}"


def plot_limit_ratio(sets, name, numerator="tfABbinned_sum_N20", reference="abcd_relaxed_binned"):
    """Expected limit of one set over the reference, hypothesis by hypothesis, grouped by bound
    state mass (12 points each: three dark photon masses, four lifetimes), coloured by lifetime"""
    import matplotlib.pyplot as plt  # pylint: disable=import-outside-toplevel
    ref = {r["signal"]: r["exp"] for r in sets[reference]}
    colours = dict(zip((3, 30, 150, 300), plt.get_cmap("Blues")([0.45, 0.62, 0.8, 0.97])))
    zds = (0.25, 1.2, 5.0)
    with plt.rc_context(SLIDE_RC):
        fig, ax = plt.subplots(figsize=(7.6, 3.9), constrained_layout=True)
        for r in sets[numerator]:
            if r["signal"] not in ref:
                continue
            i = MASSES.index(int(r["m_bound"]))
            j = zds.index(r["mzd"]) if r["mzd"] in zds else 1
            k = (3, 30, 150, 300).index(int(r["lxy"]))
            x = i + (j - 1) * 0.24 + (k - 1.5) * 0.05
            ax.plot(x, r["exp"] / ref[r["signal"]], "o", color=colours[int(r["lxy"])], ms=6.5)
        for i, m_b in enumerate(MASSES):
            q = [r["exp"] / ref[r["signal"]] for r in sets[numerator]
                 if int(r["m_bound"]) == m_b and r["signal"] in ref]
            ax.hlines(np.median(q), i - 0.42, i + 0.42, color="0.2", lw=2.2)
            ax.text(i, 12.0, f"median {np.median(q):.2f}", ha="center", fontsize=12)
        ax.axhline(1.0, color="0.5", lw=1.0, ls="--")
        ax.set_yscale("log")
        ax.set_ylim(0.03, 30)
        ax.set_xlim(-0.6, len(MASSES) - 0.4)
        ax.set_xticks(range(len(MASSES)), [f"{m} GeV" for m in MASSES])
        ax.set_xlabel(r"$m_B$ (within each: $m_{Z_d}$ = 0.25, 1.2, 5 GeV, then $L_{xy}$)")
        ax.set_ylabel("expected limit ratio")
        handles = [plt.Line2D([], [], color=colours[l], marker="o", ls="", label=rf"$L_{{xy}}$ = {l} cm")
                   for l in (3, 30, 150, 300)]
        ax.legend(handles=handles, loc="lower right", frameon=False, ncol=2, fontsize=11)
        pt.cms_label(ax, data=True, text="Work in progress", fontsize=13)
        return pt.save(fig, FIGURES, name, CAMPAIGN)


# --- the signal plane below 150 GeV, in simulation only --------------------------------------
def low_mass_simulation(directory=None, campaign=None, pixel_hit_max=None, selection=None,
                        background_directory=None):
    """{"background": {sample: {region: Shape}}, "signal": {point: {region: Shape}}} of the signal
    plane below 150 GeV (LOW_MASS: both legs displaced, nominal displacement, |dphi| 2.0, or the
    Selection given), nominal weights, from the corrected simulation (vr_abcd_4mu_study.
    simulation_files); stops at a data sample"""
    xs = pt.theory_xs_fb()
    dt.use_campaign(campaign or CAMPAIGN)
    sel = selection or st.Selection("SR below 150 GeV", **dict(
        LOW_MASS, **({"pixel_hit_max": pixel_hit_max} if pixel_hit_max else {})))
    out = {"background": {}, "signal": {}}
    for url in vs4.simulation_files(directory, background_directory):
        name = url.rsplit("/", 1)[-1][:-len(".coffea")]
        info = dt.parse_signal_name(name)
        if info is not None and not vs4.grid_points([name], xs):
            continue
        for sample, o in dt.read_coffea(url).items():
            if not dt.is_simulation(sample, o):
                raise ValueError(f"{url}: {sample} is data; this reads simulation only")
            regions = vs4._slice(o, sample, sel, "nominal")  # pylint: disable=protected-access
            if regions:
                out["background" if info is None else "signal"][sample] = regions
    return out


def low_mass_safety(sim, xs=None):
    """The group's safety verdicts for regions A to D of the signal plane below 150 GeV, worst case
    over the 96 grid points, with the stress test (vr_abcd_4mu_study.safety_row)"""
    xs = xs or pt.theory_xs_fb()
    points = vs4.grid_points(sim["signal"], xs)
    mc = {"LM": {"LM": {"nominal": sim}}}
    rows = []
    for r in range(4):
        rows.append(vs4.safety_row(mc, "LM", f"below 150 GeV {REGIONS[r]}", [("LM", r)], xs, points))
    return rows


# --- fragments for the deck --------------------------------------------------------------------
def _pm(value, error):
    return vs4.pm(value, error)


def _macro(name):
    """A LaTeX macro name from a key: configurations spelled out, letters only"""
    for key, word in {"N20": "NomTwo", "N24": "NomFour", "R20": "RelTwo", "R24": "RelFour"}.items():
        name = name.replace(key, word)
    return "".join(ch for ch in name if ch.isalpha())


def write_fragments(_res, preds, validation, signals, lim, low_rows, gain=None):
    """The fragments of tf_followup.tex (prefix fu_) and its numbers (fu_numbers.tex); the first
    argument (the study's results) is not used, kept for the notebook's call"""
    frag, macros = {}, {}
    if gain:
        frag["fu_signal_gain.tex"] = [
            f"    {lxy} cm & " + " & ".join(f"{g[m][0]:.3g} / {g[m][1]:.3g} ({g[m][0] / g[m][1]:.2f})"
                                          for m in MASSES if m in g) + " \\\\"
            for lxy, g in sorted(gain.items(), key=lambda kv: int(kv[0]))]
    tag = {"N20": "NomTwo", "N24": "NomFour", "R20": "RelTwo", "R24": "RelFour"}
    # PP's A/B predicting PD and DP: integrated
    lines = []
    for c in vs4.CONFIGS:
        v = validation[c]
        for i, key in enumerate(("PD", "DP")):
            e = v[key]
            first = (f"\\multirow{{2}}{{*}}{{{vs4.CONFIGS[c]['label']}}} & "
                     f"\\multirow{{2}}{{*}}{{{_pm(v['tf'], v['tf_err'])}}}") if i == 0 else " & "
            lines.append(f"    {first} & {key} & {e['B']:.0f} & {_pm(e['pred'], e['pred_err'])} & "
                         f"{e['A']:.0f} & {_pm(e['ratio'], e['ratio_err'])} & {e['fisher_p']:.2f} \\\\")
        lines.append("    \\midrule")
    frag["fu_validation.tex"] = lines[:-1]
    # PP's A/B predicting PD and DP: bin by bin
    lines = []
    for c in vs4.CONFIGS:
        cells = []
        for key in ("PD", "DP"):
            b = validation[c][key]["binned"]
            obs = "/".join(f"{x:.0f}" for x in b["a"])
            pred = "/".join(f"{x:.1f}" for x in b["pred"])
            cells.append(f"{obs} & {pred} & {b['chi2']:.1f}/{b['ndf']} & {b['p_toy']:.2f}")
        lines.append(f"    {vs4.CONFIGS[c]['label']} & " + " & ".join(cells) + " \\\\")
    frag["fu_validation_binned.tex"] = lines
    # what each prediction rests on
    rows = [("ABCD, relaxed", "relaxed", preds["abcd_rel"], "abcd"),
            ("TF (PP+PD+DP), relaxed", "relaxed", preds["tf_rel"], "tf"),
            ("TF (PP+PD+DP), nominal", "nominal", preds["tf_nom"], "tf"),
            ("TF (PP), nominal", "nominal", preds["tf_nom_pp"], "tf")]
    lines = []
    for label, disp, p, kind in rows:
        inp = p["inputs"]
        if kind == "abcd":
            what = f"B, C, D = {inp['B']:.0f}, {inp['C']:.0f}, {inp['D']:.0f}"
            parts = [100 / math.sqrt(inp[k]) for k in ("B", "C", "D")]
            split = f"B {parts[0]:.0f}, C {parts[1]:.0f}, D {parts[2]:.0f}"
        else:
            what = f"B = {inp['B']:.0f}; VR A/B = {inp['A_VR']:.0f}/{inp['B_VR']:.0f}"
            split = f"B {100 / math.sqrt(inp['B']):.0f}, A/B {100 * p['factor_rel']:.0f}"
        lines.append(f"    {label} & {what} & {_pm(p['total'], p['total_err'])} & "
                     f"{100 * p['total_rel']:.0f}\\% & {split} \\\\")
    frag["fu_power.tex"] = lines
    # predicted region A per bin, with its inputs (as sr_mljlj)
    def per_bin(p):
        cells = []
        for a, lo, hi, b in zip(p["A"], p["down"], p["up"], p["B"]):
            if b > 0:
                cells.append(f"${vs4.num(a)}^{{+{vs4.num2(hi)}}}_{{-{vs4.num2(lo)}}}$")
            else:
                cells.append(f"$0^{{+{vs4.num2(hi)}}}$")
        return cells
    for key, name in (("tf_nom", "fu_pred_nominal.tex"), ("tf_rel", "fu_pred_relaxed.tex"),
                      ("abcd_rel", "fu_pred_abcd.tex")):
        p = preds[key]
        frag[name] = ["    B (data) & " + " & ".join(f"{b:.0f}" for b in p["B"]) + f" & {sum(p['B']):.0f} \\\\",
                      "    A predicted & " + " & ".join(per_bin(p)) + f" & {vs4.num(p['total'])} \\\\"]
    # background and signal per bin, the three options
    lines = []
    for disp, keys, sig in (("relaxed", ("abcd_rel", "tf_rel"), signals["relaxed"]),
                            ("nominal", ("tf_nom",), signals["nominal"])):
        lines.append(f"    \\multicolumn{{10}}{{@{{}}l}}{{\\textbf{{{disp} displacement}}}} \\\\")
        for key in keys:
            p = preds[key]
            name = "background, ABCD" if key.startswith("abcd") else "background, TF"
            lines.append(f"    {name} & " + " & ".join(vs4.num(a) for a in p["A"])
                         + f" & {vs4.num(p['total'])} \\\\")
        for m_b in (500, 800):
            if m_b in sig:
                lines.append(f"    signal, {m_b} GeV & " + " & ".join(f"{x:.2f}" for x in sig[m_b])
                             + f" & {sig[m_b].sum():.3g} \\\\")
        lines.append("    \\midrule")
    frag["fu_per_bin.tex"] = lines[:-1]
    # limits
    names = {"abcd_relaxed_integrated": "four-region ABCD, relaxed, integrated",
             "abcd_relaxed_binned": "four-region ABCD, relaxed, 8 bins",
             "tfAB_sum_N20": "transfer factor PP+PD+DP, nominal, integrated",
             "tfAB_PP_N20": "transfer factor PP, nominal, integrated",
             "tfABbinned_sum_N20": "transfer factor PP+PD+DP, nominal, 8 bins",
             "tfABbinned_PP_N20": "transfer factor PP, nominal, 8 bins"}
    lines = []
    for key, label in names.items():
        e = lim.get(key)
        if e is None:
            continue
        lines.append(f"    {label} & {e['excluded']}/{e['n']} & "
                     + " & ".join(str(e["by_mass"][m]) for m in (200, 500, 800, 1000))
                     + f" & {vs4.num(e['best'])} & {e['to_reference']:.2f} \\\\")
    frag["fu_limits.tex"] = lines
    # the signal plane below 150 GeV, simulation only
    lines = []
    for r in low_rows:
        verdict = r"\vsafe" if ss.passes(r) else r"\vnotsafe"
        z = f"{r['z']:.2f}" if r["B"] > 0 else "--"
        lines.append(f"    {r['region'].replace('below 150 GeV ', '')} & {vs4.num(r['B'])} ({r['neff']:.1f}) & "
                     f"{vs4.num(r['S'])} & {100 * r['contam']:.1f} & {z} & "
                     f"{r['worst point'].replace('_', ' ')} & {verdict} \\\\")
    frag["fu_low_mass.tex"] = lines
    # numbers
    for key, p in preds.items():
        k = _macro(key)
        macros[f"fuPred{k}"] = _pm(p["total"], p["total_err"])
        macros[f"fuRel{k}"] = f"{100 * p['total_rel']:.0f}\\%"
        macros[f"fuFactor{k}"] = _pm(p["factor"], p["factor"] * p["factor_rel"])
    for c in vs4.CONFIGS:
        v = validation[c]
        macros[f"fuTFPP{tag[c]}"] = _pm(v["tf"], v["tf_err"])
        for key in ("PD", "DP"):
            macros[f"fuRatio{key}{tag[c]}"] = _pm(v[key]["ratio"], v[key]["ratio_err"])
            macros[f"fuBinP{key}{tag[c]}"] = f"{v[key]['binned']['p_toy']:.2f}"
    for key, e in lim.items():
        k = _macro(key)
        macros[f"fuExcl{k}"] = f"{e['excluded']}/{e['n']}"
        macros[f"fuToRef{k}"] = f"{e['to_reference']:.2f}"
        if e.get("to_integrated") == e.get("to_integrated") and e.get("to_integrated") is not None:
            macros[f"fuToInt{k}"] = vs4.num2(e["to_integrated"])
    for disp, sig in signals.items():
        for m_b, ev in sig.items():
            macros[f"fuSig{disp}{['two', 'five', 'eight', 'thousand'][MASSES.index(m_b)]}"] = f"{ev.sum():.3g}"
    for name, lines in frag.items():
        (SLIDES / name).write_text("\n".join(lines) + "\n")
    (SLIDES / "fu_numbers.tex").write_text(
        "".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in macros.items()))
    return sorted(frag)
