"""Helpers of the 4mu validation-region ABCD study (vr_abcd_4mu.ipynb)

The ABCD regions of the 4mu plane, the leading muon-type lepton jet's isolation (0 <= iso < 0.3
against >= 0.3) crossed with |dphi(LJ, LJ)|, with the subleading muon-type lepton jet at
0 <= iso < 0.5 and m_LJLJ >= 150 GeV, in the signal plane and in the validation regions PP, PD
and DP (the displacement cut inverted on both legs, on the leading leg, or on the subleading
leg; 150 <= m_LJLJ < 400 GeV). Four configurations change one thing at a time: the displacement
cut (nominal: at most two pixel hits on both muon-type lepton jets; relaxed: at most three) and
the |dphi| boundary (2.0 or 2.4, the same in every region).

Inputs are the campaigns of sidm/studies/systematics: the corrected simulation (systematics_v2,
every weight variation on the syst axis) and the data in the same channel (systematics_data_v1).
Every region a data step reads is first checked in simulation with the group's safety criteria
(systematics_study._judge: counting, shape and sparse-bin verdicts, the stress test, and the
union of the regions safe only through S < 1); the data step reads nothing unless all of them
pass. Region A of the signal plane is never sliced in data.
"""

import json
import math
import os
from pathlib import Path

import fsspec
import numpy as np

from sidm.studies.systematics import systematics_study as ss

dt, st = ss.dt, ss.st
# plot_tools sits next to datacard_tools, on the path systematics_study sets up
# pylint: disable-next=wrong-import-position,wrong-import-order,import-error
import plot_tools as pt  # noqa: E402

CAMPAIGN = "systematics_v2"
MC_DIR = "/store/user/scampbel/sidm_coffea_outputs/systematics_v2"
DATA_DIR = "/store/user/scampbel/sidm_coffea_outputs/systematics_data_v1"
BKG_DIR = None   # the simulated background, when not in MC_DIR (simulation_files)
RESULTS_DIR = "/store/user/scampbel/sidm_coffea_outputs/vr_abcd_4mu_results"
SLIDES = Path(__file__).resolve().parent / "slides"
CHANNEL = "SR_4mu"
PLANE = "iso_dphi"
REGIONS = "ABCD"
VR_KEYS = ("PP", "PD", "DP")
INVERTED = {"PP": ("leg0", "leg1"), "PD": ("leg0",), "DP": ("leg1",)}
VR_FLOOR, VR_CEILING = 150.0, 400.0
BASE = dict(iso_cut=0.3, iso_floor=0.0, other_iso_cut=0.5)
# pixel_hit_max is the upper edge of the last pixel-hit bin kept (the abcd6d_* edges sit at
# 0.5, 2.5 and 3.5), so 2.5 keeps at most two hits and 3.5 at most three
CONFIGS = {
    "N20": dict(label=r"nominal, $|\Delta\phi|$ 2.0", pixel_hit_max=2.5, dphi_cut=2.0),
    "N24": dict(label=r"nominal, $|\Delta\phi|$ 2.4", pixel_hit_max=2.5, dphi_cut=2.4),
    "R20": dict(label=r"relaxed, $|\Delta\phi|$ 2.0", pixel_hit_max=3.5, dphi_cut=2.0),
    "R24": dict(label=r"relaxed, $|\Delta\phi|$ 2.4", pixel_hit_max=3.5, dphi_cut=2.4),
}
DATA_APPROVAL = ("2026-11-21, the user: A, B, C, D of the validation regions PP, PD, DP at "
                 "150 <= m_LJLJ < 400 GeV, nominal and relaxed displacement, |dphi| boundary 2.0 "
                 "and 2.4, compared with simulation; signal-plane region B at nominal displacement "
                 "for the transfer factors; signal-plane region A never read")
SR_BLIND = ss.SR_BLIND
# the final state of the signal samples of each channel ("4Mu" for SR_4mu)
FINAL_STATE = {channel: fs for fs, channel in ss.FINAL_STATE_CHANNEL.items()}
# how the cards' headers name the approval of their data
CARD_APPROVAL = "approved 2026-11-21"


def selections(config):
    """{region set: Selection} of one configuration: the signal plane and the three VRs"""
    wp = dict(BASE, **{k: v for k, v in CONFIGS[config].items() if k != "label"})
    out = {"SR": st.Selection(f"SR {config}", **wp)}
    for key in VR_KEYS:
        out[key] = st.Selection(f"{key} {config}", **wp, invert_disp=INVERTED[key],
                                mass_ceiling=VR_CEILING)
    return out


def data_reads(config):
    """The (region set, region index) pairs a data step of this configuration reads: A to D of
    every VR, and, at nominal displacement, region B of the signal plane (transfer factors)"""
    reads = [(key, r) for key in VR_KEYS for r in range(4)]
    if CONFIGS[config]["pixel_hit_max"] == 2.5:
        reads.append(("SR", 1))
    return reads


# --- EOS ---------------------------------------------------------------------------------
def write_json(obj, name, directory=None):
    """Write obj as JSON to directory on EOS (through xrootd, RESULTS_DIR by default), readable by
    the owner only"""
    fs, root = fsspec.core.url_to_fs(ss.eos_url(directory or RESULTS_DIR))
    fs.makedirs(root, exist_ok=True)
    with fs.open(f"{root}/{name}", "w") as handle:
        json.dump(obj, handle, indent=1)
    return f"{ss.eos_url(directory or RESULTS_DIR)}/{name}"


def read_json(name, directory=None):
    """The JSON written by write_json"""
    fs, root = fsspec.core.url_to_fs(ss.eos_url(directory or RESULTS_DIR))
    with fs.open(f"{root}/{name}") as handle:
        return json.load(handle)


# --- simulation --------------------------------------------------------------------------
def weight_keys(registry):
    """The event weights the simulation is sliced with: the corrected nominal weight, the
    uncorrected one (genWeight alone), and every up and down variation of the registry; a
    variant entry (the isolation scaled for the jet energy) is keyed 'variant<name>'"""
    keys = ["nominal", "uncorrected"]
    for entry in registry.values():
        if "syst" in entry:
            keys += [f"{entry['syst']}Up", f"{entry['syst']}Down"]
        elif "variant" in entry:
            keys.append(f"variant{entry['variant']}")
    return keys


def _slice(out, sample, selection, key):
    """{region: Shape} of one sample for one selection and weight key"""
    if key.startswith("variant"):
        return st.region_shapes_6d(out, CHANNEL, PLANE, sample, selection=selection,
                                   variant=key[len("variant"):])
    return st.region_shapes_6d(out, CHANNEL, PLANE, sample, selection=selection, syst=key)


def grid_points(samples, xs):
    """The signal points of the safety check: a model cross section and L_xy >= 3 cm (the 96 of
    the limit grid, 4mu and 2mu2e; the 2mu2e samples leak into the 4mu channel)"""
    return sorted(p for p in samples if p in xs and pt.parse_point(p)["lxy"] >= 3.0)


def simulation_files(directory=None, background_directory=None):
    """The .coffea URLs of the corrected simulation, never systematics_study.EXCLUDED_BACKGROUNDS:
    every file of directory (MC_DIR by default), or, with a background directory (BKG_DIR by
    default; a campaign that remade the signal alone, as systematics_v4, keeps the background of
    an earlier one), the signal of directory and the background of background_directory"""
    def name(url):
        return url.rsplit("/", 1)[-1][:-len(".coffea")]
    directory = directory or MC_DIR
    background_directory = background_directory or BKG_DIR
    files = [u for u in ss.list_coffea(directory) if name(u) not in ss.EXCLUDED_BACKGROUNDS]
    if background_directory and background_directory != directory:
        files = [u for u in files if dt.parse_signal_name(name(u)) is not None]
        files += [u for u in ss.list_coffea(background_directory)
                  if name(u) not in ss.EXCLUDED_BACKGROUNDS and dt.parse_signal_name(name(u)) is None]
    if not files:
        raise FileNotFoundError(f"no .coffea files in {directory}")
    return files


def simulation_inputs(directory=None, registry=None, campaign=None, background_directory=None,
                      configs=None):
    """{config: {set: {weight: {"background": {sample: {region: Shape}},
    "signal": {point: {region: Shape}}}}}} from one pass over the corrected simulation.

    Background: every sample but systematics_study.EXCLUDED_BACKGROUNDS, every weight key (its
    nominal shapes for a variation its campaign lacks, has_weight).
    Signal: the 96 grid points; the points of the channel's final state with every weight key (for
    the limits), the others with the nominal weight only (for the safety check). Stops at a data
    sample. directory, background_directory and campaign as simulation_files and CAMPAIGN;
    configs, the configurations sliced, every one of CONFIGS by default."""
    registry = registry or ss.load_registry()
    keys = weight_keys(registry)
    xs = pt.theory_xs_fb()
    dt.use_campaign(campaign or CAMPAIGN)
    configs = list(configs or CONFIGS)
    sels = {c: selections(c) for c in configs}
    mc = {c: {s: {k: {"background": {}, "signal": {}} for k in keys} for s in sels[c]}
          for c in configs}
    for url in simulation_files(directory, background_directory):
        name = url.rsplit("/", 1)[-1][:-len(".coffea")]
        info = dt.parse_signal_name(name)
        if info is not None and not grid_points([name], xs):
            continue
        for sample, out in dt.read_coffea(url).items():
            if not dt.is_simulation(sample, out):
                raise ValueError(f"{url}: {sample} is data; this reads simulation only")
            kind = "background" if info is None else "signal"
            mine = (keys if kind == "background" or info["final_state"] == FINAL_STATE[CHANNEL]
                    else ["nominal"])
            for c in configs:
                for s, sel in sels[c].items():
                    for k in mine:
                        # a background of an earlier campaign lacks the variations added since
                        # (dsa_muon_id in systematics_v3): its nominal shapes, no shift
                        use = k if kind == "signal" or has_weight(out, k) else "nominal"
                        regions = _slice(out, sample, sel, use)
                        if regions:
                            mc[c][s][k][kind][sample] = regions
    return mc


def has_weight(out, key):
    """Whether a sample's abcd6d histogram of the channel holds a weight key of weight_keys"""
    name = st.SIXD_HISTS[CHANNEL]
    if key.startswith("variant"):
        return name + key[len("variant"):] in out["hists"]
    h = out["hists"].get(name)
    if h is None:
        return False
    if "syst" not in [a.name for a in h.axes]:
        return key == "nominal"
    return key in list(h.axes["syst"])


def totals(per_sample, r):
    """(sumw, sumw2) arrays of region r summed over the samples of {sample: {region: Shape}}"""
    shapes = [regs[r] for regs in per_sample.values() if r in regs]
    if not shapes:
        raise ValueError(f"no sample has region {REGIONS[r]}")
    return (np.sum([s.sumw for s in shapes], axis=0), np.sum([s.sumw2 for s in shapes], axis=0))


# --- the safety check --------------------------------------------------------------------
def _arrays(mc_config, members, xs, points):
    """The background (sumw, sumw2), each point's signal at its model cross section, and each
    background sample's (sumw, sumw2), over the bins of the given (set, region) members, joined"""
    b, b_w2, signal = [], [], {p: [] for p in points}
    samples = sorted({s for key, _ in members for s in mc_config[key]["nominal"]["background"]})
    per_sample = {s: ([], []) for s in samples}
    for key, r in members:
        nominal = mc_config[key]["nominal"]
        w, w2 = totals(nominal["background"], r)
        b.append(w)
        b_w2.append(w2)
        for sample in samples:
            regs = nominal["background"].get(sample, {})
            per_sample[sample][0].append(regs[r].sumw if r in regs else np.zeros_like(w))
            per_sample[sample][1].append(regs[r].sumw2 if r in regs else np.zeros_like(w))
        for p in points:
            regs = nominal["signal"].get(p, {})
            signal[p].append(regs[r].sumw * xs[p] if r in regs else np.zeros_like(w))
    join = np.concatenate
    return (join(b), join(b_w2), {s: (join(v[0]), join(v[1])) for s, v in per_sample.items()},
            {p: join(v) for p, v in signal.items()})


def safety_row(mc, config, label, members, xs, points):
    """One row of the safety table: the region (or union) of the given members judged with the
    group's criteria, worst case over the points, and again with the heaviest simulated
    background event taken out of its bin (the stress test)"""
    b, b_w2, per_sample, signal = _arrays(mc[config], members, xs, points)
    metrics, worst, verdicts = ss._judge(signal, b, b_w2)  # pylint: disable=protected-access
    row = {"config": config, "region": label, "members": [list(m) for m in members],
           "points": len(points), "B": float(b.sum()),
           "neff": float(b.sum() ** 2 / b_w2.sum()) if b_w2.sum() > 0 else 0.0,
           "worst point": worst, "S": metrics[worst]["S"],
           "contam": max(m["contam"] for m in metrics.values()),
           "z": max(m["z"] for m in metrics.values()),
           "z_binned_all": max(m["z_binned_all"] for m in metrics.values()),
           "s_sparse": verdicts["s_sparse"], "b_sparse": verdicts["b_sparse"]}
    for use in ("counting", "shape", "sparse bins"):
        row[use], row[f"{use} branch"] = verdicts[use]
    best = (0.0, None, None)
    for sample, (w, w2) in per_sample.items():
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = np.where(w > 0, w2 / w, 0.0)
        i = int(np.argmax(ratio))
        if ratio[i] > best[0]:
            best = (float(ratio[i]), sample, i)
    b_cut = b.copy()
    if best[1] is not None:
        b_cut[best[2]] = max(b_cut[best[2]] - best[0], 0.0)
    cut = ss._judge(signal, b_cut, b_w2)[2]  # pylint: disable=protected-access
    row["heaviest event"] = f"{best[1]}, weight {best[0]:.3g}" if best[1] else "none"
    row["B without it"] = float(b_cut.sum())
    for use in ("counting", "shape", "sparse bins"):
        row[f"{use}, stress test"] = cut[use][0]
    return row


def member_label(key, r):
    """'VR PP A' or 'signal plane B'"""
    return f"{'signal plane' if key == 'SR' else 'VR ' + key} {REGIONS[r]}"


def safety_table(mc, xs=None):
    """The safety rows of every region a data step reads, per configuration, and of the union of
    those safe only through the S < 1 rule (which per region does not bound their sum)"""
    xs = xs or pt.theory_xs_fb()
    points = grid_points(next(iter(mc.values()))["SR"]["nominal"]["signal"], xs)
    if len(points) != 96:
        raise ValueError(f"{len(points)} grid points, not the 96 of the limit grid")
    rows = []
    for config in CONFIGS:
        mine = [safety_row(mc, config, member_label(k, r), [(k, r)], xs, points)
                for k, r in data_reads(config)]
        by_events = [row["members"][0] for row in mine if ss.passes(row)
                     and "events" in (row["counting branch"], row["shape branch"])]
        if len(by_events) > 1:
            mine.append(safety_row(mc, config, "union of the S < 1 regions",
                                   [tuple(m) for m in by_events], xs, points))
        rows += mine
    return rows


def readable(rows, config):
    """The (set, region) pairs of a configuration that may be read in data: every verdict safe
    (systematics_study.passes), the ones safe only through S < 1 dropped if their union is not"""
    mine = [r for r in rows if r["config"] == config]
    union = next((r for r in mine if r["region"] == "union of the S < 1 regions"), None)
    out = []
    for row in mine:
        if row["region"] == "union of the S < 1 regions" or not ss.passes(row):
            continue
        if (union is not None and not ss.passes(union)
                and "events" in (row["counting branch"], row["shape branch"])):
            continue
        out.append(tuple(row["members"][0]))
    return out


def require_safe(rows, config, reads):
    """Stop unless every (set, region) a data step of this configuration reads is readable"""
    allowed = set(readable(rows, config))
    refused = [member_label(*m) for m in reads if tuple(m) not in allowed]
    if refused:
        raise RuntimeError(f"{config}: not safe to read in data: {refused}")


# --- data --------------------------------------------------------------------------------
def data_regions(rows, directory=DATA_DIR):
    """{config: {set: {region: Shape}}} of the data reads of every configuration, summed over the
    data samples, after require_safe passes for all of them. VRs only inside their 150-400 GeV
    window; of the signal plane only region B, never region A."""
    for config in CONFIGS:
        require_safe(rows, config, data_reads(config))
    dt.use_campaign(CAMPAIGN)
    sels = {c: selections(c) for c in CONFIGS}
    total = {c: {} for c in CONFIGS}
    files = ss.list_coffea(directory)
    if not files:
        raise FileNotFoundError(f"no .coffea files in {directory}")
    for url in files:
        for sample, out in dt.read_coffea(url).items():
            if dt.is_simulation(sample, out):
                raise ValueError(f"{url}: {sample} is simulation, not data")
            for config in CONFIGS:
                wanted = {}
                for key, r in data_reads(config):
                    wanted.setdefault(key, []).append(r)
                for key, regs in wanted.items():
                    sel = sels[config][key]
                    if key == "SR":
                        if sel.invert_disp or sel.mass_ceiling is not None or 0 in regs:
                            raise RuntimeError("signal-plane region A requested: BLINDING")
                        got = st.region_shapes_6d(out, CHANNEL, PLANE, sample, selection=sel,
                                                  allow_data_sr=False, regions=regs)
                    else:
                        if not sel.invert_disp or sel.mass_ceiling > VR_CEILING:
                            raise RuntimeError(f"{key}: not an approved VR and window")
                        got = st.region_shapes_6d(out, CHANNEL, PLANE, sample, selection=sel,
                                                  allow_data_sr=True, regions=regs)
                    if not got:
                        continue
                    if set(got) - set(regs) or (key == "SR" and dt.SR_ABCD_REGION in got):
                        raise RuntimeError(f"{sample} {key}: unrequested region sliced: BLINDING")
                    for r, shape in got.items():
                        if key != "SR" and (shape.edges[0] < VR_FLOOR - 1e-9
                                            or shape.edges[-1] > VR_CEILING + 1e-9):
                            raise RuntimeError(f"{key}: outside the approved window")
                        slot = total[config].setdefault(key, {})
                        slot[r] = slot[r] + shape if r in slot else shape
    for config, sets in total.items():
        for key, regs in sets.items():
            for r, shape in regs.items():
                if not np.allclose(shape.sumw, shape.sumw2):
                    raise ValueError(f"{config} {key} {REGIONS[r]}: data with non-unit weights")
    return total


def data_payload(data):
    """JSON-ready form of data_regions, with the approval and the blinding mark"""
    return {"approved": DATA_APPROVAL, "signal-plane region A": SR_BLIND,
            "regions": {c: {k: {REGIONS[r]: s.to_dict() for r, s in regs.items()}
                            for k, regs in sets.items()} for c, sets in data.items()}}


def data_from_payload(payload):
    """Inverse of data_payload, checking that no signal-plane region A came back"""
    out = {}
    for c, sets in payload["regions"].items():
        out[c] = {}
        for k, regs in sets.items():
            if k == "SR" and "A" in regs:
                raise RuntimeError("signal-plane region A in the stored data: BLINDING")
            out[c][k] = {REGIONS.index(R): st.Shape.from_dict(s) for R, s in regs.items()}
    return out


# --- results -----------------------------------------------------------------------------
def closure(a, b, c, d):
    """A/B, C/D and kappa = AD/BC with Poisson errors, and the Fisher exact p of the 2x2 table
    (whether A/B and C/D differ), for integer counts"""
    from scipy.stats import fisher_exact  # pylint: disable=import-outside-toplevel
    ab = a / b if b > 0 else float("nan")
    cd = c / d if d > 0 else float("nan")
    kappa = a * d / (b * c) if b > 0 and c > 0 else float("nan")
    rel = lambda *n: math.sqrt(sum(1.0 / x for x in n)) if min(n) > 0 else float("nan")
    p = float(fisher_exact([[int(a), int(b)], [int(c), int(d)]])[1])
    return {"A/B": (ab, ab * rel(a, b)), "C/D": (cd, cd * rel(c, d)),
            "kappa": (kappa, kappa * rel(a, b, c, d)), "fisher_p": p}


def mc_yields(mc, config, key, registry):
    """{region: {...}} of the simulated background in one region set: the corrected yield, its
    statistical error, effective number of events (sum w)^2 / sum w^2, the uncorrected yield,
    and the relative shift of each registry entry"""
    sets = mc[config][key]
    out = {}
    for r in range(4):
        w, w2 = totals(sets["nominal"]["background"], r)
        y, v = float(w.sum()), float(w2.sum())
        row = {"y": y, "stat": math.sqrt(v), "neff": y * y / v if v > 0 else 0.0,
               "uncorrected": float(totals(sets["uncorrected"]["background"], r)[0].sum()),
               "syst": {}}
        for name, entry in registry.items():
            if "flat" in entry or "per_lj" in entry:
                row["syst"][name] = ss.flat_factor(entry, CHANNEL) - 1
            elif "syst" in entry:
                up = float(totals(sets[f"{entry['syst']}Up"]["background"], r)[0].sum())
                down = float(totals(sets[f"{entry['syst']}Down"]["background"], r)[0].sum())
                row["syst"][name] = abs(up - down) / 2 / y if y > 0 else 0.0
            else:
                var = float(totals(sets[f"variant{entry['variant']}"]["background"], r)[0].sum())
                row["syst"][name] = abs(var - y) / y if y > 0 else 0.0
        row["syst_total"] = math.sqrt(sum(x * x for x in row["syst"].values()))
        out[r] = row
    return out


def mc_ratio(mc, config, key, registry, numerator, denominator):
    """A simulated ratio of region yields (numerator/denominator, region indices or tuples of them
    for a product such as AD/BC), its statistical error, and its systematic error: the ratio taken
    with every registry variation (flat entries cancel), shifts added in quadrature"""
    sets = mc[config][key]

    def value(weight):
        y = {r: float(totals(sets[weight]["background"], r)[0].sum()) for r in range(4)}
        n = math.prod(y[r] for r in numerator)
        d = math.prod(y[r] for r in denominator)
        return n / d if d > 0 else float("nan")
    nominal = value("nominal")
    stat_rel2 = 0.0
    for r in tuple(numerator) + tuple(denominator):
        w, w2 = totals(sets["nominal"]["background"], r)
        stat_rel2 += float(w2.sum()) / float(w.sum()) ** 2 if w.sum() > 0 else float("nan")
    shifts = []
    for entry in registry.values():
        if "syst" in entry:
            shifts.append(abs(value(f"{entry['syst']}Up") - value(f"{entry['syst']}Down")) / 2)
        elif "variant" in entry:
            shifts.append(abs(value(f"variant{entry['variant']}") - nominal))
    return nominal, nominal * math.sqrt(stat_rel2), math.sqrt(sum(s * s for s in shifts))


RATIOS = {"A/B": ((0,), (1,)), "C/D": ((2,), (3,)), "kappa": ((0, 3), (1, 2))}
COMBOS = {"PP": ((("PP",), 1),), "PD": ((("PD",), 1),), "DP": ((("DP",), 1),),
          "sum": ((VR_KEYS, 1),),
          # each leg's displacement effect, assumed to multiply: TF = TF(DP) TF(PD) / TF(PP)
          "dr": ((("DP",), 1), (("PD",), 1), (("PP",), -1))}


def transfer_factor(counts, ratio, combo):
    """(TF, relative error from Poisson counts) of a transfer factor ('A/B' or 'C/D') from the VR
    counts {set: [A, B, C, D]}, for one VR, their sum, or the double ratio"""
    (i_num,), (i_den,) = RATIOS[ratio]
    tf, rel2 = 1.0, 0.0
    for keys, power in COMBOS[combo]:
        n = sum(counts[k][i_num] for k in keys)
        d = sum(counts[k][i_den] for k in keys)
        if n <= 0 or d <= 0:
            return float("nan"), float("nan")
        tf *= (n / d) ** power
        rel2 += 1.0 / n + 1.0 / d
    return tf, math.sqrt(rel2)


def homogeneity(nums, dens, toys=400000, seed=20261121):
    """Pearson chi2 of a common pass fraction num/(num+den) across the VRs and its p-value from
    binomial toys at the pooled fraction, each toy re-estimating it (k - 1 degrees of freedom);
    as in the transfer-factor deck of limit_plotting"""
    nums, dens = np.asarray(nums, float), np.asarray(dens, float)
    n = nums + dens
    p = nums.sum() / n.sum()

    def chi2(a):
        a = np.atleast_2d(a)
        p_hat = a.sum(axis=-1, keepdims=True) / n.sum()
        return np.sum((a - n * p_hat) ** 2 / (n * p_hat * (1 - p_hat)), axis=-1)
    obs = float(chi2(nums)[0])
    sims = np.random.default_rng(seed).binomial(n.astype(int), p, size=(toys, len(n)))
    return obs, float(np.mean(chi2(sims) >= obs - 1e-9))


def binned_closure(shapes):
    """Region A against A_i = B_i sum C / sum D, bin by bin, for {region: Shape} of one VR: the
    prediction, its covariance (B_i, sum C, sum D Poisson; the common C/D factor correlates the
    bins), chi2 and its number of bins, and the toy p-value (Poisson toys of all four regions
    around the observed B, C, D, region A at the prediction)"""
    a, b, c, d = (shapes[r] for r in range(4))
    tf = c.sumw.sum() / d.sumw.sum()
    rel2 = c.sumw2.sum() / c.sumw.sum() ** 2 + d.sumw2.sum() / d.sumw.sum() ** 2
    pred = b.sumw * tf
    cov = np.diag(b.sumw2 * tf ** 2) + np.outer(pred, pred) * rel2
    v = cov + np.diag(a.sumw2)
    keep = np.diag(v) > 0
    res = (a.sumw - pred)[keep]
    chi2 = float(res @ np.linalg.solve(v[np.ix_(keep, keep)], res))
    rng = np.random.default_rng(20261121)
    n = 200000
    toy_a = rng.poisson(pred, size=(n, len(pred))).astype(float)
    toy_b = rng.poisson(b.sumw, size=(n, len(pred))).astype(float)
    toy_c = rng.poisson(c.sumw.sum(), size=n).astype(float)
    toy_d = rng.poisson(d.sumw.sum(), size=n).astype(float)
    ok = (toy_c > 0) & (toy_d > 0)
    toy_a, toy_b, toy_c, toy_d = toy_a[ok], toy_b[ok], toy_c[ok], toy_d[ok]
    t = toy_c / toy_d
    p_toy = toy_b * t[:, None]
    eye = np.eye(len(pred))
    vv = ((toy_b * t[:, None] ** 2 + toy_a)[:, :, None] * eye
          + p_toy[:, :, None] * p_toy[:, None, :] * (1 / toy_c + 1 / toy_d)[:, None, None]
          + 1e-12 * eye)
    r_t = toy_a - p_toy
    chi2_t = np.einsum("ij,ij->i", r_t, np.linalg.solve(vv, r_t[..., None])[..., 0])
    return {"edges": [float(e) for e in a.edges], "a": a.sumw.tolist(),
            "pred": pred.tolist(), "pred_err": np.sqrt(np.diag(cov)).tolist(),
            "chi2": chi2, "ndf": int(keep.sum()), "p_toy": float(np.mean(chi2_t >= chi2))}


def counts_of(regions):
    """[A, B, C, D] totals of {region: Shape}, None for a region not present"""
    return [float(regions[r].sumw.sum()) if r in regions else None for r in range(4)]


# --- tables and figures for the deck -------------------------------------------------------
NAMES = {"SR": "signal plane", "PP": "PP", "PD": "PD", "DP": "DP", "sum": "PP+PD+DP"}
COMBO_TEX = {"PP": "PP", "PD": "PD", "DP": "DP", "sum": "PP+PD+DP", "dr": r"DP$\times$PD/PP"}
# the transfer-factor deck of limit_plotting (<= 2 pixel hits, |dphi| 2.0, campaign
# sixd_inclusive_v1 without corrections), whose tables are shown as they are
ASIS_SLIDES = Path("/uscms_data/d3/scampbel/CMSSW_17_0_0_pre4/src/SIDM/sidm/studies/"
                   "limit_plotting/slides")
ASIS_FRAGMENTS = {"tf4_counts.tex": "asis_counts.tex", "tf4_mc.tex": "asis_mc.tex",
                  "tf4_tf.tex": "asis_tf.tex", "tf4_limits.tex": "asis_limits.tex"}
ASIS_LIMITS = Path("/uscms_data/d3/scampbel/CMSSW_17_0_0_pre4/src/SIDM/sidm/studies/"
                   "limit_plotting/campaigns/sixd_inclusive_v1/limits_6d_tfAB_sum_4mu_iso03_dphi20_v1")
# the same campaign at <= 3 pixel hits, |dphi| 2.0: VR data read 2026-11-10 and the simulation
EARLIER = Path("/uscms_data/d3/scampbel/CMSSW_17_0_0_pre4/src/SIDM/sidm/studies/"
               "limit_plotting/campaigns/sixd_inclusive_v1")


def num(x):
    """Three significant figures at most, never in exponent form; '--' for nan"""
    if x is None or x != x:
        return "--"
    if x == 0:
        return "0"
    if abs(x) >= 100:
        return f"{x:.0f}"
    digits = max(0, 2 - int(math.floor(math.log10(abs(x)))))
    return f"{x:.{digits}f}"


def num2(x):
    """Two significant figures, never in exponent form; '--' for nan"""
    if x is None or x != x:
        return "--"
    if x == 0:
        return "0"
    if abs(x) >= 10:
        return f"{x:.0f}"
    digits = max(0, 1 - int(math.floor(math.log10(abs(x)))))
    return f"{x:.{digits}f}"


def pm(value, error):
    """'$v \\pm e$' with the error's two significant figures setting the decimals"""
    if value != value or error != error:
        return "undefined"
    if error <= 0:
        return f"${num(value)}$"
    digits = max(0, 1 - int(math.floor(math.log10(error))))
    return f"${value:.{digits}f} \\pm {error:.{digits}f}$"


def data_counts(data, config):
    """{set: [A, B, C, D]} of the VR data of a configuration, with their sum"""
    out = {k: counts_of(data[config][k]) for k in VR_KEYS}
    out["sum"] = [sum(out[k][r] for k in VR_KEYS) for r in range(4)]
    return out


def results(mc, data, registry=None):
    """Every number of the deck, from the corrected simulation and the data reads"""
    registry = registry or ss.load_registry()
    res = {"configs": {c: CONFIGS[c]["label"] for c in CONFIGS}, "data": {}, "closure": {},
           "mc": {}, "mc_ratios": {}, "binned": {}, "tf": {}, "homogeneity": {}, "sr_b": {}}
    for c in CONFIGS:
        counts = data_counts(data, c)
        res["data"][c] = counts
        res["closure"][c] = {k: closure(*counts[k]) for k in counts}
        res["mc"][c] = {k: mc_yields(mc, c, k, registry) for k in ("SR",) + VR_KEYS}
        res["mc_ratios"][c] = {k: {name: mc_ratio(mc, c, k, registry, *RATIOS[name])
                                   for name in RATIOS} for k in ("SR",) + VR_KEYS}
        res["binned"][c] = {k: binned_closure(data[c][k]) for k in VR_KEYS
                            if all(data[c][k][r].sumw.sum() > 0 for r in range(4))}
        res["homogeneity"][c] = {
            name: homogeneity([counts[k][RATIOS[name][0][0]] for k in VR_KEYS],
                              [counts[k][RATIOS[name][1][0]] for k in VR_KEYS])
            for name in ("A/B", "C/D")}
        if "SR" in data[c]:
            n_b = float(data[c]["SR"][1].sumw.sum())
            res["sr_b"][c] = {"total": n_b, "bins": data[c]["SR"][1].sumw.tolist(),
                              "edges": [float(e) for e in data[c]["SR"][1].edges]}
            mc_counts = {k: [res["mc"][c][k][r]["y"] for r in range(4)] for k in VR_KEYS}
            res["tf"][c] = {}
            for ratio in ("A/B", "C/D"):
                for combo in COMBOS:
                    tf, rel = transfer_factor(counts, ratio, combo)
                    tf_mc, _ = transfer_factor(mc_counts, ratio, combo)
                    pred = n_b * tf
                    err = pred * math.sqrt(1.0 / n_b + rel ** 2) if n_b > 0 else float("nan")
                    res["tf"][c][f"{ratio} {combo}"] = {"tf": tf, "rel": rel, "pred": pred,
                                                        "pred_err": err, "tf_mc": tf_mc}
    return res


def earlier_relaxed():
    """The <= 3 pixel-hit, |dphi| 2.0 VR numbers of the earlier campaign (sixd_inclusive_v1):
    {set: [A, B, C, D]} of data, read 2026-11-10, and {set: [(yield, n_eff)] * 4} of simulation"""
    d = json.loads((EARLIER / "wp_4mu_px3_shapefit" / "data_shapes_VR.json").read_text())
    data = {k: [float(np.sum(d["regions"][k][R]["sumw"])) for R in REGIONS] for k in VR_KEYS}
    data["sum"] = [sum(data[k][r] for k in VR_KEYS) for r in range(4)]
    sim = {}
    for key in ("SR",) + VR_KEYS:
        p = json.loads((EARLIER / "vr_safety_4mu_px3" / f"shapes_{key}.json").read_text())
        row = []
        for r in range(4):
            w = w2 = 0.0
            for per in p["background"].values():
                shape = per.get(CHANNEL, {}).get(str(r))
                if shape:
                    w += float(np.sum(shape["sumw"]))
                    w2 += float(np.sum(shape["sumw2"]))
            row.append((w, w * w / w2 if w2 > 0 else 0.0))
        sim[key] = row
    return data, sim


def _data_rows(counts):
    lines = []
    for key in VR_KEYS + ("sum",):
        a, b, c, d = counts[key]
        cl = closure(a, b, c, d)
        lines.append(f"    {NAMES[key]} & {a:.0f} & {b:.0f} & {c:.0f} & {d:.0f} & "
                     f"{pm(*cl['A/B'])} & {pm(*cl['C/D'])} & {pm(*cl['kappa'])} & "
                     f"{cl['fisher_p']:.2f} \\\\")
    return lines


def write_fragments(res, figures=True):
    """The deck's LaTeX fragments (and figures) in slides/: the tables of every configuration, the
    tables of the transfer-factor deck as they are, and the numbers as macros"""
    import shutil  # pylint: disable=import-outside-toplevel
    SLIDES.mkdir(parents=True, exist_ok=True)
    for src, dst in ASIS_FRAGMENTS.items():
        shutil.copyfile(ASIS_SLIDES / src, SLIDES / dst)
    frag, macros = {}, {}
    tag = {"N20": "NomTwo", "N24": "NomFour", "R20": "RelTwo", "R24": "RelFour"}
    for c in CONFIGS:
        t = tag[c]
        frag[f"vr_data_{c}.tex"] = _data_rows(res["data"][c])
        lines = []
        for key in ("SR",) + VR_KEYS:
            y = res["mc"][c][key]
            rat = res["mc_ratios"][c][key]
            cells = [f"{num(y[r]['y'])} ({y[r]['neff']:.1f})" for r in range(4)]
            ratios = []
            for name in ("A/B", "C/D"):
                v, s, sy = rat[name]
                ratios.append("--" if v != v else f"{num2(v)} $\\pm$ {num2(s)} $\\pm$ {num2(sy)}")
            lines.append(f"    {NAMES[key]} & " + " & ".join(cells + ratios) + " \\\\")
        frag[f"vr_mc_{c}.tex"] = lines
        lines = []
        for key in VR_KEYS:
            b = res["binned"][c].get(key)
            lines.append(f"    {key} & " + (f"{b['chi2']:.1f}/{b['ndf']} & {b['p_toy']:.2f}"
                                             if b else "undefined & --") + " \\\\")
        frag[f"vr_binned_{c}.tex"] = lines
        for name in ("A/B", "C/D"):
            chi2, p = res["homogeneity"][c][name]
            macros[f"hom{name[0]}{t}"] = f"{chi2:.1f}"
            macros[f"homP{name[0]}{t}"] = f"{p:.2f}"
        cl = res["closure"][c]["sum"]
        macros[f"abSum{t}"] = pm(*cl["A/B"])
        macros[f"cdSum{t}"] = pm(*cl["C/D"])
        macros[f"kappaSum{t}"] = pm(*cl["kappa"])
        for key in VR_KEYS:
            macros[f"ab{key}{t}"] = pm(*res["closure"][c][key]["A/B"])
        if c in res["tf"]:
            lines = []
            for ratio in ("A/B", "C/D"):
                for combo in COMBOS:
                    e = res["tf"][c][f"{ratio} {combo}"]
                    lines.append(f"    {ratio} & {COMBO_TEX[combo]} & {pm(e['tf'], e['tf'] * e['rel'])}"
                                 f" & {pm(e['pred'], e['pred_err'])} & {num(e['tf_mc'])} \\\\")
            frag[f"tf_{c}.tex"] = lines
            macros[f"srB{t}"] = f"{res['sr_b'][c]['total']:.0f}"
            e = res["tf"][c]["A/B sum"]
            macros[f"predSum{t}"] = pm(e["pred"], e["pred_err"])
    # the bin-by-bin closure of every configuration in one table
    lines = []
    for key in VR_KEYS:
        cells = []
        for c in CONFIGS:
            b = res["binned"][c].get(key)
            cells.append(f"{b['chi2']:.1f}/{b['ndf']} & {b['p_toy']:.2f}" if b else "undefined & --")
        lines.append(f"    {key} & " + " & ".join(cells) + " \\\\")
    frag["vr_binned_all.tex"] = lines
    # what moving the |dphi| boundary does, region by region, at each displacement cut
    lines = []
    for disp, (c0, c1) in (("nominal", ("N20", "N24")), ("relaxed", ("R20", "R24"))):
        for key in VR_KEYS:
            d0, d1 = res["data"][c0][key], res["data"][c1][key]
            m0 = [res["mc"][c0][key][r] for r in range(4)]
            m1 = [res["mc"][c1][key][r] for r in range(4)]
            cells = [f"{d0[r]:.0f} $\\to$ {d1[r]:.0f}" for r in range(4)]
            cells += [f"{m0[r]['neff']:.1f} $\\to$ {m1[r]['neff']:.1f}" for r in range(4)]
            lines.append(f"    {disp} & {key} & " + " & ".join(cells) + " \\\\")
        lines.append("    \\midrule")
    frag["dphi_change.tex"] = lines[:-1]
    # systematic shifts of the simulated yields, largest over the VR regions, per configuration
    registry = ss.load_registry()
    lines = []
    for name in registry:
        cells = []
        for c in CONFIGS:
            vals = [res["mc"][c][k][r]["syst"][name] for k in VR_KEYS for r in range(4)
                    if res["mc"][c][k][r]["y"] > 0]
            cells.append(f"{100 * np.median(vals):.1f} / {100 * max(vals):.1f}")
        lines.append(f"    \\texttt{{{name.replace('_', chr(92) + '_')}}} & " + " & ".join(cells) + " \\\\")
    cells = []
    for c in CONFIGS:
        vals = [res["mc"][c][k][r]["syst_total"] for k in VR_KEYS for r in range(4)
                if res["mc"][c][k][r]["y"] > 0]
        cells.append(f"{100 * np.median(vals):.1f} / {100 * max(vals):.1f}")
    lines.append("    \\midrule")
    lines.append("    total (in quadrature) & " + " & ".join(cells) + " \\\\")
    frag["mc_syst.tex"] = lines
    # the corrections: corrected over uncorrected simulated yield, per region
    lines = []
    for c in CONFIGS:
        cells = []
        for key in VR_KEYS:
            for r in range(4):
                y = res["mc"][c][key][r]
                cells.append(num(y["y"] / y["uncorrected"]) if y["uncorrected"] > 0 else "--")
        lines.append(f"    {CONFIGS[c]['label']} & " + " & ".join(cells) + " \\\\")
    frag["mc_corrections.tex"] = lines
    # the earlier campaign at <= 3 pixel hits, |dphi| 2.0 (numbers read 2026-11-10)
    e_data, e_sim = earlier_relaxed()
    frag["earlier_data.tex"] = _data_rows(e_data)
    lines = []
    for key in ("SR",) + VR_KEYS:
        row = e_sim[key]
        ab = row[0][0] / row[1][0] if row[1][0] > 0 else float("nan")
        cd = row[2][0] / row[3][0] if row[3][0] > 0 else float("nan")
        lines.append(f"    {NAMES[key]} & " + " & ".join(f"{num(y)} ({n:.1f})" for y, n in row)
                     + f" & {num(ab)} & {num(cd)} \\\\")
    frag["earlier_mc.tex"] = lines
    for name, lines in frag.items():
        (SLIDES / name).write_text("\n".join(lines) + "\n")
    (SLIDES / "numbers.tex").write_text(
        "".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in macros.items()))
    made = []
    if figures:
        made.append(fig_ratios(res))
        for c in CONFIGS:
            made.append(fig_binned(res, c))
    return sorted(frag), made


COLOURS = {"PP": "#2a78d6", "PD": "#15916a", "DP": "#c67b00", "sum": "#222222"}


def fig_ratios(res):
    """A/B and C/D of every VR and their sum in each configuration: data (filled, Poisson errors)
    and corrected simulation (open)"""
    import matplotlib.pyplot as plt  # pylint: disable=import-outside-toplevel
    from matplotlib.lines import Line2D  # pylint: disable=import-outside-toplevel
    keys = VR_KEYS + ("sum",)
    with plt.rc_context(pt.GRID_RC):
        fig, axes = plt.subplots(1, 2, figsize=(13.0, 4.8), constrained_layout=True)
        for ax, name in zip(axes, ("A/B", "C/D")):
            for i, c in enumerate(CONFIGS):
                for j, key in enumerate(keys):
                    x = i + (j - 1.5) * 0.17
                    v, e = res["closure"][c][key][name]
                    if v == v:
                        ax.errorbar(x, v, yerr=e, fmt="o", color=COLOURS[key], ms=6, capsize=2)
                    else:
                        ax.annotate("undefined", (x, 0.12), rotation=90, fontsize=8,
                                    color=COLOURS[key], ha="center", va="bottom")
                    if key != "sum":
                        mv = res["mc_ratios"][c][key][name][0]
                        if mv == mv and mv > 0:
                            ax.plot(x, mv, "s", mfc="white", mec=COLOURS[key], ms=6)
            ax.axhline(1.0, color="0.5", lw=1.0, ls="--")
            ax.set_xticks(range(len(CONFIGS)), [CONFIGS[c]["label"] for c in CONFIGS],
                          fontsize=10)
            ax.set_yscale("log")
            ax.set_ylim(0.1, 30.0)
            ax.set_ylabel(name)
            ax.grid(alpha=0.25, which="both", axis="y")
        handles = [Line2D([], [], color=COLOURS[k], marker="o", ls="", label=NAMES[k])
                   for k in keys]
        handles += [Line2D([], [], color="0.3", marker="o", ls="", label="data"),
                    Line2D([], [], color="0.3", marker="s", mfc="white", ls="",
                           label="simulation (corrected)")]
        fig.legend(handles=handles, frameon=False, fontsize=10.5, ncol=6, loc="upper center",
                   bbox_to_anchor=(0.5, 0.0))
        pt.cms_label(axes, fontsize=12, data=True, text="Work in progress")
        return pt.save(fig, SLIDES / "figures", "vr_ratios", CAMPAIGN)


def fig_binned(res, config):
    """Region A of each VR in data against A_i = B_i sum C / sum D, bin by bin"""
    import matplotlib.pyplot as plt  # pylint: disable=import-outside-toplevel
    # sized for a full-width slide: the text stays above 7 pt there
    rc = dict(pt.GRID_RC, **{"font.size": 13, "axes.labelsize": 13, "xtick.labelsize": 11.5,
                             "ytick.labelsize": 11.5})
    with plt.rc_context(rc):
        fig = plt.figure(figsize=(9.8, 4.5), constrained_layout=True)
        gs = fig.add_gridspec(2, 3, height_ratios=[2.2, 1])
        tops = []
        for col, key in enumerate(VR_KEYS):
            ax = fig.add_subplot(gs[0, col])
            rax = fig.add_subplot(gs[1, col], sharex=ax)
            tops.append(ax)
            b = res["binned"][config].get(key)
            if b is None:
                empty = [REGIONS[r] for r in (2, 3) if not res["data"][config][key][r]]
                ax.text(0.5, 0.5, f"undefined:\nregion {' and '.join(empty)} holds\nno data event",
                        transform=ax.transAxes, ha="center", va="center", fontsize=12)
                ax.set_title(f"VR {key}", fontsize=12)
                ax.set_xticks([])
                ax.set_yticks([])
                rax.axis("off")
                continue
            edges = np.asarray(b["edges"])
            centres = 0.5 * (edges[:-1] + edges[1:])
            width = np.diff(edges) / 100.0
            a, pred, err = (np.asarray(b[k]) for k in ("a", "pred", "pred_err"))
            ax.fill_between(np.repeat(edges, 2)[1:-1], np.repeat((pred - err) / width, 2),
                            np.repeat((pred + err) / width, 2), color=COLOURS["PP"], alpha=0.22,
                            lw=0)
            ax.stairs(pred / width, edges, color=COLOURS["PP"], lw=1.8,
                      label=r"prediction $B_i \sum C/\sum D$")
            ax.errorbar(centres, a / width, yerr=np.sqrt(a) / width, fmt="o", color="black",
                        ms=5, capsize=2, label="region A, data")
            ax.set_yscale("log")
            ax.set_ylabel("events / 100 GeV" if col == 0 else "")
            ax.set_title(f"VR {key}: " + rf"$\chi^2$/ndf = {b['chi2']:.1f}/{b['ndf']}, "
                         f"p = {b['p_toy']:.2f}", fontsize=12)
            with np.errstate(divide="ignore", invalid="ignore"):
                ratio = np.where(pred > 0, a / pred, np.nan)
                rerr = np.where(pred > 0, np.sqrt(a) / pred, np.nan)
            rax.axhline(1.0, color=COLOURS["PP"], lw=1.4)
            rax.fill_between(np.repeat(edges, 2)[1:-1], np.repeat(1 - err / pred, 2),
                             np.repeat(1 + err / pred, 2), color=COLOURS["PP"], alpha=0.22, lw=0)
            rax.errorbar(centres, ratio, yerr=rerr, fmt="o", color="black", ms=5, capsize=2)
            rax.set_ylim(0, max(3.0, float(np.nanmax(ratio + rerr)) * 1.08))
            rax.set_ylabel("A / pred." if col == 0 else "")
            rax.set_xlabel(r"$m_{LJLJ}$ [GeV]")
        fig.suptitle(CONFIGS[config]["label"], fontsize=14)
        handles, labels = next(((h, l) for h, l in (a.get_legend_handles_labels() for a in tops)
                                if h), ([], []))
        if handles:
            fig.legend(handles, labels, frameon=False, fontsize=11.5, ncol=2, loc="upper center",
                       bbox_to_anchor=(0.5, 0.0))
        pt.cms_label(tops, fontsize=13, data=True, text="Work in progress")
        return pt.save(fig, SLIDES / "figures", f"vr_binned_{config}", CAMPAIGN)


# --- transfer-factor limits ----------------------------------------------------------------
MC_STAT_CAP = 2.0       # as datacard_tools.DatacardConfig.mc_stat_cap


def limit_points(mc, xs=None, config=None):
    """The hypotheses of the limits in the channel: its final state, a model cross section,
    L_xy >= 3 cm, signal in region A (of config; N20 if sliced, else the first configuration)"""
    xs = xs or pt.theory_xs_fb()
    config = config or ("N20" if "N20" in mc else next(iter(mc)))
    nominal = mc[config]["SR"]["nominal"]["signal"]
    return sorted(p for p in grid_points(nominal, xs) if p.startswith(f"{FINAL_STATE[CHANNEL]}_")
                  and nominal[p][0].sumw.sum() > 0)


def _signal_bins(mc, config, point, bins, weight):
    """(sumw, sumw2) of a point's signal in each card bin, a bin being a list of (set, region)"""
    out = []
    for members in bins:
        w = w2 = 0.0
        for key, r in members:
            regs = mc[config][key][weight]["signal"].get(point, {})
            if r in regs:
                w += float(regs[r].sumw.sum())
                w2 += float(regs[r].sumw2.sum())
        out.append((w, w2))
    return out


def tf_card(mc, config, point, ratio, combo, counts, n_b, registry):
    """One transfer-factor datacard, as the transfer-factor deck of limit_plotting writes it:
    bins signal-plane A and B, then the numerator and denominator regions of every VR term (each
    VR term summed over its VRs); background a free rateParam per control bin and region A =
    bNorm x TF; signal at 1 fb in every bin, with every registry entry as a nuisance and its
    simulation statistics. Region A's observation is the prediction, never data.
    Returns (text, prediction), or (None, nan) when the transfer factor is undefined."""
    (i_num,), (i_den,) = RATIOS[ratio]
    tf, _ = transfer_factor(counts, ratio, combo)
    if tf != tf:
        return None, float("nan")
    pred = n_b * tf
    names = [f"{CHANNEL}_A", f"{CHANNEL}_B"]
    members = [[("SR", 0)], [("SR", 1)]]
    obs = [pred, n_b]
    params = [("bNorm", names[1], n_b)]
    formula, pnames = "@0", ["bNorm"]
    for keys, power in COMBOS[combo]:
        tag = keys[0] if len(keys) == 1 else "VRsum"
        for r in (i_num, i_den):
            b = f"{tag}_vr{REGIONS[r]}"
            names.append(b)
            members.append([(k, r) for k in keys])
            n = sum(counts[k][r] for k in keys)
            obs.append(n)
            params.append((f"n_{tag}_{REGIONS[r]}", b, n))
            pnames.append(f"n_{tag}_{REGIONS[r]}")
        i_num, i_den = len(pnames) - 2, len(pnames) - 1
        formula += f"*@{i_num}/@{i_den}" if power > 0 else f"*@{i_den}/@{i_num}"
    nominal = _signal_bins(mc, config, point, members, "nominal")
    pad = 30
    sel = selections(config)["SR"]
    rows = []
    for name, entry in registry.items():
        if not ss.acts_in(entry, CHANNEL):
            continue   # a per_lj term of a lepton-jet type the channel lacks: a row of ones
        cells = []
        if "flat" in entry or "per_lj" in entry:
            factor = ss.flat_factor(entry, CHANNEL)
            kap = [f"{factor:.6g}" if w > 0 else "-" for w, _ in nominal]
        elif "syst" in entry:
            up = _signal_bins(mc, config, point, members, f"{entry['syst']}Up")
            down = _signal_bins(mc, config, point, members, f"{entry['syst']}Down")
            kap = [f"{d[0] / w:.5g}/{u[0] / w:.5g}" if w > 0 else "-"
                   for (w, _), u, d in zip(nominal, up, down)]
        else:
            var = _signal_bins(mc, config, point, members, f"variant{entry['variant']}")
            kap = [f"{v[0] / w:.5g}" if w > 0 and v[0] > 0 else "-"
                   for (w, _), v in zip(nominal, var)]
        for k in kap:
            cells += [k, "-"]
        rows.append((name, "lnN", cells))
    for i, (w, w2) in enumerate(nominal):
        if w <= 0 or w2 <= 0:
            continue
        rel = min(math.sqrt(w2) / w, MC_STAT_CAP)
        cells = []
        for j in range(len(names)):
            cells += [f"{1 + rel:.6g}" if j == i else "-", "-"]
        rows.append((f"mcstat_{names[i]}_signal", "lnN", cells))
    cells = names + [f"{o:.6g}" for o in obs] + [f"{w:.6g}" for w, _ in nominal]
    cells += [c for _, _, row in rows for c in row]
    width = max(len(c) for c in cells) + 2
    col = lambda vals: "".join(f"{v:<{width}}" for v in vals)
    lines = [
        f"# SIDM transfer-factor datacard -- {point}, {CHANNEL}, {config}",
        f"# selection: {sel.describe()}; VRs invert the displacement cut, "
        f"{VR_FLOOR:g} <= m_LJLJ < {VR_CEILING:g}",
        f"# background in A is bNorm x TF, TF = {ratio} {combo} = {tf:.4g}",
        "# signal normalised to 1 fb at 59.83 /fb (production cross section divided out), "
        f"corrected simulation ({CAMPAIGN}), so r = sigma / 1 fb",
        f"# DATA in signal-plane B and in the VR regions of the TF ({os.path.basename(DATA_DIR)}, "
        f"{CARD_APPROVAL}); signal-plane region A BLINDED, never read: its observation is "
        f"the prediction {pred:.4g}",
        f"imax {len(names)}  number of bins", "jmax 1  number of background processes",
        "kmax *  number of nuisance parameters", "-" * 96,
        "bin".ljust(pad) + col(names),
        "observation".ljust(pad) + col([f"{o:.6g}" for o in obs]), "-" * 96,
        "bin".ljust(pad) + col([b for b in names for _ in (0, 1)]),
        "process".ljust(pad) + col(["signal", "bkg"] * len(names)),
        "process".ljust(pad) + col(["0", "1"] * len(names)),
        "rate".ljust(pad) + col([v for w, _ in nominal for v in (f"{w:.6g}", "1")]), "-" * 96]
    name_w = max(len(n) for n, _, _ in rows) + 2
    lines += [f"{n:<{name_w}}{k:<7}" + col(c) for n, k, c in rows]
    lines.append("-" * 96)
    for name, b, start in params:
        lines.append(f"{name:<24}rateParam  {b:<16} bkg  {start:.6g}  [0,{max(start * 50, 1.0):.6g}]")
    lines.append(f"{'aNorm':<24}rateParam  {names[0]:<16} bkg  ({formula})  {','.join(pnames)}")
    text = "\n".join(lines) + "\n"
    observed = float(text.split("\nobservation")[1].split()[0])
    if not math.isclose(observed, pred, rel_tol=1e-5):
        raise RuntimeError(f"{point}: region-A observation is not the prediction: BLINDING")
    return text, pred


def write_tf_cards(mc, res, outdir, registry=None, configs=("N20", "N24")):
    """Every transfer-factor card set, one directory per configuration and variant, under outdir;
    returns {set name: (cards written, prediction)}"""
    registry = registry or ss.load_registry()
    points = limit_points(mc)
    summary = {}
    for config in configs:
        counts = res["data"][config]
        n_b = res["sr_b"][config]["total"]
        for ratio in ("A/B", "C/D"):
            for combo in COMBOS:
                name = f"tf{ratio.replace('/', '')}_{combo}_{config}"
                written, pred = 0, float("nan")
                for point in points:
                    text, pred = tf_card(mc, config, point, ratio, combo, counts, n_b, registry)
                    if text is None:
                        break
                    path = Path(outdir) / name / f"datacard_SR_4mu_{point}.txt"
                    path.parent.mkdir(parents=True, exist_ok=True)
                    path.write_text(text)
                    written += 1
                summary[name] = (written, pred)
    return summary


def tf_limit_rows(limits_dir, xs=None):
    """The limit rows (plot_tools.as_rows) of one card set, after checking the run was blinded
    and holds no observed limit"""
    import csv  # pylint: disable=import-outside-toplevel
    import yaml  # pylint: disable=import-outside-toplevel
    meta = yaml.safe_load((Path(limits_dir) / "limits.meta.yaml").read_text())
    if meta["combine"].get("blinded") is not True or meta["combine"].get("observed_limits_present"):
        raise RuntimeError(f"{limits_dir}: not a blinded, expected-only run")
    with open(Path(limits_dir) / "limits.csv", encoding="utf-8") as handle:
        if any(row.get("obs") for row in csv.DictReader(handle)):
            raise RuntimeError(f"{limits_dir}: an observed limit is present")
    return pt.as_rows(Path(limits_dir) / "limits.csv", xs or pt.theory_xs_fb())


def tf_limits_summary(limits_root, res, xs=None):
    """{set: {...}} of every transfer-factor limit set under limits_root (blinded runs only): the
    predicted background, the expected exclusions in all and per bound-state mass, the best limit,
    and the median ratio to the nominal transfer factor (A/B, PP+PD+DP) of the same configuration"""
    xs = xs or pt.theory_xs_fb()
    rows = {}
    for d in sorted(Path(limits_root).iterdir()):
        if (d / "limits.csv").exists():
            rows[d.name] = [r for r in tf_limit_rows(d, xs) if r["lxy"] >= 3.0 and r["signal"] in xs]
    out = {}
    for name, rr in rows.items():
        config = name.rsplit("_", 1)[1]
        ratio, combo = name[2:4], name.split("_")[1]
        ref = {r["signal"]: r["exp"] for r in rows[f"tfAB_sum_{config}"]}
        tf = res["tf"][config][f"{ratio[0]}/{ratio[1]} {combo}"]
        out[name] = {"config": config, "ratio": f"{ratio[0]}/{ratio[1]}", "combo": combo,
                     "prediction": tf["pred"], "n": len(rr),
                     "excluded": sum(r["r_theory"] < 1 for r in rr),
                     "by_mass": {m: sum(r["r_theory"] < 1 for r in rr if r["m_bound"] == m)
                                 for m in (200.0, 500.0, 800.0, 1000.0)},
                     "best": min(r["exp"] for r in rr),
                     "to_nominal": float(np.median([r["exp"] / ref[r["signal"]] for r in rr]))}
    return out, rows


def write_limit_fragments(summary, rows, xs=None):
    """The limits table of every configuration (as the transfer-factor deck's, without the
    simulated rows) and the comparison figure of the nominal transfer factor"""
    xs = xs or pt.theory_xs_fb()
    for config in ("N20", "N24"):
        lines = []
        for ratio in ("AB", "CD"):
            for combo in COMBOS:
                e = summary.get(f"tf{ratio}_{combo}_{config}")
                label = f"{ratio[0]}/{ratio[1]} & {COMBO_TEX[combo]}"
                if e is None:
                    lines.append(f"    {label} & undefined & & & & & & & \\\\")
                    continue
                lines.append(f"    {label} & {num(e['prediction'])} & {e['excluded']}/{e['n']} & "
                             + " & ".join(str(e["by_mass"][m]) for m in (200.0, 500.0, 800.0, 1000.0))
                             + f" & {num(e['best'])} & {e['to_nominal']:.2f} \\\\")
            if ratio == "AB":
                lines.append("    \\midrule")
        (SLIDES / f"tf_limits_{config}.tex").write_text("\n".join(lines) + "\n")
    # 2.4 over 2.0, hypothesis by hypothesis, for every variant defined at both
    lines = []
    for ratio in ("AB", "CD"):
        for combo in COMBOS:
            a, b = rows.get(f"tf{ratio}_{combo}_N20"), rows.get(f"tf{ratio}_{combo}_N24")
            if not a or not b:
                continue
            ref = {r["signal"]: r["exp"] for r in a}
            q = [r["exp"] / ref[r["signal"]] for r in b if r["signal"] in ref]
            lines.append(f"    {ratio[0]}/{ratio[1]} & {COMBO_TEX[combo]} & {np.median(q):.2f} & "
                         f"{min(q):.2f} & {max(q):.2f} \\\\")
    (SLIDES / "tf_limits_24_over_20.tex").write_text("\n".join(lines) + "\n")
    macros = {}
    for config, tag in (("N20", "NomTwo"), ("N24", "NomFour")):
        e = summary["tfAB_sum_" + config]
        macros[f"exclABsum{tag}"] = f"{e['excluded']}/{e['n']}"
        macros[f"bestABsum{tag}"] = num(e["best"])
    a_, b_ = rows["tfAB_sum_N20"], rows["tfAB_sum_N24"]
    ref = {r["signal"]: r["exp"] for r in a_}
    q = [r["exp"] / ref[r["signal"]] for r in b_]
    macros["ratioABsumFourTwo"] = f"{np.median(q):.2f}"
    macros["ratioABsumFourTwoMin"] = f"{min(q):.2f}"
    macros["ratioABsumFourTwoMax"] = f"{max(q):.2f}"
    (SLIDES / "limits_numbers.tex").write_text(
        "".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in macros.items()))
    asis = [r for r in pt.as_rows(ASIS_LIMITS / "limits.csv", xs)
            if r["fs"] == "4Mu" and r["lxy"] >= 3.0 and r["signal"] in xs]
    sets = {r"nominal, $|\Delta\phi|$ 2.0": rows["tfAB_sum_N20"],
            r"nominal, $|\Delta\phi|$ 2.4": rows["tfAB_sum_N24"],
            "earlier inputs, 2.0": asis}
    return pt.compare_limits_grid(
        sets, "4Mu", SLIDES / "figures", CAMPAIGN, name="tf_limits_AB_sum",
        colours={k: c for k, c in zip(sets, ("#2a78d6", "#15916a", "#222222"))},
        observed=False, band=True, data=True, theory=pt.theory_by_mass(xs),
        set_title="A/B, PP+PD+DP",
        title="4Mu, at most 2 pixel hits: expected 95% CL limits (blinded), transfer factor A/B")


def jsonable(obj):
    """obj with tuples as lists, numpy numbers as Python numbers, nan as None, keys as str"""
    if isinstance(obj, dict):
        return {str(k): jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [jsonable(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return jsonable(obj.tolist())
    if isinstance(obj, (np.floating, float)):
        return None if obj != obj else float(obj)
    if isinstance(obj, np.integer):
        return int(obj)
    return obj


def run_tf_limits(card_root, limits_root, log_dir):
    """Combine's blinded expected limits (run_combine_limits.py, --run blind by default) for every
    card set under card_root, written under limits_root"""
    combine = ss.find_combine()
    if combine is None:
        raise RuntimeError("Combine not found: not on the PATH and no LPC release")
    os.makedirs(log_dir, exist_ok=True)
    for d in sorted(Path(card_root).iterdir()):
        ss.run_script("run_combine_limits.py", "--datacards", str(d),
                      "--outdir", str(Path(limits_root) / d.name), "-j", "8", "--force",
                      combine=combine, log=os.path.join(log_dir, f"{d.name}.log"))


def write_safety_fragments(rows):
    """The safety check for the deck: one summary row per configuration, and every row of the
    table (backup), with the verdict over all six checks (systematics_study.passes)"""
    SLIDES.mkdir(parents=True, exist_ok=True)
    lines = []
    for config in CONFIGS:
        mine = [r for r in rows if r["config"] == config]
        regions = [r for r in mine if r["region"] != "union of the S < 1 regions"]
        top_s = max(regions, key=lambda r: r["S"])
        top_c = max(regions, key=lambda r: r["contam"])
        union = next((r for r in mine if r["region"] == "union of the S < 1 regions"), None)
        verdict = r"\vsafe" if all(ss.passes(r) for r in mine) else r"\vnotsafe"
        lines.append(f"    {CONFIGS[config]['label']} & {len(regions)} & {num(top_s['S'])} "
                     f"({top_s['region']}) & {100 * top_c['contam']:.1f}\\% ({top_c['region']}) & "
                     f"{max(r['z_binned_all'] for r in regions):.2f} & "
                     + (r"\vsafe" if union is not None and ss.passes(union) else
                        ("--" if union is None else r"\vnotsafe")) + f" & {verdict} \\\\")
        full = [f"    {r['region']} & {num(r['B'])} ({r['neff']:.1f}) & "
                f"{num(r['S'])} & {100 * r['contam']:.1f} & {r['z']:.2f} & "
                f"{r['z_binned_all']:.2f} & {num(r['s_sparse'])} & "
                + (r"\vsafe" if ss.passes(r) else r"\vnotsafe") + " \\\\" for r in mine]
        (SLIDES / f"safety_full_{config}.tex").write_text("\n".join(full) + "\n")
    (SLIDES / "safety_summary.tex").write_text("\n".join(lines) + "\n")
    regions = [r for r in rows if r["region"] != "union of the S < 1 regions"]
    top = max(regions, key=lambda r: r["S"])
    macros = {"safeNRows": str(len(regions)), "safeAll": "yes" if all(ss.passes(r) for r in rows) else "no",
              "safeMaxS": num(top["S"]), "safeMaxSWhere": f"{top['region']}, {CONFIGS[top['config']]['label']}",
              "safeMaxSPoint": top["worst point"].replace("_", " ")}
    (SLIDES / "safety_numbers.tex").write_text(
        "".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in macros.items()))


# --- the two methods compared: the numbers of the deck's argument ----------------------------
# Signal-plane regions B, C and D in data, from the stores of the studies that read them (region A
# never): the current inputs at relaxed displacement, |dphi| 2.0 (the systematics study's
# data-driven limits, approved 2026-11-16), and the earlier inputs (sixd_inclusive_v1) at nominal
# (approved 2026-11-04) and relaxed displacement (2026-11-10), |dphi| 2.0.
SR_STORE_CURRENT = ("/store/user/scampbel/sidm_coffea_outputs/systematics_v2_limits_data/inputs/"
                    "with/shapes_SR_4mu.json")
SR_STORE_EARLIER = {"N20": EARLIER / "wp_4mu" / "data_counts_SR.json",
                    "R20": EARLIER / "wp_4mu_px3_shapefit" / "data_shapes_SR.json"}
# the earlier inputs' VR counts at nominal displacement, |dphi| 2.0 (approved 2026-11-07)
VR_STORE_EARLIER = EARLIER / "wp_4mu_tf" / "data_counts_VR.json"
DATA_COLOUR, SIM_COLOUR = "#222222", "#c67b00"


def _region(entry, r):
    """entry[r] of a dict keyed by region index: int keys in memory, str keys after JSON"""
    return entry[r] if r in entry else entry[str(r)]


def _value(x):
    """A number of the results, with None (an undefined value after JSON) as nan"""
    return float("nan") if x is None else float(x)


def _check_store_selection(selection, config, where):
    """Stop unless a stored selection is the 4mu signal plane of this configuration"""
    relaxed = "pixel hits<=3" in selection
    if "|dphi|>=2," not in selection or relaxed != (config == "R20"):
        raise RuntimeError(f"{where}: selection {selection!r} is not the {config} plane")


def signal_plane_counts():
    """{inputs: {config: [B, C, D]}} of the signal plane in data, from the stores of the studies
    that read them: 'current' at relaxed displacement, 'earlier' at nominal and relaxed
    displacement, all at |dphi| 2.0. Stops at a stored region A."""
    with fsspec.open(ss.eos_url(SR_STORE_CURRENT), "rt") as handle:
        store = json.load(handle)
    _check_store_selection(store["meta"]["selection"], "R20", SR_STORE_CURRENT)
    regions = store["data"]["channels"][CHANNEL]
    if "A" in regions or not isinstance(store["data"].get("A"), str):
        raise RuntimeError(f"{SR_STORE_CURRENT}: signal-plane region A stored: BLINDING")
    out = {"current": {"R20": [float(np.sum(regions[R]["sumw"])) for R in "BCD"]}, "earlier": {}}
    for config, path in SR_STORE_EARLIER.items():
        store = json.loads(path.read_text())
        _check_store_selection(store["selection"], config, path)
        if not isinstance(store.get("A"), str) or "A" in store.get("regions", {}):
            raise RuntimeError(f"{path}: signal-plane region A stored: BLINDING")
        if "regions" in store:
            out["earlier"][config] = [float(np.sum(store["regions"][R]["sumw"])) for R in "BCD"]
        else:
            out["earlier"][config] = [float(store[R]) for R in "BCD"]
    return out


def earlier_nominal():
    """{set: [A, B, C, D]} of the earlier inputs' VR data at nominal displacement, |dphi| 2.0 (the
    table as it was presented), with their sum"""
    store = json.loads(VR_STORE_EARLIER.read_text())
    out = {k: [float(store["regions"][k][R]) for R in REGIONS] for k in VR_KEYS}
    out["sum"] = [sum(out[k][r] for k in VR_KEYS) for r in range(4)]
    return out


def sim_over_data(res, config):
    """{set: [cell] * 4}: the simulated over the observed yield, region by region, of every VR and
    of the signal plane's region B where data were read. A cell is (ratio, error, observed,
    simulated, effective simulated events), the error from the simulation's statistics and the
    data's Poisson error; the ratio is nan for an empty data region; None marks a region not read"""
    out = {}
    for key in ("SR",) + VR_KEYS:
        row = []
        for r in range(4):
            if key == "SR":
                n = res["sr_b"][config]["total"] if r == 1 and config in res["sr_b"] else None
            else:
                n = res["data"][config][key][r]
            if n is None:
                row.append(None)
                continue
            m = _region(res["mc"][config][key], r)
            y, stat = m["y"], m["stat"]
            if n > 0 and y > 0:
                ratio = y / n
                row.append((ratio, ratio * math.sqrt((stat / y) ** 2 + 1.0 / n), n, y, m["neff"]))
            else:
                row.append((float("nan"), float("nan"), n, y, m["neff"]))
        out[key] = row
    return out


def leg_effects(counts):
    """A/B with one leg's displacement changed at a time, from the VR counts {set: [A, B, C, D]}: PD
    over PP (the subleading leg displaced instead of prompt) and DP over PP (the leading leg), each
    (ratio, Poisson error, Fisher exact p of the 2x2 table of A and B); PP's share of the summed B"""
    from scipy.stats import fisher_exact  # pylint: disable=import-outside-toplevel
    pp = counts["PP"]
    out = {"pp_share": pp[1] / sum(counts[k][1] for k in VR_KEYS)}
    for key in ("PD", "DP"):
        x = counts[key]
        ratio = (x[0] / x[1]) / (pp[0] / pp[1])
        rel = math.sqrt(1 / x[0] + 1 / x[1] + 1 / pp[0] + 1 / pp[1])
        p = float(fisher_exact([[int(x[0]), int(x[1])], [int(pp[0]), int(pp[1])]])[1])
        out[key] = (ratio, ratio * rel, p)
    return out


def _log_table(cells, columns, row_total):
    """log probability of the first row of a 2 x k table with both margins fixed (columns: the
    column totals)"""
    lc = lambda n, k: math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)  # noqa: E731
    return sum(lc(n, k) for n, k in zip(columns, cells)) - lc(sum(columns), row_total)


def flat_ratio_p(a, b):
    """Two-sided exact p of one A/(A+B) in every m_LJLJ bin: the probability, with both margins of
    the 2 x k table fixed, of the tables no more probable than the observed one"""
    import itertools  # pylint: disable=import-outside-toplevel
    a, b = [int(x) for x in a], [int(x) for x in b]
    n = [x + y for x, y in zip(a, b)]
    total = sum(a)
    observed = _log_table(a, n, total)
    p = 0.0
    for cells in itertools.product(*[range(k + 1) for k in n[:-1]]):
        last = total - sum(cells)
        if 0 <= last <= n[-1]:
            lp = _log_table(list(cells) + [last], n, total)
            if lp <= observed + 1e-9:
                p += math.exp(lp)
    return min(p, 1.0)


def same_shape_p(rows, rng, permutations=100000):
    """Permutation p of one m_LJLJ shape for every row of a table of counts (rows: VRs, columns:
    mass bins), both margins fixed, with the Pearson chi2 as the statistic"""
    t = np.asarray(rows, float)
    labels = np.repeat(np.arange(t.shape[0]), t.sum(1).astype(int))
    cols = np.concatenate([np.repeat(np.arange(t.shape[1]), r.astype(int)) for r in t])

    def chi2(tab):
        e = tab.sum(1, keepdims=True) * tab.sum(0, keepdims=True) / tab.sum()
        m = e > 0
        return (((tab - e) ** 2)[m] / e[m]).sum()
    observed, k = chi2(t), 0
    for _ in range(permutations):
        rng.shuffle(cols)
        tab = np.zeros_like(t)
        np.add.at(tab, (labels, cols), 1)
        k += chi2(tab) >= observed - 1e-9
    return (k + 1) / (permutations + 1)


def vr_mass_bins(data, config, key, r):
    """(counts, low edges, high edges) of one VR data region in its m_LJLJ bins inside the window"""
    s = data[config][key][r]
    edges = np.asarray(s.edges, float)
    keep = (edges[:-1] >= VR_FLOOR) & (edges[1:] <= VR_CEILING)
    w, w2 = np.asarray(s.sumw, float), np.asarray(s.sumw2, float)
    if not np.allclose(w, w2):
        raise RuntimeError("data with non-unit weights")
    return w[keep], edges[:-1][keep], edges[1:][keep]


def method_checks(res, data):
    """The numbers of the method comparison that results() does not hold, per configuration: the
    simulated over observed yields, the mean simulated weight per region ((sum w^2) / sum w), A/B
    with one leg's displacement changed at a time, the exact p of a flat A/B in m_LJLJ (each VR and
    their sum), the permutation p of one m_LJLJ shape of A+B for the three VRs; with the signal-plane
    counts read by other studies and the earlier inputs' VR counts at nominal displacement"""
    rng = np.random.default_rng(20261122)
    out = {"configs": {}, "signal_plane": signal_plane_counts(),
           "earlier_nominal": earlier_nominal()}
    for c in CONFIGS:
        a, b = {}, {}
        for key in VR_KEYS:
            a[key], lo, hi = vr_mass_bins(data, c, key, 0)
            b[key] = vr_mass_bins(data, c, key, 1)[0]
        a["sum"], b["sum"] = sum(a[k] for k in VR_KEYS), sum(b[k] for k in VR_KEYS)
        mean_weight = {}
        for key in ("SR",) + VR_KEYS:
            cells = [_region(res["mc"][c][key], r) for r in range(4)]
            mean_weight[key] = [m["y"] / m["neff"] if m["neff"] > 0 else float("nan")
                                for m in cells]
        out["configs"][c] = {
            "sim_over_data": sim_over_data(res, c),
            "mean_weight": mean_weight,
            "legs": leg_effects(res["data"][c]),
            "double_ratio": transfer_factor(res["data"][c], "A/B", "dr"),
            "mass_bins": [[float(x), float(y)] for x, y in zip(lo, hi)],
            "ab_bins": {k: [a[k].tolist(), b[k].tolist()] for k in a},
            "flat_ab_p": {k: flat_ratio_p(a[k], b[k]) for k in a},
            "same_shape_p": same_shape_p([a[k] + b[k] for k in VR_KEYS], rng),
        }
    return out


def _cell(c):
    """One simulated-over-observed cell of a table"""
    if c is None:
        return "--"
    ratio, err, n, y = (_value(x) for x in c[:4])
    if ratio != ratio:
        return f"obs.\\ {n:.0f}, sim.\\ {num2(y)}"
    return pm(ratio, err)


def _abcd_prediction(b, c, d):
    """B C/D with its Poisson error, nan where it is undefined"""
    if c <= 0 or d <= 0:
        return float("nan"), float("nan")
    pred = b * c / d
    return pred, pred * math.sqrt(1 / b + 1 / c + 1 / d)


def _sim_sum_ratio(res, config, num_r, den_r):
    """A simulated ratio of PP+PD+DP and its statistical error"""
    cells = {k: (_region(res["mc"][config][k], num_r), _region(res["mc"][config][k], den_r))
             for k in VR_KEYS}
    yn, yd = sum(n["y"] for n, _ in cells.values()), sum(d["y"] for _, d in cells.values())
    if yn <= 0 or yd <= 0:
        return float("nan"), float("nan")
    vn = sum(n["stat"] ** 2 for n, _ in cells.values())
    vd = sum(d["stat"] ** 2 for _, d in cells.values())
    return yn / yd, yn / yd * math.sqrt(vn / yn ** 2 + vd / yd ** 2)


def write_method_fragments(res, checks, limits):
    """The fragments of the method comparison in slides/: the simulated over observed yields, the
    region-C table, the checks of summing the VRs, the transfer-factor estimators with their
    blinded expected exclusions, the signal-plane tables, and the numbers (method_numbers.tex)"""
    SLIDES.mkdir(parents=True, exist_ok=True)
    tag = {"N20": "NomTwo", "N24": "NomFour", "R20": "RelTwo", "R24": "RelFour"}
    frag, macros = {}, {}
    # simulated over observed, region by region
    for name, configs in (("simdata_nominal.tex", ("N20", "N24")),
                          ("simdata_relaxed.tex", ("R20", "R24"))):
        lines = []
        for c in configs:
            rows = checks["configs"][c]["sim_over_data"]
            keys = [k for k in ("SR",) + VR_KEYS if any(x is not None for x in rows[k])]
            for i, key in enumerate(keys):
                first = (f"\\multirow{{{len(keys)}}}{{*}}{{{CONFIGS[c]['label']}}}" if i == 0
                         else "")
                lines.append(f"    {first} & {NAMES[key]} & "
                             + " & ".join(_cell(x) for x in rows[key]) + " \\\\")
            lines.append("    \\midrule")
        frag[name] = lines[:-1]
    # regions C and D, data against simulation, with the effective simulated events and the
    # mean simulated weight of regions A and C: |dphi| 2.0 for the slide, every configuration
    for name, configs in (("region_c.tex", ("N20", "R20")), ("region_c_all.tex", tuple(CONFIGS))):
        lines = []
        for c in configs:
            for i, key in enumerate(VR_KEYS):
                d = res["data"][c][key]
                m = [_region(res["mc"][c][key], r) for r in range(4)]
                first = f"\\multirow{{3}}{{*}}{{{CONFIGS[c]['label']}}}" if i == 0 else ""
                lines.append(f"    {first} & {key} & {d[2]:.0f} & {num(m[2]['y'])} ({m[2]['neff']:.1f}) & "
                             f"{d[3]:.0f} & {num(m[3]['y'])} ({m[3]['neff']:.1f}) & "
                             f"{num(_value(checks['configs'][c]['mean_weight'][key][0]))} & "
                             f"{num(_value(checks['configs'][c]['mean_weight'][key][2]))} \\\\")
            lines.append("    \\midrule")
        frag[name] = lines[:-1]
    # summing the VRs: one leg at a time (rows) per configuration (columns)
    rows = {"share": [], "PD": [], "DP": [], "dr": [], "sum": []}
    for c in CONFIGS:
        e = checks["configs"][c]
        legs = e["legs"]
        rows["share"].append(f"{100 * legs['pp_share']:.0f}\\%")
        for key in ("PD", "DP"):
            r_, err, p = legs[key]
            rows[key].append(f"{pm(r_, err)} ({p:.2f})")
        tf, rel = e["double_ratio"]
        rows["dr"].append(pm(tf, tf * rel))
        rows["sum"].append(pm(*[_value(x) for x in res["closure"][c]["sum"]["A/B"]]))
    labels = {"share": "PP's share of the summed B",
              "PD": "PD/PP: subleading leg displaced",
              "DP": "DP/PP: leading leg displaced",
              "dr": r"DP$\times$PD/PP",
              "sum": "PP+PD+DP"}
    frag["sum_checks.tex"] = [f"    {labels[k]} & " + " & ".join(v) + " \\\\" for k, v in rows.items()]
    # A/B against m_LJLJ: one configuration per row
    lines = []
    for c in CONFIGS:
        e = checks["configs"][c]
        lines.append(f"    {CONFIGS[c]['label']} & "
                     + " & ".join(f"{e['flat_ab_p'][k]:.2f}" for k in VR_KEYS + ("sum",))
                     + f" & {e['same_shape_p']:.2f} \\\\")
    frag["mass_checks.tex"] = lines
    # A and B of each VR in the m_LJLJ bins, nominal displacement, |dphi| 2.0
    e = checks["configs"]["N20"]
    lines = []
    for key in VR_KEYS + ("sum",):
        a, b = e["ab_bins"][key]
        lines.append(f"    {NAMES[key]} & " + " & ".join(f"{x:.0f}/{y:.0f}" for x, y in zip(a, b))
                     + " \\\\")
    frag["ab_bins_N20.tex"] = lines
    # the transfer-factor estimators, with their blinded expected exclusions
    assumes = {"sum": "neither leg's displacement changes A/B",
               "DP": "only the leading leg's displacement matters",
               "dr": "each leg may change A/B; the effects multiply"}
    lines = []
    for combo in ("sum", "DP", "dr"):
        cells = []
        for c in ("N20", "N24"):
            t = res["tf"][c][f"A/B {combo}"]
            lim = limits[f"tfAB_{combo}_{c}"]
            cells += [pm(t["tf"], t["tf"] * t["rel"]), pm(t["pred"], t["pred_err"]),
                      f"{lim['excluded']}/{lim['n']}"]
        lines.append(f"    {COMBO_TEX[combo]} & " + " & ".join(cells) + " \\\\")
    frag["estimators.tex"] = lines
    frag["estimator_assumptions.tex"] = [f"    \\item[] {COMBO_TEX[c]}: {assumes[c]}" for c in assumes]
    # the signal plane: the simulation, and the data read here and by other studies
    sp = checks["signal_plane"]
    for c, name in (("N20", "sr_nominal.tex"), ("R20", "sr_relaxed.tex")):
        m = [_region(res["mc"][c]["SR"], r) for r in range(4)]
        sim_pred = m[1]["y"] * m[2]["y"] / m[3]["y"]
        lines = [f"    simulation & {num(m[0]['y'])} ({m[0]['neff']:.1f}) & "
                 + " & ".join(f"{num(m[r]['y'])} ({m[r]['neff']:.1f})" for r in (1, 2, 3))
                 + f" & {num(sim_pred)} \\\\"]
        for inputs in ("current", "earlier"):
            if c in sp[inputs]:
                b, cc, d = sp[inputs][c]
                pred = _abcd_prediction(b, cc, d)
                lines.append(f"    data, {inputs} inputs & not read & {b:.0f} & {cc:.0f} & {d:.0f} & "
                             f"{pm(*pred)} \\\\")
            elif inputs == "current" and c in res["sr_b"]:
                lines.append(f"    data, current inputs & not read & {res['sr_b'][c]['total']:.0f} & "
                             "not read & not read & -- \\\\")
        frag[name] = lines
    # numbers quoted in the text
    for c in CONFIGS:
        t = tag[c]
        for key in VR_KEYS + ("sum",):
            cl = res["closure"][c][key]
            macros[f"kap{key}{t}"] = pm(*[_value(x) for x in cl["kappa"]])
            macros[f"cd{key}{t}"] = pm(*[_value(x) for x in cl["C/D"]])
            macros[f"fisher{key}{t}"] = f"{cl['fisher_p']:.2f}"
        for key in VR_KEYS:
            for name in ("A/B", "C/D"):
                v, s, sy = (_value(x) for x in res["mc_ratios"][c][key][name])
                macros[f"sim{name[0]}{name[2]}{key}{t}"] = num2(v)
                macros[f"sim{name[0]}{name[2]}{key}{t}Err"] = num2(math.hypot(s, sy))
        e = checks["configs"][c]
        for key in ("PD", "DP"):
            r_, err, p = e["legs"][key]
            macros[f"leg{key}{t}"] = pm(r_, err)
            macros[f"legP{key}{t}"] = f"{p:.2f}"
        macros[f"share{t}"] = f"{100 * e['legs']['pp_share']:.0f}\\%"
        macros[f"flatPD{t}"] = f"{e['flat_ab_p']['PD']:.2f}"
        macros[f"shapeP{t}"] = f"{e['same_shape_p']:.2f}"
        for key in VR_KEYS:
            mw = e["mean_weight"][key]
            macros[f"wA{key}{t}"] = num2(mw[0])
            macros[f"wB{key}{t}"] = num2(mw[1])
            macros[f"wC{key}{t}"] = num2(mw[2])
        for key in VR_KEYS:
            cell = e["sim_over_data"][key][2]
            macros[f"simdataC{key}{t}"] = num2(cell[0]) if cell and cell[0] == cell[0] else "--"
    m = [_region(res["mc"]["N20"]["SR"], r) for r in range(4)]
    ab_vr = _value(res["closure"]["N20"]["sum"]["A/B"][0])
    v, s, sy = (_value(x) for x in res["mc_ratios"]["N20"]["SR"]["A/B"])
    macros.update({
        "simSRA": num(m[0]["y"]), "simSRAneff": f"{m[0]['neff']:.1f}",
        "simSRB": num2(m[1]["y"]), "simSRBneff": f"{m[1]['neff']:.1f}",
        "simSRAB": f"${num2(v)} \\pm {num2(s)} \\pm {num2(sy)}$",
        "simSRpred": num2(m[1]["y"] * ab_vr),
        "simSRBoverData": num2(m[1]["y"] / res["sr_b"]["N20"]["total"]),
        "dataSRBoverSim": num2(res["sr_b"]["N20"]["total"] / m[1]["y"]),
    })
    macros["simABsumNomTwo"] = pm(*_sim_sum_ratio(res, "N20", 0, 1))
    b, cc, d = sp["current"]["R20"]
    macros.update({"srRelB": f"{b:.0f}", "srRelC": f"{cc:.0f}", "srRelD": f"{d:.0f}",
                   "srRelPred": pm(*_abcd_prediction(b, cc, d)),
                   "srRelCD": pm(cc / d, cc / d * math.sqrt(1 / cc + 1 / d))})
    eb, ec, ed = sp["earlier"]["R20"]
    macros.update({"srEarRelB": f"{eb:.0f}", "srEarRelC": f"{ec:.0f}", "srEarRelD": f"{ed:.0f}",
                   "srEarRelPred": pm(*_abcd_prediction(eb, ec, ed))})
    nb, nc, nd = sp["earlier"]["N20"]
    macros.update({"srEarNomB": f"{nb:.0f}", "srEarNomC": f"{nc:.0f}", "srEarNomD": f"{nd:.0f}"})
    mr = [_region(res["mc"]["R20"]["SR"], r) for r in range(4)]
    macros.update({"simSRRelA": num(mr[0]["y"]), "simSRRelAneff": f"{mr[0]['neff']:.1f}",
                   "simSRRelPred": num2(mr[1]["y"] * mr[2]["y"] / mr[3]["y"])})
    early = checks["earlier_nominal"]
    for key in VR_KEYS + ("sum",):
        cl = closure(*early[key])
        macros[f"kapEar{key}"] = pm(*cl["kappa"])
    for name, lines in frag.items():
        (SLIDES / name).write_text("\n".join(lines) + "\n")
    (SLIDES / "method_numbers.tex").write_text(
        "".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in macros.items()))
    return sorted(frag)


def fig_ratio_compare(res, configs, name, ylim):
    """A/B and C/D of each VR and of their sum, in the two configurations of one displacement cut:
    data (filled, Poisson errors) against the corrected simulation (open, statistical and
    systematic errors); a simulated value below the axis is drawn as an arrow with its value"""
    import matplotlib.pyplot as plt  # pylint: disable=import-outside-toplevel
    from matplotlib.lines import Line2D  # pylint: disable=import-outside-toplevel
    keys = VR_KEYS + ("sum",)
    markers = ("o", "^")
    rc = dict(pt.GRID_RC, **{"font.size": 13, "axes.labelsize": 13.5, "axes.titlesize": 14,
                             "xtick.labelsize": 12.5, "ytick.labelsize": 12})
    with plt.rc_context(rc):
        fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.15), sharey=True, constrained_layout=True)
        for ax, ratio in zip(axes, ("A/B", "C/D")):
            (num_r,), (den_r,) = RATIOS[ratio]
            for i, c in enumerate(configs):
                for j, key in enumerate(keys):
                    x = j + (-0.3 if i == 0 else 0.06)
                    v, e = (_value(t) for t in res["closure"][c][key][ratio])
                    if v == v and v > 0 and e == e:
                        ax.errorbar(x, v, yerr=[[min(e, 0.93 * v)], [e]], fmt=markers[i],
                                    color=DATA_COLOUR, ms=7, capsize=2.5, lw=1.5)
                    else:
                        # undefined in data: the label sits where the marker would be
                        ax.annotate(f"{REGIONS[den_r]} = 0", (x, 1.0), rotation=90,
                                    fontsize=11.5, ha="center", va="center", color=DATA_COLOUR,
                                    bbox=dict(fc="white", ec="none", pad=0.5))
                    if key == "sum":
                        sv, se = _sim_sum_ratio(res, c, num_r, den_r)
                    else:
                        sv, s, sy = (_value(t) for t in res["mc_ratios"][c][key][ratio])
                        se = math.hypot(s, sy)
                    xs_ = x + 0.17
                    if not (sv == sv and sv > 0):
                        continue
                    if sv < ylim[0]:
                        ax.annotate("", (xs_, ylim[0] * 1.05), (xs_, ylim[0] * 4.0),
                                    arrowprops=dict(arrowstyle="->", color=SIM_COLOUR, lw=1.6))
                        ax.annotate(num2(sv), (xs_, ylim[0] * 4.6), fontsize=10.5,
                                    color=SIM_COLOUR, ha="center", va="bottom", rotation=90)
                        continue
                    lo = min(se, 0.93 * sv) if se == se else 0.0
                    ax.errorbar(xs_, sv, yerr=[[lo], [se if se == se else 0.0]], fmt=markers[i],
                                mfc="white", mec=SIM_COLOUR, color=SIM_COLOUR, ms=7, capsize=2.5,
                                lw=1.3)
            ax.axhline(1.0, color="0.55", lw=1.0, ls="--")
            ax.set_xticks(range(len(keys)), [NAMES[k] for k in keys])
            ax.set_xlim(-0.6, len(keys) - 0.4)
            ax.set_yscale("log")
            ax.set_ylim(*ylim)
            ax.set_title(ratio)
            ax.grid(alpha=0.25, which="major", axis="y")
        axes[0].set_ylabel("ratio of region counts")
        handles = []
        for i, c in enumerate(configs):
            b = f"{CONFIGS[c]['dphi_cut']:.1f}"
            handles.append(Line2D([], [], color=DATA_COLOUR, marker=markers[i], ls="",
                                  ms=7, label=rf"data, $|\Delta\phi|$ {b}"))
        for i, c in enumerate(configs):
            b = f"{CONFIGS[c]['dphi_cut']:.1f}"
            handles.append(Line2D([], [], color=SIM_COLOUR, marker=markers[i], mfc="white",
                                  ls="", ms=7, label=rf"simulation, $|\Delta\phi|$ {b}"))
        fig.legend(handles=handles, frameon=False, fontsize=12, ncol=4, loc="upper center",
                   bbox_to_anchor=(0.5, 0.0), handletextpad=0.2, columnspacing=1.2)
        pt.cms_label(axes, fontsize=13, data=True, text="Work in progress")
        return pt.save(fig, SLIDES / "figures", name, CAMPAIGN)


def fig_kappa(res, earlier):
    """kappa = AD/BC of the data in each VR and their sum, with Poisson errors: the earlier inputs'
    table as it was presented, then the four configurations, one panel each"""
    import matplotlib.pyplot as plt  # pylint: disable=import-outside-toplevel
    keys = VR_KEYS + ("sum",)
    panels = [("earlier inputs:\n" + r"nominal, $|\Delta\phi|$ 2.0", earlier)]
    panels += [(CONFIGS[c]["label"].replace(", ", ",\n"), res["data"][c]) for c in CONFIGS]
    rc = dict(pt.GRID_RC, **{"font.size": 13, "axes.labelsize": 13, "xtick.labelsize": 11.5,
                             "ytick.labelsize": 13})
    with plt.rc_context(rc):
        fig, axes = plt.subplots(1, len(panels), figsize=(10.2, 3.7), sharey=True, sharex=True,
                                 constrained_layout=True)
        for ax, (title, counts) in zip(axes, panels):
            for j, key in enumerate(keys):
                y = len(keys) - 1 - j
                v, e = closure(*counts[key])["kappa"]
                if v == v and e == e:
                    ax.errorbar(v, y, xerr=e, fmt="o", color=COLOURS[key], ms=7, capsize=2.5,
                                lw=1.6)
                else:
                    ax.text(1.3, y, "D = 0", ha="center", va="center", fontsize=11.5,
                            color=COLOURS[key])
            ax.axvline(1.0, color="0.55", lw=1.0, ls="--")
            ax.set_xlim(0.0, 2.6)
            ax.set_xticks([0, 1, 2])
            ax.set_ylim(-0.6, len(keys) - 0.4)
            ax.set_title(title, fontsize=12)
            ax.set_xlabel(r"$\kappa = AD/BC$")
            ax.grid(alpha=0.25, axis="x")
        axes[0].set_yticks(range(len(keys)), [NAMES[k] for k in reversed(keys)])
        pt.cms_label(axes, fontsize=12.5, data=True, text="Work in progress")
        return pt.save(fig, SLIDES / "figures", "kappa_data", CAMPAIGN)


def method_figures(res, checks):
    """The figures of the method comparison: A/B and C/D against the simulation at nominal and at
    relaxed displacement, and kappa of the data in every configuration"""
    return [fig_ratio_compare(res, ("N20", "N24"), "ratios_nominal", (2e-3, 40.0)),
            fig_ratio_compare(res, ("R20", "R24"), "ratios_relaxed", (2e-3, 40.0)),
            fig_kappa(res, checks["earlier_nominal"])]
