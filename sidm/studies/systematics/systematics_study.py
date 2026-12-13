"""Helpers shared by the notebooks of the systematics study

Notebook-side code only, like corrections_study, which this builds on for loading the
merged outputs of the corrections campaign and for the figure conventions. It adds the
working-point cuts of the limit planes, the signal points the limits use, the
isolation efficiencies read from the per-lepton-jet histograms, the statistical
precision of a pileup variation, and, for the limits notebooks, the reading of the
ABCD inputs and their systematic variations through the limit_plotting tools and the
running of the Combine scripts in sidm/scripts.
"""

import argparse
import collections
import csv
import dataclasses
import functools
import json
import math
import operator
import os
import shutil
import subprocess
import sys
from pathlib import Path

import awkward as ak
import fsspec
import hist
import matplotlib.pyplot as plt
import numpy as np

from sidm import BASE_DIR
from sidm.studies.corrections import corrections_study as study
from sidm.tools.corrections import Corrections
from sidm.tools.utilities import get_eff_hist, load_yaml

# datacard_tools and shape_tools import each other by module name, as the limit
# scripts use them, so their directory goes on the path, as does that of the Combine
# scripts, which the notebooks run
LIMIT_PLOTTING = os.path.join(BASE_DIR, "studies", "limit_plotting")
SCRIPTS = os.path.join(BASE_DIR, "scripts")
for _path in (LIMIT_PLOTTING, SCRIPTS):
    if _path not in sys.path:
        sys.path.insert(0, _path)
# pylint: disable=wrong-import-position,wrong-import-order,import-error
import datacard_tools as dt  # noqa: E402
import shape_tools as st  # noqa: E402
import run_combine_limits as rcl  # noqa: E402
# pylint: enable=wrong-import-position,wrong-import-order,import-error

REGISTRY = os.path.join(os.path.dirname(os.path.abspath(__file__)), "systematics.yaml")

# The lepton-jet isolation cuts of region A in the limit planes
# (sidm/studies/limit_plotting): the muon-type lepton jet below 0.3 and the other
# lepton jet below 0.5, which is the egamma-type one in 2mu2e and the subleading
# muon-type one in 4mu. Each entry is (is_mu, cut) for the per-lepton-jet histograms.
ISO_CUTS = {
    "2Mu2E": {"muon LJ": (True, 0.3), "other LJ": (False, 0.5)},
    "4Mu": {"muon LJ": (True, 0.3), "other LJ": (True, 0.5)},
}

# The campaign channel used for every number here: the category with |dphi| > 2.
# Its isolation cuts act on mu_ljs/egm_ljs, not on the lepton jets the category is
# built from (corrections README, "Found along the way"), so it is inclusive in the
# isolation, as a study of migrations across the isolation cut needs.
CHANNEL = dict(study.SR)


def lifetime_rank(samples):
    """{sample: 1 for the shortest lifetime of its (final state, m_phi, m_zd), 2, ...}"""
    groups = collections.defaultdict(list)
    for s in samples:
        p = study.parse_point(s)
        groups[(p["final_state"], p["m_phi"], p["m_zd"])].append((p["ctau"], s))
    return {s: i + 1 for points in groups.values() for i, (_, s) in enumerate(sorted(points))}


def limit_grid(samples):
    """The signal points the limits use: m_phi of 200 GeV and above (the masses with a
    model cross section), without the shortest lifetime (median L_xy about 0.2 cm),
    which the group no longer considers. 48 points per final state."""
    rank = lifetime_rank(samples)
    return [s for s in samples if study.parse_point(s)["m_phi"] >= 200 and rank[s] >= 2]


def an_hypotheses(samples):
    """The signal hypotheses of the AN's limits (Sec. 8): m_phi of 200 GeV and above, every
    lifetime, the shortest included. 60 points per final state; limit_grid is a subset."""
    return [s for s in samples if study.parse_point(s)["m_phi"] >= 200]


def iso_efficiency(h, is_mu, cut, scale=1.0):
    """Fraction of the lepton jets of one type with isolation below cut

    h is a per-lepton-jet isolation histogram (is_mu x iso on [0, 0.5) in 0.01 bins).
    scale multiplies every isolation, which moves the cut to cut/scale; inside a bin
    the entries are taken as uniform. Values of 0.5 and above are in the overflow, so a
    cut that moves above 0.5 cannot gain anything: only scale >= 1 is exact there.
    """
    values = h[{"is_mu": is_mu}].values(flow=True)  # underflow, 50 bins, overflow
    total = values.sum()
    if total <= 0:
        return np.nan
    edges = h.axes["iso"].edges
    cut = cut / scale
    inside = values[1:-1]
    passed = values[0] + inside[edges[1:] <= cut + 1e-12].sum()
    partial = (edges[:-1] < cut) & (edges[1:] > cut + 1e-12)
    if partial.any():
        i = int(np.argmax(partial))
        passed += inside[i] * (cut - edges[i]) / (edges[i + 1] - edges[i])
    return passed / total


def event_iso_shift(nominal, varied, final_state, scale=1.0):
    """Relative change of the two-lepton-jet isolation efficiency of region A

    Sum over the two lepton jets of the relative change of the per-lepton-jet
    efficiency at its cut: exact to first order in the change. nominal and varied are
    per-lepton-jet isolation histograms; scale is passed to iso_efficiency for the
    varied one.
    """
    total = 0.0
    for is_mu, cut in ISO_CUTS[final_state].values():
        e_nom = iso_efficiency(nominal, is_mu, cut)
        e_var = iso_efficiency(varied, is_mu, cut, scale)
        total += e_var / e_nom - 1 if e_nom > 0 else 0.0
    return total


def ordered_points(samples, final_state):
    """The signal points of one final state, ordered by m_phi, then m_zd, then ctau"""
    points = [s for s in samples if study.parse_point(s)["final_state"] == final_state]
    return sorted(points, key=lambda s: tuple(study.parse_point(s)[k] for k in ("m_phi", "m_zd", "ctau")))


def mass_ticks(ax, points, label=True):
    """Separate and label the m_phi groups on an axis with one entry per point of ordered_points

    label=False leaves out the axis title, for the upper panels of a stack.
    """
    masses = [study.parse_point(s)["m_phi"] for s in points]
    starts = [0] + [i for i in range(1, len(masses)) if masses[i] != masses[i - 1]]
    ends = starts[1:] + [len(masses)]
    for start in starts[1:]:
        ax.axvline(start - 0.5, color=study.GRAY, lw=0.8, ls=":")
    ax.set_xticks([(a + b - 1) / 2 for a, b in zip(starts, ends)])
    ax.set_xticklabels([f"{masses[a]:g}" for a in starts])
    if label:
        ax.set_xlabel(r"$m_\Phi$ (GeV); within each mass, $m_{Z_d}$ and then $c\tau$ increase")


def headroom(ax, fraction=0.35):
    """Extend the y range upwards by a fraction of itself, to keep a legend clear of the data"""
    low, high = ax.get_ylim()
    ax.set_ylim(low, high + fraction * (high - low))


def _ratios(h_nominal, h_varied):
    """Nominal yields, their variances, and the varied-over-nominal ratio per bin"""
    y = h_nominal.values(flow=True)
    ratio = np.divide(h_varied.values(flow=True), y, out=np.ones_like(y), where=y > 0)
    return y, h_nominal.variances(flow=True), ratio


def _weighted_mean(y, v, d):
    """Mean of a per-event quantity d that is constant within each bin, and its uncertainty"""
    total = y.sum()
    mean = np.sum(y * d) / total
    return float(mean), float(np.sqrt(np.sum(v * (d - mean) ** 2)) / total)


def pileup_shift(h_nominal, h_varied):
    """(relative shift of the yield, its statistical uncertainty) from nTrueInt histograms

    The pileup weight is a function of nTrueInt alone, so in each bin b every event
    changes by the same factor r_b = Y_varied(b) / Y_nominal(b). The shift is
    sum_b Y(b) (r_b - 1) / sum_b Y(b) and its variance sum_b V(b) (r_b - 1 - shift)^2 /
    (sum_b Y(b))^2, with V(b) the sum of squared nominal weights in the bin. In the
    campaign's binning three bins hold two integers (corrections README, "Integer
    quantities on bin edges"); there r_b is their average, a negligible approximation.
    """
    y, v, ratio = _ratios(h_nominal, h_varied)
    return _weighted_mean(y, v, ratio - 1)


def pileup_halfwidth(h_nominal, h_up, h_down):
    """((up - down) / 2 of the relative yield change, its statistical uncertainty)

    The up and down shifts come from the same events and are anti-correlated, so the
    uncertainty is computed for the per-event half-difference directly rather than by
    adding the two shifts' uncertainties.
    """
    y, v, r_up = _ratios(h_nominal, h_up)
    _, _, r_down = _ratios(h_nominal, h_down)
    return _weighted_mean(y, v, (r_up - r_down) / 2)


# --- pileup in data: the good primary vertices in the Z -> mumu control region ---------
# Approved 2026-11-16 (the advisor, via the user): data in Z_to_mumu_control_region, the
# good-PV count only (campaign npv_data_v1, every 100th file of each run period). The
# simulation is the corrections_v1 campaign, which has the same channel and histogram.
NPV_CHANNEL = "Z_to_mumu_control_region"
NPV_DATA_DIR = "/store/user/scampbel/sidm_coffea_outputs/npv_data_v1"
NPV_RESULTS_DIR = "/store/user/scampbel/sidm_coffea_outputs/npv_data_v1_results"
# only_pileup: the pileup weight alone; pileupUp/Down are relative to nominal (all corrections)
NPV_CATEGORIES = ("only_pileup", "uncorrected", "nominal", "pileupUp", "pileupDown")
# the background groups of the limits: DYJetsToLL, which holds the muon pairs of DYJetsToMuMu
NPV_BACKGROUNDS = {name: study.BACKGROUNDS[name]
                   for name in (r"DY$\to\ell\ell$", "QCD", r"$t\bar{t}$", "diboson")}


def npv_data(directory=NPV_DATA_DIR):
    """(values, variances, edges) of the good-PV count in data in NPV_CHANNEL, summed over
    the data samples of directory"""
    total = None
    for url in list_coffea(directory):
        for sample, out in dt.read_coffea(url).items():
            if dt.is_simulation(sample, out):
                raise ValueError(f"{url}: {sample} is simulation, not data")
            h = out["hists"]["pv_npvsGood"][{"channel": NPV_CHANNEL}]
            total = h if total is None else total + h
    return total.values(), total.variances(), total.axes[0].edges


def npv_simulation(outputs):
    """{category: {group: (values, variances)}} of the good-PV count of the simulated
    background in NPV_CHANNEL, for each of NPV_CATEGORIES, from corrections_study.load"""
    out = {category: {} for category in NPV_CATEGORIES}
    for group, samples in NPV_BACKGROUNDS.items():
        for category in NPV_CATEGORIES:
            values = variances = 0.0
            for sample in samples:
                h = study.syst_hist(outputs[sample]["hists"]["pv_npvsGood"], category, NPV_CHANNEL)
                h = h[{"channel": NPV_CHANNEL}]
                values, variances = values + h.values(), variances + h.variances()
            out[category][group] = (values, variances)
    return out


def plot_npv(data, simulation, edges, xmax=70):
    """The good-PV count in data against the simulated background, stacked by group, every
    simulated distribution normalised to the data: with the pileup weight (stack), with the
    genWeight alone (dashed), and the change under the pileup variations (band in the ratio).
    Returns (figure, {"data_mean", "mc_mean", "mc_mean_uncorrected", "chi2", "ndf"})."""
    import plot_tools as pt   # pylint: disable=import-outside-toplevel,import-error
    y, v = data[0], data[1]
    totals = {c: sum(vals for vals, _ in simulation[c].values()) for c in NPV_CATEGORIES}
    scale = {c: y.sum() / totals[c].sum() for c in NPV_CATEGORIES}
    weighted = totals["only_pileup"] * scale["only_pileup"]
    weighted_var = (sum(var for _, var in simulation["only_pileup"].values())
                    * scale["only_pileup"] ** 2)
    nominal = totals["nominal"] * scale["nominal"]
    centers = 0.5 * (edges[1:] + edges[:-1])

    fig, (ax, rax) = plt.subplots(2, 1, figsize=(10, 9), sharex=True,
                                  gridspec_kw={"height_ratios": [3, 1], "hspace": 0.05})
    bottom = np.zeros_like(y)
    colors = (study.BLUE, study.ORANGE, study.AQUA, study.GRAY)
    for (group, (vals, _)), color in zip(simulation["only_pileup"].items(), colors):
        ax.stairs(bottom + vals * scale["only_pileup"], edges, baseline=bottom, fill=True,
                  color=color, label=group)
        bottom = bottom + vals * scale["only_pileup"]
    ax.stairs(totals["uncorrected"] * scale["uncorrected"], edges, color=study.BLACK, ls="--",
              lw=1.5, label="simulation, genWeight only")
    ax.errorbar(centers, y, yerr=np.sqrt(v), fmt="o", color="k", ms=4, label="data")
    ax.set_ylabel("events (simulation normalised to data)")
    ax.set_xlim(edges[0], xmax)
    ax.legend(fontsize=13)

    ok = (weighted > 0) & (nominal > 0)
    ratio = np.divide(y, weighted, out=np.full_like(y, np.nan), where=ok)
    rax.errorbar(centers, ratio, yerr=np.divide(np.sqrt(v), weighted, out=np.zeros_like(y), where=ok),
                 fmt="o", color="k", ms=4)
    up, down = (np.divide(totals[c] * scale[c], nominal, out=np.ones_like(y), where=ok)
                for c in ("pileupUp", "pileupDown"))
    rax.fill_between(edges[:-1], np.minimum(up, down), np.maximum(up, down), step="post",
                     color=study.ORANGE, alpha=0.4, lw=0, label="pileup weight variations")
    rax.stairs(np.divide(totals["uncorrected"] * scale["uncorrected"], weighted,
                         out=np.ones_like(y), where=ok), edges, color=study.BLACK, ls="--", lw=1.5)
    rax.axhline(1.0, color="k", lw=0.8)
    rax.set_ylim(0.5, 1.5)
    rax.set_xlabel("number of good primary vertices")
    rax.set_ylabel("data / simulation")
    rax.legend(fontsize=12, loc="upper left")
    pt.cms_label(ax, lumi=None, data=True, text="Work in progress")

    # shape agreement where both have entries; the simulation is normalised to the data,
    # so one degree of freedom goes into that
    keep = ok & (y > 0)
    chi2 = float(np.sum((y[keep] - weighted[keep]) ** 2 / (v[keep] + weighted_var[keep])))

    def mean(values):
        """mean number of good vertices of a distribution"""
        return float(np.sum(values * centers) / np.sum(values))
    summary = {"data_mean": mean(y), "mc_mean": mean(weighted),
               "mc_mean_uncorrected": mean(totals["uncorrected"]),
               "mc_mean_up": mean(totals["pileupUp"]), "mc_mean_down": mean(totals["pileupDown"]),
               "chi2": chi2, "ndf": int(keep.sum()) - 1}
    return fig, summary


def npv_ratio(data, simulation):
    """Data over the pileup-weighted simulation of the good-PV count in the Z -> mumu control
    region, both normalised to unit area, per bin (one where the simulation is empty)"""
    y = data[0] / data[0].sum()
    total = sum(values for values, _ in simulation["only_pileup"].values())
    mc = total / total.sum()
    return np.divide(y, mc, out=np.ones_like(y), where=mc > 0)


def npv_reweighted_shift(sample_out, channel, ratio):
    """Relative change of a sample's yield in channel when its good-PV distribution (with the
    pileup weight alone) is weighted by ratio (npv_ratio): how much the signal yield would move
    if the simulation were made to match the vertex count of the data"""
    h = study.syst_hist(sample_out["hists"]["pv_npvsGood"], "only_pileup", channel)
    values = h[{"channel": channel}].values()
    return float(np.sum(values * ratio) / values.sum() - 1) if values.sum() > 0 else float("nan")


# --- the ABCD inputs of the limits ---------------------------------------------------

# Region A of the working points (iso x |dphi| plane, m_LJLJ >= 150 GeV). 2mu2e: muon-type
# LJ 0 <= iso < 0.3, |dphi| >= 2.6 against a control side below 2.4, egamma-type LJ
# iso < 0.5; the default displacement cuts, at most two pixel hits on the muon-type LJ and
# at least one missing hit on the egamma-type LJ. 4mu: leading muon-type LJ 0 <= iso < 0.3,
# |dphi| >= 2.0, subleading iso < 0.5; at most three pixel hits on both LJs (the group's
# loosened cut; pixel_hit_max is the upper edge of the 3-hit bin of the abcd6d_* axes).
PLANE = "iso_dphi"
WORKING_POINTS = {
    "SR_2mu2e": st.Selection("2mu2e working point", iso_cut=0.3, dphi_cut=2.6, dphi_cr=2.4,
                             other_iso_cut=0.5, iso_floor=0.0),
    "SR_4mu": st.Selection("4mu working point", iso_cut=0.3, dphi_cut=2.0,
                           other_iso_cut=0.5, iso_floor=0.0, pixel_hit_max=3.5),
}
# The ABCD plane of the limits in each channel, as the group decided (2026-11-25). 2mu2e keeps
# the isolation-|dphi| plane of its working point. 4mu takes the isolation-displacement plane:
# regions A and B are those of the working point (the leading muon-type LJ isolated or not, both
# LJs displaced, |dphi| >= 2.0), and regions C and D the same with the displacement cut inverted
# on both LJs (PROMPT_PROMPT, the validation region PP) at 150 <= m_LJLJ < 400 GeV. The
# prediction is A_i = B_i x C/D, C and D summed over their bins (abcd_workspace.py, global_tf).
LIMIT_PLANES = {"SR_2mu2e": "iso_dphi", "SR_4mu": "iso_disp"}
PROMPT_PROMPT = dataclasses.replace(WORKING_POINTS["SR_4mu"], name="4mu prompt-prompt",
                                    invert_disp=("leg0", "leg1"), mass_ceiling=400.0)
FINAL_STATE_CHANNEL = {"2Mu2E": "SR_2mu2e", "4Mu": "SR_4mu"}
# DYJetsToMuMu holds the muon pairs of DYJetsToLL, so the two must never be added
# (corrections_study.BACKGROUNDS); the limits use DYJetsToLL, as the earlier
# productions did (sixd_inclusive_v1 has no DYJetsToMuMu)
EXCLUDED_BACKGROUNDS = ("DYJetsToMuMu_M10to50", "DYJetsToMuMu_M50")


# the lepton jets of each type that an event of each channel holds, for the per_lj entries of
# systematics.yaml: a 2mu2e event has one muon-type and one egamma-type lepton jet, a 4mu event
# two muon-type ones
LJ_MULTIPLICITY = {"SR_2mu2e": {"muon": 1, "egamma": 1}, "SR_4mu": {"muon": 2, "egamma": 0}}


REGISTRY_KINDS = ("flat", "syst", "variant", "per_lj", "per_point")
# the kinds whose size is a number per point and channel, which scales the nominal shapes
SCALE_KINDS = ("flat", "per_lj", "per_point")


def load_registry(path=REGISTRY):
    """{nuisance: entry} of systematics.yaml, each entry checked to be of exactly one kind"""
    registry = load_yaml(path)
    for name, entry in registry.items():
        kinds = [k for k in REGISTRY_KINDS if k in entry]
        if len(kinds) != 1:
            raise ValueError(f"{path}: {name} needs exactly one of {', '.join(REGISTRY_KINDS)}; "
                             f"has {kinds}")
        if "per_lj" in entry and entry.get("lj_type") not in ("muon", "egamma"):
            raise ValueError(f"{path}: {name} needs lj_type muon or egamma")
        if "per_point" in entry and "column" not in entry:
            raise ValueError(f"{path}: {name} needs the column of its per_point table")
    return registry


@functools.lru_cache(maxsize=None)
def per_point_table(path, column):
    """{signal point: value} of one column of the table of a per_point entry: a CSV with one row
    per signal point (column "point"), on EOS (read through xrootd) or local"""
    with fsspec.open(eos_url(path), "rt") as f:
        return {row["point"]: float(row[column]) for row in csv.DictReader(f)}


def _masses(point):
    """(final state, m_B, m_Zd) of a signal point's name, None for another name"""
    p = dt.parse_signal_name(point)
    return (p["final_state"], p["m_mediator"], p["m_darkphoton"]) if p else None


def scale_factor(entry, channel, point):
    """1 + the relative size of a flat, per_lj or per_point entry of systematics.yaml for one
    signal point in its channel: per_point the value of the point's row of its table or, for a
    point the table lacks, the largest value of the rows with its final state and m_Zd at the
    nearest m_B (the L1 term of the trigger is measured on the limit grid only, m_B from 200 to
    1000 GeV; it depends on the lifetime far less than on m_B, with which it grows); the others as
    flat_factor gives them"""
    if "per_point" in entry:
        values = per_point_table(entry["per_point"], entry["column"])
        if point in values:
            return 1 + values[point]
        masses = _masses(point)
        rows = [(_masses(p), v) for p, v in values.items()]
        rows = [(m[1], v) for m, v in rows
                if masses is not None and m is not None and (m[0], m[2]) == (masses[0], masses[2])]
        if not rows:
            raise KeyError(f"{entry['per_point']} has no row for {point} nor for its final state and m_Zd")
        nearest = min(abs(m_b - masses[1]) for m_b, _ in rows)
        return 1 + max(v for m_b, v in rows if abs(m_b - masses[1]) == nearest)
    return flat_factor(entry, channel)


def flat_factor(entry, channel):
    """1 + the relative size of a flat or per_lj entry of systematics.yaml in one channel: a
    flat entry as it is, a per_lj entry compounded over the channel's lepton jets of its type
    (LJ_MULTIPLICITY), which shift together"""
    if "flat" in entry:
        return 1 + entry["flat"]
    return (1 + entry["per_lj"]) ** LJ_MULTIPLICITY[channel][entry["lj_type"]]


def acts_in(entry, channel, point=None):
    """Whether an entry of systematics.yaml can change the signal in a channel (at one signal
    point, if given): a per_lj entry cannot where the channel has no lepton jets of its type, nor
    a per_point entry at a point where its value is zero, and Combine leaves such a row of ones out
    of the workspace, so it can be neither scanned nor fitted there"""
    if "per_point" in entry:
        return point is None or scale_factor(entry, channel, point) != 1
    return "per_lj" not in entry or LJ_MULTIPLICITY[channel][entry["lj_type"]] > 0


def region_totals(regions):
    """{region index: summed yield} of {region index: Shape}"""
    return {r: float(shape.sumw.sum()) for r, shape in regions.items()}


def _on_edges(shape, edges):
    """shape on the bins edges, which begin with its own, empty beyond them: regions C and D
    of the isolation-displacement plane on the m_LJLJ bins of regions A and B"""
    n = shape.nbins
    if not np.allclose(np.asarray(edges[:n + 1], dtype=float), shape.edges):
        raise ValueError(f"edges {list(edges)} do not begin with {shape.edges.tolist()}")
    empty = np.zeros(len(edges) - 1 - n)
    return st.Shape(edges, np.concatenate([shape.sumw, empty]),
                    np.concatenate([shape.sumw2, empty]))


def limit_regions(out, channel, sample, syst="nominal", variant=""):
    """{region index: Shape} of one sample in the ABCD plane of the limits in a channel
    (LIMIT_PLANES), with the event weight syst or the histogram variant, on the m_LJLJ bins of
    the working point; None if the sample lacks the channel.

    In the isolation-displacement plane regions A and B are those of the working point and
    regions C and D the isolated and non-isolated events of PROMPT_PROMPT, empty above its
    m_LJLJ ceiling. Region A of the signal plane is left out of data
    (shape_tools.region_shapes_6d); C and D lie outside it and are read in data as approved
    (DATA_APPROVAL).
    """
    selection = WORKING_POINTS[channel]
    if LIMIT_PLANES[channel] == "iso_dphi":
        return st.region_shapes_6d(out, channel, PLANE, sample, selection=selection,
                                   syst=syst, variant=variant)
    if (set(PROMPT_PROMPT.invert_disp) != {"leg0", "leg1"} or PROMPT_PROMPT.mass_ceiling is None
            or PROMPT_PROMPT.mass_ceiling > 400.0):
        raise RuntimeError(f"{PROMPT_PROMPT.describe()}: not the approved prompt-prompt region")
    regions = st.region_shapes_6d(out, channel, PLANE, sample, selection=selection,
                                  syst=syst, variant=variant, regions=[0, 1])
    if not regions:
        return regions
    prompt = st.region_shapes_6d(out, channel, PLANE, sample, selection=PROMPT_PROMPT,
                                 syst=syst, variant=variant, regions=[0, 1], allow_data_sr=True)
    for region, source in ((2, 0), (3, 1)):
        regions[region] = _on_edges(prompt[source], regions[1].edges)
    return regions


def variations(out, sample, channel, entry, nominal):
    """{"up": {region index: Shape}, "down": ...} of one systematics.yaml entry for one
    signal sample in its channel, nominal being its {region index: Shape}

    A flat, per_lj or per_point entry scales the nominal shapes (scale_factor), a syst entry
    takes the Up and Down weight categories of the syst axis, and a variant has an up variation
    only: the histogram filled with the varied input.
    """
    if any(kind in entry for kind in SCALE_KINDS):
        factor = scale_factor(entry, channel, sample)
        return {"up": {r: s.scaled(factor) for r, s in nominal.items()},
                "down": {r: s.scaled(1 / factor) for r, s in nominal.items()}}

    def regions(**varied):
        return limit_regions(out, channel, sample, **varied)

    if "syst" in entry:
        return {"up": regions(syst=f"{entry['syst']}Up"),
                "down": regions(syst=f"{entry['syst']}Down")}
    return {"up": regions(variant=entry["variant"])}


def signal_kappas(out, sample, channel, nominal, registry):
    """{nuisance: {region name: kappa}} of one signal point, a kappa being a number or [down, up]

    nominal is the point's {region index: Shape} in its channel; the varied yields are
    sliced the same way (variations). A flat, per_lj or per_point entry gives its value
    (scale_factor), the same in every region.
    """
    nom = region_totals(nominal)
    kappas = {}
    for name, entry in registry.items():
        if any(kind in entry for kind in SCALE_KINDS):
            values = {r: scale_factor(entry, channel, sample) for r in nom}
        else:
            ratio = {}
            for direction, shapes in variations(out, sample, channel, entry, nominal).items():
                totals = region_totals(shapes)
                ratio[direction] = {r: totals[r] / nom[r] if nom[r] > 0 else 1.0 for r in nom}
            values = ({r: [ratio["down"][r], ratio["up"][r]] for r in nom} if "down" in ratio
                      else ratio["up"])
        kappas[name] = {dt.ABCD_REGIONS[r]: v for r, v in values.items()}
    return kappas


def kappa_size(kappa):
    """Size of a log-normal kappa as a fraction: |kappa - 1|, or half the difference of
    [down, up]"""
    return abs(kappa[1] - kappa[0]) / 2 if isinstance(kappa, list) else abs(kappa - 1)


def signal_mc_stat(payload, point, channel, region="0"):
    """Relative statistical uncertainty of a signal point's yield in one region (its index,
    as a string), from a shapes payload: the mcstat row abcd_workspace.py writes"""
    shape = payload["signal"][point][channel][region]
    total = sum(shape["sumw"])
    return math.sqrt(sum(shape["sumw2"])) / total if total > 0 else float("nan")


def freeze_variants(registry):
    """{label: what --freezeParameters fixes} of the limit breakdown: each systematic of the
    registry left out in turn, all of them, and every constrained nuisance, the statistical
    uncertainty of the simulated signal included, which leaves the statistics of the
    (Asimov) data alone"""
    variants = {f"without {name}": name for name in registry}
    variants["without any systematic"] = ",".join(registry)
    variants["statistics only"] = "allConstrainedNuisances"
    return variants


def abcd_inputs(directory, registry, weights=("nominal",), background_directory=None):
    """Background shapes, signal shapes and signal kappas from one campaign's merged outputs

    One pass over the .coffea files of directory, which holds signal and background
    (told apart by name, as abcd_datacards.py does for such a campaign), leaving out
    EXCLUDED_BACKGROUNDS. With background_directory, the background comes from there instead
    (its signal files left out) and only the signal from directory, for a campaign that remade
    the signal alone. The shapes are made with each event weight in weights, a
    category of the syst axis ("nominal" is with the corrections, "uncorrected" the
    genWeight alone), and with "nominal" in any case, since the kappas are relative to it.
    Returns {weights: (background, signal)}, background being
    {sample: {channel: {region: Shape}}} and signal the same for the signal in the
    channel of its final state, and {point: {nuisance: {region name: kappa}}}.
    """
    categories = ["nominal"] + [w for w in weights if w != "nominal"]
    shapes = {w: ({}, {}) for w in categories}
    kappas = {}
    for url in simulation_files(directory, background_directory):
        for sample, out in dt.read_coffea(url).items():
            info = dt.parse_signal_name(sample)
            if info is None:
                for w in categories:
                    shapes[w][0][sample] = sample_shapes(out, sample, list(WORKING_POINTS), w)
                continue
            channel = FINAL_STATE_CHANNEL[info["final_state"]]
            per_weight = {w: sample_shapes(out, sample, [channel], w) for w in categories}
            if per_weight["nominal"]:
                for w in categories:
                    shapes[w][1][sample] = per_weight[w]
                kappas[sample] = signal_kappas(out, sample, channel,
                                               per_weight["nominal"][channel], registry)
    return shapes, kappas


def simulation_files(directory, background_directory=None):
    """The .coffea URLs of the simulation of the limits, never EXCLUDED_BACKGROUNDS: every file
    of directory, which holds signal and background (told apart by name), or, with
    background_directory, the signal of directory and the background of background_directory"""
    def sample(url):
        return url.rsplit("/", 1)[-1][:-len(".coffea")]
    files = [url for url in list_coffea(directory) if sample(url) not in EXCLUDED_BACKGROUNDS]
    if background_directory is not None and background_directory != directory:
        files = [url for url in files if dt.parse_signal_name(sample(url)) is not None]
        files += [url for url in list_coffea(background_directory)
                  if sample(url) not in EXCLUDED_BACKGROUNDS
                  and dt.parse_signal_name(sample(url)) is None]
    if not files:
        raise FileNotFoundError(f"no .coffea files in {directory}")
    return files


def sample_shapes(out, sample, channels, syst="nominal"):
    """{channel: {region: Shape}} of one sample in the planes of the limits (limit_regions)
    with the event weight syst (a category of the syst axis), channels it lacks left out"""
    shapes = {ch: limit_regions(out, ch, sample, syst=syst) for ch in channels}
    return {ch: regions for ch, regions in shapes.items() if regions}


# --- collision data in the control regions ---------------------------------------------
# Approved 2026-11-16 (the advisor, via the user): regions B, C and D of the signal plane in
# data, their m_LJLJ distributions included, for blinded data-driven expected limits. Approved
# 2026-11-21 (the user): regions A to D of the 4mu validation regions at 150 <= m_LJLJ < 400
# GeV, among them PP, whose regions A and B are regions C and D of the 4mu
# isolation-displacement plane (LIMIT_PLANES); data_control_regions reads them only after the
# safety check in simulation (prompt_prompt_safety). Region A of the signal plane is never
# sliced in data: shape_tools.region_shapes_6d leaves it out of anything not positively
# identified as simulation, and data_control_regions stops if it gets it anyway.
DATA_APPROVAL = {
    "SR_2mu2e": "signal-plane regions B, C and D in data, m_LJLJ included (approved 2026-11-16); "
                "region A never read",
    "SR_4mu": "signal-plane region B in data, m_LJLJ included (approved 2026-11-16), and regions A "
              "and B of the prompt-prompt validation region at 150 <= m_LJLJ < 400 GeV (approved "
              "2026-11-21) as regions C and D; region A never read",
}
# where each channel's regions B, C and D of data come from, for the cards
DATA_REGIONS = {
    "SR_2mu2e": "regions B, C and D of the signal plane",
    "SR_4mu": "region B of the signal plane and, as regions C and D, the isolated and "
              "non-isolated events with both lepton jets prompt at 150 <= m_LJLJ < 400 GeV",
}
# Where 03_limits.ipynb writes its data-driven limits (next to the campaign's merged
# directory), and the estimate of the region-A background that 04 and 05 check: the
# integrated one (one m_LJLJ bin), the likelihood of the AN's limits (Sec. 8).
LIMITS_SUFFIX = "_limits_data"
LIMITS_METHOD = "integrated"
SR_BLIND = "blinded: never read"   # the mark abcd_workspace.py --sr-data-blinded checks


def prompt_prompt_safety(directory, background_directory=None):
    """Rows of a safety table (safety_row; control sample PROMPT_PROMPT.name) of regions C and D
    of the 4mu isolation-displacement plane, the isolated and non-isolated events of
    PROMPT_PROMPT, which data_control_regions reads in data. They are judged in the corrected
    simulation (nominal weights, the files of simulation_files) with the group's criteria, every
    quantity at its worst over the 96 points of the limit grid (both final states, L_xy >= 3 cm)
    at their model cross sections, over the m_LJLJ bins; with the union of the two if both are
    safe only through S < 1. Stops at a data sample."""
    # pylint: disable-next=import-outside-toplevel,import-error
    import plot_tools as pt
    xs = pt.theory_xs_fb()
    background, signal = {0: {}, 1: {}}, {0: {}, 1: {}}
    for url in simulation_files(directory, background_directory):
        for sample, out in dt.read_coffea(url).items():
            if not dt.is_simulation(sample, out):
                raise ValueError(f"{url}: {sample} is data; the safety check reads simulation only")
            regions = st.region_shapes_6d(out, "SR_4mu", PLANE, sample, selection=PROMPT_PROMPT,
                                          regions=[0, 1])
            if not regions:
                continue
            for r, shape in regions.items():
                if dt.parse_signal_name(sample) is None:
                    background[r][sample] = (shape.sumw, shape.sumw2)
                elif sample in xs and pt.parse_point(sample)["lxy"] >= 3.0:
                    signal[r][sample] = shape.sumw * xs[sample]
    if len(signal[0]) != 96:
        raise ValueError(f"{len(signal[0])} signal points with a model cross section and "
                         "L_xy >= 3 cm, not the 96 of the limit grid")
    rows = [{"control sample": PROMPT_PROMPT.name, **safety_row(f"region {name}", background[r],
                                                                signal[r])}
            for r, name in ((0, "C"), (1, "D"))]
    if all(passes(row) and "events" in (row["counting branch"], row["shape branch"])
           for row in rows):
        both = {s: tuple(np.concatenate([background[0][s][k], background[1][s][k]]) for k in (0, 1))
                for s in background[0]}
        rows.append({"control sample": PROMPT_PROMPT.name,
                     **safety_row("union of the S < 1 regions", both,
                                  {p: np.concatenate([signal[0][p], signal[1][p]])
                                   for p in signal[0]})})
    return rows


def data_control_regions(directory, safety):
    """{channel: {region: Shape}} of regions B, C and D in data in the planes of the limits
    (limit_regions), summed over the data samples of directory (one campaign's merged outputs).
    Stops before opening anything unless the rows of prompt_prompt_safety mark regions C and D
    of the isolation-displacement plane safe."""
    if "iso_disp" in LIMIT_PLANES.values():
        require_safe(safety, PROMPT_PROMPT.name, ["region C", "region D"])
    files = list_coffea(directory)
    if not files:
        raise FileNotFoundError(f"no .coffea files in {directory}")
    total = {}
    for url in files:
        for sample, out in dt.read_coffea(url).items():
            if dt.is_simulation(sample, out):
                raise ValueError(f"{url}: {sample} is simulation, not data")
            for channel in WORKING_POINTS:
                regions = limit_regions(out, channel, sample)
                if not regions:
                    continue
                if dt.SR_ABCD_REGION in regions:
                    raise RuntimeError(f"{sample}: region A of data was sliced: BLINDING")
                slot = total.setdefault(channel, {})
                for region, shape in regions.items():
                    slot[region] = slot[region] + shape if region in slot else shape
    return total


def limit_selection(channel):
    """The selection of a channel's plane of the limits, as text: the working point, and for the
    isolation-displacement plane the prompt-prompt selection of regions C and D"""
    text = WORKING_POINTS[channel].describe()
    if LIMIT_PLANES[channel] == "iso_disp":
        text += f"; regions C and D: {PROMPT_PROMPT.describe()}"
    return text


def write_payloads(outdir, background, signal, weights="nominal", data=None):
    """shapes_<channel>.json for abcd_workspace.py, one per channel with its plane of the limits,
    recording the event weight (syst category) the shapes were made with. With data
    (data_control_regions), each payload also carries regions B, C and D of data, region A
    marked as never read, for abcd_workspace.py --sr-data-blinded."""
    grouped = st.group_shapes(background)
    paths = {}
    for channel in WORKING_POINTS:
        plane = LIMIT_PLANES[channel]
        observable = st.Observable(name=f"ljlj_mass_{plane}", hists={}, axis="ljlj_mass",
                                   label=r"$m_{LJLJ}$ [GeV]",
                                   note=f"6D slice, plane {plane}, {limit_selection(channel)}")
        points = {s: per_channel for s, per_channel in signal.items() if channel in per_channel}
        paths[channel] = st.export_shapes(
            Path(outdir) / f"shapes_{channel}.json", grouped, points, observable,
            channels=[channel],
            meta={"plane": plane, "selection": limit_selection(channel), "weights": weights,
                  "normalisation": "signal normalised to 1 fb at 59.83 /fb (production "
                                   "cross section divided out), so r = sigma / 1 fb"})
        if data is not None:
            payload = json.loads(paths[channel].read_text())
            payload["mc_only"] = False
            payload["data"] = {
                "A": SR_BLIND, "approved": DATA_APPROVAL[channel], "regions": DATA_REGIONS[channel],
                "channels": {channel: {name: data[channel][region].to_dict()
                                       for region, name in ((1, "B"), (2, "C"), (3, "D"))}}}
            paths[channel].write_text(json.dumps(payload, indent=1))
    return paths


# --- EOS through xrootd ----------------------------------------------------------------
# The limits notebook reads its inputs from EOS and writes its outputs there through
# xrootd (fsspec-xrootd), so it runs the same where EOS is mounted (the LPC) and where it
# is not (CoffeaCasa).

EOS_REDIRECTOR = "root://cmseos.fnal.gov"


def eos_url(path):
    """The xrootd URL of an EOS path (/eos/uscms/store/... or /store/...); URLs and other
    local paths are returned as they are"""
    path = str(path)
    if path.startswith("/eos/uscms/store/"):
        path = path[len("/eos/uscms"):]
    return f"{EOS_REDIRECTOR}/{path}" if path.startswith("/store/") else path


def list_coffea(directory):
    """URLs of the .coffea files of a directory on EOS (or local), in name order"""
    fs, root = fsspec.core.url_to_fs(eos_url(directory))
    if not fs.exists(root):
        return []
    return sorted(fs.unstrip_protocol(p) for p in fs.glob(f"{root.rstrip('/')}/*.coffea"))


def upload(local_dir, directory):
    """Copy every file under local_dir to directory on EOS (or local), keeping the tree

    Written through fs.open, since fsspec-xrootd does not implement put_file, and made
    readable by everyone afterwards, as xrdcp leaves them (an xrootd open makes them private).
    """
    fs, root = fsspec.core.url_to_fs(eos_url(directory))
    for path in sorted(Path(local_dir).rglob("*")):
        if path.is_file():
            target = f"{root.rstrip('/')}/{path.relative_to(local_dir)}"
            fs.makedirs(os.path.dirname(target), exist_ok=True)
            with open(path, "rb") as source, fs.open(target, "wb") as copy:
                shutil.copyfileobj(source, copy)
            if hasattr(fs, "chmod"):
                fs.chmod(target, 0o644)
    # The directory listings cached while writing are stale now, and with a listing of a
    # parent in its cache fsspec-xrootd fails to open the files below it ("_ls_from_cache()
    # failed to function"), so reading the outputs back would fail.
    fs.invalidate_cache()


def download(directory, local_dir):
    """Copy the files of directory on EOS (or local) into local_dir, for Combine, which
    reads local files only"""
    fs, root = fsspec.core.url_to_fs(eos_url(directory))
    os.makedirs(local_dir, exist_ok=True)
    for entry in fs.ls(root, detail=True):
        if entry["type"] == "file":
            target = os.path.join(local_dir, os.path.basename(entry["name"]))
            with fs.open(entry["name"], "rb") as source, open(target, "wb") as copy:
                shutil.copyfileobj(source, copy)
    fs.invalidate_cache()   # as in upload


def limits_outputs(limits_dir, registry):
    """The signal systematics 03_limits.ipynb wrote to limits_dir, {"sources", "kappas",
    "registry", "planes"}, checked to come from the current registry and planes of the limits
    (LIMIT_PLANES), so that a notebook built on the outputs of 03_limits stops when 03_limits
    needs a rerun"""
    try:
        with fsspec.open(f"{eos_url(limits_dir)}/inputs/with/systematics.json") as f:
            systematics = json.load(f)
    except OSError as err:
        raise FileNotFoundError(f"no outputs of 03_limits.ipynb in {limits_dir}: "
                                "run it first") from err
    if systematics.get("registry") != registry:
        raise RuntimeError(f"the outputs in {limits_dir} do not come from the current "
                           "systematics.yaml: rerun 03_limits.ipynb first")
    if systematics.get("planes") != LIMIT_PLANES:
        raise RuntimeError(f"the outputs in {limits_dir} do not come from the current planes "
                           "of the limits (LIMIT_PLANES): rerun 03_limits.ipynb first")
    return systematics


# --- Combine, from the notebooks -------------------------------------------------------

def find_combine():
    """Where Combine is, as the scripts in sidm/scripts take it: an argparse.Namespace
    with no_cmsenv and combine_cmssw, or None. Combine is taken from the PATH if it is
    there (e.g. a conda installation), else from the release run_combine_limits.py uses
    at the LPC, which COMBINE_CMSSW_BASE overrides."""
    release = os.environ.get("COMBINE_CMSSW_BASE", rcl.DEFAULT_COMBINE_CMSSW)
    if shutil.which("combine"):
        return argparse.Namespace(no_cmsenv=True, combine_cmssw=None)
    if os.path.isdir(release):
        return argparse.Namespace(no_cmsenv=False, combine_cmssw=release)
    return None


def run_logged(command, log, check=True):
    """Run a command with its output in the file log, and return its exit code; with
    check, a failure raises with the end of the log"""
    with open(log, "w", encoding="utf-8") as f:
        proc = subprocess.run([str(c) for c in command], stdout=f, stderr=subprocess.STDOUT,
                              check=False)
    if proc.returncode and check:
        raise RuntimeError(f"failed, see {log}:\n" + Path(log).read_text(encoding="utf-8")[-2000:])
    return proc.returncode


def run_script(script, *args, combine, log, check=True):
    """Run a script of sidm/scripts with this Python, told where Combine is (find_combine),
    with its output in the file log (run_logged)"""
    where = ["--no-cmsenv"] if combine.no_cmsenv else ["--combine-cmssw", combine.combine_cmssw]
    return run_logged([sys.executable, os.path.join(SCRIPTS, script), *args, *where], log, check)


# --- The lepton-jet reconstruction efficiency (lj_reco_efficiency.md, step 1) --------------

# The merged outputs of condor/campaign_configs/lj_reco_eff_v1.yaml, written out as
# corrections_study.CAMPAIGN_DIR is, so the notebook reads them wherever it runs
LJ_RECO_DIR = "/store/user/scampbel/sidm_coffea_outputs/lj_reco_eff_v1"

# Per lepton-jet type, the channels of the efficiency chain of sidm/studies/ljRecoEffi_studies
# and its per-dark-photon histograms: L_xy, pT, and the map of L_xy against the opening angle
# of the two leptons. The denominator holds every generator dark photon decaying to that
# lepton, in events that pass the base selection; the numerator those within Delta R < 0.4 of
# a lepton jet, in events with one matched to a selected lepton jet of that type.
LJ_EFFICIENCY = {
    "muon-type": {"num": "baseNoLj_A_mumu_matched_lj", "den": "baseNoLj_A_mumu",
                  "lxy": "genAs_toMu_lxy", "pt": "genAs_toMu_pt",
                  "map": "genA_toMu_lxy_vs_daughters_dR",
                  "pt_high": "genAs_toMu_pt_highRange", "lxy_low": "genAs_toMu_lxy_lowRange"},
    "egamma-type": {"num": "baseNoLj_A_ee_matched_lj", "den": "baseNoLj_A_ee",
                    "lxy": "genAs_toE_lxy", "pt": "genAs_toE_pt",
                    "map": "genA_toE_lxy_vs_daughters_dR",
                    "pt_high": "genAs_toE_pt_highRange", "lxy_low": "genAs_toE_lxy_lowRange"},
}
LJ_EFFICIENCY_VARIABLES = ("lxy", "pt", "map", "pt_high", "lxy_low")

# Where the dark photon decays: inside the pixel layers, in the strip tracker, beyond the
# tracker; the bounds are bin edges of the L_xy histograms (5 cm bins)
LXY_REGIMES = {"Lxy < 10 cm": (0.0, 10.0), "10 cm <= Lxy < 100 cm": (10.0, 100.0),
               "Lxy >= 100 cm": (100.0, np.inf)}


def lj_efficiency_inputs(directory=LJ_RECO_DIR):
    """{sample: {lepton-jet type: {variable: (numerator, denominator)}}} from the merged
    outputs of the lj_reco_eff_v1 campaign, variable one of LJ_EFFICIENCY_VARIABLES ("lxy",
    "pt", "map", and "pt_high" and "lxy_low", the ranges up to 700 GeV and down to 20 cm); a
    type without dark photons in a sample (egamma-type in 4mu) is left out"""
    inputs = {}
    for url in list_coffea(directory):
        for sample, out in dt.read_coffea(url).items():
            hists = out["hists"]
            per_type = {}
            for lj_type, spec in LJ_EFFICIENCY.items():
                pairs = {v: (hists[spec[v]][{"channel": spec["num"]}],
                             hists[spec[v]][{"channel": spec["den"]}]) for v in LJ_EFFICIENCY_VARIABLES}
                if pairs["lxy"][1].sum(flow=True).value > 0:
                    per_type[lj_type] = pairs
            inputs[sample] = per_type
    return inputs


def counts(hist_):
    """A histogram of one sample as counts of simulated events. Every event of a signal sample
    carries the same weight, so (sum of weights)^2 / (sum of squared weights) per bin is the
    number of events in it."""
    out = hist_.copy()
    view = out.view(flow=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        n = np.where(view.variance > 0, view.value ** 2 / view.variance, 0.0)
    view.value, view.variance = n, n
    return out


def summed(inputs, samples, lj_type, variable):
    """(numerator, denominator) of one variable, summed over the samples that have it as
    counts of simulated dark photons, so each counts once whatever the cross section of its
    sample. Weighted sums would let the samples of the largest cross sections dominate, and
    their effective counts could put more events in a numerator bin than in its denominator."""
    pairs = [inputs[s][lj_type][variable] for s in samples if lj_type in inputs[s]]
    return (functools.reduce(operator.add, (counts(num) for num, _ in pairs)),
            functools.reduce(operator.add, (counts(den) for _, den in pairs)))


def efficiency(num, den):
    """utilities.get_eff_hist (efficiency histogram, Clopper-Pearson errors), quiet about
    empty bins"""
    with np.errstate(divide="ignore", invalid="ignore"):
        return get_eff_hist(num, den)


def regime_fractions(num, den):
    """The efficiency of one sample and, per LXY_REGIMES entry, the fraction of its matched
    dark photons decaying there, from its L_xy histograms (flow bins included)"""
    edges = num.axes[0].edges
    lower = np.concatenate([[-np.inf], edges[:-1], [edges[-1]]])   # of each flow bin
    matched = num.values(flow=True)
    total = matched.sum()
    fractions = {name: float(matched[(lower >= lo) & (lower < hi)].sum() / total)
                 if total > 0 else np.nan for name, (lo, hi) in LXY_REGIMES.items()}
    return float(total / den.values(flow=True).sum()), fractions


def efficiency_points(inputs, samples, lj_type, variable):
    """Bin centres, efficiencies and their errors of one lepton-jet type against "lxy", "pt" or
    "dR" (the map projected over L_xy, in logarithmic bins), summed over samples"""
    if variable == "dR":
        num, den = summed(inputs, samples, lj_type, "map")
        num, den = num.project(num.axes[1].name), den.project(den.axes[1].name)
        edges = num.axes[0].edges
        centers = np.sqrt(edges[:-1] * edges[1:])
    else:
        num, den = summed(inputs, samples, lj_type, variable)
        centers = num.axes[0].centers
    eff, errors = efficiency(num, den)
    return centers, eff.values(), errors


def plot_lj_efficiency(inputs, groups, lj_type, title):
    """The efficiency of one lepton-jet type against L_xy, the dark photon pT and the opening
    angle of its leptons, one curve per group of samples ({label: [samples]}); the opening
    angle comes from the map, projected over L_xy"""
    fig, axes = plt.subplots(1, 3, figsize=(19, 5.2), sharey=True)
    for (label, samples), colour in zip(groups.items(), (study.BLUE, study.ORANGE, study.AQUA,
                                                          study.GRAY)):
        if not any(lj_type in inputs[s] for s in samples):
            continue
        for ax, variable in zip(axes, ("lxy", "pt", "dR")):
            x, y, errors = efficiency_points(inputs, samples, lj_type, variable)
            ax.errorbar(x, y, yerr=errors, fmt="o", ms=3.5, color=colour, label=label)
    for ax, xlabel in zip(axes, (r"dark photon $L_{xy}$ (cm)", r"dark photon $p_T$ (GeV)",
                                 r"$\Delta R(\ell, \ell)$ of the dark photon")):
        ax.set_xlabel(xlabel)
    axes[2].set_xscale("log")
    axes[0].set_ylabel(f"{lj_type} lepton-jet efficiency")
    axes[0].set_ylim(0, 1.15)
    axes[0].legend(fontsize=12, title=title, title_fontsize=12, loc="upper right")
    study.cms_label(axes)
    return fig


def plot_lj_efficiency_map(inputs, samples, lj_type, ax, min_events=2.0):
    """The efficiency of one lepton-jet type in the plane of L_xy and the opening angle, summed
    over samples (summed); bins with fewer than min_events simulated dark photons are blank"""
    num, den = summed(inputs, samples, lj_type, "map")
    eff, _ = efficiency(num, den)
    values = np.where(den.values() >= min_events, eff.values(), np.nan)
    mesh = ax.pcolormesh(num.axes[0].edges, num.axes[1].edges, values.T, vmin=0, vmax=1,
                         cmap="viridis")
    ax.set_yscale("log")
    ax.set_xlabel(r"dark photon $L_{xy}$ (cm)")
    ax.set_ylabel(r"$\Delta R(\ell, \ell)$")
    return mesh


def plot_regimes(inputs, points, lj_type, title):
    """Per signal point (ordered_points), the efficiency of one lepton-jet type, and where its
    matched dark photons decay (LXY_REGIMES)"""
    results = [regime_fractions(*inputs[s][lj_type]["lxy"]) for s in points]
    x = np.arange(len(points))
    fig, (top, bottom) = plt.subplots(2, 1, figsize=(15, 7.5), sharex=True,
                                      gridspec_kw={"height_ratios": [1, 1.3], "hspace": 0.06})
    top.plot(x, [eff for eff, _ in results], "o", ms=4, color=study.BLACK)
    top.set_ylim(0, 1.05)
    top.set_ylabel("efficiency")
    top.set_title(title, fontsize=14)
    stacked = np.zeros(len(points))
    for name, colour in zip(LXY_REGIMES, (study.BLUE, study.ORANGE, study.AQUA)):
        values = np.array([fractions[name] for _, fractions in results])
        bottom.bar(x, values, bottom=stacked, width=0.85, color=colour, label=name)
        stacked += values
    bottom.set_ylim(0, 1.25)
    bottom.set_ylabel("fraction of the matched\ndark photons")
    bottom.legend(ncol=3, fontsize=12, loc="upper left")
    mass_ticks(top, points, label=False)
    mass_ticks(bottom, points)
    study.cms_label(top)
    return fig


# ------------------------------------------------------------------------------------------
# The coverage map of the control samples (lj_reco_efficiency.md, step 3, "Bins without a
# measurement")

# What the control samples of step 2 reach, per lepton-jet type, in the generator quantities of
# step 1: the dark photon's pT (GeV) and L_xy (cm), and the opening angle dR of its two leptons.
# Muon-type: the J/psi probes from the 30 GeV threshold to 300 GeV (notebooks 07 and 08), from
# dR = 0.03, below which the sideband subtraction does not close (07, section 6.1), to 0.4, with
# their vertex out to 15 cm (08, section 6); the DSA muons are measured with prompt muons (09, 10),
# which test them at any L_xy, since the muons of a boosted dark photon point back to the beam
# line. Egamma-type: the photons of Z -> mumu gamma from 30 to 120 GeV, converted and unconverted
# (08); a photon is one object and its conversion radius is not in the ntuples, so neither the
# opening angle nor the displacement is measured. A lepton jet outside a range takes the nearest
# measured bin, which the coverage map records.
LJ_COVERAGE = {
    "muon-type": {"pt": (30.0, 300.0), "dR": (0.03, 0.4), "lxy": (0.0, 15.0)},
    "egamma-type": {"pt": (30.0, 120.0)},
}


def _shares(axis, lo, hi):
    """Per bin of axis, flow bins included, the fraction of its width inside [lo, hi): linear in
    the axis value (also on a logarithmic axis), 0 for a flow bin unless the range reaches it"""
    edges = axis.edges
    inner = np.clip((np.minimum(hi, edges[1:]) - np.maximum(lo, edges[:-1])) / np.diff(edges), 0.0, 1.0)
    under = [1.0 if lo < edges[0] else 0.0] if axis.traits.underflow else []
    over = [1.0 if hi > edges[-1] else 0.0] if axis.traits.overflow else []
    return np.concatenate([under, inner, over])


def fraction_inside(h, ranges):
    """The fraction of the content of h (flow bins included) inside the given ranges, one
    (low, high) per axis or None for no limit; a bin that holds a boundary is split in
    proportion to its width"""
    values = h.values(flow=True)
    total = float(values.sum())
    if total <= 0:
        return np.nan
    weights = np.ones_like(values)
    for k, (axis, rng) in enumerate(zip(h.axes, ranges)):
        if rng is not None:
            shape = [1] * values.ndim
            shape[k] = -1
            weights = weights * _shares(axis, *rng).reshape(shape)
    return float((values * weights).sum()) / total


def coverage_fractions(pairs, lj_type):
    """For one sample (pairs: its {variable: (numerator, denominator)} from lj_efficiency_inputs)
    and lepton-jet type, the fractions of its matched dark photons below and above each range of
    LJ_COVERAGE, and for the muon-type ones outside the J/psi measurement in the plane of L_xy and
    dR (L_xy beyond 15 cm or dR outside 0.03 to 0.4): the shares of its lepton jets that take the
    nearest measured bin"""
    hists = {"pt": pairs["pt_high"][0], "lxy": pairs["lxy_low"][0],
             "dR": pairs["map"][0].project(pairs["map"][0].axes[1].name)}
    out = {}
    for variable, (lo, hi) in LJ_COVERAGE[lj_type].items():
        out[f"{variable} below"] = fraction_inside(hists[variable], [(-np.inf, lo)])
        out[f"{variable} above"] = fraction_inside(hists[variable], [(hi, np.inf)])
    if "dR" in LJ_COVERAGE[lj_type]:
        cov = LJ_COVERAGE[lj_type]
        out["outside the J/psi plane"] = 1.0 - fraction_inside(pairs["map"][0], [cov["lxy"], cov["dR"]])
    return out


# ------------------------------------------------------------------------------------------
# Lepton-jet control samples (lj_reco_efficiency.md, step 2)

# The merged simulation outputs of condor/campaign_configs/lj_reco_cr_v2.yaml
LJ_CR_DIR = "/store/user/scampbel/sidm_coffea_outputs/lj_reco_cr_v2"
# Per control sample: its channel and probe histogram (sidm/configs/selections.yaml,
# sidm/definitions/hists.py) in the version a data campaign reads, whose probes have no other
# lepton jet of the signal selection's kinds (objects._alone), so no event of the signal region
# enters; the version without that condition (*_all), for the simulation only; the lepton-jet
# type it tests; and its mass axis with the peak and the sidebands that subtract the background
# under the peak (GeV). For the Z, the photons that do not come from the Z decay make a
# background that rises steeply with m(mumu gamma), which a straight line between distant
# sidebands overestimates under the peak; a narrow peak with adjacent sidebands keeps the
# subtraction close to linear (first run of 07: Drell-Yan efficiencies above 1 with 80-100 GeV
# and sidebands of 20 GeV, 0.86 to 0.99 with these windows, as a quadratic fit gives)
LJ_CR = {
    "Z -> mumu gamma": {"channel": "lj_cr_Z_to_mumugamma_alone", "hist": "lj_cr_zmmg_probes_alone",
                        "channel_all": "lj_cr_Z_to_mumugamma", "hist_all": "lj_cr_zmmg_probes",
                        "label": r"$Z \to \mu\mu\gamma$",
                        "lj_type": "egamma-type", "mass": "m_mmg", "peak": (85.0, 95.0),
                        "sidebands": ((75.0, 85.0), (95.0, 105.0))},
    "J/psi -> mumu": {"channel": "lj_cr_JPsi_to_mumu_alone", "hist": "lj_cr_jpsi_probes_alone",
                      "channel_all": "lj_cr_JPsi_to_mumu", "hist_all": "lj_cr_jpsi_probes",
                      "label": r"$J/\psi \to \mu\mu$",
                      "lj_type": "muon-type", "mass": "m_mumu", "peak": (2.9, 3.3),
                      "sidebands": ((2.6, 2.9), (3.3, 3.6))},
}

# Version 3 of the control samples (campaign lj_reco_cr_v3, simulation; lj_reco_efficiency.md):
# the purer Z -> mumu gamma probes (final-state radiation: isolated muons and
# m(mumu) + m(mumu gamma) < 180 GeV, objects.zmmg_probe_photons with fsr), and the J/psi probes
# against the displacement of their dimuon vertex, split along it for the safety check, since
# displaced dark photons of 5 GeV reach the J/psi mass window at large displacement. Same peaks and
# sidebands as LJ_CR.
LJ_CR_V3_DIR = "/store/user/scampbel/sidm_coffea_outputs/lj_reco_cr_v3"
LJ_CR_V3 = {
    "Z -> mumu gamma, FSR": {**LJ_CR["Z -> mumu gamma"], "hist": "lj_cr_zmmg_fsr_probes_alone",
                             "label": r"$Z \to \mu\mu\gamma$, FSR selection"},
    "J/psi -> mumu, vertex": {**LJ_CR["J/psi -> mumu"], "hist": "lj_cr_jpsi_vertex_probes_alone",
                              "label": r"$J/\psi \to \mu\mu$ against $L_{xy}$", "split": "vtx_lxy"},
}
# The same probes with their generator truth, simulation only: "truth" is the axis that tells the
# probes matched to a generated FSR photon or J/psi (closure, truth_efficiency)
LJ_CR_GEN = {
    "Z -> mumu gamma": {**LJ_CR["Z -> mumu gamma"], "hist": "lj_cr_zmmg_probes_alone_gen",
                        "truth": "gen_fsr"},
    "Z -> mumu gamma, FSR": {**LJ_CR_V3["Z -> mumu gamma, FSR"],
                             "hist": "lj_cr_zmmg_fsr_probes_alone_gen", "truth": "gen_fsr"},
    "J/psi -> mumu": {**LJ_CR["J/psi -> mumu"], "hist": "lj_cr_jpsi_probes_alone_gen",
                      "truth": "gen_match"},
}
# The DSA-muon reconstruction and selection of prompt muons, simulation only: Z -> mumu probes
# (objects.dsa_probe_muons) and the muon pairs of J/psi -> mumu, without a trigger in the channel
# (the trigger axes of hists.trigger_axes tell the triggers apart)
DSA_CR = {
    "Z -> mumu, DSA": {"channel": "dsa_cr_Z_to_mumu_alone", "hist": "dsa_cr_z_probes_alone",
                       "label": r"$Z \to \mu\mu$, DSA muons", "mass": "m_tp",
                       "peak": (81.0, 101.0), "sidebands": ((71.0, 81.0), (101.0, 111.0))},
    "J/psi -> mumu, DSA": {**LJ_CR["J/psi -> mumu"], "channel": "dsa_cr_JPsi_to_mumu_alone",
                           "hist": "dsa_cr_jpsi_probes_alone",
                           "label": r"$J/\psi \to \mu\mu$, DSA muons"},
}

# where 07_lj_reco_control_samples.ipynb writes the safety table and figures of version 3, and
# 09_dsa_prompt_muons.ipynb its figures
LJ_CR_V3_RESULTS_DIR = "/store/user/scampbel/sidm_coffea_outputs/lj_reco_cr_v3_results"
DSA_RESULTS_DIR = f"{LJ_CR_V3_RESULTS_DIR}/dsa_prompt"


# The group's criteria for reading a region of data, agreed in the review of the first VR-safety
# deck (2026-11-04) and applied to every working point since (for example the 4mu working point
# with |dphi| >= 2.4): judged in simulation, every quantity at its worst over the 96 points of
# the limit grid (4mu and 2mu2e, L_xy >= 3 cm) at their model cross sections. Safe if the region
# expects under one signal event, or if S/(S+B) < 5% and the Asimov significance Z < 1; not safe
# if S/(S+B) > 10% or Z > 2; caution in between. A shape use is judged with the binned Z. The
# same thresholds are in the local slides/vr_safety.py of sidm/studies/limit_plotting.
SAFE_EVENTS = 1.0
SAFE_CONTAM, UNSAFE_CONTAM = 0.05, 0.10
SAFE_Z, UNSAFE_Z = 1.0, 2.0
# One rule beyond the decks: the bins of a region that expect under one background event are
# judged together as one more region with the same criteria. The decks report the signal in
# those bins but leave it out of the verdict; a fine probe histogram can hold a signal-dominated
# tail there while the region as a whole passes (the first J/psi test: about 5 signal events in
# bins without simulated background). Used with the user's agreement (2026-11-16) until the
# advisor rules on it; set to False to judge exactly as the decks do.
STRICT_SPARSE_BINS = True


def asimov(s, b):
    """Asimov discovery significance of s over b, per element, with no background uncertainty:
    leaving it out makes Z larger, the cautious direction for a safety call. b > 0."""
    s, b = np.asarray(s, dtype=float), np.asarray(b, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        z2 = 2.0 * ((s + b) * np.log1p(s / b) - s)
    return np.sqrt(np.clip(np.nan_to_num(z2), 0.0, None))


def safety_verdict(s, contam, z):
    """("safe" | "caution" | "not safe", branch) of the group's criteria; branch is "events"
    when the S < 1 rule decided it, "rel" otherwise"""
    if s < SAFE_EVENTS:
        return "safe", ("rel" if contam < SAFE_CONTAM and z < SAFE_Z else "events")
    if contam < SAFE_CONTAM and z < SAFE_Z:
        return "safe", "rel"
    if contam > UNSAFE_CONTAM or z > UNSAFE_Z:
        return "not safe", "rel"
    return "caution", "rel"


def region_metrics(s, b, b_w2):
    """Contamination and visibility of the signal s over the background b, both flat arrays of
    bins, b_w2 the background's sums of squared weights. z_binned combines the bins expecting at
    least one background event, z_binned_all every bin with background; s_sparse is the signal
    in the bins expecting under one background event."""
    total_s, total_b = float(s.sum()), float(b.sum())
    meas, pos = b >= 1.0, b > 0
    return {"S": total_s, "B": total_b,
            "neff": total_b ** 2 / float(b_w2.sum()) if b_w2.sum() > 0 else 0.0,
            "contam": total_s / (total_s + total_b) if total_s + total_b > 0 else 0.0,
            "z": float(asimov(total_s, total_b)) if total_b > 0 else (math.inf if total_s > 0 else 0.0),
            "z_binned": float(np.sqrt(np.sum(asimov(s[meas], b[meas]) ** 2))),
            "z_binned_all": float(np.sqrt(np.sum(asimov(s[pos], b[pos]) ** 2))),
            "s_sparse": float(s[~meas].sum())}


def lj_cr_inputs(directory=LJ_CR_DIR, alone=True, specs=None):
    """{"signal": {point: {control sample: hist}}, "background": {sample: {...}}} of the probe
    histograms of specs (LJ_CR by default) from the merged simulation outputs, the signal at the
    1 fb reference (datacard_tools.read_coffea): the versions a data campaign reads, or with
    alone=False those without the condition on other lepton jets. Stops at a data sample: this
    reads simulation."""
    specs = LJ_CR if specs is None else specs
    channel, name = ("channel", "hist") if alone else ("channel_all", "hist_all")
    inputs = {"signal": {}, "background": {}}
    for url in list_coffea(directory):
        for sample, out in dt.read_coffea(url).items():
            if not dt.is_simulation(sample, out):
                raise ValueError(f"{url}: {sample} is data; the safety check reads simulation only")
            kind = "signal" if dt.parse_signal_name(sample) else "background"
            inputs[kind][sample] = {cr: keep_only(out["hists"][spec[name]][{"channel": spec[channel]}],
                                                  spec.get("keep"))
                                    for cr, spec in specs.items()}
    return inputs


def keep_only(h, keep):
    """Set to zero, in place, every bin of h outside keep ({name of an integer axis: the values to
    keep}; None keeps everything) and return h: a spec's "keep" selects the part of a histogram
    that a safety check judges and a data step reads"""
    if not keep:
        return h
    view = h.view(flow=True)
    names = [a.name for a in h.axes]
    for name, values in keep.items():
        axis = h.axes[name]
        offset = 1 if axis.traits.underflow else 0
        kept = {int(axis.index(v)) + offset for v in values}
        k = names.index(name)
        index = [slice(None)] * view.ndim
        index[k] = [i for i in range(view.shape[k]) if i not in kept]
        if view.dtype.names:
            for field in ("value", "variance"):
                view[field][tuple(index)] = 0.0
        else:
            view[tuple(index)] = 0.0
    return h


def _slices(axis):
    """(label, index) of every bin of a histogram axis in the flow=True layout, flow bins
    included, so that nothing a data histogram holds escapes the check"""
    flow = axis.traits.underflow, axis.traits.overflow
    edges = axis.edges
    out = [(f"< {edges[0]:g}", 0)] if flow[0] else []
    out += [(f"{lo:g} to {hi:g}", i + flow[0]) for i, (lo, hi) in enumerate(zip(edges[:-1], edges[1:]))]
    if flow[1]:
        out.append((f">= {edges[-1]:g}", len(edges) - 1 + flow[0]))
    return out


def _heaviest_event(background):
    """(weight, sample, flat bin) of the heaviest simulated background event in a region, from
    {sample: (sumw, sumw2)} over its flat bins, estimated per sample and bin as sumw2/sumw: exact
    for a bin of one event or of events of one weight, a lower bound otherwise"""
    best = (0.0, None, None)
    for sample, (w, w2) in background.items():
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = np.where(w > 0, w2 / w, 0.0)
        i = int(np.argmax(ratio))
        if ratio[i] > best[0]:
            best = (float(ratio[i]), sample, i)
    return best


def _judge(signal, b, b_w2):
    """The metrics of each point's signal (signal: {point: flat bins}) over the background b, the
    worst point, and the verdicts of the group's criteria (counting, shape, sparse bins)"""
    metrics = {p: region_metrics(s, b, b_w2) for p, s in signal.items()}
    worst = max(metrics, key=lambda p: metrics[p]["S"])
    contam = max(m["contam"] for m in metrics.values())
    # the bins expecting under one background event, judged together as one more region
    sparse = b < 1.0
    s_sp = max(float(s[sparse].sum()) for s in signal.values())
    b_sp = float(b[sparse].sum())
    z_sp = float(asimov(s_sp, b_sp)) if b_sp > 0 else (math.inf if s_sp > 0 else 0.0)
    verdicts = {
        "counting": safety_verdict(metrics[worst]["S"], contam,
                                   max(m["z"] for m in metrics.values())),
        "shape": safety_verdict(metrics[worst]["S"], contam,
                                max(m["z_binned_all"] for m in metrics.values())),
        "sparse bins": safety_verdict(s_sp, s_sp / (s_sp + b_sp) if s_sp + b_sp > 0 else 0.0, z_sp),
        "s_sparse": s_sp, "b_sparse": b_sp}
    return metrics, worst, verdicts


def _region_row(cr, region, take, ctx):
    """One row of lj_cr_safety (safety_row, the control sample first): take maps a flow=True
    array of the probe histogram to the region's flat bins; ctx holds the background histograms,
    the signal histograms and the model cross sections"""
    background = {s: (take(h.values(flow=True)), take(h.variances(flow=True)))
                  for s, h in ctx["background"].items()}
    signal = {p: take(h.values(flow=True)) * ctx["xs"][p] for p, h in ctx["signal"].items()}
    return {"control sample": cr, **safety_row(region, background, signal)}


def safety_row(region, background, signal):
    """One row of a safety table: the metrics of a region and its verdicts, worst case over the
    points, and the verdicts again with the heaviest simulated background event taken out of its
    bin (the stress test). background is {sample: (sumw, sumw2)} and signal {point: sumw at its
    model cross section}, all over the region's flat bins."""
    b = sum(w for w, _ in background.values())
    b_w2 = sum(w2 for _, w2 in background.values())
    metrics, worst, verdicts = _judge(signal, b, b_w2)
    worst_z = max(metrics, key=lambda p: metrics[p]["z_binned_all"])
    row = {"region": region, "points": len(signal),
           "B": metrics[worst]["B"], "neff": metrics[worst]["neff"], "worst point": worst,
           "S": metrics[worst]["S"], "contam": max(m["contam"] for m in metrics.values()),
           "z": max(m["z"] for m in metrics.values()),
           "z_binned": max(m["z_binned"] for m in metrics.values()),
           "z_binned_all": metrics[worst_z]["z_binned_all"], "worst point binned": worst_z,
           "s_sparse": verdicts["s_sparse"], "b_sparse": verdicts["b_sparse"]}
    for use in ("counting", "shape", "sparse bins"):
        row[use], row[f"{use} branch"] = verdicts[use]
    # stress test: the heaviest simulated background event of the region taken out of its bin
    weight, sample, i = _heaviest_event(background)
    b_cut = b.copy()
    if sample is not None:
        b_cut[i] = max(b_cut[i] - weight, 0.0)
    cut = _judge(signal, b_cut, b_w2)[2]
    row["heaviest event"] = f"{sample}, weight {weight:.3g}" if sample else "none"
    row["B without it"] = float(b_cut.sum())
    for use in ("counting", "shape", "sparse bins"):
        row[f"{use}, stress test"] = cut[use][0]
    return row


def _taker(indices, axis):
    """A function mapping a flow=True array of a probe histogram to the flat bins of the given
    indices of one axis (None: every bin)"""
    def take(arr):
        return (arr if indices is None else np.take(arr, indices, axis=axis)).ravel()
    return take


VERDICT_KEYS = ("counting", "shape", "counting, stress test", "shape, stress test")
SPARSE_VERDICT_KEYS = ("sparse bins", "sparse bins, stress test")


def passes(row):
    """Whether every verdict of a row of lj_cr_safety is safe, the sparse-bin ones only with
    STRICT_SPARSE_BINS"""
    keys = VERDICT_KEYS + (SPARSE_VERDICT_KEYS if STRICT_SPARSE_BINS else ())
    return all(row[key] == "safe" for key in keys)


def lj_cr_safety(inputs, split_axis="probe_pt", specs=None):
    """The group's criteria applied to each control sample before any data, one row per region:
    the whole probe histogram, each bin of split_axis with the other axes kept (the regions a data
    step reads), and the union of the split-axis regions that are safe only through the S < 1
    rule, which per region does not bound their sum (the union check of the working-point decks).

    Each row has the background B and its effective number of simulated events, the worst signal
    point and its S, the worst S/(S+B), Z and binned Z over the 96 points of the limit grid at
    their model cross sections, and three verdicts: counting (integrated Z), shape (binned Z over
    the bins with background) and sparse bins (the bins expecting under one background event,
    judged together as one region; it decides only with STRICT_SPARSE_BINS), each also with the
    heaviest simulated background event removed from its bin (the stress test).

    specs are the control samples (LJ_CR by default); one whose entry has a "split" key is split
    along that axis instead of split_axis."""
    specs = LJ_CR if specs is None else specs
    # pylint: disable-next=import-outside-toplevel,import-error
    import plot_tools as pt
    xs = pt.theory_xs_fb()
    # the points with a model cross section and L_xy >= 3 cm; not limit_grid, which ranks the
    # lifetimes among the samples it is given, and the campaign holds only these points
    points = sorted(p for p in inputs["signal"] if p in xs and pt.parse_point(p)["lxy"] >= 3.0)
    if len(points) != 96:
        raise ValueError(f"{len(points)} signal points with a model cross section and "
                         "L_xy >= 3 cm, not the 96 of the limit grid")
    rows = []
    for cr, spec in specs.items():
        ctx = {"background": {s: per[cr] for s, per in inputs["background"].items()},
               "signal": {p: inputs["signal"][p][cr] for p in points}, "xs": xs}
        axes = next(iter(ctx["background"].values())).axes
        split = spec.get("split", split_axis)
        k = [a.name for a in axes].index(split)
        slices = _slices(axes[split])
        mine = [_region_row(cr, "whole histogram", _taker(None, k), ctx)]
        mine += [_region_row(cr, f"{split} {label}", _taker([index], k), ctx)
                 for label, index in slices]
        by_events = [index for (_, index), row in zip(slices, mine[1:])
                     if passes(row) and "events" in (row["counting branch"], row["shape branch"])]
        if len(by_events) > 1:
            mine.append(_region_row(cr, "union of the S < 1 regions", _taker(by_events, k), ctx))
        rows += mine
    return rows


def lj_cr_readable(rows, cr):
    """The split-axis regions of a control sample that may be read in data: those whose verdicts
    are all safe (passes), without the ones safe only through S < 1 when their union is not"""
    mine = [r for r in rows if r["control sample"] == cr]
    union = next((r for r in mine if r["region"] == "union of the S < 1 regions"), None)
    out = []
    for r in mine:
        if r["region"] in ("whole histogram", "union of the S < 1 regions") or not passes(r):
            continue
        if (union is not None and not passes(union)
                and "events" in (r["counting branch"], r["shape branch"])):
            continue
        out.append(r["region"])
    return out


def require_safe(rows, cr, regions):
    """Stop unless every region a data step reads is safe (lj_cr_readable): the data step of a
    control sample calls this before it opens anything derived from data"""
    allowed = set(lj_cr_readable(rows, cr))
    refused = [r for r in regions if r not in allowed]
    if refused or not regions:
        raise RuntimeError(f"{cr}: not safe to read in data: {refused or 'nothing requested'}; "
                           f"safe regions: {sorted(allowed)}")


# where 07_lj_reco_control_samples.ipynb writes the safety table and its figures; the data step
# reads the table back (lj_cr_verdicts) and refuses every region it does not mark safe
LJ_CR_RESULTS_DIR = "/store/user/scampbel/sidm_coffea_outputs/lj_reco_cr_v2_results"


def write_verdicts(rows, directory=LJ_CR_RESULTS_DIR):
    """Write the safety table of lj_cr_safety to directory as safety.json, with the switch it was
    judged with and the readable regions per control sample"""
    samples = list(dict.fromkeys(r["control sample"] for r in rows))
    table = {"strict_sparse_bins": STRICT_SPARSE_BINS, "rows": rows,
             "readable": {cr: lj_cr_readable(rows, cr) for cr in samples}}
    fs, root = fsspec.core.url_to_fs(eos_url(directory))
    fs.makedirs(root, exist_ok=True)
    with fs.open(f"{root.rstrip('/')}/safety.json", "w") as f:
        json.dump(table, f, indent=1, default=float)
    fs.invalidate_cache()


def lj_cr_verdicts(directory=LJ_CR_RESULTS_DIR):
    """The safety table written by write_verdicts, checked to be judged with the current
    STRICT_SPARSE_BINS, so that a change of the rule forces the check to be redone"""
    with fsspec.open(f"{eos_url(directory)}/safety.json", "rt") as f:
        table = json.load(f)
    if table["strict_sparse_bins"] != STRICT_SPARSE_BINS:
        raise RuntimeError("the safety table was judged with STRICT_SPARSE_BINS = "
                           f"{table['strict_sparse_bins']}; rerun the safety check")
    return table["rows"]


def probe_counts(inputs, specs, groups=None):
    """[(control sample, group, probes in the peak, their effective number of simulated events,
    the sidebands scaled to the peak's width)] of the simulated background, per group of
    LJ_CR_GROUPS (or groups) and in total (group "total")"""
    groups = LJ_CR_GROUPS if groups is None else groups
    rows = []
    for cr, spec in specs.items():
        (lo, hi), sidebands = spec["peak"], spec["sidebands"]
        k = (hi - lo) / sum(b - a for a, b in sidebands)
        totals = [0.0, 0.0, 0.0]
        for group, samples in groups.items():
            hists = [inputs["background"][s][cr] for s in samples if s in inputs["background"]]
            if not hists:
                continue
            h = sum(hists)
            peak = mass_window(h, spec["mass"], lo, hi).sum(flow=True)
            side = k * sum(mass_window(h, spec["mass"], a, b).sum(flow=True).value
                           for a, b in sidebands)
            neff = peak.value ** 2 / peak.variance if peak.variance > 0 else 0.0
            rows.append((cr, group, peak.value, neff, side))
            totals = [totals[0] + peak.value, totals[1] + peak.variance, totals[2] + side]
        rows.append((cr, "total", totals[0], totals[0] ** 2 / totals[1] if totals[1] else 0.0,
                     totals[2]))
    return rows


def mass_window(h, axis, lo, hi):
    """h summed over the bins of axis between the bin edges lo and hi. The edges are found by
    value: on a Regular axis hist.loc can round an edge into the bin below it (loc(2.9) on
    Regular(20, 2.6, 3.6) is the bin from 2.85 to 2.9), which would move the window by a bin."""
    edges = h.axes[axis].edges
    first, last = (int(np.argmin(np.abs(edges - x))) for x in (lo, hi))
    if not (np.isclose(edges[first], lo) and np.isclose(edges[last], hi)):
        raise ValueError(f"{lo} and {hi} are not bin edges of {axis}: {list(edges)}")
    return h[{axis: slice(first, last, sum)}]


def probe_efficiency(h, spec, axis, passing=("passing", (1,))):
    """The passing fraction of the probes of one control sample (h: its probe histogram, summed
    over samples; spec: its LJ_CR entry) against one axis, with the background under the mass
    peak subtracted using the sidebands, scaled by the ratio of the widths (a linear background).
    passing names the axis that tells passing probes and its bins that pass (for the DSA count of
    the J/psi probes, ("n_dsa", (2,))). Returns {"edges", "eff", "err", "probes", "passing"} over
    the bins of axis, its flow bins included at either end; err follows from the sums of squared
    weights, which are the counts in data."""
    (p_lo, p_hi), sidebands = spec["peak"], spec["sidebands"]
    k = (p_hi - p_lo) / sum(hi - lo for lo, hi in sidebands)
    name, bins = passing
    peak = mass_window(h, spec["mass"], p_lo, p_hi).project(axis, name)
    side = sum(mass_window(h, spec["mass"], lo, hi).project(axis, name)
               for lo, hi in sidebands)
    values = peak.values(flow=True) - k * side.values(flow=True)
    variances = peak.variances(flow=True) + k * k * side.variances(flow=True)
    is_pass = np.isin(np.arange(values.shape[1]), bins)
    passing, probes = values[:, is_pass].sum(axis=1), values.sum(axis=1)
    var_pass, var_fail = variances[:, is_pass].sum(axis=1), variances[:, ~is_pass].sum(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        eff = np.where(probes > 0, passing / probes, np.nan)
        # passing and failing probes are independent: d(eff) = ((1-eff) dP, -eff dF) / N
        err = np.sqrt((1 - eff) ** 2 * var_pass + eff ** 2 * var_fail) / probes
    return {"axis": peak.axes[0], "edges": peak.axes[0].edges, "eff": eff, "err": err,
            "probes": probes, "passing": passing}


def truth_efficiency(h, spec, axis, passing=("passing", (1,))):
    """The passing fraction of the probes the generator matches (the spec's "truth" axis at 1) in
    the mass peak, against one axis: the efficiency the sideband subtraction of probe_efficiency
    estimates, which needs no subtraction here. Same layout as probe_efficiency."""
    p_lo, p_hi = spec["peak"]
    name, bins = passing
    view = mass_window(h[{spec["truth"]: 1}], spec["mass"], p_lo, p_hi).project(axis, name)
    values, variances = view.values(flow=True), view.variances(flow=True)
    is_pass = np.isin(np.arange(values.shape[1]), bins)
    pass_, probes = values[:, is_pass].sum(axis=1), values.sum(axis=1)
    var_pass, var_fail = variances[:, is_pass].sum(axis=1), variances[:, ~is_pass].sum(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        eff = np.where(probes > 0, pass_ / probes, np.nan)
        err = np.sqrt((1 - eff) ** 2 * var_pass + eff ** 2 * var_fail) / probes
    return {"axis": view.axes[0], "edges": view.axes[0].edges, "eff": eff, "err": err,
            "probes": probes, "passing": pass_}


def closure(h, spec, axis):
    """The closure test of the sideband subtraction in simulation: {"sidebands": probe_efficiency
    of all the probes of h, "truth": truth_efficiency of those the generator matches}; h holds the
    spec's truth axis (an LJ_CR_GEN histogram)"""
    return {"sidebands": probe_efficiency(h[{spec["truth"]: sum}], spec, axis),
            "truth": truth_efficiency(h, spec, axis)}


def efficiency_ratio(data, simulation):
    """The data/simulation ratio of two probe_efficiency results, with its uncertainty (positive
    also where the sideband subtraction leaves a passing fraction below zero)"""
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = data["eff"] / simulation["eff"]
        err = np.abs(ratio) * np.sqrt((data["err"] / data["eff"]) ** 2
                                      + (simulation["err"] / simulation["eff"]) ** 2)
    return ratio, err


# the background groups of the control samples: those of corrections_study without DYJetsToMuMu,
# whose muon pairs DYJetsToLL holds
LJ_CR_GROUPS = {name: samples for name, samples in study.BACKGROUNDS.items()
                if not set(samples) & set(EXCLUDED_BACKGROUNDS)}


def in_range(axis, values):
    """values over the flow=True bins of a histogram axis, cut to its in-range bins"""
    start = 1 if axis.traits.underflow else 0
    return values[start:start + len(axis)]


def plot_probe_distribution(inputs, cr, axis, points=(), ax=None):
    """The probes of one control sample in simulation against one axis of its probe histogram,
    on a log scale: the background stacked by group (LJ_CR_GROUPS) and the given signal points at
    their model cross sections, in-range bins only"""
    # pylint: disable-next=import-outside-toplevel,import-error
    import plot_tools as pt
    xs = pt.theory_xs_fb()
    if ax is None:
        _, ax = plt.subplots(figsize=(8, 6))
    bottom, edges = None, None
    colours = (study.BLUE, study.ORANGE, study.AQUA, study.GRAY)
    for (group, samples), colour in zip(LJ_CR_GROUPS.items(), colours):
        hists = [inputs["background"][s][cr] for s in samples if s in inputs["background"]]
        if not hists:
            continue
        proj = sum(hists).project(axis)
        edges, values = proj.axes[0].edges, proj.values()
        base = np.zeros_like(values) if bottom is None else bottom
        ax.stairs(base + values, edges, baseline=base, fill=True, color=colour, label=group)
        bottom = base + values
    for point, style in zip(points, ("-", "--", ":", "-.")):
        proj = inputs["signal"][point][cr].project(axis)
        ax.stairs(proj.values() * xs[point], proj.axes[0].edges, color=study.BLACK,
                  linestyle=style, linewidth=2, label=f"{point} (model)")
    ax.set_yscale("log")
    ax.set_ylim(bottom=1e-2)
    if edges is not None:
        ax.set_xlim(edges[0], edges[-1])
    ax.set_xlabel(inputs["background"][next(iter(inputs["background"]))][cr].axes[axis].label)
    ax.set_ylabel("probes")
    ax.legend(fontsize=11)
    return ax


# the colour, marker, fill and marker size of up to four curves drawn in the same bins: each style
# has its own size, so the points of two curves that coincide both stay visible
CURVE_STYLES = ((study.BLACK, "o", "full", 7), (study.BLUE, "s", "none", 9),
                (study.ORANGE, "^", "full", 5), (study.AQUA, "D", "none", 11))


def errorbar(ax, points, errors, style, label=None):
    """Points (x, y) with error bars (xerr, yerr) in one of CURVE_STYLES (colour, marker, fill,
    marker size)"""
    colour, marker, fill, size = style
    ax.errorbar(*points, xerr=errors[0], yerr=errors[1], fmt=marker, fillstyle=fill,
                markersize=size, markeredgewidth=1.5, color=colour, label=label)


def plot_probe_efficiency(results, ax=None, categorical=False):
    """Passing fractions against one axis ({label: probe_efficiency result}, up to four), in-range
    bins: each point at the centre of its bin, with the bin's width as its horizontal bar. The
    curves share the bins and differ in colour and marker (CURVE_STYLES). With categorical, every
    bin is drawn one unit wide and labelled by its edges, for axes that start at zero and span
    decades (a radius, a displacement)."""
    if ax is None:
        _, ax = plt.subplots(figsize=(8, 6))
    for (label, r), style in zip(results.items(), CURVE_STYLES):
        edges = np.arange(len(r["edges"]), dtype=float) if categorical else r["edges"]
        errorbar(ax, (0.5 * (edges[1:] + edges[:-1]), in_range(r["axis"], r["eff"])),
                 (0.5 * np.diff(edges), in_range(r["axis"], r["err"])), style, label)
    if categorical:
        edges = next(iter(results.values()))["edges"]
        ax.set_xticks(np.arange(len(edges)), [f"{e:g}" for e in edges], rotation=45, fontsize=13)
    ax.set_ylim(0, 1.1)
    ax.set_xlabel(next(iter(results.values()))["axis"].label)
    ax.set_ylabel("passing fraction")
    ax.legend(fontsize=14)
    return ax


# The merged data outputs of the control samples (campaign lj_reco_cr_data_v1, not yet run): the
# alone versions only, filled for the regions the safety table marks safe
LJ_CR_DATA_DIR = "/store/user/scampbel/sidm_coffea_outputs/lj_reco_cr_data_v1"


def readable_bins(rows, cr, axis):
    """Indices, in the flow=True layout of axis, of the bins of the split axis (probe pT) that the
    safety table marks readable for one control sample"""
    allowed = set(lj_cr_readable(rows, cr))
    return [index for label, index in _slices(axis)
            if f"{axis.name} {label}" in allowed]


def lj_cr_data(rows, directory=LJ_CR_DATA_DIR, split_axis="probe_pt", specs=None, samples=None):
    """{control sample: probe histogram summed over the data samples} of the alone versions of
    specs (LJ_CR by default), with every bin of the split axis (split_axis, or the spec's
    "split") that the safety table (rows, from lj_cr_verdicts) does not mark readable, and every
    bin outside the spec's "keep" (keep_only), set to zero before anything else is done with it;
    stops through require_safe unless at least one region is readable, and at any simulated
    sample. samples, a function of the sample name, keeps some of the data samples (one run
    period, say), and the files of the others are not read."""
    specs = LJ_CR if specs is None else specs
    out = {}
    for url in list_coffea(directory):
        if samples is not None and not samples(os.path.basename(url).rsplit(".", 1)[0]):
            continue
        for sample, sample_out in dt.read_coffea(url).items():
            if samples is not None and not samples(sample):
                continue
            if dt.is_simulation(sample, sample_out):
                raise ValueError(f"{url}: {sample} is simulation, not data")
            for cr, spec in specs.items():
                h = keep_only(sample_out["hists"][spec["hist"]][{"channel": spec["channel"]}],
                              spec.get("keep"))
                out[cr] = h if cr not in out else out[cr] + h
    for cr, h in out.items():
        split = specs[cr].get("split", split_axis)
        axis = h.axes[split]
        keep = readable_bins(rows, cr, axis)
        require_safe(rows, cr, [f"{split} {label}" for label, index in _slices(axis)
                                if index in keep])
        zero_unreadable(h, rows, cr, split)
    return out


def zero_unreadable(h, rows, cr, split):
    """Set to zero, in place, every bin of the split axis of h that the safety table (rows) does
    not mark readable for control sample cr, and return h: what lj_cr_data does to the data, so
    that the simulation compared with them can cover the same regions"""
    keep = readable_bins(rows, cr, h.axes[split])
    k = [a.name for a in h.axes].index(split)
    view = h.view(flow=True)
    index = [slice(None)] * view.ndim
    index[k] = [i for i in range(view.shape[k]) if i not in keep]
    for field in ("value", "variance"):     # the weighted view takes no scalar as a whole
        view[field][tuple(index)] = 0.0
    return h


# where 08_lj_reco_data.ipynb writes its figures and the passing fractions in data and simulation
LJ_CR_DATA_RESULTS_DIR = "/store/user/scampbel/sidm_coffea_outputs/lj_reco_cr_data_v1_results"
# the data of version 3 (campaign lj_reco_cr_data_v2: the histograms of LJ_CR_V3, read through the
# safety table of LJ_CR_V3_RESULTS_DIR), and where section 6 of 08_lj_reco_data.ipynb writes
LJ_CR_DATA_V2_DIR = "/store/user/scampbel/sidm_coffea_outputs/lj_reco_cr_data_v2"
LJ_CR_DATA_V2_RESULTS_DIR = "/store/user/scampbel/sidm_coffea_outputs/lj_reco_cr_data_v2_results"
# the data of the DSA muons of prompt muons (campaign dsa_prompt_data_v1: the histograms of DSA_CR
# from the unskimmed DoubleMuon ntuples of 2018C, read through the safety table of DSA_RESULTS_DIR),
# and where 10_dsa_prompt_data.ipynb writes
DSA_DATA_DIR = "/store/user/scampbel/sidm_coffea_outputs/dsa_prompt_data_v1"
DSA_DATA_RESULTS_DIR = "/store/user/scampbel/sidm_coffea_outputs/dsa_prompt_data_v1_results"
# campaign dsa_prompt_data_v2: the Z -> mumu DSA tag and probe in every run period of 2018, from
# the skimmed DoubleMuon ntuples, which keep the events of the analysis triggers; one sample per
# block of a period, DoubleMuon_2018<period>_<block> (10_dsa_prompt_data.ipynb, section 7)
DSA_PERIOD_DATA_DIR = "/store/user/scampbel/sidm_coffea_outputs/dsa_prompt_data_v2"
RUN_PERIODS_2018 = ("A", "B", "C", "D")


def in_period(period):
    """A filter of the data sample names (lj_cr_data's samples) that keeps one run period of 2018"""
    return lambda sample: sample.startswith(f"DoubleMuon_2018{period}")


def period_spread(values, errors):
    """(chi2, degrees of freedom, largest |pull|) of quantities measured in several run periods,
    arrays of shape (periods, bins), around their weighted mean in each bin: how well one value
    per bin describes every period"""
    weights = 1 / errors ** 2
    mean = (values * weights).sum(axis=0) / weights.sum(axis=0)
    pulls = (values - mean) / errors
    return float((pulls ** 2).sum()), values.size - values.shape[1], float(np.abs(pulls).max())


def plot_mass_data_mc(data, inputs, cr, sel=None, ax=None, specs=None, scale=1.0):
    """The probe mass of one control sample in data (points) and in the simulation (stacked by
    group, at its luminosity times scale), for the probes that sel (a dict of histogram slices)
    keeps; specs are the control samples (LJ_CR by default). A scale other than one compares the
    shapes when the data cover only part of the luminosity."""
    spec = (LJ_CR if specs is None else specs)[cr]
    if ax is None:
        _, ax = plt.subplots(figsize=(8, 6))
    bottom = None
    for (group, samples), colour in zip(LJ_CR_GROUPS.items(),
                                        (study.BLUE, study.ORANGE, study.AQUA, study.GRAY)):
        hists = [inputs["background"][s][cr] for s in samples if s in inputs["background"]]
        if not hists:
            continue
        mass = sum(hists)
        mass = (mass[sel] if sel else mass).project(spec["mass"])
        base = np.zeros(len(mass.values())) if bottom is None else bottom
        ax.stairs(base + scale * mass.values(), mass.axes[0].edges, baseline=base, fill=True,
                  color=colour, label=group)
        bottom = base + scale * mass.values()
    mass = (data[cr][sel] if sel else data[cr]).project(spec["mass"])
    ax.errorbar(mass.axes[0].centers, mass.values(), yerr=np.sqrt(mass.variances()), fmt="o",
                color=study.BLACK, label="data")
    ax.set_xlabel(mass.axes[0].label)
    ax.set_ylabel("probes")
    ax.legend(fontsize=11)
    return ax


def plot_efficiency_comparison(results, reference, top, bottom, categorical=False, numerator="data"):
    """Passing fractions ({label: probe_efficiency result}, the data under "data") in the top
    panel, and in the bottom panel the ratio of the data (or of the curve named numerator) to the
    curve named reference, or to each curve of a list of references, drawn in that curve's colour
    and marker; categorical as for plot_probe_efficiency"""
    plot_probe_efficiency(results, ax=top, categorical=categorical)
    references = [reference] if isinstance(reference, str) else list(reference)
    styles = dict(zip(results, CURVE_STYLES))
    edges, axis = results[numerator]["edges"], results[numerator]["axis"]
    x = np.arange(len(edges), dtype=float) if categorical else edges
    for ref in references:
        ratio, err = efficiency_ratio(results[numerator], results[ref])
        errorbar(bottom, (0.5 * (x[1:] + x[:-1]), in_range(axis, ratio)),
                 (0.5 * np.diff(x), in_range(axis, err)),
                 CURVE_STYLES[0] if len(references) == 1 else styles[ref])
    if categorical:
        bottom.set_xticks(x, [f"{e:g}" for e in edges], rotation=45, fontsize=13)
    bottom.axhline(1.0, color=study.GRAY, linestyle=":")
    bottom.set_ylim(0.6, 1.4)
    bottom.set_ylabel(f"{numerator} / {reference}" if len(references) == 1 else f"{numerator} / simulation",
                      fontsize=12)
    bottom.set_xlabel(top.get_xlabel())
    top.set_xlabel("")
    top.tick_params(labelbottom=False)


def efficiency_table(results, reference):
    """[(low edge, high edge, data, its uncertainty, reference, its uncertainty, ratio, its
    uncertainty)] over the in-range bins, results as for plot_efficiency_comparison"""
    data, ref = results["data"], results[reference]
    ratio, err = efficiency_ratio(data, ref)
    columns = [in_range(data["axis"], x) for x in (data["eff"], data["err"], ref["eff"],
                                                   ref["err"], ratio, err)]
    return [(lo, hi, *values) for lo, hi, *values in zip(data["edges"][:-1], data["edges"][1:],
                                                         *columns)]


def integrated_efficiency(h, spec, passing=("passing", (1,))):
    """(passing fraction, its uncertainty, probes) of all the probes of h, its other axes summed,
    after the sideband subtraction of probe_efficiency; passing as for probe_efficiency"""
    (p_lo, p_hi), sidebands = spec["peak"], spec["sidebands"]
    k = (p_hi - p_lo) / sum(hi - lo for lo, hi in sidebands)
    peak = mass_window(h, spec["mass"], p_lo, p_hi).project(passing[0])
    side = sum(mass_window(h, spec["mass"], lo, hi).project(passing[0]) for lo, hi in sidebands)
    values = peak.values() - k * side.values()
    variances = peak.variances() + k * k * side.variances()
    is_pass = np.isin(np.arange(len(values)), passing[1])
    probes = values.sum()
    eff = values[is_pass].sum() / probes
    return eff, math.sqrt((1 - eff) ** 2 * variances[is_pass].sum()
                          + eff ** 2 * variances[~is_pass].sum()) / probes, probes


# --- step 3: the scale factor per DSA muon (lj_reco_efficiency.md) ---------------------------

# the trigger axes of the DSA probe histograms (hists.trigger_axes)
DSA_TRIGGERS = ("trig_analysis", "trig_isomu24", "trig_tkmu")
# the correctionlib file of the scale factor per DSA muon, in the repository, which
# sidm/configs/corrections.yaml registers as dsa_muon_id; 10_dsa_prompt_data.ipynb writes it
DSA_SF_FILE = os.path.join(os.path.dirname(BASE_DIR), "sidm", "data", "corrections",
                           "dsa_muon_sf_2018.json")
DSA_SF_NAME = "DSA_muon_reco_ID_SF"
# the trigger of the nominal measurement, Mu37_TkMu27: its second leg needs only a tracker muon
DSA_SF_TRIGGER = "trig_tkmu"
# the measurements whose difference from the nominal one (Mu37_TkMu27, every probe) is the
# systematic uncertainty of the scale factor: (label, trigger, more slices)
DSA_SF_ALTERNATIVES = (("analysis triggers", "trig_analysis", {}),
                       ("IsoMu24", "trig_isomu24", {}),
                       ("tight probes", "trig_tkmu", {"probe_tight": 1}))


def select_trigger(h, trigger, **extra):
    """The probes of a DSA probe histogram that fired one trigger (an axis of DSA_TRIGGERS), its
    other trigger axes summed, with more slices in extra"""
    present = [a.name for a in h.axes if a.name in DSA_TRIGGERS]
    return h[{trigger: 1, **{k: sum for k in present if k != trigger}, **extra}]


def subtracted_counts(h, spec, axis, passing=("passing", (1,))):
    """(passing, failing, their variances) of the probes of h per bin of axis, flow bins
    included, after the sideband subtraction of probe_efficiency; with axis None, of all the
    probes, as arrays of one element"""
    (p_lo, p_hi), sidebands = spec["peak"], spec["sidebands"]
    k = (p_hi - p_lo) / sum(hi - lo for lo, hi in sidebands)
    name, bins = passing
    axes = (name,) if axis is None else (axis, name)
    peak = mass_window(h, spec["mass"], p_lo, p_hi).project(*axes)
    side = sum(mass_window(h, spec["mass"], lo, hi).project(*axes) for lo, hi in sidebands)
    values = np.atleast_2d(peak.values(flow=True) - k * side.values(flow=True))
    variances = np.atleast_2d(peak.variances(flow=True) + k * k * side.variances(flow=True))
    is_pass = np.isin(np.arange(values.shape[1]), bins)
    return (values[:, is_pass].sum(axis=1), values[:, ~is_pass].sum(axis=1),
            variances[:, is_pass].sum(axis=1), variances[:, ~is_pass].sum(axis=1))


def in_range_with_overflow(axis, values):
    """values over the flow=True bins of a histogram axis, cut to its in-range bins, with the
    overflow added to the last one"""
    start = 1 if axis.traits.underflow else 0
    out = np.array(values[start:start + len(axis)], dtype=float)
    if axis.traits.overflow:
        out[-1] += values[start + len(axis)]
    return out


def merge_groups(probes, min_probes):
    """Groups of adjacent bins (lists of indices into probes) holding at least min_probes probes
    each: a bin with fewer joins the bins above it, and a short group left at the top joins the
    group below, so a sparse bin takes the value of its nearest well-measured neighbours"""
    groups, current = [], []
    for i in range(len(probes)):
        current.append(i)
        if sum(probes[j] for j in current) >= min_probes:
            groups.append(current)
            current = []
    if current:
        if groups:
            groups[-1] += current
        else:
            groups.append(current)
    return groups


def _dsa_counts(h, spec, trigger, extra, i):
    """(passing, failing, their variances) per in-range probe-pT bin, the overflow in the last, of
    |eta| bin i of a Z -> mumu DSA probe histogram, for one trigger and more slices"""
    view = select_trigger(h, trigger, **{"probe_tight": sum, **extra})[{"probe_abseta": i}]
    return [in_range_with_overflow(h.axes["probe_pt"], a)
            for a in subtracted_counts(view, spec, "probe_pt")]


def _group_fraction(tallies, group):
    """(passing fraction, its uncertainty) of the probes of a group of bins of _dsa_counts"""
    p, f, vp, vf = (a[group].sum() for a in tallies)
    eff = p / (p + f)
    return eff, math.sqrt((1 - eff) ** 2 * vp + eff ** 2 * vf) / (p + f)


def _fill_dsa_group(out, i, group, tallies):
    """Fill one group of probe-pT bins of |eta| bin i into the table of dsa_scale_factors; tallies
    is {label: (data, simulation) _dsa_counts}, the nominal measurement under None"""
    (e_d, u_d), (e_s, u_s) = (_group_fraction(c, group) for c in tallies[None])
    sf = e_d / e_s
    out["sf"][i, group] = sf
    out["stat"][i, group] = sf * math.hypot(u_d / e_d, u_s / e_s)
    out["probes"][i, group] = tallies[None][0][0][group].sum() + tallies[None][0][1][group].sum()
    for label, (c_d, c_s) in tallies.items():
        if label is not None:
            out["alternatives"][label][i, group] = (_group_fraction(c_d, group)[0]
                                                    / _group_fraction(c_s, group)[0])
    out["syst"][i, group] = max((abs(alt[i, group[0]] - sf)
                                 for alt in out["alternatives"].values()), default=0.0)


def dsa_sf_groups(data, spec, *, min_probes=2000, trigger=DSA_SF_TRIGGER):
    """The groups of probe-pT bins, per |eta| bin, that dsa_scale_factors merges for the data
    histogram data (merge_groups of its probes after the subtraction): given to dsa_scale_factors
    for other data, they make tables that compare bin by bin"""
    return [merge_groups(sum(_dsa_counts(data, spec, trigger, {}, i)[:2]), min_probes)
            for i in range(len(data.axes["probe_abseta"]))]


def dsa_scale_factors(data, simulation, spec, *, alternatives=DSA_SF_ALTERNATIVES,
                      min_probes=2000, trigger=DSA_SF_TRIGGER, groups=None):
    """The scale factor per DSA muon from the Z -> mumu tag and probe (data and simulation: its
    probe histograms, spec: DSA_CR["Z -> mumu, DSA"]): data over simulation of the fraction of
    prompt muons with a selected DSA muon, with the trigger DSA_SF_TRIGGER (or trigger, for the
    run periods that only the skim holds), in the bins of probe pT and |eta| of the histogram. In each |eta| bin, pT bins with fewer than min_probes probes in
    data after the subtraction are merged with their neighbours (merge_groups), and the probes
    above the last pT edge join the last bin; groups (dsa_sf_groups of other data) sets the
    merged bins instead. Each bin's uncertainty is its statistical one and,
    as a systematic, the largest change of the scale factor with any of alternatives ((label,
    trigger, more slices)), measured on the same groups of bins.

    Returns {"pt_edges", "abseta_edges", "sf", "stat", "syst", "up", "down", "probes",
    "alternatives": {label: sf}}, each array of shape (|eta| bins, pT bins)."""
    pt_axis, eta_axis = data.axes["probe_pt"], data.axes["probe_abseta"]
    shape = (len(eta_axis), len(pt_axis))
    out = {"pt_edges": np.asarray(pt_axis.edges), "abseta_edges": np.asarray(eta_axis.edges),
           "sf": np.zeros(shape), "stat": np.zeros(shape), "syst": np.zeros(shape),
           "probes": np.zeros(shape), "alternatives": {label: np.zeros(shape)
                                                       for label, _, _ in alternatives}}
    for i in range(len(eta_axis)):
        tallies = {label: [_dsa_counts(h, spec, trig, extra, i) for h in (data, simulation)]
                  for label, trig, extra in ((None, trigger, {}), *alternatives)}
        probes = tallies[None][0][0] + tallies[None][0][1]
        for group in merge_groups(probes, min_probes) if groups is None else groups[i]:
            _fill_dsa_group(out, i, group, tallies)
    total = np.hypot(out["stat"], out["syst"])
    out["up"], out["down"] = out["sf"] + total, out["sf"] - total
    return out


def write_dsa_correction(table, path=DSA_SF_FILE):
    """Write the scale factor per DSA muon (dsa_scale_factors) as a correctionlib file with the
    inputs abseta, pt (of the DSA muon) and ValType (sf, sfup or sfdown), binned as the table.
    Its flow is clamp: a DSA muon above the last pT edge takes the last bin, the nearest
    measured one."""
    # pylint: disable-next=import-outside-toplevel
    from sidm.tools.corrections import import_correctionlib
    import_correctionlib()
    # pylint: disable-next=import-outside-toplevel,import-error
    import correctionlib.schemav2 as cs

    def binning(values):
        return cs.MultiBinning(nodetype="multibinning", inputs=["abseta", "pt"],
                               edges=[[float(e) for e in table["abseta_edges"]],
                                      [float(e) for e in table["pt_edges"]]],
                               content=[float(v) for v in np.asarray(values).ravel()],
                               flow="clamp")

    correction = cs.Correction(
        name=DSA_SF_NAME, version=1,
        description=("Data/simulation scale factor of the reconstruction and selection of a DSA "
                     "muon (pT > 10 GeV, |eta| < 2.4, displaced ID, eta-phi veto) for a muon: "
                     "Z -> mumu tag and probe on the unskimmed DoubleMuon data of 2018C with "
                     "HLT_Mu37_TkMu27 against Drell-Yan simulation (sidm/studies/systematics, "
                     "10_dsa_prompt_data.ipynb). Up and down: the statistical uncertainty and the "
                     "largest change with the trigger or the probe ID, in quadrature."),
        inputs=[cs.Variable(name="abseta", type="real", description="|eta| of the DSA muon"),
                cs.Variable(name="pt", type="real", description="pT of the DSA muon (GeV)"),
                cs.Variable(name="ValType", type="string", description="sf, sfup or sfdown")],
        output=cs.Variable(name="weight", type="real", description="scale factor"),
        data=cs.Category(nodetype="category", input="ValType", content=[
            cs.CategoryItem(key=key, value=binning(table[name]))
            for key, name in (("sf", "sf"), ("sfup", "up"), ("sfdown", "down"))]))
    cset = cs.CorrectionSet(schema_version=2, corrections=[correction],
                            description="Scale factors measured by the SIDM analysis, 2018")
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(cset.model_dump_json(indent=1, exclude_unset=True) + "\n",
                          encoding="utf8")
    return path


# --- step 3: the lepton-jet reconstruction and selection with the corrections applied --------

# campaign lj_reco_cr_v4: the probes of the control samples in simulation with the scale factors
# of the lepton-jet constituents on each passing probe (an sf axis); 12_lj_corrected_closure.ipynb
# compares them with the data of lj_reco_cr_data_v1, lj_reco_cr_data_v2 and dsa_prompt_data_v1
# and writes to LJ_CLOSURE_RESULTS_DIR
LJ_CR_V4_DIR = "/store/user/scampbel/sidm_coffea_outputs/lj_reco_cr_v4"
LJ_CLOSURE_RESULTS_DIR = "/store/user/scampbel/sidm_coffea_outputs/lj_reco_cr_v4_results"


def with_sf(specs):
    """The specs of the probe histograms with scale factors (the _sf versions in
    sidm/definitions/hists.py) of the same control samples, for campaign lj_reco_cr_v4"""
    return {cr: {**spec, "hist": f"{spec['hist']}_sf"} for cr, spec in specs.items()}


def corrected_efficiency(h, spec, axis, category, passing=("passing", (1,))):
    """probe_efficiency of a probe histogram with scale factors (an sf axis) with the corrections
    of one category applied: the passing probes weighted by their scale factors over all the
    probes unweighted (category "none"), since a scale factor changes the probability to pass,
    not the number of probes. The statistical uncertainty is that of the unweighted passing
    fraction, scaled by the mean scale factor of the passing probes. axis None integrates over
    every bin."""
    p_c = subtracted_counts(h[{"sf": category}], spec, axis, passing)[0]
    p_0, f_0, vp_0, vf_0 = subtracted_counts(h[{"sf": "none"}], spec, axis, passing)
    total = p_0 + f_0
    with np.errstate(divide="ignore", invalid="ignore"):
        eff_0 = p_0 / total
        err_0 = np.sqrt((1 - eff_0) ** 2 * vp_0 + eff_0 ** 2 * vf_0) / total
        scale = p_c / p_0
    out = {"eff": eff_0 * scale, "err": np.abs(err_0 * scale), "probes": total, "passing": p_c}
    if axis is not None:
        out["axis"], out["edges"] = h.axes[axis], h.axes[axis].edges
    return out


def corrected_ratios(data, simulation, spec, sel=None, passing=("passing", (1,))):
    """{category of the sf axis: (data/simulation, its statistical uncertainty)} of the passing
    fraction of all the probes that sel (a dict of slices) keeps, after the sideband subtraction:
    "none" is the simulation without scale factors, "nominal" with them (the corrections
    applied, corrected_efficiency), and <correction>Up/Down with one of them shifted"""
    sel = sel or {}
    d, du, _ = integrated_efficiency(data[sel], spec, passing)
    out = {}
    for category in simulation.axes["sf"]:
        r = corrected_efficiency(simulation[sel], spec, None, category, passing)
        s, su = float(r["eff"][0]), float(r["err"][0])
        out[category] = (d / s, d / s * math.hypot(du / d, su / s))
    return out


def closure_size(ratio, err):
    """The size of the additional lepton-jet systematic from a data/simulation ratio with the
    corrections applied: the non-closure |1 - ratio|, or its statistical uncertainty where that
    is larger, since the test cannot exclude a non-closure of that size"""
    return max(abs(1 - ratio), err)


# --- the FSR closure: the pixel-seed veto and a second Drell-Yan generator ---------------------

# campaign fsr_pixel_seed_v1, Drell-Yan only: DYJetsToLL_M50 (MadGraph+Pythia, as in every other
# campaign) and DYJetsToMuMu_M50 (MiNNLO+PHOTOS, independent events), with the FSR closure
# histogram with the scale factors and the seed histogram (hists.zmmg_probe_seed_hist): each
# probe's pixel seed, whether it passes the other cuts of the lepton-jet photons, whether a
# selected electron lies within dR < 0.025, and the photons and electrons of its matched
# egamma-type lepton jet; 12_lj_corrected_closure.ipynb, section 3.1
FSR_SEED_DIR = "/store/user/scampbel/sidm_coffea_outputs/fsr_pixel_seed_v1"
FSR_SEED_HIST = "lj_cr_zmmg_fsr_probes_alone_seed"
# the |eta| bins of the seed histogram that take the barrel and the endcap factor of the veto; the
# gap goes with the endcap, as photon_pixel_veto takes every photon outside the barrel as endcap
PIXEL_VETO_REGIONS = {"barrel": slice(0, 1, sum), "endcap": slice(1, None, sum)}


def pixel_veto_sf(year="2018"):
    """{"barrel", "endcap": factor} of the photon pixel-seed veto as photon_pixel_veto applies it
    (EGM, Loose, inclusive in R9), read through the corrections"""
    photons = ak.Array([[{"pt": 40.0, "eta": 0.5, "isScEtaEB": True},
                         {"pt": 40.0, "eta": 2.0, "isScEtaEB": False}]])
    corr = Corrections(year, ["photon_pixel_veto"])
    sf = ak.flatten(corr.object_sf("photon_pixel_veto", photons, "pixelSeed"))
    return {"barrel": float(sf[0]), "endcap": float(sf[1])}


def fsr_seed_inputs(directory=FSR_SEED_DIR):
    """{sample: {"seed": seed histogram, FSR control sample: closure histogram with the scale
    factors}} of campaign fsr_pixel_seed_v1, DYJetsToMuMu_M50 normalised without its
    generator-weight outlier (corrections_study.drop_genweight_outliers), so that it can be added
    to another sample. Stops at a data sample: the campaign is simulation only."""
    fsr = "Z -> mumu gamma, FSR"
    spec = with_sf({fsr: LJ_CR_V3[fsr]})[fsr]
    inputs = {}
    for url in list_coffea(directory):
        for sample, out in dt.read_coffea(url).items():
            if not dt.is_simulation(sample, out):
                raise ValueError(f"{url}: {sample} is data; fsr_pixel_seed_v1 is simulation only")
            if sample in study.GENWEIGHT_OUTLIERS:
                study.drop_genweight_outliers(sample, out, study.background_skim_factor(sample))
            inputs[sample] = {"seed": out["hists"][FSR_SEED_HIST][{"channel": spec["channel"]}],
                              fsr: out["hists"][spec["hist"]][{"channel": spec["channel"]}]}
    return inputs


def seed_outcomes(h, pixel_seed, above=30):
    """(with the photon, of electrons only, none): the fractions of the FSR probes above `above`
    GeV matched to a generated FSR photon, with (pixel_seed 1) or without (0) a pixel seed, whose
    matched egamma-type lepton jet holds the photon, holds only electrons, or that have none; h is
    the seed histogram"""
    t = h[{"gen_fsr": 1, "probe_pt": slice(hist.loc(above), None, sum), "m_mmg": sum,
           "probe_r9": sum, "probe_abseta": sum, "probe_pixelSeed": pixel_seed,
           "probe_photon_id": sum, "probe_electron_near": sum}]
    v = t.values(flow=True)     # lepton-jet photons by electrons: -1 (no lepton jet), 0, 1, 2, >= 3
    with_photon, electrons_only = v[2:, 1:].sum() / v.sum(), v[1, 2:].sum() / v.sum()
    return with_photon, electrons_only, 1 - with_photon - electrons_only


def seed_passing(h, pixel_seed, above=30):
    """{"edges", "eff", "err"}: the fraction of the FSR probes matched to a generated FSR photon,
    with or without a pixel seed, that have a matched egamma-type lepton jet, in each bin of the
    probe pT from `above` GeV, with the binomial uncertainty of the effective entries; h is the
    seed histogram"""
    t = h[{"gen_fsr": 1, "m_mmg": sum, "probe_r9": sum, "probe_abseta": sum,
           "probe_pixelSeed": pixel_seed}]
    edges = t.axes["probe_pt"].edges
    keep = [i for i, lo in enumerate(edges[:-1]) if lo >= above]
    eff, err = [], []
    for i in keep:
        b = t[{"probe_pt": i}]
        v, w2 = b.values(flow=True), b.variances(flow=True)
        f = v[..., 1:, 1:].sum() / v.sum()
        eff.append(f)
        err.append(math.sqrt(max(f * (1 - f), 0.0) * w2.sum()) / v.sum())
    return {"edges": edges[keep[0]:keep[-1] + 2], "eff": np.array(eff), "err": np.array(err)}


def pixel_veto_factors(h, sf, spec=None, above=30):
    """{region: (e, per photon, reweighted)} for "barrel", "endcap" and "both" (e None there): the
    factor that the pixel-veto scale factor puts on the passing fraction of the FSR probes above
    `above` GeV of the seed histogram h, after the sideband subtraction of the closure (spec, the
    Z -> mumu gamma one by default). Per photon is how the closure applies it: each photon of the
    passing lepton jet carries the factor. The efficiency reweighting of the veto acts on the
    probes that pass the other photon cuts, x SF without a pixel seed and x (1 - SF e)/(1 - e) with
    one (e the simulated fraction without a seed), so that the fraction without a seed becomes
    SF e as in data, while a photon that fails the veto still passes when an electron makes its
    lepton jet. sf: {"barrel", "endcap": factor} (pixel_veto_sf)"""
    spec = LJ_CR["Z -> mumu gamma"] if spec is None else spec
    (p_lo, p_hi), sidebands = spec["peak"], spec["sidebands"]
    k = (p_hi - p_lo) / sum(hi - lo for lo, hi in sidebands)
    out, totals = {}, np.zeros(3)
    for region, abseta in PIXEL_VETO_REGIONS.items():
        t = h[{"gen_fsr": sum, "probe_pt": slice(hist.loc(above), None, sum), "probe_r9": sum,
               "probe_abseta": abseta}]
        v = (mass_window(t, spec["mass"], p_lo, p_hi).values(flow=True)
             - k * sum(mass_window(t, spec["mass"], lo, hi).values(flow=True) for lo, hi in sidebands))
        # v: pixel seed, passes the other photon cuts, electron near, lepton-jet photons, electrons
        passing = v[..., 1:, 1:]
        n_photons = np.arange(passing.shape[3])          # 0, 1, 2, and >= 3 counted as 3
        eps = v[0, 1].sum() / v[:, 1].sum()
        per_photon = (passing * sf[region] ** n_photons[:, None]).sum()
        reweighted = (passing[:, 0].sum() + sf[region] * passing[0, 1].sum()
                      + (1 - sf[region] * eps) / (1 - eps) * passing[1, 1].sum())
        out[region] = (eps, per_photon / passing.sum(), reweighted / passing.sum())
        totals += (passing.sum(), per_photon, reweighted)
    out["both"] = (None, totals[1] / totals[0], totals[2] / totals[0])
    return out


# The trigger efficiency (trigger_efficiency.md), campaign trigger_eff_v1, simulation only: the
# signal without the trigger (channels SR_2mu2e_noTrigger and SR_4mu_noTrigger), and Z -> mumu and
# J/psi -> mumu in the channels dsa_cr_*, whose histograms carry the analysis triggers and the
# reference triggers as axes. The efficiency is the fraction of the signal events, or of the probes,
# at trig_analysis = 1; for the probes, among those whose event fired the reference, Mu37_TkMu27.
# 13_trigger_efficiency.ipynb writes its figures and the safety table to TRIGGER_RESULTS_DIR.
TRIGGER_DIR = "/store/user/scampbel/sidm_coffea_outputs/trigger_eff_v1"
TRIGGER_RESULTS_DIR = "/store/user/scampbel/sidm_coffea_outputs/trigger_efficiency_results"
TRIGGER_SR = {"2Mu2E": "SR_2mu2e_noTrigger", "4Mu": "SR_4mu_noTrigger"}
TRIGGER_SIGNAL_HISTS = ("trigger_sr_muons", "trigger_sr_displacement")
TRIGGER_CR = {
    "Z -> mumu, trigger": {**DSA_CR["Z -> mumu, DSA"], "hist": "trigger_z_probes_alone",
                           "label": r"$Z \to \mu\mu$, analysis triggers"},
    "J/psi -> mumu, trigger": {**DSA_CR["J/psi -> mumu, DSA"], "hist": "trigger_jpsi_probes_alone",
                               "label": r"$J/\psi \to \mu\mu$, analysis triggers"},
}
TRIGGER_REFERENCE = "trig_tkmu"
TRIGGER_PASS = ("trig_analysis", (1,))
# the data of the trigger efficiency (campaign trigger_eff_data_v1: the histograms of TRIGGER_CR from
# the unskimmed DoubleMuon ntuples of 2018C, read through the safety table of TRIGGER_RESULTS_DIR),
# and where 14_trigger_corrections.ipynb writes the scale factors, their checks and its figures
TRIGGER_DATA_DIR = "/store/user/scampbel/sidm_coffea_outputs/trigger_eff_data_v1"
TRIGGER_CORRECTIONS_DIR = "/store/user/scampbel/sidm_coffea_outputs/trigger_corrections_results"
# version 2 (campaign trigger_eff_v2, simulation only): the signal by trigger stage (the L1 seeds,
# the paths without the L2-L1 matching) and against the dR of its two leading muons in fine bins
TRIGGER_V2_DIR = "/store/user/scampbel/sidm_coffea_outputs/trigger_eff_v2"
TRIGGER_SIGNAL_HISTS_V2 = ("trigger_sr_dR_fine", "trigger_sr_gen_dR", "trigger_sr_levels")
# version 4 (campaign trigger_eff_v4, simulation only): version 2 with the L1 seeds of the analysis
# triggers in the 2018 menu (hists.TRIGGER_L1_DIMU; version 2 used an earlier list)
TRIGGER_V4_DIR = "/store/user/scampbel/sidm_coffea_outputs/trigger_eff_v4"
# The EGamma cross-check (trigger_efficiency.md, "The EGamma cross-check"; 15_trigger_egamma.ipynb):
# the probes of TRIGGER_CR in the channels trigger_cr_*_egamma, which also allow an egamma-type
# lepton jet and keep the signal region out, against the EGamma reference. The safety check and the
# data read only the probes of events that fired it ("keep": egamma_ref 1 to 3), since the EGamma
# dataset also holds events of other paths; TRIGGER_EGAMMA_CR_ALL keeps every event, for the
# simulation alone (campaign trigger_eff_v3), where the efficiency without a reference is known.
TRIGGER_EGAMMA_DIR = "/store/user/scampbel/sidm_coffea_outputs/trigger_eff_v3"
TRIGGER_EGAMMA_DATA_DIR = "/store/user/scampbel/sidm_coffea_outputs/trigger_eff_egamma_data_v1"
TRIGGER_EGAMMA_RESULTS_DIR = "/store/user/scampbel/sidm_coffea_outputs/trigger_egamma_results"
EGAMMA_REFERENCE = {"egamma_ref": (1, 2, 3)}
TRIGGER_EGAMMA_CR = {
    "Z -> mumu, EGamma": {**TRIGGER_CR["Z -> mumu, trigger"], "channel": "trigger_cr_Z_to_mumu_egamma",
                          "hist": "trigger_z_probes_egamma", "keep": EGAMMA_REFERENCE,
                          "label": r"$Z \to \mu\mu$, EGamma reference"},
    "J/psi -> mumu, EGamma": {**TRIGGER_CR["J/psi -> mumu, trigger"],
                              "channel": "trigger_cr_JPsi_to_mumu_egamma",
                              "hist": "trigger_jpsi_probes_egamma", "keep": EGAMMA_REFERENCE,
                              "label": r"$J/\psi \to \mu\mu$, EGamma reference"},
}
TRIGGER_EGAMMA_CR_ALL = {cr: {**spec, "keep": None} for cr, spec in TRIGGER_EGAMMA_CR.items()}

# EXO-21-006 (arXiv:2205.08582, section 6): the trigger efficiency of muons with a large d0, measured
# with cosmic muons: per muon a correction of 0.99 (0.96) at d0 = 10 (100) cm, with an uncertainty of
# about 10% (35%), correlated among its categories. Between its points, and from no correction at
# d0 = 0, the rule here is linear in d0 and constant beyond 100 cm: one choice of a rule the paper
# leaves open.
EXO_D0_CM = (0.0, 10.0, 100.0)
EXO_D0_CORRECTION = (1.0, 0.99, 0.96)
EXO_D0_UNCERTAINTY = (0.0, 0.10, 0.35)


def exo_d0_effect(h, edge="upper"):
    """(yield factor, relative uncertainty) of the EXO-21-006 d0 correction on the triggered events
    of h, the trigger_sr_displacement histogram of one signal point. Both trigger muons are taken at
    the event's largest generated |d0| (gen_d0), at the upper (or lower) edge of its bin, and their
    uncertainties add linearly (fully correlated): with edge "upper" an upper bound of the effect.
    With "lower" it is the value at the lower bin edges, not a lower bound, since both muons still
    sit at the largest |d0|. Events beyond the last bin take the value at its upper edge."""
    view = h[{"trig_analysis": 1}].project("gen_d0")
    edges = view.axes[0].edges
    inner = edges[1:] if edge == "upper" else edges[:-1]
    at = np.concatenate([[0.0], inner, [edges[-1]]])          # underflow, bins, overflow
    values = view.values(flow=True)
    correction = np.interp(at, EXO_D0_CM, EXO_D0_CORRECTION)
    uncertainty = np.interp(at, EXO_D0_CM, EXO_D0_UNCERTAINTY)
    total = values.sum()
    return float((values * correction ** 2).sum() / total), float((values * 2 * uncertainty).sum() / total)


# the correctionlib file of the trigger corrections, in the repository, which
# sidm/configs/corrections.yaml registers as trigger_sf, trigger_dR, trigger_reference and
# trigger_displacement; 14_trigger_corrections.ipynb writes it
TRIGGER_SF_FILE = os.path.join(os.path.dirname(BASE_DIR), "sidm", "data", "corrections",
                               "trigger_sf_2018.json")


def _linear_formula(x0, y0, slope):
    """y0 + slope * (x - x0) as a TFormula expression"""
    sign = "-" if slope < 0 else "+"
    return f"({y0!r}{sign}{abs(slope)!r}*(x-{x0!r}))"


def write_trigger_correction(proposal, path=TRIGGER_SF_FILE):
    """Write the trigger corrections adopted on 2026-12-08 as a correctionlib file, from proposal
    (trigger_sf_proposal.json of 14_trigger_corrections.ipynb): per event, the factor of the
    efficiency of the analysis triggers, chosen by n_mu_ljs, the muon-type lepton jets of the
    candidate pair: the Z map at abseta_1 and abseta_2 for a 4mu pair (2), the J/psi factor at
    abseta_1, the muon-type lepton jet, for a 2mu2e pair (1), 1 for any other event. Four
    corrections, one per factor of the event weight, so that each uncertainty has its own
    variation:
      trigger_sf            the factor; up and down its statistical uncertainty, every bin
                            shifted together
      trigger_dR            1; up and down (factor +- dR uncertainty) / factor (2mu2e only)
      trigger_reference     1; up and down 1 +- the reference uncertainty
      trigger_displacement  the EXO-21-006 rule (EXO_D0_*) at gen_d0, both trigger muons at the
                            event's largest generated |d0|: c^2, and c^2 (1 +- 2u), the two
                            uncertainties added linearly
    Every input is clamped to its outermost bins. The L1 uncertainty is per signal point
    (systematics.yaml) and not here."""
    # pylint: disable-next=import-outside-toplevel
    from sidm.tools.corrections import import_correctionlib
    import_correctionlib()
    # pylint: disable-next=import-outside-toplevel,import-error
    import correctionlib.schemav2 as cs

    edges = [float(e) for e in proposal["abseta_edges"]]
    z, j = proposal["4Mu"], proposal["2Mu2E"]
    z_sf, z_stat, z_ref = (np.asarray(z[k], dtype=float) for k in ("sf", "stat", "reference_relative"))
    j_sf, j_stat, j_dr, j_ref = (np.asarray(j[k], dtype=float)
                                 for k in ("sf", "stat", "dR", "reference_relative"))
    pair_inputs = [cs.Variable(name="n_mu_ljs", type="int",
                               description="muon-type lepton jets of the candidate pair: 2 (4mu), "
                                           "1 (2mu2e), 0 without a pair"),
                   cs.Variable(name="abseta_1", type="real",
                               description="|eta| of the first muon-type lepton jet"),
                   cs.Variable(name="abseta_2", type="real",
                               description="|eta| of the second lepton jet of the pair")]
    val_type = cs.Variable(name="ValType", type="string", description="nominal, up or down")
    weight = cs.Variable(name="weight", type="real", description="factor of the event weight")

    def by_pair(four_mu, two_mu2e):
        """four_mu, a map in abseta_1 and abseta_2, for a 4mu pair; two_mu2e, a binning in
        abseta_1, for a 2mu2e pair; 1 otherwise"""
        return cs.Category(nodetype="category", input="n_mu_ljs", default=1.0, content=[
            cs.CategoryItem(key=2, value=cs.MultiBinning(
                nodetype="multibinning", inputs=["abseta_1", "abseta_2"], edges=[edges, edges],
                content=[float(v) for v in np.asarray(four_mu).ravel()], flow="clamp")),
            cs.CategoryItem(key=1, value=cs.Binning(
                nodetype="binning", input="abseta_1", edges=edges,
                content=[float(v) for v in two_mu2e], flow="clamp"))])

    def by_val_type(nominal, up, down):
        """the nominal, up and down nodes, chosen by ValType"""
        return cs.Category(nodetype="category", input="ValType", content=[
            cs.CategoryItem(key=key, value=value)
            for key, value in (("nominal", nominal), ("up", up), ("down", down))])

    source = ("the data/simulation ratio of the efficiency of the analysis triggers given "
              "HLT_Mu37_TkMu27, 2018C DoubleMuon data against simulation "
              "(sidm/studies/systematics, 14_trigger_corrections.ipynb, adopted 2026-12-08)")
    ones = np.ones_like(z_sf)
    corrections = [
        cs.Correction(
            name="trigger_sf", version=1, inputs=pair_inputs + [val_type], output=weight,
            description=(f"Trigger factor per event, {source}: the Z -> mumu map at the |eta| of the "
                         "two lepton jets of a 4mu pair, the J/psi -> mumu factor (dR 0.03 to 0.12) "
                         "at the |eta| of the muon-type lepton jet of a 2mu2e pair, 1 otherwise. Up "
                         "and down: the statistical uncertainty, every bin shifted together."),
            data=by_val_type(by_pair(z_sf, j_sf), by_pair(z_sf + z_stat, j_sf + j_stat),
                            by_pair(z_sf - z_stat, j_sf - j_stat))),
        cs.Correction(
            name="trigger_dR", version=1, inputs=pair_inputs + [val_type], output=weight,
            description=("The dR dependence of the 2mu2e trigger factor (half the range of the "
                         "J/psi ratio from dR 0.03 to 0.12) as a factor of 1 with up and down "
                         "(factor +- uncertainty) / factor; 1 for a 4mu pair and other events."),
            data=by_val_type(1.0, by_pair(ones, (j_sf + j_dr) / j_sf),
                            by_pair(ones, (j_sf - j_dr) / j_sf))),
        cs.Correction(
            name="trigger_reference", version=1, inputs=pair_inputs + [val_type], output=weight,
            description=("The uncertainty of the trigger factor from the reference trigger, "
                         "max(|1 - alpha|, sigma_alpha), alpha the efficiency given "
                         "HLT_Mu37_TkMu27 over that without it in simulation, as a factor of 1 "
                         "with up and down 1 +- uncertainty."),
            data=by_val_type(1.0, by_pair(1 + z_ref, 1 + j_ref), by_pair(1 - z_ref, 1 - j_ref))),
    ]

    # the EXO-21-006 rule: per muon c(d0) and u(d0), linear between EXO_D0_CM and constant
    # beyond; the event takes c^2 and c^2 (1 +- 2u)
    def displacement(sign):
        """the rule at gen_d0: c^2 without a sign, c^2 (1 + 2u) for +, c^2 (1 - 2u) for -"""
        content = []
        for (x0, x1), (c0, c1), (u0, u1) in zip(zip(EXO_D0_CM, EXO_D0_CM[1:]),
                                                 zip(EXO_D0_CORRECTION, EXO_D0_CORRECTION[1:]),
                                                 zip(EXO_D0_UNCERTAINTY, EXO_D0_UNCERTAINTY[1:])):
            c = _linear_formula(x0, c0, (c1 - c0) / (x1 - x0))
            u = _linear_formula(x0, u0, (u1 - u0) / (x1 - x0))
            expression = f"{c}*{c}" + (f"*(1{sign}2*{u})" if sign else "")
            content.append(cs.Formula(nodetype="formula", expression=expression, parser="TFormula",
                                      variables=["gen_d0"]))
        c, u = EXO_D0_CORRECTION[-1], EXO_D0_UNCERTAINTY[-1]
        content.append(c * c * (1 + {"": 0, "+": 2 * u, "-": -2 * u}[sign]))
        return cs.Binning(nodetype="binning", input="gen_d0",
                          edges=[float(e) for e in EXO_D0_CM] + [1.0e4], content=content,
                          flow="clamp")

    corrections.append(cs.Correction(
        name="trigger_displacement", version=1,
        inputs=[cs.Variable(name="gen_d0", type="real",
                            description="largest generated |d0| of the muons of the dark photons (cm)"),
                val_type],
        output=weight,
        description=("The EXO-21-006 correction of the trigger efficiency of displaced muons "
                     "(arXiv:2205.08582, section 6): per muon 0.99 (0.96) at d0 = 10 (100) cm with "
                     "10% (35%) uncertainty, linear in d0 from none at 0 and constant beyond 100 cm, "
                     "both trigger muons at the event's largest generated |d0| (an upper estimate). "
                     "Nominal c^2, up and down c^2 (1 +- 2u)."),
        data=by_val_type(displacement(""), displacement("+"), displacement("-"))))

    cset = cs.CorrectionSet(schema_version=2, corrections=corrections,
                            description="Trigger corrections measured by the SIDM analysis, 2018")
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(cset.model_dump_json(indent=1, exclude_unset=True) + "\n",
                          encoding="utf8")
    return path


def selection_fraction(h, selection, axis, spec=None):
    """The fraction of the entries of h in a selection against one axis, flow bins included, in the
    layout of probe_efficiency ({"axis", "edges", "eff", "err", "entries"}, with "selected",
    "v_selected" and "v_entries" for total_fraction). selection is a dict of bins of other axes of
    h, or a list of such dicts for disjoint parts (an OR of flags is the list of its combinations).
    With spec (a TRIGGER_CR entry) after the sideband subtraction (_subtracted_view). The selected
    entries and the others are independent, as in _passing_fraction."""
    parts = [selection] if isinstance(selection, dict) else selection
    view, n_all, v_all = _subtracted_view(h, spec, (axis,))
    n_sel, v_sel = 0.0, 0.0
    for part in parts:
        _, n, v = _subtracted_view(h[part], spec, (axis,))
        n_sel, v_sel = n_sel + n, v_sel + v
    v_out = np.clip(v_all - v_sel, 0, None)
    with np.errstate(divide="ignore", invalid="ignore"):
        eff = np.where(n_all != 0, n_sel / n_all, np.nan)
        err = np.sqrt((1 - eff) ** 2 * v_sel + eff ** 2 * v_out) / np.abs(n_all)
    return {"axis": view.axes[0], "edges": view.axes[0].edges, "eff": eff, "err": err, "entries": n_all,
            "selected": n_sel, "v_selected": v_sel, "v_entries": v_all}


def total_fraction(r):
    """(fraction, uncertainty, entries) of a selection_fraction result summed over its bins"""
    n_all, n_sel = float(np.sum(r["entries"])), float(np.sum(r["selected"]))
    v_sel, v_all = float(np.sum(r["v_selected"])), float(np.sum(r["v_entries"]))
    eff = n_sel / n_all
    return eff, math.sqrt((1 - eff) ** 2 * v_sel + eff ** 2 * max(v_all - v_sel, 0.0)) / abs(n_all), n_all


# the stages of the analysis triggers as disjoint selections of the flags of the version-2 "levels"
# histograms (hists.TRIGGER_LEVELS), for selection_fraction. Only the seeds of l1_dimu seed the
# analysis triggers; an event with a single-muon seed alone (l1_single, the seeds of Mu37_TkMu27) is
# lost at L1. "no L1 muon seed", no seed of either kind, is the f of CMS_trigger_l1: the events that
# data triggered by Mu37_TkMu27 cannot contain.
TRIGGER_STAGES = {
    "no L1 muon seed": [{"l1_dimu": 0, "l1_single": 0}],
    "single-muon seed only": [{"trig_analysis": 0, "l1_dimu": 0, "l1_single": 1}],
    "seed of the analysis triggers, HLT fails": [{"trig_analysis": 0, "l1_dimu": 1}],
    "seed of the analysis triggers, HLT fails, passes without the L2-L1 matching":
        [{"trig_analysis": 0, "l1_dimu": 1, "hlt_nol2match": 1}],
    "passes": [{"trig_analysis": 1}],
}


def trigger_drawable(r, max_err=0.2, min_neff=10):
    """A copy of an efficiency result whose unreadable bins are NaN, so that they are not drawn: an
    uncertainty above max_err, a value outside [0, 1] (possible after the sideband subtraction), or
    fewer than min_neff effective simulated events where r gives them"""
    eff, err = np.asarray(r["eff"], dtype=float), np.asarray(r["err"], dtype=float)
    bad = ~np.isfinite(eff) | (err > max_err) | (eff < 0) | (eff > 1)
    if "neff" in r:
        bad |= np.asarray(r["neff"]) < min_neff
    return dict(r, eff=np.where(bad, np.nan, eff), err=np.where(bad, np.nan, err))


def trigger_categorical_ticks(ax, edges, fontsize=20):
    """Label the bins of a categorical axis by their edges, legibly at slide size"""
    ax.set_xticks(np.arange(len(edges)), [f"{e:g}" for e in edges], rotation=60, ha="right",
                  rotation_mode="anchor", fontsize=fontsize)


def trigger_map_ratio(d, s):
    """The data/simulation ratio of two trigger_map results, in the layout of trigger_map"""
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = d["eff"] / s["eff"]
        err = np.abs(ratio) * np.hypot(d["err"] / d["eff"], s["err"] / s["eff"])
    return dict(d, eff=ratio, err=err)


def map_cells(m):
    """(values, uncertainties) of a trigger_map result over its in-range bins, x down and y across"""
    return tuple(np.stack([in_range(m["y"], row) for row in in_range(m["x"], m[k])])
                 for k in ("eff", "err"))


def trigger_show_map(label, m, max_err=0.1, digits=3):
    """Print a trigger_map result over its in-range bins, x down and y across; a bin with an
    uncertainty above max_err prints as a dot"""
    xs, ys = m["x"], m["y"]
    eff, err = (np.stack([in_range(ys, row) for row in in_range(xs, m[k])]) for k in ("eff", "err"))
    print(label, "(rows:", xs.label, "; columns:", ys.label + f"; a dot: uncertainty above {max_err:g})")
    print(" " * 12 + "".join(f"{lo:>6g}-{hi:<5g}" for lo, hi in zip(ys.edges[:-1], ys.edges[1:])))
    for (lo, hi), row, row_err in zip(zip(xs.edges[:-1], xs.edges[1:]), eff, err):
        print(f"{lo:>5g}-{hi:<5g} " + "".join(f"{e:>12.{digits}f}" if u <= max_err else f"{'.':>12s}"
                                                for e, u in zip(row, row_err)))


def trigger_signal_inputs(directory=TRIGGER_DIR, hists=TRIGGER_SIGNAL_HISTS):
    """{"2Mu2E" or "4Mu": {point: {name: hist}}}: the histograms hists (TRIGGER_SIGNAL_HISTS, or
    TRIGGER_SIGNAL_HISTS_V2 for version 2) of each signal point in its channel without the trigger,
    at the 1 fb reference (datacard_tools.read_coffea). Stops at a data sample: this reads
    simulation."""
    out = {final_state: {} for final_state in TRIGGER_SR}
    for url in list_coffea(directory):
        for sample, o in dt.read_coffea(url).items():
            if not dt.is_simulation(sample, o):
                raise ValueError(f"{url}: {sample} is data; the trigger study reads simulation only")
            point = dt.parse_signal_name(sample)
            if point is None:
                continue
            channel = TRIGGER_SR[point["final_state"]]
            out[point["final_state"]][sample] = {name: o["hists"][name][{"channel": channel}]
                                                 for name in hists}
    return out


def _passing_fraction(values, variances, passing):
    """(eff, err, entries, neff) per row of flow=True arrays whose last axis is the passing axis
    (passing: its passing bins); passing and failing entries are independent"""
    is_pass = np.isin(np.arange(values.shape[-1]), passing)
    n_pass, n_all = values[..., is_pass].sum(axis=-1), values.sum(axis=-1)
    v_pass, v_fail = variances[..., is_pass].sum(axis=-1), variances[..., ~is_pass].sum(axis=-1)
    with np.errstate(divide="ignore", invalid="ignore"):
        eff = np.where(n_all > 0, n_pass / n_all, np.nan)
        err = np.sqrt((1 - eff) ** 2 * v_pass + eff ** 2 * v_fail) / n_all
        neff = np.where(v_pass + v_fail > 0, n_all ** 2 / (v_pass + v_fail), 0.0)
    return eff, err, n_all, neff


def trigger_efficiency(h, axis=None, passing=TRIGGER_PASS):
    """The fraction of the entries of h that pass (passing: an axis and its passing bins, the
    analysis triggers by default) against one axis, flow bins included, or in total (axis None):
    {"axis", "edges", "eff", "err", "entries", "neff"}, in the layout of probe_efficiency; neff is
    the effective number of simulated events"""
    name, bins = passing
    view = h.project(axis, name) if axis else h.project(name)
    values, variances = view.values(flow=True), view.variances(flow=True)
    eff, err, entries, neff = _passing_fraction(values, variances, bins)
    if axis is None:
        return {"eff": float(eff), "err": float(err), "entries": float(entries), "neff": float(neff)}
    return {"axis": view.axes[0], "edges": view.axes[0].edges, "eff": eff, "err": err,
            "entries": entries, "neff": neff}


def trigger_signal_sum(inputs, final_state, name, select=None):
    """The histogram name summed over the points of final_state (each at 1 fb), or over those
    that select(parsed point) accepts; None if there are none"""
    hists = [per[name] for point, per in inputs[final_state].items()
             if select is None or select(dt.parse_signal_name(point))]
    return functools.reduce(operator.add, hists) if hists else None


def trigger_signal_table(inputs):
    """One row per signal point: its grid coordinates, the selected events at 1 fb, their
    effective number of simulated events, and the efficiency of the analysis triggers after the
    offline selection, with its uncertainty"""
    rows = []
    for final_state, points in inputs.items():
        for point, per in sorted(points.items()):
            p = dt.parse_signal_name(point)
            r = trigger_efficiency(per["trigger_sr_muons"])
            rows.append({"final state": final_state, "point": point, "m_b": p["m_mediator"],
                         "m_zd": p["m_darkphoton"], "ctau_mm": p["ctau"], "events_1fb": r["entries"],
                         "neff": r["neff"], "eff": r["eff"], "err": r["err"]})
    return rows


def _subtracted_view(h, spec, axes):
    """(view, values, variances) of h projected on axes, flow bins included: with spec (a
    TRIGGER_CR entry) the mass peak less its sidebands scaled to the peak's width, as in
    probe_efficiency; without, h itself"""
    if spec is None:
        view = h.project(*axes)
        return view, view.values(flow=True), view.variances(flow=True)
    (p_lo, p_hi), sidebands = spec["peak"], spec["sidebands"]
    k = (p_hi - p_lo) / sum(hi - lo for lo, hi in sidebands)
    peak = mass_window(h, spec["mass"], p_lo, p_hi).project(*axes)
    side = sum(mass_window(h, spec["mass"], lo, hi).project(*axes) for lo, hi in sidebands)
    return (peak, peak.values(flow=True) - k * side.values(flow=True),
            peak.variances(flow=True) + k * k * side.variances(flow=True))


def trigger_map(h, x, y, spec=None, passing=TRIGGER_PASS):
    """The passing fraction against two axes x and y, flow bins included: {"x", "y", "eff", "err",
    "entries"}. With spec (a TRIGGER_CR entry) h is a probe histogram and the background under the
    mass peak is subtracted with the sidebands (_subtracted_view)."""
    name, bins = passing
    view, values, variances = _subtracted_view(h, spec, (x, y, name))
    eff, err, entries, _ = _passing_fraction(values, variances, bins)
    return {"x": view.axes[0], "y": view.axes[1], "eff": eff, "err": err, "entries": entries}


def trigger_reference_views(h):
    """{"no reference", "IsoMu24", "Mu37_TkMu27"}: a probe histogram with no condition on the
    reference triggers, and with the event firing each of them, the reference axes summed. The
    J/psi histograms carry no IsoMu24 axis, so they give the first and the last only."""
    refs = [a for a in ("trig_isomu24", "trig_tkmu") if a in h.axes.name]
    out = {"no reference": h[{a: sum for a in refs}]}
    for label, axis in (("IsoMu24", "trig_isomu24"), ("Mu37_TkMu27", "trig_tkmu")):
        if axis in refs:
            out[label] = h[{axis: 1, **{a: sum for a in refs if a != axis}}]
    return out


# --- the EGamma cross-check (trigger_efficiency.md, "The EGamma cross-check") -----------------

# the groups of the EGamma reference as values of the egamma_ref axis (hists.TRIGGER_EGAMMA_REFERENCE)
EGAMMA_GROUPS = {"single electron": 1, "double electron": 2, "photon": 3}
# an EGamma trigger object at least this far from both muons of a probe (an edge of the egamma_dR
# axis): the reference can have fired on something other than the probe's muons and their radiation
EGAMMA_AWAY = 0.4
# the L1 muon seeds on the l1_seeds axis (hists.TRIGGER_L1_CODES): a seed of either kind fired (a
# seed of the analysis triggers or a single-muon seed, those of Mu37_TkMu27; without one, the f of
# CMS_trigger_l1), a seed of the analysis triggers fired, a single-muon seed alone fired; and the
# events of a menu that holds every seed (code 4 left out)
L1_ANY = ("l1_seeds", (1, 2, 3))
L1_ANALYSIS = ("l1_seeds", (1, 3))
L1_SINGLE_ONLY = ("l1_seeds", (2,))
L1_KNOWN = {"l1_seeds": slice(0, 4)}
# the values of the period axis of the Z histogram (hists.run_period_code)
EGAMMA_PERIODS = {f"2018{p}": i + 1 for i, p in enumerate(RUN_PERIODS_2018)}
# A Z -> mumu event with two tags enters the probe histograms twice, once per (tag, probe) order
# (objects.dsa_probe_muons), with one trigger decision: 98% of the probes above 30 GeV in Drell-Yan
# simulation. The variances of the histograms treat the two entries as independent; doubling them
# makes the statistical uncertainties right wherever both entries of an event fall into one bin
# (totals, the |eta| map averaged with its transpose, subsets of whole events) and conservative for
# single bins of the probe's pT or |eta|.
Z_PAIR_VARIANCE_FACTOR = 2.0


def scale_variances(h, factor):
    """A copy of the weighted histogram h with its variances multiplied by factor"""
    out = h.copy()
    view = out.view(flow=True)
    view.variance = view.variance * factor
    return out


def egamma_simulation(directory=TRIGGER_EGAMMA_DIR):
    """The simulation of the EGamma cross-check, read once: (inputs, totals). totals is {control
    sample: probe histogram summed over the background samples} with every event, for the
    simulation's own efficiencies; inputs is lj_cr_inputs of TRIGGER_EGAMMA_CR, the probes of the
    events without the EGamma reference set to zero (keep_only), for the safety check. The period
    axis, filled only at 0 in simulation, is summed."""
    inputs = lj_cr_inputs(directory, specs=TRIGGER_EGAMMA_CR_ALL)
    for per_kind in inputs.values():
        for per in per_kind.values():
            for cr, h in per.items():
                if "period" in h.axes.name:
                    per[cr] = h[{"period": sum}]
    background = list(inputs["background"].values())
    # a copy to start from, so that keep_only below, in place, leaves the totals as they are
    totals = {cr: functools.reduce(operator.add, (per[cr] for per in background[1:]),
                                   background[0][cr].copy())
              for cr in TRIGGER_EGAMMA_CR}
    for per_kind in inputs.values():
        for per in per_kind.values():
            for cr, spec in TRIGGER_EGAMMA_CR.items():
                keep_only(per[cr], spec["keep"])
    return inputs, totals


def egamma_views(h, away=None):
    """A probe histogram of the EGamma cross-check by reference, the reference axes summed: "no
    reference" (every event; simulation only, since the data keep only the EGamma reference),
    "Mu37_TkMu27", "EGamma" (any group of the EGamma reference), "EGamma and Mu37_TkMu27", and each
    group of EGAMMA_GROUPS alone. With away (EGAMMA_AWAY), only the probes whose event has an EGamma
    trigger object at least that far from both muons of the probe (egamma_dR); without, that axis is
    summed too. The other axes stay."""
    h = h[{"egamma_dR": sum if away is None else slice(hist.loc(away), None, sum)}]
    any_group = slice(1, None, sum)
    out = {"no reference": h[{"egamma_ref": sum, "trig_tkmu": sum}],
           "Mu37_TkMu27": h[{"egamma_ref": sum, "trig_tkmu": 1}],
           "EGamma": h[{"egamma_ref": any_group, "trig_tkmu": sum}],
           "EGamma and Mu37_TkMu27": h[{"egamma_ref": any_group, "trig_tkmu": 1}]}
    out.update({group: h[{"egamma_ref": code, "trig_tkmu": sum}] for group, code in EGAMMA_GROUPS.items()})
    return out


def reference_bias(h, spec, axes=(), given=("trig_tkmu", (1,)), passing=TRIGGER_PASS):
    """alpha: the passing fraction of the probes of h whose event also fired a second reference
    (given: an axis and its bins; Mu37_TkMu27 by default) over that of all the probes of h, after
    the sideband subtraction of spec, against axes (none: in total), flow bins included. Among the
    events of an independent reference (EGamma), alpha is the bias that the second reference brings
    to the efficiency measured with it, in data as in simulation. The probes with and without the
    second reference, passing or failing, are four disjoint sets; their independent uncertainties
    give that of alpha. {"axes", "alpha", "err", "eff_given", "eff_all", "entries"}."""
    (g_name, g_bins), (p_name, p_bins) = given, passing
    view, values, variances = _subtracted_view(h, spec, (*axes, g_name, p_name))
    is_g = np.isin(np.arange(values.shape[-2]), g_bins)
    is_p = np.isin(np.arange(values.shape[-1]), p_bins)
    cells = ((is_g, is_p), (is_g, ~is_p), (~is_g, is_p), (~is_g, ~is_p))
    p1, f1, p0, f0 = (values[..., g, :][..., p].sum(axis=(-2, -1)) for g, p in cells)
    variance = [variances[..., g, :][..., p].sum(axis=(-2, -1)) for g, p in cells]
    n1, n_all, p_all = p1 + f1, p1 + f1 + p0 + f0, p1 + p0
    with np.errstate(divide="ignore", invalid="ignore"):
        eff_given, eff_all = p1 / n1, p_all / n_all
        alpha = eff_given / eff_all
        # d ln(alpha) / d(P1, F1, P0, F0), alpha = P1 N / (N1 P)
        slopes = (1 / p1 + 1 / n_all - 1 / n1 - 1 / p_all, 1 / n_all - 1 / n1, 1 / n_all - 1 / p_all,
                  1 / n_all)
        err = np.abs(alpha) * np.sqrt(sum(s ** 2 * v for s, v in zip(slopes, variance)))
    return {"axes": list(view.axes[:len(axes)]), "alpha": alpha, "err": err, "eff_given": eff_given,
            "eff_all": eff_all, "entries": n_all}


def corrected_trigger_efficiency(h, spec, axis, sf, eta_axes, passing=TRIGGER_PASS):
    """The passing fraction of the probes of a simulated probe histogram h with each passing probe
    weighted by a factor at its bins of eta_axes (sf, over their in-range bins, as the adopted
    factors), after the sideband subtraction of spec, against axis (None: in total), flow bins
    included: the simulation with the factor applied, to compare with data (and with a factor of
    one, the data over the same probes). The probes beyond the in-range bins of eta_axes are left
    out, as in the factors; the denominator is not weighted, since a factor changes the probability
    to pass, not the number of probes. The uncertainty propagates the variances of the passing and
    the failing probes. axis may be one of eta_axes. {"axis", "edges", "eff", "err", "entries"},
    as probe_efficiency (without axis: numbers)."""
    name, bins = passing
    lead = (axis,) if axis and axis not in eta_axes else ()
    view, values, variances = _subtracted_view(h, spec, (*lead, *eta_axes, name))
    for k, eta in enumerate(eta_axes):
        a = view.axes[eta]
        inner = np.arange(len(a)) + (1 if a.traits.underflow else 0)
        values, variances = (x.take(inner, axis=len(lead) + k) for x in (values, variances))
    is_pass = np.isin(np.arange(values.shape[-1]), bins)
    p, f = values[..., is_pass].sum(axis=-1), values[..., ~is_pass].sum(axis=-1)
    vp, vf = variances[..., is_pass].sum(axis=-1), variances[..., ~is_pass].sum(axis=-1)
    w = np.asarray(sf, dtype=float)
    over = tuple(len(lead) + k for k, eta in enumerate(eta_axes) if eta != axis)
    n = (p + f).sum(axis=over)
    with np.errstate(divide="ignore", invalid="ignore"):
        eff = (p * w).sum(axis=over) / n
        e = np.expand_dims(eff, over)
        err = np.sqrt(((w - e) ** 2 * vp + e ** 2 * vf).sum(axis=over)) / np.abs(n)
    if not axis:
        return {"eff": float(eff), "err": float(err), "entries": float(n)}
    out_axis = view.axes[axis]
    if axis in eta_axes:   # back to the flow=True layout of the axis, its flow bins empty
        pad = (int(out_axis.traits.underflow), int(out_axis.traits.overflow))
        eff, err = (np.pad(x, pad, constant_values=np.nan) for x in (eff, err))
        n = np.pad(n, pad)
    return {"axis": out_axis, "edges": out_axis.edges, "eff": eff, "err": err, "entries": n}


def adopted_trigger_factors(directory=TRIGGER_CORRECTIONS_DIR):
    """The trigger factors and uncertainties adopted on 2026-12-08, as 14_trigger_corrections.ipynb
    wrote them (trigger_sf_proposal.json): {"abseta_edges", "4Mu": {"sf", "stat",
    "reference_relative", "per_muon", ...}, "2Mu2E": {"sf", "stat", "dR", "reference_relative",
    "dR_range", ...}}, the maps and factors over the |eta| bins"""
    with fsspec.open(f"{eos_url(directory)}/trigger_sf_proposal.json", "rt") as f:
        return json.load(f)
