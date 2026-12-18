"""Module to define the base SIDM processor"""

# python
import copy
import numpy as np
# columnar analysis
from coffea import processor
from coffea import lumi_tools
from coffea.nanoevents.methods import nanoaod
from coffea.nanoevents.methods import vector as cvec
import coffea.nanoevents.transforms as tr
import awkward as ak
import fastjet
import vector
#local
from sidm import BASE_DIR
from sidm.tools import selection, cutflow, utilities
from sidm.tools.corrections import Corrections, resolve_names, weight_categories
from sidm.tools.lj_vertex_chi2 import lj_best_vertex_chi2
from sidm.definitions.hists import (hist_defs, counter_defs, vtx_chi2_or_raw_dsa_hists, probe_hists,
                                    trigger_sf_inputs)
from sidm.definitions.objects import (preLj_objs, postLj_objs, postLj_objs_MC, on_demand_preLj_objs,
                                     on_demand_probe_objs, add_lj_candidates)

def _patched_local2global(stack):
    """
    Original: index,target_offsets,!local2global
    Turn jagged local index into global index
    """
    target_offsets = ak.Array(stack.pop())
    index = ak.Array(stack.pop())
    index = index.mask[index >= 0] + target_offsets[:-1]
    index = index.mask[index < target_offsets[1:]]

    out = ak.flatten(ak.fill_none(index, -1), axis=None)
    out = ak.values_astype(out, np.int64)

    stack.append(out)
tr.local2global = _patched_local2global

class _AwkwardColumnAccumulator(processor.AccumulatorABC):
    """Accumulator that concatenates per-chunk awkward arrays.

    Used only for the optional debug output. Each chunk contributes one awkward
    array; chunks are stored by reference and concatenated lazily when `.value`
    is accessed, which keeps accumulation memory-efficient and avoids converting
    columns to Python lists.
    """

    def __init__(self, chunks=None):
        self._chunks = list(chunks) if chunks is not None else []

    def identity(self):
        return _AwkwardColumnAccumulator()

    def add(self, other):
        self._chunks.extend(other._chunks)
        return self

    @property
    def value(self):
        if not self._chunks:
            return ak.Array([])
        if len(self._chunks) == 1:
            return self._chunks[0]
        return ak.concatenate(self._chunks)

class SidmProcessor(processor.ProcessorABC):
    """Class to apply selections, make histograms, and make cutflows

    Accepts NanoEvents records built with LLPNanoAODSchema (sidm/tools/llpnanoaodschema.py).
    Selections are chosen by supplying a list of selection names (as defined in
    selections_cfg), and histograms are chosen by providing a list of histogram collection
    names (as defined in histograms_cfg).

    Arguments:
        channel_names: selections to run; each is one cutflow and one entry of the
            "channel" axis of every histogram.
        hist_collection_names: histogram collections to fill.
        lj_reco_choices: lepton-jet clustering distance parameters, as strings. With more
            than one, histograms get an "lj_reco" axis and the cutflows an lj_reco level.
        selections_cfg, histograms_cfg, run_periods_cfg: config files, relative to sidm/.
        unweighted_hist: fill histograms with unit weights; postprocess then leaves them
            unscaled (the weighted cutflow column is still scaled).
        verbose: print each cut as it is applied, and the traceback of any histogram
            that cannot be filled.
        corrections, monitor_corrections, syst_hists: the standard corrections, see the
            comment in __init__.
        debug, debug_branches, include_default_debug_branches, debug_suppress_failures:
            optional per-event output, see below.

    process returns {dataset: out} with
        out["cutflow"][channel]: SimpleCutflow (keyed by lj_reco first if several)
        out["hists"][name]: hist.Hist
        out["counters"][lj_reco][channel][name]: object counts in the selected events
        out["metadata"]: n_evts, scaled_sum_weights, year, is_data, production,
            unweighted_hist, n_removed_golden_json; when corrections are requested also
            corrections (and monitored_corrections), plus scaled_sum_weights_corrected
            and object_corrections for simulation
    postprocess scales the cutflows and histograms of simulation by
    lumi*xs*gen_filter_eff/scaled_sum_weights (utilities.get_lumixs_weight; signal at 1 fb)
    and adds metadata["gen_filter_eff"].

    Debug output: with debug=True, out["debug"][lj_reco][channel][branch] is an
    accumulator whose .value is an awkward array concatenated over chunks. A branch is a
    function (sel_objs, events) -> array. sel_objs holds the objects after the channel's
    event selection, so branches reading it are over selected events; branches reading
    the raw events stay full-chunk. default_debug_branches() gives passing_weights and
    gen_weights; debug_branches adds or replaces branches, and
    include_default_debug_branches=False drops the defaults. A branch that raises is
    skipped with a warning unless debug_suppress_failures=False. Example:
    sidm/test_notebooks/debug_branch_demo.ipynb.
    """

    def __init__(
        self,
        channel_names,
        hist_collection_names,
        lj_reco_choices=["0.4"],
        selections_cfg="configs/selections.yaml",
        histograms_cfg="configs/hist_collections.yaml",
        run_periods_cfg="configs/run_periods.yaml",
        unweighted_hist=False,
        verbose=False,
        debug=False,
        debug_branches=None,
        include_default_debug_branches=True,
        debug_suppress_failures=True,
        corrections=True,
        syst_hists=False,
        monitor_corrections=None,
    ):
        self.channel_names = channel_names
        self.hist_collection_names = hist_collection_names
        self.lj_reco_choices = lj_reco_choices
        self.selections_cfg = selections_cfg
        self.histograms_cfg = histograms_cfg
        self.run_periods_cfg = run_periods_cfg
        self.unweighted_hist = unweighted_hist
        # dsaMuonsRaw and the dimuon-vertex tables feed only mu_ljs.vtx_chi2 and the histograms
        # in vtx_chi2_or_raw_dsa_hists: load them, and compute vtx_chi2, only if requested
        self.vtx_chi2_needed = self.needs_vtx_chi2_inputs()
        # the uncut photon and muon copies, for the probes of the lepton-jet control samples
        self.probes_needed = self.needs_probe_inputs()
        self.obj_defs = {name: obj_def for name, obj_def in preLj_objs.items()
                         if (self.vtx_chi2_needed or name not in on_demand_preLj_objs)
                         and (self.probes_needed or name not in on_demand_probe_objs)}
        self.postLj_objs = postLj_objs
        self.postLj_objs_MC = postLj_objs_MC
        self.verbose = verbose

        # Optional debug output. Disabled by default, no effect on the standard
        # output. When debug=True, an additional out["debug"] dict is added:
        #
        #     out["debug"][lj_reco][channel][branch_name]  -> _AwkwardColumnAccumulator
        #     read with: output[dataset]["debug"]["0.4"][channel]["name"].value
        #
        # apply_evt_cuts already filters sel_objs to the events passing the event
        # selection, so branches that read sel_objs are over selected events;
        # branches that read raw `events` (e.g. gen weights) stay full-chunk.
        #
        # Supply analysis-specific branches via debug_branches, e.g.:
        #     SidmProcessor(..., debug=True, debug_branches=sidm_debug_branches(),
        #                   include_default_debug_branches=False)
        self.debug = debug
        self.debug_suppress_failures = debug_suppress_failures

        self.debug_branches = {}
        if include_default_debug_branches:
            self.debug_branches.update(self.default_debug_branches())
        if debug_branches is not None:
            self.debug_branches.update(debug_branches)

        # Standard CMS corrections from configs/corrections.yaml, applied to
        # simulation only. True (the default) applies the config's default
        # list; a list names the corrections to apply; None keeps the plain
        # genWeight. Each
        # channel's cutflow then also holds the weighted count of every weight
        # category (corrections.weight_categories: the uncorrected and
        # one-correction references and the up/down variations), and
        # syst_hists=True adds a "syst" axis with the same categories to every
        # histogram. monitor_corrections are evaluated but not applied; they
        # add with_<name> categories showing what applying them would do.
        self.corrections = resolve_names(corrections)
        self.monitored = resolve_names(monitor_corrections)
        self.weight_categories = weight_categories(self.corrections, self.monitored)
        self.syst_hists = syst_hists
        if syst_hists and not self.corrections:
            raise ValueError("syst_hists=True needs corrections to vary")
        if syst_hists and unweighted_hist:
            raise ValueError("syst_hists=True needs weighted histograms")
        if self.monitored and not self.corrections:
            raise ValueError("monitor_corrections needs corrections to compare with")
        if set(self.monitored) & set(self.corrections):
            raise ValueError(f"{sorted(set(self.monitored) & set(self.corrections))} "
                             "cannot be both applied and monitored")

    def process(self, events):
        """Apply selections, make histograms and cutflow"""
        is_data = events.metadata["is_data"]
        year = str(events.metadata["year"])
        # gen-filter production tag from make_fileset; absent in hand-built filesets
        production = events.metadata.get("production")

        # apply golden json
        n_removed = 0
        if is_data:
            run_periods_cfg = utilities.load_yaml(f"{BASE_DIR}/{self.run_periods_cfg}")
            golden_mask = lumi_tools.LumiMask(f"{BASE_DIR}/data/{run_periods_cfg[year]['golden_json']}")
            n_original = len(events)
            events = events[golden_mask(events.run, events.luminosityBlock)]
            n_removed = n_original - len(events)
            print(f"Applying {year} Golden JSON: {n_removed} events removed")

        # create object collections
        # fixme: only include objs used in cuts or hists
        objs = {}
        for obj_name, obj_def in self.obj_defs.items():
            try:
                obj = obj_def(events)
            except AttributeError:
                print(f"Warning: {obj_name} not found in this sample. Skipping.")
                continue
            objs[obj_name] = obj

            # pt order
            objs[obj_name] = self.order(objs[obj_name])


            # add lxy attribute to particles with children
            if hasattr(obj, "children"):
                objs[obj_name]["lxy"] = utilities.lxy(objs[obj_name])

            # add dxy wrt beamspot for all objs that don't already have it
            if hasattr(obj, "vx") and hasattr(obj, "pt") and not hasattr(obj, "dxy") and "bs" in objs:
                objs[obj_name]["dxy"] = utilities.dxy(objs[obj_name], ref=objs["bs"])

            # add dimension to one-per-event objects to allow independent obj and evt cuts
            # skip objects with no fields
            if objs[obj_name].ndim == 1 and "x" in obj.fields:
                counts = ak.ones_like(objs[obj_name].x, dtype=np.int32)
                objs[obj_name] = ak.unflatten(objs[obj_name], counts)


        cutflows = {}
        counters = {}
        debug_output = {} if self.debug else None

        # define histograms
        hists = self.build_histograms()

        # define pre-lj object, lj, post-lj obj, and event cuts per channel
        ch_cuts = self.build_cuts()

        # define event weights. evt_weights stays the plain genWeight: it sets
        # the lumi*xs normalization, which must not include the corrections.
        weights, corrector, object_corrections = None, None, {}
        if not is_data:
            evt_weights = self.obj_defs["weight"](events)
            if self.corrections:
                corrector = Corrections(year, self.corrections + self.monitored)
                weights = corrector.event_weights(events)
        else:
            evt_weights = ak.broadcast_arrays(1.0, self.obj_defs["met"](events))[0]

        # The lepton jets depend only on the pre-LJ object cuts and lj_reco, so
        # channels that share both (e.g. base, 2mu2e and 4mu) reuse one
        # clustering, which is most of the processing time.
        lj_cache = {}

        # loop through lj reco choices and channels, treating each lj+channel pair as a unique Selection
        for channel, cuts in ch_cuts.items():
            obj_selection = selection.JaggedSelection(cuts["obj"], self.verbose)
            nested_selection = selection.NestedSelection(cuts["obj"], self.verbose)

            for lj_reco in self.lj_reco_choices:
                cache_key = (repr(cuts["obj"]), lj_reco)
                if cache_key in lj_cache:
                    sel_objs = lj_cache[cache_key].copy()
                else:
                    sel_objs = objs.copy()

                    # apply selections on matched_muons within the DSA muons and matched_dsa_muons within the PF muons
                    # remove None entries from matched PF or DSA muons before applying cuts
                    sel_objs["dsaMuons"]["good_matched_muons"] = nested_selection.apply_obj_cuts(sel_objs, ak.drop_none(sel_objs["dsaMuons"].matched_muons), "muons")
                    sel_objs["muons"]["good_matched_dsa_muons"] = nested_selection.apply_obj_cuts(sel_objs, ak.drop_none(sel_objs["muons"].matched_dsa_muons), "dsaMuons")
                    # Same list on the uncut DSA copy. dsaMuons loses the cross-cleaned muons a few
                    # lines below, so this is the only place a histogram can still ask which PF muon
                    # a discarded DSA track was matched against (sidm.definitions.hists.matched_dsa_seg).
                    if "dsaMuonsRaw" in sel_objs:
                        sel_objs["dsaMuonsRaw"]["good_matched_muons"] = nested_selection.apply_obj_cuts(sel_objs, ak.drop_none(sel_objs["dsaMuonsRaw"].matched_muons), "muons")

                    # apply pre-LJ object selection
                    sel_objs = obj_selection.apply_obj_cuts(sel_objs)

                    # reconstruct lepton jets
                    sel_objs["ljs"] = self.build_lepton_jets(sel_objs, float(lj_reco))
                    # the dimuon-vertex tables are inputs to the LJ vertex match only (vtx_chi2 is on
                    # the LJs); drop them so later cuts never slice them. The probes of the J/psi
                    # control sample also read the PAT table (hists.jpsi_vertex_probe_hist), which
                    # is then kept; the event cuts mask it with the other collections.
                    for vtx_table in ("dsaMuonVertex", "patMuonVertex", "patDsaMuonVertex"):
                        if vtx_table == "patMuonVertex" and self.probes_needed:
                            continue
                        sel_objs.pop(vtx_table, None)

                    # the two lines above set fields of objs["muons"] and
                    # objs["dsaMuons"] in place for each channel, so cache
                    # snapshots that later channels cannot change
                    lj_cache[cache_key] = {**sel_objs, "muons": copy.copy(sel_objs["muons"]),
                                           "dsaMuons": copy.copy(sel_objs["dsaMuons"])}
                    # dsaMuonsRaw has good_matched_muons set in place above as well
                    if "dsaMuonsRaw" in sel_objs:
                        lj_cache[cache_key]["dsaMuonsRaw"] = copy.copy(sel_objs["dsaMuonsRaw"])

                built_from = {} if weights is not None else None
                sel_objs = self.select_lepton_jets(sel_objs, cuts, is_data, built_from=built_from)

                evt_selection = selection.Selection(cuts["evt"], self.verbose)

                # attach event weights. With corrections, the object SFs come
                # from the objects the event cuts use (Corrections.sf_sources):
                # the selected objects of a collection the cuts read, else the
                # lepton-jet constituents if they read lepton jets, else none.
                # Every weight category rides along so the event cuts slim it
                # with the rest, as do the factors themselves (weight_factors,
                # one column per factor and shift) for histograms of the
                # corrections.
                applied = {}
                if weights is None:
                    sel_objs["evt_weights"] = evt_weights
                else:
                    ch_weights = weights.copy()
                    sources = corrector.sf_sources(
                        cuts["obj"], evt_selection.collections_read(sel_objs, built_from))
                    corrector.add_object_weights(ch_weights, sel_objs, sources)
                    # the trigger corrections of a channel that requires the trigger,
                    # per event from its candidate pair of lepton jets
                    triggers = corrector.trigger_corrections(cuts["evt"])
                    if triggers:
                        corrector.add_trigger_weights(ch_weights, trigger_sf_inputs(sel_objs),
                                                      triggers)
                    applied = {name: wp for name, (wp, _) in sources.items()}
                    object_corrections[channel] = processor.set_accumulator(
                        [f"{name}:{wp}:{source}" for name, (wp, source) in sources.items()]
                        + [f"{name}:{corrector.entry(name)['event_cut']}:candidate_ljs"
                           for name in triggers])
                    sel_objs["evt_weights"] = ak.Array(ch_weights.category("nominal", self.monitored))
                    sel_objs["evt_weight_variations"] = ak.zip({
                        c: ch_weights.category(c, self.monitored) for c in self.weight_categories
                    })
                    sel_objs["weight_factors"] = ak.zip(ch_weights.factor_columns(
                        ["genWeight"] + self.corrections + self.monitored))

                # apply event selection
                sel_objs = evt_selection.apply_evt_cuts(sel_objs)

                # optional debug output (no effect unless debug=True).
                # apply_evt_cuts has already trimmed sel_objs to events passing the
                # event selection, so branches that read sel_objs are over selected
                # events; branches that read raw `events` stay full-chunk.
                if self.debug:
                    lj_reco_key = str(lj_reco)
                    if lj_reco_key not in debug_output:
                        debug_output[lj_reco_key] = {}
                    debug_output[lj_reco_key][channel] = self.fill_debug_branches(
                        sel_objs, events
                    )

                # fill all hists

                # fixme: disable cutflows due to sequential event cut implementation
                # store cutflow in separate dict
                if lj_reco not in cutflows:
                    cutflows[str(lj_reco)] = {}
                cutflows[str(lj_reco)][channel] = evt_selection.cutflow

                # fill histograms for this channel+lj_reco pair. year and
                # object_corrections ({correction: working point}) let fill
                # functions evaluate the SFs this channel applied.
                sel_objs["ch"] = channel
                sel_objs["lj_reco"] = lj_reco
                sel_objs["year"] = year
                sel_objs["object_corrections"] = applied
                hist_weights = sel_objs["evt_weights"]
                if self.unweighted_hist:
                    hist_weights =  ak.ones_like(hist_weights)
                if self.syst_hists:
                    # a variation that does not apply here equals the nominal
                    # weight; data fills "nominal" only
                    hist_weights = {"nominal": hist_weights}
                    if "evt_weight_variations" in sel_objs:
                        hist_weights.update({c: sel_objs["evt_weight_variations"][c]
                                             for c in self.weight_categories})
                for h in hists.values():
                    h.fill(sel_objs, hist_weights, self.verbose)

                # Fill counters
                if lj_reco not in counters:
                    counters[lj_reco] = {}
                counters[lj_reco][channel] = {}

                for name, counter in counter_defs.items():
                    try:
                        counters[lj_reco][channel][name] = counter(sel_objs)
                    except (KeyError, AttributeError) as e:
                        print(f"Warning: cannot fill counter {name}. Skipping.")

        # lose lj_reco dimension to cutflows if only one reco was run
        # fixme: disable cutflows due to sequential event cut implemention
        if len(self.lj_reco_choices) == 1:
            cutflows = cutflows[self.lj_reco_choices[0]]

        out = {
            "cutflow": cutflows,
            "hists": {n: h.hist for n, h in hists.items()}, # output hist.Hists, not Histograms
            "counters": counters,
            "metadata": {
                "n_evts": events.metadata["entrystop"] - events.metadata["entrystart"],
                "scaled_sum_weights": ak.sum(evt_weights)/events.metadata["skim_factor"],
                # add sample metadata as set_accumulator to only keep unique values during accumulation
                "year": processor.set_accumulator([year]),
                "is_data": processor.set_accumulator([is_data]),
                "production": processor.set_accumulator([production]),
                "unweighted_hist": processor.set_accumulator([self.unweighted_hist]),
                "n_removed_golden_json": n_removed,
            },
        }

        # Record what was corrected. scaled_sum_weights_corrected is the sum of
        # genWeight times each event-level correction, so its ratio to
        # scaled_sum_weights shows how much a correction changes the total
        # before any selection. Only added when corrections were requested, so
        # an uncorrected run keeps the old output layout.
        if self.corrections:
            out["metadata"]["corrections"] = processor.set_accumulator(
                [] if is_data else self.corrections)
            if self.monitored:
                out["metadata"]["monitored_corrections"] = processor.set_accumulator(
                    [] if is_data else self.monitored)
            if weights is not None:
                skim = events.metadata["skim_factor"]
                genweight = weights.factor("genWeight")
                corrected = {name: float(np.sum(genweight * weights.factor(name))) / skim
                             for name in weights.names if name != "genWeight"}
                corrected["all_event_level"] = float(np.sum(
                    weights.category("nominal", self.monitored))) / skim
                out["metadata"]["scaled_sum_weights_corrected"] = corrected
                # {channel: {"<correction>:<working point>:<source>"}}, source
                # being the collection whose selected objects gave the SFs
                # (e.g. "muons") or "ljs" for the lepton-jet constituents; a
                # trigger correction has its event cut as the working point and
                # the candidate pair (candidate_ljs) as the source
                out["metadata"]["object_corrections"] = object_corrections

        # optional debug output: keep the standard return shape, add one key
        if self.debug:
            out["debug"] = debug_output

        return {events.metadata["dataset"]: out}

    @staticmethod
    def default_debug_branches():
        """Minimal, analysis-agnostic debug branches.

        passing_weights reads sel_objs, so it is over selected events.
        gen_weights reads raw events, so it stays full-chunk (useful for scaling);
        it is skipped on data (no Generator) when debug_suppress_failures=True.
        Anything analysis-specific should be supplied via debug_branches.
        """
        return {
            "passing_weights": lambda sel_objs, events: sel_objs["evt_weights"],
            "gen_weights": lambda sel_objs, events: (
                events.Generator.weight if hasattr(events, "Generator") else ak.Array([])
            ),
        }

    def fill_debug_branches(self, sel_objs, events):
        """Evaluate all registered debug branches for one channel + lj_reco pair.

        apply_evt_cuts has already trimmed sel_objs to the events passing the full
        event selection, so branches reading sel_objs are automatically over
        selected events; branches reading raw `events` (e.g. generator weights)
        remain full-chunk. Each branch is wrapped in its own try/except so one
        failing branch does not abort the job (unless debug_suppress_failures is
        False). Results are stored as awkward arrays in an accumulator that
        concatenates across chunks.
        """
        debug = {}
        for name, branch_func in self.debug_branches.items():
            try:
                value = self._to_debug_array(branch_func(sel_objs, events))
                debug[name] = _AwkwardColumnAccumulator([value])
            except Exception as e:
                if not self.debug_suppress_failures:
                    raise
                print(f"Warning: cannot fill debug branch {name}. Skipping. Error: {e}")
                debug[name] = _AwkwardColumnAccumulator()
        return debug

    @staticmethod
    def _to_debug_array(value):
        """Coerce a branch result into a plain, picklable awkward array.

        NanoAOD / `vector` LorentzVector behaviors are implemented with lambdas,
        which the distributed (condor) pickler cannot serialize when the output is
        shipped back from the workers. Any array that still carries that behavior
        (e.g. a saved `ljs`/object collection, or a weight that kept its behavior)
        breaks pickling. So we strip behavior and record/array names and store plain
        data. numpy arrays and Python lists are wrapped directly; a bare scalar
        becomes a length-1 array.

        A branch that returns an input column unchanged (e.g. a NanoAOD weight)
        returns a virtual array that still reads from the ROOT file. A
        multiprocess executor pickles the output after the file is closed, so
        the array is materialized here, while the file is still open.
        """
        if isinstance(value, ak.Array):
            arr = ak.materialize(value)
        else:
            try:
                arr = ak.Array(value)
            except (ValueError, TypeError):
                arr = ak.Array([value])

        # drop behavior (the unpicklable lambdas live here) and metadata names
        return ak.Array(ak.without_parameters(arr).layout)

    def make_vector(self, objs, collection, fields, type_id=None, mass=None):
        shape = ak.ones_like(objs[collection].pt, dtype=np.dtype(int))
        # all objects must have the same fields to later concatenate and cluster them
        # set fields that aren't available for a given object to be -1
        # these additional fields will be removed after clustering anyway
        forms = {f: objs[collection][f] if f in objs[collection].fields else -1*shape for f in fields}
        forms["part_type"] = objs[collection]["type"] if type_id is None else type_id*shape
        forms["mass"] = objs[collection]["mass"] if mass is None else mass*shape
        if type_id == 8:
            forms["trkNumPixelHits"] = 0*shape
            forms["trkNumTrkLayers"] = 0*shape
        if type_id == 3:
            forms["vx"] = forms["innerVx"]
            forms["vy"] = forms["innerVy"]
            forms["vz"] = forms["innerVz"]
        if type_id == 4:
            forms["lostHits"] = 999*shape
        return vector.zip(forms)

    def make_constituent(self, consts, type_ids, name, fields):
        """Return array of particles of given type_ids, name, and only specified fields"""
        # OR of one mask per type: ak.any over a generator of masks gives the
        # same result but builds it event by event in python
        is_relevant = consts.part_type == type_ids[0]
        for type_id in type_ids[1:]:
            is_relevant = is_relevant | (consts.part_type == type_id)
        relevant_consts = consts[is_relevant]
        forms = {f: relevant_consts.__getattr__(f) for f in fields}
        return ak.zip(forms, with_name=name, behavior=nanoaod.behavior)

    def build_lepton_jets(self, objs, lj_reco):
        """Reconstruct lepton jets according to defintion given by lj_reco"""

        # Use electron/muon/photon/dsamuon collections with a custom distance parameter
        collections = ["muons", "dsaMuons", "electrons", "photons"]
        fields = [objs[c].fields for c in collections]

        unsafe_fields = ['muonIdxG','dsaIdxG','matched_muons','matched_dsa_muons','good_matched_muons','good_matched_dsa_muons']

        all_fields = list(set().union(*fields))
        for field in unsafe_fields:
            try:
                all_fields.remove(field)
            except ValueError:
                continue

        muon_inputs = self.make_vector(objs, "muons", all_fields,  type_id=3)
        dsa_inputs = self.make_vector(objs, "dsaMuons", all_fields, type_id=8, mass=0.106)
        ele_inputs = self.make_vector(objs, "electrons", all_fields, type_id=2)
        photon_inputs = self.make_vector(objs, "photons", all_fields, type_id=4)
        lj_inputs = ak.concatenate([muon_inputs, dsa_inputs, ele_inputs, photon_inputs], axis=-1)

        distance_param = abs(lj_reco)
        jet_def = fastjet.JetDefinition(fastjet.antikt_algorithm, distance_param)
        cluster = fastjet.ClusterSequence(lj_inputs, jet_def)
        jets = cluster.inclusive_jets()

        # turn lepton jets back into LorentzVectors that match existing structures
        ljs = ak.zip(
            {"x": jets.x,
             "y": jets.y,
             "z": jets.z,
             "t": jets.t},
            with_name="LorentzVector",
            behavior=nanoaod.behavior
        )

        # add fields to access LJ constituents
        consts = cluster.constituents()
        common_fields = list(set(fields[0]).intersection(*fields[1:]))
        ljs["constituents"] = self.make_constituent(consts, [2, 3, 4, 8], "PtEtaPhiMCollection", common_fields)


    ######
        ## FIX ME! Won't be able to access the dsaMuon matches from the LJ constituent muon, and vice versa
        ## (can only access it from the original muon collection in objects)

        objs["dsaMuons"]["mass"] = ak.full_like(objs["dsaMuons"].pt, 0.105712890625)

        safe_pf_fields = list(objs["muons"].fields) + ["vx", "vy", "vz"]
        safe_dsa_fields = list(objs["dsaMuons"].fields) +  ["trkNumPixelHits","trkNumTrkLayers" ]

        for field in unsafe_fields:
            if field in safe_pf_fields:
                safe_pf_fields.remove(field)
            if field in safe_dsa_fields:
                safe_dsa_fields.remove(field)

        extra_muon_fields =  ["trkNumPixelHits","trkNumTrkLayers", "vx", "vy", "vz" ]
        muon_fields = list(set(safe_pf_fields).intersection(safe_dsa_fields)) + extra_muon_fields
       

        ljs["muons"] = self.make_constituent(consts, [3, 8], "Muon", muon_fields)
        ljs["pfMuons"] = self.make_constituent(consts, [3], "Muon", safe_pf_fields)
        ljs["dsaMuons"] = self.make_constituent(consts, [8], "DSAMuon", safe_dsa_fields)
    ######
        extra_egamma_fields  = ["lostHits"]
        safe_electron_fields = list(objs["electrons"].fields)
        safe_photon_fields = list(objs["photons"].fields)
        egamma_fields  =  list(set(safe_electron_fields).intersection(safe_photon_fields)) + extra_egamma_fields
        ljs ["egamma"]  = self.make_constituent(consts, [2, 4], "Egamma", egamma_fields)
        ljs["electrons"] = self.make_constituent(consts, [2], "Electron",safe_electron_fields )
        ljs["photons"] = self.make_constituent(consts, [4], "Photon", safe_photon_fields)

        # define LJ-level quantities

        # number of constituents
        ljs["pfMu_n"] = ak.num(ljs.pfMuons, axis=-1)
        ljs["dsaMu_n"] = ak.num(ljs.dsaMuons, axis=-1)
        ljs["muon_n"] = ak.num(ljs.muons, axis=-1)
        ljs["electron_n"] = ak.num(ljs.electrons, axis=-1)
        ljs["photon_n"] = ak.num(ljs.photons, axis=-1)

        # dRSpread (the maximum dR betwen any pair of constituents in each lepton jet)
        # a) for each constituent, find the dR between it and all other constituents in the same LJ
        # b) flatten that into a list of dRs per LJ
        # c) and then take the maximum dR per LJ, leaving us with a single value per LJ
        ljs["dRSpread"] = ak.max(ak.flatten(
            ljs["constituents"].metric_table(ljs["constituents"], axis=2), axis=-1), axis=-1)
        ljs["vxSpread_dsa"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["dsaMuons"].metric_table(ljs["dsaMuons"], axis=2, metric = utilities.vx_diff), axis=-1), axis=-1), 0)
        ljs["vySpread_dsa"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["dsaMuons"].metric_table(ljs["dsaMuons"], axis=2, metric = utilities.vy_diff), axis=-1), axis=-1), 0)
        ljs["vzSpread_dsa"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["dsaMuons"].metric_table(ljs["dsaMuons"], axis=2, metric = utilities.vz_diff), axis=-1), axis=-1), 0)
        ljs["dxySpread_dsa"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["dsaMuons"].metric_table(ljs["dsaMuons"], axis=2, metric = utilities.dxy_diff), axis=-1), axis=-1), 0)
        ljs["dzSpread_dsa"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["dsaMuons"].metric_table(ljs["dsaMuons"], axis=2, metric = utilities.dz_diff), axis=-1), axis=-1), 0)
        ljs["vxySpread_dsa"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["dsaMuons"].metric_table(ljs["dsaMuons"], axis=2, metric = utilities.vxy_diff), axis=-1), axis=-1), 0)
        ljs["vyzSpread_dsa"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["dsaMuons"].metric_table(ljs["dsaMuons"], axis=2, metric = utilities.vyz_diff), axis=-1), axis=-1), 0)
        ljs["vzxSpread_dsa"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["dsaMuons"].metric_table(ljs["dsaMuons"], axis=2, metric = utilities.vzx_diff), axis=-1), axis=-1), 0)
        ljs["v3dSpread_dsa"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["dsaMuons"].metric_table(ljs["dsaMuons"], axis=2, metric = utilities.v3d_diff), axis=-1), axis=-1), 0)
        
        ljs["vxSpread_pf"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["pfMuons"].metric_table(ljs["pfMuons"], axis=2, metric = utilities.vx_diff), axis=-1), axis=-1), 0)
        ljs["vySpread_pf"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["pfMuons"].metric_table(ljs["pfMuons"], axis=2, metric = utilities.vy_diff), axis=-1), axis=-1), 0)
        ljs["vzSpread_pf"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["pfMuons"].metric_table(ljs["pfMuons"], axis=2, metric = utilities.vz_diff), axis=-1), axis=-1), 0)
        ljs["dxySpread_pf"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["pfMuons"].metric_table(ljs["pfMuons"], axis=2, metric = utilities.dxy_diff), axis=-1), axis=-1), 0)
        ljs["dzSpread_pf"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["pfMuons"].metric_table(ljs["pfMuons"], axis=2, metric = utilities.dz_diff), axis=-1), axis=-1), 0)
        ljs["vxySpread_pf"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["pfMuons"].metric_table(ljs["pfMuons"], axis=2, metric = utilities.vxy_diff), axis=-1), axis=-1), 0)
        ljs["vyzSpread_pf"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["pfMuons"].metric_table(ljs["pfMuons"], axis=2, metric = utilities.vyz_diff), axis=-1), axis=-1), 0)
        ljs["vzxSpread_pf"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["pfMuons"].metric_table(ljs["pfMuons"], axis=2, metric = utilities.vzx_diff), axis=-1), axis=-1), 0)
        ljs["v3dSpread_pf"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["pfMuons"].metric_table(ljs["pfMuons"], axis=2, metric = utilities.v3d_diff), axis=-1), axis=-1), 0)
        ljs["dzVzdiff_pf"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["pfMuons"].metric_table(ljs["pfMuons"], axis=2, metric = utilities.vz_diff_minus_dz_diff), axis=-1), axis=-1), 0)

        ljs["dxySpread_ele"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["electrons"].metric_table(ljs["electrons"], axis=2, metric = utilities.dxy_diff), axis=-1), axis=-1), 0)
        ljs["dzSpread_ele"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["electrons"].metric_table(ljs["electrons"], axis=2, metric = utilities.dz_diff), axis=-1), axis=-1), 0)

        ljs["vxSpread_mu"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["muons"].metric_table(ljs["muons"], axis=2, metric = utilities.vx_diff), axis=-1), axis=-1), 0)
        ljs["vySpread_mu"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["muons"].metric_table(ljs["muons"], axis=2, metric = utilities.vy_diff), axis=-1), axis=-1), 0)
        ljs["vzSpread_mu"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["muons"].metric_table(ljs["muons"], axis=2, metric = utilities.vz_diff), axis=-1), axis=-1), 0)
        ljs["dxySpread_mu"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["muons"].metric_table(ljs["muons"], axis=2, metric = utilities.dxy_diff), axis=-1), axis=-1), 0)
        ljs["dzSpread_mu"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["muons"].metric_table(ljs["muons"], axis=2, metric = utilities.dz_diff), axis=-1), axis=-1), 0)
        ljs["vxySpread_mu"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["muons"].metric_table(ljs["muons"], axis=2, metric = utilities.vxy_diff), axis=-1), axis=-1), 0)
        ljs["vyzSpread_mu"] =ak.fill_none(ak.max(ak.flatten(
            ljs["muons"].metric_table(ljs["muons"], axis=2, metric = utilities.vyz_diff), axis=-1), axis=-1), 0)
        ljs["vzxSpread_mu"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["muons"].metric_table(ljs["muons"], axis=2, metric = utilities.vzx_diff), axis=-1), axis=-1), 0)
        ljs["v3dSpread_mu"] =  ak.fill_none(ak.max(ak.flatten(
            ljs["muons"].metric_table(ljs["muons"], axis=2, metric = utilities.v3d_diff), axis=-1), axis=-1), 0)

        # LJ isolation
        ljs["matched_jet"] = ljs.nearest(objs["jets"], threshold=0.4)       
        ljs["lepton_fraction"] =  ljs["matched_jet"].chEmEF + ljs["matched_jet"].neEmEF + ljs["matched_jet"].muEF
        ljs["isolation"] = ak.fill_none((ljs["matched_jet"].energy / ljs.energy) * (1 - (ljs["lepton_fraction"])), 0)
        ljs["dR_matched_jet"] = ljs.delta_r(ljs["matched_jet"])

        # best within-LJ dimuon-vertex fit quality. -1 = no stored vertex whose
        # both legs are constituents of this LJ; -1 FAILS the keep-cuts by
        # design, the opposite convention to the *Spread_* variables, which
        # fill 0 (= passes) when a muon category is absent. The vertex tables
        # only exist in LLPNanoAOD inputs; unless ALL THREE resolved, vtx_chi2
        # is NaN and every vtx_chi2 cut (keep and inverse alike) selects
        # nothing -- with only a subset of tables, LJs of the missing category
        # would get -1 ("no vertex") and silently migrate into the
        # inverse-cut region. See sidm/tools/lj_vertex_chi2.py.
        vtx_table_names = [("dsaMuonVertex", "dsa"), ("patMuonVertex", "pat"),
                           ("patDsaMuonVertex", "mix")]
        vtx_tables = [(objs[n], k) for n, k in vtx_table_names if n in objs]
        if not self.vtx_chi2_needed:
            pass  # nothing requested reads vtx_chi2 (see __init__), so the LJs get no such field
        elif len(vtx_tables) == len(vtx_table_names):
            ljs["vtx_chi2"] = lj_best_vertex_chi2(
                ljs.pfMuons.idx, ljs.dsaMuons.idx, vtx_tables)
        else:
            missing = [n for n, _ in vtx_table_names if n not in objs]
            print(f"Warning: vtx_chi2 disabled: missing vertex table(s) {missing}. "
                  "Every vtx_chi2 cut will select nothing.")
            ljs["vtx_chi2"] = ak.full_like(ljs.pt, np.nan)

        # todo: add LJ displacement

        # pt order the new LJs
        ljs = self.order(ljs)
        ljs = ak.with_field(ljs, ak.local_index(ljs.pt), "idx")

        # return the new LJ collection
        return ljs

    def needs_vtx_chi2_inputs(self):
        """True if a requested channel has a cut whose name contains vtx_chi2, or a requested
        histogram is in vtx_chi2_or_raw_dsa_hists. Cuts are recognized by name only, so a cut
        that reads vtx_chi2 must have "vtx_chi2" in its name."""
        selection_menu = utilities.load_yaml(f"{BASE_DIR}/{self.selections_cfg}")
        for channel in self.channel_names:
            cuts = selection_menu.get(channel, {})
            if any("vtx_chi2" in str(cut) for cut in utilities.flatten(cuts)):
                return True
        hist_menu = utilities.load_yaml(f"{BASE_DIR}/{self.histograms_cfg}")
        for collection in self.hist_collection_names:
            if set(utilities.flatten(hist_menu.get(collection, []))) & vtx_chi2_or_raw_dsa_hists:
                return True
        return False

    def needs_probe_inputs(self):
        """True if a requested channel has a cut whose name contains "probe", or a requested
        histogram is in probe_hists: the lepton-jet control samples, whose probes are found in
        the uncut photon and muon collections (objects.on_demand_probe_objs)."""
        selection_menu = utilities.load_yaml(f"{BASE_DIR}/{self.selections_cfg}")
        for channel in self.channel_names:
            cuts = selection_menu.get(channel, {})
            if any("probe" in str(cut) for cut in utilities.flatten(cuts)):
                return True
        hist_menu = utilities.load_yaml(f"{BASE_DIR}/{self.histograms_cfg}")
        for collection in self.hist_collection_names:
            if set(utilities.flatten(hist_menu.get(collection, []))) & probe_hists:
                return True
        return False

    def select_lepton_jets(self, objs, cuts, is_data, *, built_from=None):
        """Apply LJ cuts and select the pair, optionally recording collection sources.

        This stage also accepts in-memory reconstructed jets, independently of
        NanoEvents input, weights and event selection.
        """
        sel_objs = selection.JaggedSelection(cuts["lj"], self.verbose).apply_obj_cuts(objs)
        post_objects = self.postLj_objs if is_data else {**self.postLj_objs, **self.postLj_objs_MC}
        for name, definition in post_objects.items():
            if built_from is None:
                sel_objs[name] = definition(sel_objs)
            else:
                recorder = selection.CollectionRecorder(sel_objs)
                sel_objs[name] = definition(recorder)
                built_from[name] = recorder.looked_up
        sel_objs = selection.JaggedSelection(cuts["postLj_obj"], self.verbose).apply_obj_cuts(sel_objs)
        if built_from is None:
            return add_lj_candidates(sel_objs)

        recorder = selection.CollectionRecorder(sel_objs)
        selected = add_lj_candidates(recorder)
        built_from["candidate_ljs"] = recorder.looked_up
        built_from["candidate_mu_ljs"] = {"candidate_ljs"}
        built_from["candidate_egm_ljs"] = {"candidate_ljs"}
        return selected

    def build_cuts(self):
        """ Make list of pre-lj object, lj, post-lj obj, and event cuts per channel"""

        selection_menu = utilities.load_yaml(f"{BASE_DIR}/{self.selections_cfg}")

        ch_cuts = {}

        for channel in self.channel_names:
            ch_cuts[channel] = {}
            ch_cuts[channel]["obj"] = {}
            ch_cuts[channel]["preLj_obj"] = {}
            ch_cuts[channel]["lj"] = {}
            ch_cuts[channel]["postLj_obj"] = {}
            ch_cuts[channel]["evt"] = {}

            cuts = selection_menu[channel]
            for obj, obj_cuts in cuts["obj_cuts"].items():
                if obj not in ch_cuts[channel]["obj"]:
                    ch_cuts[channel]["obj"][obj] = []
                ch_cuts[channel]["obj"][obj] = utilities.flatten(obj_cuts)

            if "preLj_obj_cuts" in cuts:
                for obj, obj_cuts in cuts["preLj_obj_cuts"].items():
                    ch_cuts[channel]["preLj_obj"][obj] = utilities.flatten(obj_cuts)

            if "postLj_obj_cuts" in cuts:
                for obj, obj_cuts in cuts["postLj_obj_cuts"].items():
                    if obj == "ljs":
                        ch_cuts[channel]["lj"][obj] = utilities.flatten(obj_cuts)
                    else:
                        ch_cuts[channel]["postLj_obj"][obj] = utilities.flatten(obj_cuts)

            if "evt_cuts" in cuts:
                ch_cuts[channel]["evt"] = utilities.flatten(cuts["evt_cuts"])

        return ch_cuts

    def build_histograms(self):
        """Create dictionary of Histogram objects"""
        hist_menu = utilities.load_yaml(f"{BASE_DIR}/{self.histograms_cfg}")
        systematics = ["nominal"] + self.weight_categories if self.syst_hists else None
        # build dictionary and create hist.Hist objects
        hists = {}
        for collection in self.hist_collection_names:
            collection = utilities.flatten(hist_menu[collection])
            for hist_name in collection:
                hists[hist_name] = copy.deepcopy(hist_defs[hist_name])
                # Add lj_reco axis only when more than one reco is run
                lj_reco_names = self.lj_reco_choices if len(self.lj_reco_choices) > 1 else None
                hists[hist_name].make_hist(hist_name, self.channel_names, lj_reco_names,
                                           systematics=systematics)
        return hists

    def order(self, obj):
        """Explicitly order objects"""
        # pt order objects with a pt attribute
        if hasattr(obj, "pt"):
            obj = obj[ak.argsort(obj.pt, ascending=False)]
        # fixme: would be good to explicitly order other objects as well
        return obj

    def postprocess(self, accumulator):
        """Modify accumulator after process has run on all chunks"""
        # scale cutflow and hists according to lumi*xs*gen_filter_eff
        for sample, output in accumulator.items():
            if len(output["metadata"]["is_data"]) != 1 or len(output["metadata"]["year"]) != 1:
                print(f"WARNING: {sample} has more than one value for is_data or year. Not scaling histograms or cutflows.")
                continue

            if list(output["metadata"]["is_data"])[0]:
                print(f"{sample} is data. Not scaling histograms or cutflows.")
                continue

            productions = output["metadata"].get("production", {None})
            production = next(iter(productions)) if len(productions) == 1 else None
            gen_filter_eff = utilities.get_gen_filter_eff(sample, production)
            print(f"{sample} is simulation. Scaling histograms or cutflows according to "
                  f"lumi*xs*gen_filter_eff (gen_filter_eff = {gen_filter_eff:.4g}, "
                  f"production {production}).")
            # set_accumulator, like year/is_data, so a merge of chunks keeps one value
            accumulator[sample]["metadata"]["gen_filter_eff"] = processor.set_accumulator([gen_filter_eff])
            year = list(output["metadata"]["year"])[0]
            sum_weights = output["metadata"]["scaled_sum_weights"]
            lumixs_weight = utilities.get_lumixs_weight(sample, year, sum_weights, production)
            for name in output["cutflow"]:
                accumulator[sample]["cutflow"][name].scale(lumixs_weight)
            if not self.unweighted_hist:
                for name in output["hists"]:
                    accumulator[sample]["hists"][name] *= lumixs_weight
