"""AN helpers consolidated into static, isolated calculation/plot sections.

Original module APIs are exposed by namespace bindings. No deleted helper is
loaded, and candidate variants contain ordinary Python functions, not runtime
source compilation. Data observation guards remain in the original algorithms.
"""

from importlib import import_module as _an_import_module
from pathlib import Path as _an_Path
import ast as _an_ast
from contextlib import contextmanager as _an_contextmanager
from contextvars import ContextVar as _an_ContextVar
from functools import lru_cache as _an_lru_cache
import os as _an_os


_AN_01_INPUT_ROOT = _an_ContextVar("abcd_an_01_input_root", default=None)


@_an_lru_cache(maxsize=1)
def _an_reference_root():
    """Restore the archived comparison inputs into a checkout-local, Git-ignored cache."""
    import hashlib
    import tarfile
    from tempfile import TemporaryDirectory

    archive = _an_Path(__file__).resolve().with_name("abcd_an_reference.tar.xz")
    with archive.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
        root = archive.parent / ".cache" / "abcd_an_reference" / digest
        root.mkdir(parents=True, exist_ok=True)
        stream.seek(0)
        with tarfile.open(fileobj=stream, mode="r|xz") as records, TemporaryDirectory(dir=root) as staging:
            pending = _an_Path(staging) / "member"
            for record in records:
                relative = _an_Path(record.name)
                if not record.isfile() or relative.is_absolute() or ".." in relative.parts:
                    raise ValueError(f"Unexpected reference archive member: {record.name}")
                target = root / relative
                if not target.resolve().is_relative_to(root):
                    raise ValueError(f"Reference path escapes the cache: {target}")
                with records.extractfile(record) as source:
                    data = source.read()
                if target.is_file() and target.read_bytes() == data:
                    continue
                target.parent.mkdir(parents=True, exist_ok=True)
                # Concurrent kernels may restore the same member. Publish only complete files.
                pending.write_bytes(data)
                pending.replace(target)
    return root


def _an_01_reference_dir():
    return _an_reference_root() / "01_2MU2E_AN_reference"


def an_vertex_reference_dir():
    """Return the event, vertex and geometry inputs used by notebook 02."""
    return _an_reference_root() / "02_2MU2E_AN_reference"


@_an_contextmanager
def _an_01_input_root(input_root=None):
    """Use one production studies directory for this report invocation."""
    default = _an_Path(__file__).resolve().parents[1]
    root = _an_Path(input_root or _an_os.environ.get("SIDM_INPUT_ROOT") or default)
    token = _AN_01_INPUT_ROOT.set(root.expanduser().resolve())
    try:
        yield _AN_01_INPUT_ROOT.get()
    finally:
        _AN_01_INPUT_ROOT.reset(token)


def _an_01_production_path(recorded_path):
    """Resolve a production artifact using its original studies-relative path."""
    root = _AN_01_INPUT_ROOT.get()
    if root is None:
        default = _an_Path(__file__).resolve().parents[1]
        root = _an_Path(_an_os.environ.get("SIDM_INPUT_ROOT") or default).expanduser().resolve()
    path = _an_Path(recorded_path)
    if path.is_absolute():
        if path.is_relative_to(root):
            return path
        for parent in path.parents:
            if parent.name == "studies" and parent.parent.name == "sidm":
                return root / path.relative_to(parent)
        raise ValueError(f"Cannot locate the sidm/studies prefix in the recorded path {path}")
    if path.parts[:2] == ("sidm", "studies"):
        path = path.relative_to("sidm/studies")
    elif path.parts[:1] == ("studies",):
        path = path.relative_to("studies")
    return root / path


def _an_4mu_reference_dir():
    """Directory containing the archived 4μ selections and released observations."""
    return _an_reference_root() / "4mu_reference" / "ABCD_finalize"


def _an_4mu_calculation_sha256():
    """Fingerprint the shared implementation for 03/04 and its downstream readers."""
    import hashlib
    import inspect
    import json

    source = _an_Path(__file__).read_text()
    digest = hashlib.sha256()
    for helper in (_ANNamespace, _an_module, _an_get, _an_logical_tree, _an_01_input_root,
                   _an_01_production_path, _an_reference_root, _an_4mu_reference_dir, _an_4mu_settings,
                   _an_4mu_historical_path):
        digest.update(inspect.getsource(helper).encode())
    for module in ("abcd_an_common", "abcd_an_4mu", "abcd_an_4mu_mass"):
        start = f"\n# BEGIN AN MODULE: {module}\n"
        end = f"\n# END AN MODULE: {module}\n"
        section = source.split(start, 1)[1].split(end, 1)[0]
        digest.update(section.encode())
        digest.update(json.dumps(_AN_NAMESPACES[module]._bindings, sort_keys=True).encode())
    return digest.hexdigest()


def _an_4mu_settings():
    import json

    source = _an_4mu_reference_dir() / "04_4mu_VR2_summary_outputs" / "manifest.json"
    settings = json.loads(source.read_text())["settings"]
    for key in ("bkg_dir", "signal_dir", "data_dir"):
        settings[key] = str(_an_01_production_path(settings[key]))
    return settings


def _an_4mu_historical_path(directory, recorded_path):
    """Locate an archived path while retaining its original subdirectory."""
    parts = _an_Path(recorded_path).parts
    if "ABCD_finalize" in parts:
        return directory.joinpath(*parts[parts.index("ABCD_finalize") + 1:])
    path = _an_Path(recorded_path)
    if path.is_absolute():
        raise ValueError(f"Missing ABCD_finalize component in archived path: {path}")
    return directory / path


def _an_01_data_manifest(source_dir):
    """Index the 68 historical data records by their relocated production paths."""
    import pandas as pd

    manifest = pd.read_csv(source_dir.parent / "03_2mu2e_VR2_summary_outputs" / "input_manifest.csv")
    data = manifest.loc[manifest.source.eq("DATA selected VR candidates")].copy()
    data["path"] = data["path"].map(lambda path: str(_an_01_production_path(path)))
    return data.set_index("path", verify_integrity=True)


class _ANNamespace:
    """Expose an original AN API backed by statically isolated globals."""
    __slots__ = ('_module', '_bindings', '_name')

    def __init__(self, module, bindings, name):
        object.__setattr__(self, '_module', module)
        object.__setattr__(self, '_bindings', bindings)
        object.__setattr__(self, '_name', name)

    def __getattr__(self, name):
        module = _an_import_module(self._module)
        if name in ('__file__', '__name__'):
            return getattr(module, name)
        target = self._bindings.get(name)
        if target is None:
            raise AttributeError(name)
        return getattr(module, target)

    def __setattr__(self, name, value):
        target = self._bindings.get(name)
        if target is None:
            raise AttributeError(name)
        setattr(_an_import_module(self._module), target, value)


def _an_module(name):
    return _AN_NAMESPACES[name]


def _an_get(name, attribute):
    return getattr(_AN_NAMESPACES[name], attribute)


def _an_logical_tree(name):
    """Inspect the actual static section using the original global spellings."""
    namespace = _AN_NAMESPACES[name]
    source = _an_Path(namespace.__file__).read_text()
    begin, end = '# BEGIN AN MODULE: '+name+'\n', '# END AN MODULE: '+name+'\n'
    section = source.split(begin, 1)[1].split(end, 1)[0]
    reverse = {new: old for old, new in namespace._bindings.items()}

    class Restore(_an_ast.NodeTransformer):
        def visit_Name(self, node):
            node.id = reverse.get(node.id, node.id)
            return node

        def visit_Global(self, node):
            node.names = [reverse.get(x, x) for x in node.names]
            return node

        def visit_FunctionDef(self, node):
            node.name = reverse.get(node.name, node.name)
            return self.generic_visit(node)

        visit_AsyncFunctionDef = visit_FunctionDef
        visit_ClassDef = visit_FunctionDef

        def visit_Import(self, node):
            for alias in node.names:
                if alias.asname in reverse:
                    old = reverse[alias.asname]
                    alias.asname = None if old == alias.name.split('.')[0] else old
            return node

        def visit_ImportFrom(self, node):
            for alias in node.names:
                if alias.asname in reverse:
                    old = reverse[alias.asname]
                    alias.asname = None if old == alias.name else old
            return node

        def visit_Assign(self, node):
            if len(node.targets) == 1:
                targets = node.targets[0].elts if isinstance(node.targets[0], _an_ast.Tuple) else [node.targets[0]]
                values = node.value.elts if isinstance(node.value, _an_ast.Tuple) else [node.value]
                if len(targets) == len(values) and all(isinstance(t, _an_ast.Name) for t in targets):
                    if all(isinstance(v, _an_ast.Call) and isinstance(v.func, _an_ast.Name)
                           and v.func.id == '_an_get' for v in values):
                        modules = [v.args[0].value for v in values]
                        if len(set(modules)) == 1:
                            aliases = []
                            for target, value in zip(targets, values):
                                old, original = reverse.get(target.id, target.id), value.args[1].value
                                aliases.append(_an_ast.alias(name=original, asname=None if old == original else old))
                            return _an_ast.ImportFrom(module=modules[0], names=aliases, level=0)
                    if len(values) == 1 and isinstance(values[0], _an_ast.Call) and isinstance(values[0].func, _an_ast.Name) and values[0].func.id == '_an_module':
                        original = values[0].args[0].value
                        old = reverse.get(targets[0].id, targets[0].id)
                        return _an_ast.Import(names=[_an_ast.alias(name=original, asname=None if old == original else old)])
            return self.generic_visit(node)

    return _an_ast.fix_missing_locations(Restore().visit(_an_ast.parse(section)))

_AN_NAMESPACES = {}
_AN_NAMESPACES['abcd_4mu_loose_displacement'] = _ANNamespace('abcd_an_common', {'CACHE_VERSION': 'an_4mu_loose_displacement_CACHE_VERSION', 'FINALIZE_DIR': 'an_4mu_loose_displacement_FINALIZE_DIR', 'OUTPUT_NAME': 'an_4mu_loose_displacement_OUTPUT_NAME', 'Path': 'an_4mu_loose_displacement_Path', 'REGIONS': 'an_4mu_loose_displacement_REGIONS', 'SIDM_DIR': 'an_4mu_loose_displacement_SIDM_DIR', 'STATES': 'an_4mu_loose_displacement_STATES', '_load_moments': 'an_4mu_loose_displacement__load_moments', '_model_gate': 'an_4mu_loose_displacement__model_gate', '_model_parameters': 'an_4mu_loose_displacement__model_parameters', '_project_moments': 'an_4mu_loose_displacement__project_moments', '_window_tables': 'an_4mu_loose_displacement__window_tables', 'build_study': 'an_4mu_loose_displacement_build_study', 'common': 'an_4mu_loose_displacement_common', 'folder': 'an_4mu_loose_displacement_folder', 'gc': 'an_4mu_loose_displacement_gc', 'hashlib': 'an_4mu_loose_displacement_hashlib', 'json': 'an_4mu_loose_displacement_json', 'lab_ctau': 'an_4mu_loose_displacement_lab_ctau', 'np': 'an_4mu_loose_displacement_np', 'pd': 'an_4mu_loose_displacement_pd', 'pickle': 'an_4mu_loose_displacement_pickle', 'sys': 'an_4mu_loose_displacement_sys', 'yaml': 'an_4mu_loose_displacement_yaml'}, 'abcd_4mu_loose_displacement')
_AN_NAMESPACES['abcd_4mu_loose_displacement_data'] = _ANNamespace('abcd_an_common', {'CACHE_VERSION': 'an_4mu_loose_displacement_data_CACHE_VERSION', 'DATA_FIELDS': 'an_4mu_loose_displacement_data_DATA_FIELDS', 'MASS_EDGES': 'an_4mu_loose_displacement_data_MASS_EDGES', 'Path': 'an_4mu_loose_displacement_data_Path', 'REGIONS': 'an_4mu_loose_displacement_data_REGIONS', 'STATES': 'an_4mu_loose_displacement_data_STATES', '_assert_protected_slice': 'an_4mu_loose_displacement_data__assert_protected_slice', '_data_histogram': 'an_4mu_loose_displacement_data__data_histogram', '_data_inputs': 'an_4mu_loose_displacement_data__data_inputs', '_decisions': 'an_4mu_loose_displacement_data__decisions', '_mass_key': 'an_4mu_loose_displacement_data__mass_key', '_read_approved': 'an_4mu_loose_displacement_data__read_approved', '_safe_window': 'an_4mu_loose_displacement_data__safe_window', '_selection': 'an_4mu_loose_displacement_data__selection', '_statistics': 'an_4mu_loose_displacement_data__statistics', '_validate_gates': 'an_4mu_loose_displacement_data__validate_gates', '_validate_result': 'an_4mu_loose_displacement_data__validate_result', 'build_data_study': 'an_4mu_loose_displacement_data_build_data_study', 'common': 'an_4mu_loose_displacement_data_common', 'gc': 'an_4mu_loose_displacement_data_gc', 'hashlib': 'an_4mu_loose_displacement_data_hashlib', 'json': 'an_4mu_loose_displacement_data_json', 'mc': 'an_4mu_loose_displacement_data_mc', 'np': 'an_4mu_loose_displacement_data_np', 'pd': 'an_4mu_loose_displacement_data_pd', 'pickle': 'an_4mu_loose_displacement_data_pickle'}, 'abcd_4mu_loose_displacement_data')
_AN_NAMESPACES['abcd_4mu_loose_displacement_plots'] = _ANNamespace('abcd_an_plots', {'COMPRESSED_TABLES': 'an_4mu_loose_displacement_plots_COMPRESSED_TABLES', 'FAMILIES': 'an_4mu_loose_displacement_plots_FAMILIES', 'FIGURE_KEY': 'an_4mu_loose_displacement_plots_FIGURE_KEY', 'LOOSE_FIGURES': 'an_4mu_loose_displacement_plots_LOOSE_FIGURES', 'Line2D': 'an_4mu_loose_displacement_plots_Line2D', 'OUTPUT_NAME': 'an_4mu_loose_displacement_plots_OUTPUT_NAME', 'OWNED_FIGURES': 'an_4mu_loose_displacement_plots_OWNED_FIGURES', 'PLANES': 'an_4mu_loose_displacement_plots_PLANES', 'Patch': 'an_4mu_loose_displacement_plots_Patch', 'Path': 'an_4mu_loose_displacement_plots_Path', 'REGIONS': 'an_4mu_loose_displacement_plots_REGIONS', 'STATUS_COLORS': 'an_4mu_loose_displacement_plots_STATUS_COLORS', 'STATUS_LABELS': 'an_4mu_loose_displacement_plots_STATUS_LABELS', '_catalog_entry': 'an_4mu_loose_displacement_plots__catalog_entry', '_companion_baseline_figure': 'an_4mu_loose_displacement_plots__companion_baseline_figure', '_empty_comparison_figure': 'an_4mu_loose_displacement_plots__empty_comparison_figure', '_figure44': 'an_4mu_loose_displacement_plots__figure44', '_file_record': 'an_4mu_loose_displacement_plots__file_record', '_four_scope_composition': 'an_4mu_loose_displacement_plots__four_scope_composition', '_gate_aliases': 'an_4mu_loose_displacement_plots__gate_aliases', '_json_value': 'an_4mu_loose_displacement_plots__json_value', '_log_vr_data_figure': 'an_4mu_loose_displacement_plots__log_vr_data_figure', '_loose_spec': 'an_4mu_loose_displacement_plots__loose_spec', '_mass_figure': 'an_4mu_loose_displacement_plots__mass_figure', '_mass_reading_legend': 'an_4mu_loose_displacement_plots__mass_reading_legend', '_mass_upper_aliases': 'an_4mu_loose_displacement_plots__mass_upper_aliases', '_nominal_count_figure': 'an_4mu_loose_displacement_plots__nominal_count_figure', '_nominal_plot_tables': 'an_4mu_loose_displacement_plots__nominal_plot_tables', '_nominal_signal_yield_figure': 'an_4mu_loose_displacement_plots__nominal_signal_yield_figure', '_nominal_simple_contamination': 'an_4mu_loose_displacement_plots__nominal_simple_contamination', '_nov06_axis': 'an_4mu_loose_displacement_plots__nov06_axis', '_or_legend': 'an_4mu_loose_displacement_plots__or_legend', '_or_window_status': 'an_4mu_loose_displacement_plots__or_window_status', '_source_record': 'an_4mu_loose_displacement_plots__source_record', '_table': 'an_4mu_loose_displacement_plots__table', '_uniform_vr_ratio_range': 'an_4mu_loose_displacement_plots__uniform_vr_ratio_range', '_update_status_map': 'an_4mu_loose_displacement_plots__update_status_map', '_update_upper_reference': 'an_4mu_loose_displacement_plots__update_upper_reference', 'build_figures': 'an_4mu_loose_displacement_plots_build_figures', 'datetime': 'an_4mu_loose_displacement_plots_datetime', 'gzip': 'an_4mu_loose_displacement_plots_gzip', 'hashlib': 'an_4mu_loose_displacement_plots_hashlib', 'io': 'an_4mu_loose_displacement_plots_io', 'json': 'an_4mu_loose_displacement_plots_json', 'np': 'an_4mu_loose_displacement_plots_np', 'pd': 'an_4mu_loose_displacement_plots_pd', 'plt': 'an_4mu_loose_displacement_plots_plt', 'save_report': 'an_4mu_loose_displacement_plots_save_report', 'show_saved_figure': 'an_4mu_loose_displacement_plots_show_saved_figure', 'timezone': 'an_4mu_loose_displacement_plots_timezone', 'warnings': 'an_4mu_loose_displacement_plots_warnings'}, 'abcd_4mu_loose_displacement_plots')
_AN_NAMESPACES['abcd_4mu_loose_displacement_report'] = _ANNamespace('abcd_an_common', {'COMMON_ISO_GRID': 'an_4mu_loose_displacement_report_COMMON_ISO_GRID', 'COMMON_PHI_GRID': 'an_4mu_loose_displacement_report_COMMON_PHI_GRID', 'CURRENT_SPECS': 'an_4mu_loose_displacement_report_CURRENT_SPECS', 'PRIMARY_WINDOWS': 'an_4mu_loose_displacement_report_PRIMARY_WINDOWS', 'Path': 'an_4mu_loose_displacement_report_Path', 'REGIONS': 'an_4mu_loose_displacement_report_REGIONS', 'SPEC': 'an_4mu_loose_displacement_report_SPEC', 'STATES': 'an_4mu_loose_displacement_report_STATES', 'STAT_FIELDS': 'an_4mu_loose_displacement_report_STAT_FIELDS', 'X_EDGES': 'an_4mu_loose_displacement_report_X_EDGES', 'Y_EDGES': 'an_4mu_loose_displacement_report_Y_EDGES', '_angular_acceptance': 'an_4mu_loose_displacement_report__angular_acceptance', '_assert_nominal_A_disjoint': 'an_4mu_loose_displacement_report__assert_nominal_A_disjoint', '_bin_geometry': 'an_4mu_loose_displacement_report__bin_geometry', '_bound_mask': 'an_4mu_loose_displacement_report__bound_mask', '_common_mc': 'an_4mu_loose_displacement_report__common_mc', '_common_points': 'an_4mu_loose_displacement_report__common_points', '_compact_regions': 'an_4mu_loose_displacement_report__compact_regions', '_companion_baseline_table': 'an_4mu_loose_displacement_report__companion_baseline_table', '_current_closure': 'an_4mu_loose_displacement_report__current_closure', '_current_tables': 'an_4mu_loose_displacement_report__current_tables', '_evaluate': 'an_4mu_loose_displacement_report__evaluate', '_fingerprint': 'an_4mu_loose_displacement_report__fingerprint', '_folded_tables': 'an_4mu_loose_displacement_report__folded_tables', '_freeze_json': 'an_4mu_loose_displacement_report__freeze_json', '_gate_aliases': 'an_4mu_loose_displacement_report__gate_aliases', '_geometry_key': 'an_4mu_loose_displacement_report__geometry_key', '_hash_frame': 'an_4mu_loose_displacement_report__hash_frame', '_loose_read_queries': 'an_4mu_loose_displacement_report__loose_read_queries', '_loose_selection': 'an_4mu_loose_displacement_report__loose_selection', '_loose_storage_sum': 'an_4mu_loose_displacement_report__loose_storage_sum', '_mass_upper': 'an_4mu_loose_displacement_report__mass_upper', '_native_cube': 'an_4mu_loose_displacement_report__native_cube', '_native_mc': 'an_4mu_loose_displacement_report__native_mc', '_nominal_statistics': 'an_4mu_loose_displacement_report__nominal_statistics', '_plane_slices': 'an_4mu_loose_displacement_report__plane_slices', '_point_aliases': 'an_4mu_loose_displacement_report__point_aliases', '_quantiles': 'an_4mu_loose_displacement_report__quantiles', '_ratio': 'an_4mu_loose_displacement_report__ratio', '_rectangle': 'an_4mu_loose_displacement_report__rectangle', '_rectangle_regions': 'an_4mu_loose_displacement_report__rectangle_regions', '_save_cache': 'an_4mu_loose_displacement_report__save_cache', '_scope_plane': 'an_4mu_loose_displacement_report__scope_plane', '_scope_specs': 'an_4mu_loose_displacement_report__scope_specs', '_signature': 'an_4mu_loose_displacement_report__signature', '_statistics': 'an_4mu_loose_displacement_report__statistics', '_unified_data': 'an_4mu_loose_displacement_report__unified_data', '_validate_loose': 'an_4mu_loose_displacement_report__validate_loose', '_validate_point_proof': 'an_4mu_loose_displacement_report__validate_point_proof', 'ast': 'an_4mu_loose_displacement_report_ast', 'build_loose_report': 'an_4mu_loose_displacement_report_build_loose_report', 'chi2': 'an_4mu_loose_displacement_report_chi2', 'common': 'an_4mu_loose_displacement_report_common', 'core': 'an_4mu_loose_displacement_report_core', 'data_api': 'an_4mu_loose_displacement_report_data_api', 'erf': 'an_4mu_loose_displacement_report_erf', 'gc': 'an_4mu_loose_displacement_report_gc', 'gzip': 'an_4mu_loose_displacement_report_gzip', 'hashlib': 'an_4mu_loose_displacement_report_hashlib', 'json': 'an_4mu_loose_displacement_report_json', 'np': 'an_4mu_loose_displacement_report_np', 'pd': 'an_4mu_loose_displacement_report_pd', 'pickle': 'an_4mu_loose_displacement_report_pickle', 'review': 'an_4mu_loose_displacement_report_review', 'sqrt': 'an_4mu_loose_displacement_report_sqrt', 'sys': 'an_4mu_loose_displacement_report_sys', 'yaml': 'an_4mu_loose_displacement_report_yaml'}, 'abcd_4mu_loose_displacement_report')
_AN_NAMESPACES['abcd_4mu_loose_followup'] = _ANNamespace('abcd_an_common', {'ISO_GRID': 'an_4mu_loose_followup_ISO_GRID', 'PHI_GRID': 'an_4mu_loose_followup_PHI_GRID', 'Path': 'an_4mu_loose_followup_Path', 'VR_PHI_GRID': 'an_4mu_loose_followup_VR_PHI_GRID', 'WINDOWS': 'an_4mu_loose_followup_WINDOWS', '_ac_mass_shape_rows': 'an_4mu_loose_followup__ac_mass_shape_rows', '_background_ac_mass_shapes': 'an_4mu_loose_followup__background_ac_mass_shapes', '_conditional_ac_mass_shapes': 'an_4mu_loose_followup__conditional_ac_mass_shapes', '_dphi_statistics_tables': 'an_4mu_loose_followup__dphi_statistics_tables', '_existing_mass_data': 'an_4mu_loose_followup__existing_mass_data', '_existing_nominal_data_controls': 'an_4mu_loose_followup__existing_nominal_data_controls', '_identity': 'an_4mu_loose_followup__identity', '_injection': 'an_4mu_loose_followup__injection', '_mass_tables': 'an_4mu_loose_followup__mass_tables', '_nominal_signal_model_tables': 'an_4mu_loose_followup__nominal_signal_model_tables', '_phi_tables': 'an_4mu_loose_followup__phi_tables', '_poisson_product_profile': 'an_4mu_loose_followup__poisson_product_profile', '_prediction_variance_budget': 'an_4mu_loose_followup__prediction_variance_budget', '_process_tables': 'an_4mu_loose_followup__process_tables', '_sensitivity': 'an_4mu_loose_followup__sensitivity', '_signal_abcd_mass_fractions': 'an_4mu_loose_followup__signal_abcd_mass_fractions', '_subset_fraction': 'an_4mu_loose_followup__subset_fraction', '_support_moments': 'an_4mu_loose_followup__support_moments', '_validate_added_signal_diagnostics': 'an_4mu_loose_followup__validate_added_signal_diagnostics', '_validate_dphi_statistics': 'an_4mu_loose_followup__validate_dphi_statistics', '_validate_followup': 'an_4mu_loose_followup__validate_followup', '_vr_phi_contamination_tables': 'an_4mu_loose_followup__vr_phi_contamination_tables', 'attach_default_prediction_profile': 'an_4mu_loose_followup_attach_default_prediction_profile', 'attach_phi_ac_ratio_tables': 'an_4mu_loose_followup_attach_phi_ac_ratio_tables', 'attach_vr_precision_tables': 'an_4mu_loose_followup_attach_vr_precision_tables', 'build_followup': 'an_4mu_loose_followup_build_followup', 'gzip': 'an_4mu_loose_followup_gzip', 'hashlib': 'an_4mu_loose_followup_hashlib', 'np': 'an_4mu_loose_followup_np', 'pd': 'an_4mu_loose_followup_pd', 'pickle': 'an_4mu_loose_followup_pickle', 'report': 'an_4mu_loose_followup_report'}, 'abcd_4mu_loose_followup')
_AN_NAMESPACES['abcd_4mu_loose_followup_data'] = _ANNamespace('abcd_an_common', {'Path': 'an_4mu_loose_followup_data_Path', 'SCOPES': 'an_4mu_loose_followup_data_SCOPES', '_selection': 'an_4mu_loose_followup_data__selection', '_validate_data': 'an_4mu_loose_followup_data__validate_data', '_validate_geometry': 'an_4mu_loose_followup_data__validate_geometry', 'build_followup_data': 'an_4mu_loose_followup_data_build_followup_data', 'gc': 'an_4mu_loose_followup_data_gc', 'hashlib': 'an_4mu_loose_followup_data_hashlib', 'json': 'an_4mu_loose_followup_data_json', 'np': 'an_4mu_loose_followup_data_np', 'pd': 'an_4mu_loose_followup_data_pd', 'report': 'an_4mu_loose_followup_data_report'}, 'abcd_4mu_loose_followup_data')
_AN_NAMESPACES['abcd_4mu_loose_followup_plots'] = _ANNamespace('abcd_an_plots', {'COLORS': 'an_4mu_loose_followup_plots_COLORS', 'FIGURES': 'an_4mu_loose_followup_plots_FIGURES', 'Line2D': 'an_4mu_loose_followup_plots_Line2D', 'Path': 'an_4mu_loose_followup_plots_Path', 'SCOPES': 'an_4mu_loose_followup_plots_SCOPES', '_ac_mass_shapes': 'an_4mu_loose_followup_plots__ac_mass_shapes', '_background_ac_mass_shapes': 'an_4mu_loose_followup_plots__background_ac_mass_shapes', '_default_nominal_statistics': 'an_4mu_loose_followup_plots__default_nominal_statistics', '_default_prediction_profile': 'an_4mu_loose_followup_plots__default_prediction_profile', '_mass_comparison': 'an_4mu_loose_followup_plots__mass_comparison', '_mass_fraction_panel': 'an_4mu_loose_followup_plots__mass_fraction_panel', '_mass_gates': 'an_4mu_loose_followup_plots__mass_gates', '_mass_scan': 'an_4mu_loose_followup_plots__mass_scan', '_phi_ac_ratio_by_mass': 'an_4mu_loose_followup_plots__phi_ac_ratio_by_mass', '_phi_injection': 'an_4mu_loose_followup_plots__phi_injection', '_phi_statistics_tradeoff': 'an_4mu_loose_followup_plots__phi_statistics_tradeoff', '_phi_tradeoff': 'an_4mu_loose_followup_plots__phi_tradeoff', '_process_support': 'an_4mu_loose_followup_plots__process_support', '_region_handles': 'an_4mu_loose_followup_plots__region_handles', '_selected_models': 'an_4mu_loose_followup_plots__selected_models', '_signal_abcd_mass_fractions': 'an_4mu_loose_followup_plots__signal_abcd_mass_fractions', '_signal_ac': 'an_4mu_loose_followup_plots__signal_ac', '_signal_label': 'an_4mu_loose_followup_plots__signal_label', '_vr_phi_contamination': 'an_4mu_loose_followup_plots__vr_phi_contamination', '_vr_phi_precision': 'an_4mu_loose_followup_plots__vr_phi_precision', 'build_figures': 'an_4mu_loose_followup_plots_build_figures', 'datetime': 'an_4mu_loose_followup_plots_datetime', 'gzip': 'an_4mu_loose_followup_plots_gzip', 'io': 'an_4mu_loose_followup_plots_io', 'json': 'an_4mu_loose_followup_plots_json', 'np': 'an_4mu_loose_followup_plots_np', 'original': 'an_4mu_loose_followup_plots_original', 'pd': 'an_4mu_loose_followup_plots_pd', 'plt': 'an_4mu_loose_followup_plots_plt', 'save_followup': 'an_4mu_loose_followup_plots_save_followup', 'timezone': 'an_4mu_loose_followup_plots_timezone'}, 'abcd_4mu_loose_followup_plots')
_AN_NAMESPACES['abcd_an_4mu'] = _ANNamespace('abcd_an_common', {'CACHE_VERSION': 'an_4mu_CACHE_VERSION', 'DEFAULT_SPEC': 'an_4mu_DEFAULT_SPEC', 'FINALIZE_DIR': 'an_4mu_FINALIZE_DIR', 'HIT_MARGINAL_SPEC': 'an_4mu_HIT_MARGINAL_SPEC', 'ISO_SCAN': 'an_4mu_ISO_SCAN', 'MASS_EDGES': 'an_4mu_MASS_EDGES', 'PARTNER_ISO': 'an_4mu_PARTNER_ISO', 'PHI_SCAN': 'an_4mu_PHI_SCAN', 'Path': 'an_4mu_Path', 'SIDM_DIR': 'an_4mu_SIDM_DIR', 'STATES': 'an_4mu_STATES', '_boundary_scan': 'an_4mu__boundary_scan', '_evaluate': 'an_4mu__evaluate', '_legacy_regression': 'an_4mu__legacy_regression', '_metadata_scalar': 'an_4mu__metadata_scalar', '_native_projection_signature': 'an_4mu__native_projection_signature', '_parameters': 'an_4mu__parameters', '_public_observations': 'an_4mu__public_observations', '_public_row': 'an_4mu__public_row', '_reference_models': 'an_4mu__reference_models', '_store_plane': 'an_4mu__store_plane', '_sum_planes': 'an_4mu__sum_planes', '_validate_native': 'an_4mu__validate_native', '_validate_spec': 'an_4mu__validate_spec', '_window_planes': 'an_4mu__window_planes', 'ast': 'an_4mu_ast', 'common': 'an_4mu_common', 'folder': 'an_4mu_folder', 'fourmu_binning_rectangles': 'an_4mu_fourmu_binning_rectangles', 'gc': 'an_4mu_gc', 'hashlib': 'an_4mu_hashlib', 'json': 'an_4mu_json', 'legacy_mc': 'an_4mu_legacy_mc', 'load_fourmu_inputs': 'an_4mu_load_fourmu_inputs', 'make_fourmu_tables': 'an_4mu_make_fourmu_tables', 'np': 'an_4mu_np', 'pd': 'an_4mu_pd', 'pickle': 'an_4mu_pickle', 'primary_partner_inputs': 'an_4mu_primary_partner_inputs', 'public_data': 'an_4mu_public_data', 'statistics_from_regions': 'an_4mu_statistics_from_regions', 'sys': 'an_4mu_sys', 'threadpool_limits': 'an_4mu_threadpool_limits'}, 'abcd_an_4mu')
_AN_NAMESPACES['abcd_an_4mu_mass'] = _ANNamespace('abcd_an_common', {'CACHE_VERSION': 'an_4mu_mass_CACHE_VERSION', 'Path': 'an_4mu_mass_Path', 'STATES': 'an_4mu_mass_STATES', '_assert_protected_slice': 'an_4mu_mass__assert_protected_slice', '_blank_statistics': 'an_4mu_mass__blank_statistics', '_compare_legacy_counts': 'an_4mu_mass__compare_legacy_counts', '_data_decisions': 'an_4mu_mass__data_decisions', '_data_inputs': 'an_4mu_mass__data_inputs', '_mass_key': 'an_4mu_mass__mass_key', '_mass_tables': 'an_4mu_mass__mass_tables', '_median_ratio': 'an_4mu_mass__median_ratio', '_primary_key': 'an_4mu_mass__primary_key', '_primary_mask': 'an_4mu_mass__primary_mask', '_primary_reader_signature': 'an_4mu_mass__primary_reader_signature', '_primary_requests': 'an_4mu_mass__primary_requests', '_primary_selection': 'an_4mu_mass__primary_selection', '_public_observations': 'an_4mu_mass__public_observations', '_read_approved': 'an_4mu_mass__read_approved', '_read_primary_rectangles': 'an_4mu_mass__read_primary_rectangles', '_reuse_primary_counts': 'an_4mu_mass__reuse_primary_counts', '_safe_window': 'an_4mu_mass__safe_window', '_selection': 'an_4mu_mass__selection', '_signal_A': 'an_4mu_mass__signal_A', '_statistics': 'an_4mu_mass__statistics', '_test_guards': 'an_4mu_mass__test_guards', '_validate_gates': 'an_4mu_mass__validate_gates', '_validate_result': 'an_4mu_mass__validate_result', 'ast': 'an_4mu_mass_ast', 'base': 'an_4mu_mass_base', 'common': 'an_4mu_mass_common', 'gc': 'an_4mu_mass_gc', 'hashlib': 'an_4mu_mass_hashlib', 'json': 'an_4mu_mass_json', 'np': 'an_4mu_mass_np', 'pd': 'an_4mu_mass_pd', 'pickle': 'an_4mu_mass_pickle', 'public_data': 'an_4mu_mass_public_data', 'run_fourmu_mass_study': 'an_4mu_mass_run_fourmu_mass_study', 'run_fourmu_primary_data': 'an_4mu_mass_run_fourmu_primary_data', 'threadpool_limits': 'an_4mu_mass_threadpool_limits'}, 'abcd_an_4mu_mass')
_AN_NAMESPACES['abcd_an_4mu_mass_plots'] = _ANNamespace('abcd_an_plots', {'COARSE_LOW_EDGES': 'an_4mu_mass_plots_COARSE_LOW_EDGES', 'REFERENCE_KEYS': 'an_4mu_mass_plots_REFERENCE_KEYS', 'STATES': 'an_4mu_mass_plots_STATES', '_fourmu_canvas_labels': 'an_4mu_mass_plots__fourmu_canvas_labels', '_move_reference': 'an_4mu_mass_plots__move_reference', '_notes': 'an_4mu_mass_plots__notes', '_pp_ge150_gate': 'an_4mu_mass_plots__pp_ge150_gate', '_presentation_retention': 'an_4mu_mass_plots__presentation_retention', '_reference_label': 'an_4mu_mass_plots__reference_label', '_validate_inputs': 'an_4mu_mass_plots__validate_inputs', 'make_fourmu_mass_figures': 'an_4mu_mass_plots_make_fourmu_mass_figures', 'np': 'an_4mu_mass_plots_np', 'pd': 'an_4mu_mass_plots_pd', 'plt': 'an_4mu_mass_plots_plt', 'warnings': 'an_4mu_mass_plots_warnings'}, 'abcd_an_4mu_mass_plots')
_AN_NAMESPACES['abcd_an_4mu_plots'] = _ANNamespace('abcd_an_plots', {'BoundaryNorm': 'an_4mu_plots_BoundaryNorm', 'COLORS': 'an_4mu_plots_COLORS', 'Line2D': 'an_4mu_plots_Line2D', 'ListedColormap': 'an_4mu_plots_ListedColormap', 'LogNorm': 'an_4mu_plots_LogNorm', 'MODEL_COLORS': 'an_4mu_plots_MODEL_COLORS', 'PROCESS_COLORS': 'an_4mu_plots_PROCESS_COLORS', 'Patch': 'an_4mu_plots_Patch', 'REGIONS': 'an_4mu_plots_REGIONS', 'Rectangle': 'an_4mu_plots_Rectangle', 'STATES': 'an_4mu_plots_STATES', '_axis_label': 'an_4mu_plots__axis_label', '_boundary_closure': 'an_4mu_plots__boundary_closure', '_boundary_diagnostic': 'an_4mu_plots__boundary_diagnostic', '_boundary_path': 'an_4mu_plots__boundary_path', '_coarsen': 'an_4mu_plots__coarsen', '_composition_figure': 'an_4mu_plots__composition_figure', '_composition_table': 'an_4mu_plots__composition_table', '_displacement_figure': 'an_4mu_plots__displacement_figure', '_mass_bound_scan': 'an_4mu_plots__mass_bound_scan', '_mass_gate_map': 'an_4mu_plots__mass_gate_map', '_mass_reference_closure': 'an_4mu_plots__mass_reference_closure', '_model_label': 'an_4mu_plots__model_label', '_nonclosure_figure': 'an_4mu_plots__nonclosure_figure', '_overlay': 'an_4mu_plots__overlay', '_partner_figure': 'an_4mu_plots__partner_figure', '_plane_figure': 'an_4mu_plots__plane_figure', '_plane_on_axis': 'an_4mu_plots__plane_on_axis', '_planes_figure': 'an_4mu_plots__planes_figure', '_public_data_planes': 'an_4mu_plots__public_data_planes', '_public_rows': 'an_4mu_plots__public_rows', '_reference_samples': 'an_4mu_plots__reference_samples', '_reference_yields': 'an_4mu_plots__reference_yields', '_region_contamination': 'an_4mu_plots__region_contamination', '_row_label': 'an_4mu_plots__row_label', '_sample_lifetime': 'an_4mu_plots__sample_lifetime', '_schematic': 'an_4mu_plots__schematic', '_scope_mass': 'an_4mu_plots__scope_mass', '_scope_title': 'an_4mu_plots__scope_title', '_sensitivity_figure': 'an_4mu_plots__sensitivity_figure', '_style': 'an_4mu_plots__style', '_subleading_displacement': 'an_4mu_plots__subleading_displacement', '_support_figure': 'an_4mu_plots__support_figure', '_vr_scan': 'an_4mu_plots__vr_scan', '_yield_ratio': 'an_4mu_plots__yield_ratio', 'make_fourmu_figures': 'an_4mu_plots_make_fourmu_figures', 'np': 'an_4mu_plots_np', 'patheffects': 'an_4mu_plots_patheffects', 'pd': 'an_4mu_plots_pd', 'plt': 'an_4mu_plots_plt'}, 'abcd_an_4mu_plots')
_AN_NAMESPACES['abcd_an_4mu_reference_plots'] = _ANNamespace('abcd_an_plots', {'COLORS': 'an_4mu_reference_plots_COLORS', 'FunctionType': 'an_4mu_reference_plots_FunctionType', 'Line2D': 'an_4mu_reference_plots_Line2D', 'LogNorm': 'an_4mu_reference_plots_LogNorm', 'MODULE_DIR': 'an_4mu_reference_plots_MODULE_DIR', 'Normalize': 'an_4mu_reference_plots_Normalize', 'OMITTED': 'an_4mu_reference_plots_OMITTED', 'Patch': 'an_4mu_reference_plots_Patch', 'Path': 'an_4mu_reference_plots_Path', 'REGIONS': 'an_4mu_reference_plots_REGIONS', 'Rectangle': 'an_4mu_reference_plots_Rectangle', 'STATES': 'an_4mu_reference_plots_STATES', '_axis_label': 'an_4mu_reference_plots__axis_label', '_backup_figures': 'an_4mu_reference_plots__backup_figures', '_bin_purity': 'an_4mu_reference_plots__bin_purity', '_broad_figure': 'an_4mu_reference_plots__broad_figure', '_clone': 'an_4mu_reference_plots__clone', '_closure_scan': 'an_4mu_reference_plots__closure_scan', '_composition': 'an_4mu_reference_plots__composition', '_composition_plot': 'an_4mu_reference_plots__composition_plot', '_context': 'an_4mu_reference_plots__context', '_current_canvas': 'an_4mu_reference_plots__current_canvas', '_data_planes': 'an_4mu_reference_plots__data_planes', '_efficiency_selected': 'an_4mu_reference_plots__efficiency_selected', '_efficiency_tables': 'an_4mu_reference_plots__efficiency_tables', '_fixed_model': 'an_4mu_reference_plots__fixed_model', '_flow_group': 'an_4mu_reference_plots__flow_group', '_full_plane': 'an_4mu_reference_plots__full_plane', '_group_study': 'an_4mu_reference_plots__group_study', '_mass_appendix': 'an_4mu_reference_plots__mass_appendix', '_mass_label': 'an_4mu_reference_plots__mass_label', '_mc_closure_summary': 'an_4mu_reference_plots__mc_closure_summary', '_mc_nominal_prediction': 'an_4mu_reference_plots__mc_nominal_prediction', '_mc_region_support': 'an_4mu_reference_plots__mc_region_support', '_multi_scope_gate': 'an_4mu_reference_plots__multi_scope_gate', '_native_coarse': 'an_4mu_reference_plots__native_coarse', '_nonclosure': 'an_4mu_reference_plots__nonclosure', '_partner_tables': 'an_4mu_reference_plots__partner_tables', '_path': 'an_4mu_reference_plots__path', '_paths': 'an_4mu_reference_plots__paths', '_pixel_figures': 'an_4mu_reference_plots__pixel_figures', '_primary_data': 'an_4mu_reference_plots__primary_data', '_primary_figures': 'an_4mu_reference_plots__primary_figures', '_question': 'an_4mu_reference_plots__question', '_rebin_tables': 'an_4mu_reference_plots__rebin_tables', '_rectangle_mask': 'an_4mu_reference_plots__rectangle_mask', '_rectangle_moments': 'an_4mu_reference_plots__rectangle_moments', '_rectangular_plane': 'an_4mu_reference_plots__rectangular_plane', '_regional_aliases': 'an_4mu_reference_plots__regional_aliases', '_scan_axis': 'an_4mu_reference_plots__scan_axis', '_scan_rows': 'an_4mu_reference_plots__scan_rows', '_schematic': 'an_4mu_reference_plots__schematic', '_selected_axis': 'an_4mu_reference_plots__selected_axis', '_selection': 'an_4mu_reference_plots__selection', '_significance_table': 'an_4mu_reference_plots__significance_table', '_validation_figures': 'an_4mu_reference_plots__validation_figures', '_yield_ratio_summary': 'an_4mu_reference_plots__yield_ratio_summary', 'asimov_significance': 'an_4mu_reference_plots_asimov_significance', 'cached': 'an_4mu_reference_plots_cached', 'candidate_regions': 'an_4mu_reference_plots_candidate_regions', 'gc': 'an_4mu_reference_plots_gc', 'hashlib': 'an_4mu_reference_plots_hashlib', 'json': 'an_4mu_reference_plots_json', 'load_fourmu_broad_kinematics': 'an_4mu_reference_plots_load_fourmu_broad_kinematics', 'make_fourmu_reference_figures': 'an_4mu_reference_plots_make_fourmu_reference_figures', 'np': 'an_4mu_reference_plots_np', 'old_groups': 'an_4mu_reference_plots_old_groups', 'old_mc': 'an_4mu_reference_plots_old_mc', 'old_partner': 'an_4mu_reference_plots_old_partner', 'old_rebin': 'an_4mu_reference_plots_old_rebin', 'pd': 'an_4mu_reference_plots_pd', 'pickle': 'an_4mu_reference_plots_pickle', 'plt': 'an_4mu_reference_plots_plt'}, 'abcd_an_4mu_reference_plots')
_AN_NAMESPACES['abcd_an_4mu_report'] = _ANNamespace('abcd_an_plots', {'GROUP_LABELS': 'an_4mu_report_GROUP_LABELS', 'Markdown': 'an_4mu_report_Markdown', 'OUTPUTS': 'an_4mu_report_OUTPUTS', 'Path': 'an_4mu_report_Path', 'REFERENCE_SPEC': 'an_4mu_report_REFERENCE_SPEC', '_auxiliary_tables': 'an_4mu_report__auxiliary_tables', '_documentation_tables': 'an_4mu_report__documentation_tables', '_file_hash': 'an_4mu_report__file_hash', '_json_default': 'an_4mu_report__json_default', '_protected_inputs': 'an_4mu_report__protected_inputs', '_ratio_moments': 'an_4mu_report__ratio_moments', '_report_validation': 'an_4mu_report__report_validation', '_save_report': 'an_4mu_report__save_report', 'build_fourmu_report': 'an_4mu_report_build_fourmu_report', 'datetime': 'an_4mu_report_datetime', 'display': 'an_4mu_report_display', 'hashlib': 'an_4mu_report_hashlib', 'json': 'an_4mu_report_json', 'np': 'an_4mu_report_np', 'pd': 'an_4mu_report_pd', 'plt': 'an_4mu_report_plt', 'show_fourmu_figure': 'an_4mu_report_show_fourmu_figure', 'show_fourmu_flow': 'an_4mu_report_show_fourmu_flow', 'show_fourmu_group': 'an_4mu_report_show_fourmu_group', 'show_fourmu_table': 'an_4mu_report_show_fourmu_table', 'timezone': 'an_4mu_report_timezone'}, 'abcd_an_4mu_report')
_AN_NAMESPACES['abcd_an_4mu_wp_comparison'] = _ANNamespace('abcd_an_plots', {'Line2D': 'an_4mu_wp_comparison_Line2D', 'Normalize': 'an_4mu_wp_comparison_Normalize', 'Path': 'an_4mu_wp_comparison_Path', '_AN_HELPER_DIR': 'an_4mu_wp_comparison__AN_HELPER_DIR', '_CASES': 'an_4mu_wp_comparison__CASES', '_COLORS': 'an_4mu_wp_comparison__COLORS', '_LABELS': 'an_4mu_wp_comparison__LABELS', '_PARAMETERS': 'an_4mu_wp_comparison__PARAMETERS', '_PRIMARY_WINDOWS': 'an_4mu_wp_comparison__PRIMARY_WINDOWS', '_check': 'an_4mu_wp_comparison__check', '_close': 'an_4mu_wp_comparison__close', '_closure_figure': 'an_4mu_wp_comparison__closure_figure', '_contamination_figure': 'an_4mu_wp_comparison__contamination_figure', '_make_primary_mass_comparison': 'an_4mu_wp_comparison__make_primary_mass_comparison', '_model_legend': 'an_4mu_wp_comparison__model_legend', '_model_style': 'an_4mu_wp_comparison__model_style', '_model_tables': 'an_4mu_wp_comparison__model_tables', '_paired_axes': 'an_4mu_wp_comparison__paired_axes', '_plot_style': 'an_4mu_wp_comparison__plot_style', '_prepare_case': 'an_4mu_wp_comparison__prepare_case', '_primary_mass_scatter': 'an_4mu_wp_comparison__primary_mass_scatter', '_primary_mass_significance_figure': 'an_4mu_wp_comparison__primary_mass_significance_figure', '_primary_mass_yield_figure': 'an_4mu_wp_comparison__primary_mass_yield_figure', '_ratio': 'an_4mu_wp_comparison__ratio', '_scatter_models': 'an_4mu_wp_comparison__scatter_models', '_scope': 'an_4mu_wp_comparison__scope', '_significance_figure': 'an_4mu_wp_comparison__significance_figure', '_summary': 'an_4mu_wp_comparison__summary', '_truth': 'an_4mu_wp_comparison__truth', '_yield_figure': 'an_4mu_wp_comparison__yield_figure', 'asimov_significance': 'an_4mu_wp_comparison_asimov_significance', 'base': 'an_4mu_wp_comparison_base', 'deepcopy': 'an_4mu_wp_comparison_deepcopy', 'make_fourmu_wp_comparison': 'an_4mu_wp_comparison_make_fourmu_wp_comparison', 'np': 'an_4mu_wp_comparison_np', 'pd': 'an_4mu_wp_comparison_pd', 'plt': 'an_4mu_wp_comparison_plt', 'sys': 'an_4mu_wp_comparison_sys'}, 'abcd_an_4mu_wp_comparison')
_AN_NAMESPACES['abcd_an_an_reference'] = _ANNamespace('abcd_an_plots', {'COMPONENTS': 'an_an_reference_COMPONENTS', 'Path': 'an_an_reference_Path', 'REFERENCE_NAME': 'an_an_reference_REFERENCE_NAME', 'REGIONS': 'an_an_reference_REGIONS', '_channel_selection': 'an_an_reference__channel_selection', '_composition_inputs': 'an_an_reference__composition_inputs', '_document_crosswalk': 'an_an_reference__document_crosswalk', '_file_hash': 'an_an_reference__file_hash', '_reference_consistency': 'an_an_reference__reference_consistency', '_signal_inputs': 'an_an_reference__signal_inputs', '_statistical_handoff': 'an_an_reference__statistical_handoff', 'attach_an_reference': 'an_an_reference_attach_an_reference', 'hashlib': 'an_an_reference_hashlib', 'json': 'an_an_reference_json', 'np': 'an_an_reference_np', 'pd': 'an_an_reference_pd'}, 'abcd_an_an_reference')
_AN_NAMESPACES['abcd_an_cached_plots'] = _ANNamespace('abcd_an_plots', {'ANGLE_COLORS': 'an_cached_plots_ANGLE_COLORS', 'BUFFER_ID': 'an_cached_plots_BUFFER_ID', 'COLORS': 'an_cached_plots_COLORS', 'LOOSE_ID': 'an_cached_plots_LOOSE_ID', 'LogNorm': 'an_cached_plots_LogNorm', 'MASS_LABELS': 'an_cached_plots_MASS_LABELS', 'Normalize': 'an_cached_plots_Normalize', 'Path': 'an_cached_plots_Path', 'Rectangle': 'an_cached_plots_Rectangle', 'STATES': 'an_cached_plots_STATES', '_add': 'an_cached_plots__add', '_approach_closure': 'an_cached_plots__approach_closure', '_axes': 'an_cached_plots__axes', '_background_significance_comparison': 'an_cached_plots__background_significance_comparison', '_bool': 'an_cached_plots__bool', '_boundaries': 'an_cached_plots__boundaries', '_closure_scan': 'an_cached_plots__closure_scan', '_closure_summary': 'an_cached_plots__closure_summary', '_control_counts': 'an_cached_plots__control_counts', '_data_planes': 'an_cached_plots__data_planes', '_figure_section': 'an_cached_plots__figure_section', '_gap_mc_closure': 'an_cached_plots__gap_mc_closure', '_gap_purity': 'an_cached_plots__gap_purity', '_gap_support': 'an_cached_plots__gap_support', '_loose_mc_closure': 'an_cached_plots__loose_mc_closure', '_loose_tradeoff': 'an_cached_plots__loose_tradeoff', '_modelwise_significance': 'an_cached_plots__modelwise_significance', '_nominal_contamination': 'an_cached_plots__nominal_contamination', '_prediction_table': 'an_cached_plots__prediction_table', '_scan_label': 'an_cached_plots__scan_label', '_scan_selected': 'an_cached_plots__scan_selected', '_schematic': 'an_cached_plots__schematic', '_selection': 'an_cached_plots__selection', '_vr_prediction': 'an_cached_plots__vr_prediction', 'make_cached_figures': 'an_cached_plots_make_cached_figures', 'make_nominal_yield_comparison': 'an_cached_plots_make_nominal_yield_comparison', 'np': 'an_cached_plots_np', 'pd': 'an_cached_plots_pd', 'plt': 'an_cached_plots_plt'}, 'abcd_an_cached_plots')
_AN_NAMESPACES['abcd_an_common'] = _ANNamespace('abcd_an_common', {'COMPARISON_VARIABLES': 'COMPARISON_VARIABLES', 'Path': 'Path', '_FINALIZE_NAMESPACES': '_FINALIZE_NAMESPACES', '_FinalizeNamespace': '_FinalizeNamespace', '_comparison_add': '_comparison_add', '_comparison_current_cube': '_comparison_current_cube', '_comparison_group': '_comparison_group', '_comparison_hash': '_comparison_hash', '_comparison_payload': '_comparison_payload', '_comparison_plane': '_comparison_plane', '_comparison_split': '_comparison_split', '_comparison_validate_arrays': '_comparison_validate_arrays', '_comparison_validate_hist': '_comparison_validate_hist', '_extension_data_payload': '_extension_data_payload', '_finalize_import_module': '_finalize_import_module', '_numpy_core': '_numpy_core', '_numpy_multiarray': '_numpy_multiarray', '_numpy_numeric': '_numpy_numeric', 'abcd_4mu_final_data': 'abcd_4mu_final_data', 'abcd_4mu_final_mc': 'abcd_4mu_final_mc', 'add_candidate': 'add_candidate', 'candidate_input_record': 'candidate_input_record', 'candidate_signal_paths': 'candidate_signal_paths', 'coffea': 'coffea', 'finalize_4mu_final_data_DATA_FIELDS': 'finalize_4mu_final_data_DATA_FIELDS', 'finalize_4mu_final_data_Path': 'finalize_4mu_final_data_Path', 'finalize_4mu_final_data_REGIONS': 'finalize_4mu_final_data_REGIONS', 'finalize_4mu_final_data__atoms': 'finalize_4mu_final_data__atoms', 'finalize_4mu_final_data__basis': 'finalize_4mu_final_data__basis', 'finalize_4mu_final_data__blank_statistics': 'finalize_4mu_final_data__blank_statistics', 'finalize_4mu_final_data__bounds': 'finalize_4mu_final_data__bounds', 'finalize_4mu_final_data__public_inputs': 'finalize_4mu_final_data__public_inputs', 'finalize_4mu_final_data__public_masks': 'finalize_4mu_final_data__public_masks', 'finalize_4mu_final_data__record': 'finalize_4mu_final_data__record', 'finalize_4mu_final_data__rectangle': 'finalize_4mu_final_data__rectangle', 'finalize_4mu_final_data__statistics': 'finalize_4mu_final_data__statistics', 'finalize_4mu_final_data_hashlib': 'finalize_4mu_final_data_hashlib', 'finalize_4mu_final_data_json': 'finalize_4mu_final_data_json', 'finalize_4mu_final_data_np': 'finalize_4mu_final_data_np', 'finalize_4mu_final_data_pd': 'finalize_4mu_final_data_pd', 'finalize_4mu_final_data_qr': 'finalize_4mu_final_data_qr', 'finalize_4mu_final_data_solve_triangular': 'finalize_4mu_final_data_solve_triangular', 'finalize_4mu_final_mc__parameters': 'finalize_4mu_final_mc__parameters', 'finalize_4mu_final_mc_candidate_masks': 'finalize_4mu_final_mc_candidate_masks', 'finalize_4mu_final_mc_candidate_regions': 'finalize_4mu_final_mc_candidate_regions', 'finalize_4mu_final_mc_common': 'finalize_4mu_final_mc_common', 'finalize_4mu_final_mc_np': 'finalize_4mu_final_mc_np', 'finalize_review_mc_sr_working_points_asimov_significance': 'finalize_review_mc_sr_working_points_asimov_significance', 'finalize_review_mc_sr_working_points_np': 'finalize_review_mc_sr_working_points_np', 'finalize_sideband_tradeoff_REGIONS': 'finalize_sideband_tradeoff_REGIONS', 'finalize_sideband_tradeoff_np': 'finalize_sideband_tradeoff_np', 'finalize_sideband_tradeoff_statistics_from_regions': 'finalize_sideband_tradeoff_statistics_from_regions', 'hashlib': 'hashlib', 'np': 'np', 'review_mc_sr_working_points': 'review_mc_sr_working_points', 'sys': 'sys'}, 'abcd_an_common')
_AN_NAMESPACES['abcd_an_data'] = _ANNamespace('abcd_an_common', {'BUFFER': 'an_data_BUFFER', 'DISCLOSURE_POLICY': 'an_data_DISCLOSURE_POLICY', 'MASS_LEAVES': 'an_data_MASS_LEAVES', 'Path': 'an_data_Path', 'STATES': 'an_data_STATES', '_atomic_geometry': 'an_data__atomic_geometry', '_blank_statistics': 'an_data__blank_statistics', '_data_statistics': 'an_data__data_statistics', '_figures': 'an_data__figures', '_immutable_an_public_records': 'an_data__immutable_an_public_records', '_mc_gate': 'an_data__mc_gate', '_new_pp_mass_data': 'an_data__new_pp_mass_data', '_nominal_A_safe_mass_window': 'an_data__nominal_A_safe_mass_window', '_plane_masks': 'an_data__plane_masks', '_pp_atomic_mc': 'an_data__pp_atomic_mc', '_public_basis': 'an_data__public_basis', '_public_masks': 'an_data__public_masks', '_public_records': 'an_data__public_records', '_read_approved_pp': 'an_data__read_approved_pp', '_rectangle': 'an_data__rectangle', '_region_masks': 'an_data__region_masks', '_run_data_studies': 'an_data__run_data_studies', '_snapshot_record_key': 'an_data__snapshot_record_key', '_validated_an_snapshot_records': 'an_data__validated_an_snapshot_records', '_write_policy_snapshot': 'an_data__write_policy_snapshot', '_write_public_snapshot': 'an_data__write_public_snapshot', 'gc': 'an_data_gc', 'hashlib': 'an_data_hashlib', 'json': 'an_data_json', 'np': 'an_data_np', 'pd': 'an_data_pd', 'plt': 'an_data_plt', 'qr': 'an_data_qr', 'run_data_studies': 'an_data_run_data_studies', 'solve_triangular': 'an_data_solve_triangular', 'sys': 'an_data_sys', 'threadpool_limits': 'an_data_threadpool_limits'}, 'abcd_an_data')
_AN_NAMESPACES['abcd_an_egm_study'] = _ANNamespace('abcd_an_plots', {'Line2D': 'an_egm_study_Line2D', 'MU_STATES': 'an_egm_study_MU_STATES', 'Patch': 'an_egm_study_Patch', 'Path': 'an_egm_study_Path', 'REGIONS': 'an_egm_study_REGIONS', '_abcd_statistics': 'an_egm_study__abcd_statistics', '_before_after': 'an_egm_study__before_after', '_efficiency': 'an_egm_study__efficiency', '_efficiency_models': 'an_egm_study__efficiency_models', '_gains': 'an_egm_study__gains', '_inventory': 'an_egm_study__inventory', '_known_derivatives': 'an_egm_study__known_derivatives', '_known_ratio_error': 'an_egm_study__known_ratio_error', '_model_axes': 'an_egm_study__model_axes', '_neff': 'an_egm_study__neff', '_nested_ratio': 'an_egm_study__nested_ratio', '_parameters': 'an_egm_study__parameters', '_partner_axis': 'an_egm_study__partner_axis', '_partner_intermediate': 'an_egm_study__partner_intermediate', '_partner_purity': 'an_egm_study__partner_purity', '_partner_tradeoff': 'an_egm_study__partner_tradeoff', '_region_efficiency': 'an_egm_study__region_efficiency', '_sensitivity_gain': 'an_egm_study__sensitivity_gain', 'asimov_significance': 'an_egm_study_asimov_significance', 'buffer_regions': 'an_egm_study_buffer_regions', 'hashlib': 'an_egm_study_hashlib', 'json': 'an_egm_study_json', 'make_egm_study': 'an_egm_study_make_egm_study', 'np': 'an_egm_study_np', 'pd': 'an_egm_study_pd', 'plt': 'an_egm_study_plt', 'run_partner_isolation_study': 'an_egm_study_run_partner_isolation_study'}, 'abcd_an_egm_study')
_AN_NAMESPACES['abcd_an_extended_aux'] = _ANNamespace('abcd_an_plots', {'BUFFER_ID': 'an_extended_aux_BUFFER_ID', 'COARSE_X': 'an_extended_aux_COARSE_X', 'COARSE_Y': 'an_extended_aux_COARSE_Y', 'FINE_X': 'an_extended_aux_FINE_X', 'MODULE_DIR': 'an_extended_aux_MODULE_DIR', 'ORIGINAL_SOURCE': 'an_extended_aux_ORIGINAL_SOURCE', 'PRIMARY_HIGH': 'an_extended_aux_PRIMARY_HIGH', 'Path': 'an_extended_aux_Path', 'SIDM_ROOT': 'an_extended_aux_SIDM_ROOT', 'SPEC': 'an_extended_aux_SPEC', '_MODULES': 'an_extended_aux__MODULES', '_binning_schemes': 'an_extended_aux__binning_schemes', '_candidate_rectangle_region': 'an_extended_aux__candidate_rectangle_region', '_candidate_source': 'an_extended_aux__candidate_source', '_display_model_reason': 'an_extended_aux__display_model_reason', '_fixed_model_scan': 'an_extended_aux__fixed_model_scan', '_merge': 'an_extended_aux__merge', '_nominal_binning_figures': 'an_extended_aux__nominal_binning_figures', '_select_display_models': 'an_extended_aux__select_display_models', 'candidate_buffer_regions': 'an_extended_aux_candidate_buffer_regions', 'candidate_buffer_statistics': 'an_extended_aux_candidate_buffer_statistics', 'candidate_modules': 'an_extended_aux_candidate_modules', 'candidate_region_masks': 'an_extended_aux_candidate_region_masks', 'hashlib': 'an_extended_aux_hashlib', 'json': 'an_extended_aux_json', 'make_auxiliary_figures': 'an_extended_aux_make_auxiliary_figures', 'np': 'an_extended_aux_np', 'pd': 'an_extended_aux_pd', 'primary_math_label': 'an_extended_aux_primary_math_label', 'types': 'an_extended_aux_types'}, 'abcd_an_extended_aux')
_AN_NAMESPACES['abcd_an_extended_data'] = _ANNamespace('abcd_an_common', {'B_VALUES': 'an_extended_data_B_VALUES', 'CACHE_VERSION': 'an_extended_data_CACHE_VERSION', 'CANDIDATE_ID': 'an_extended_data_CANDIDATE_ID', 'C_VALUES': 'an_extended_data_C_VALUES', 'MASS_WINDOWS': 'an_extended_data_MASS_WINDOWS', 'PRIMARY_VR_HIGH': 'an_extended_data_PRIMARY_VR_HIGH', 'Path': 'an_extended_data_Path', 'SIDM_DIR': 'an_extended_data_SIDM_DIR', 'SPEC': 'an_extended_data_SPEC', 'STATES': 'an_extended_data_STATES', '_assert_no_nominal_A_selection': 'an_extended_data__assert_no_nominal_A_selection', '_blank_statistics': 'an_extended_data__blank_statistics', '_candidate_id': 'an_extended_data__candidate_id', '_data_statistics': 'an_extended_data__data_statistics', '_finite_max': 'an_extended_data__finite_max', '_gate': 'an_extended_data__gate', '_integral': 'an_extended_data__integral', '_mass_window': 'an_extended_data__mass_window', '_prepare_cells': 'an_extended_data__prepare_cells', '_protect_both_nominal_A': 'an_extended_data__protect_both_nominal_A', '_read_requests': 'an_extended_data__read_requests', '_rebin_plane': 'an_extended_data__rebin_plane', '_rectangles': 'an_extended_data__rectangles', '_regional_gates': 'an_extended_data__regional_gates', '_request': 'an_extended_data__request', '_resolve_regions': 'an_extended_data__resolve_regions', '_selection': 'an_extended_data__selection', '_validate_primary_counts': 'an_extended_data__validate_primary_counts', '_validate_primary_projections': 'an_extended_data__validate_primary_projections', 'binning_schemes': 'an_extended_data_binning_schemes', 'buffer_regions': 'an_extended_data_buffer_regions', 'common': 'an_extended_data_common', 'folder': 'an_extended_data_folder', 'gc': 'an_extended_data_gc', 'hashlib': 'an_extended_data_hashlib', 'json': 'an_extended_data_json', 'np': 'an_extended_data_np', 'pd': 'an_extended_data_pd', 'pickle': 'an_extended_data_pickle', 'run_full_data_study': 'an_extended_data_run_full_data_study', 'statistics_from_regions': 'an_extended_data_statistics_from_regions', 'sys': 'an_extended_data_sys'}, 'abcd_an_extended_data')
_AN_NAMESPACES['abcd_an_extended_inputs'] = _ANNamespace('abcd_an_common', {'BUFFER_ID': 'an_extended_inputs_BUFFER_ID', 'B_VALUES': 'an_extended_inputs_B_VALUES', 'C_VALUES': 'an_extended_inputs_C_VALUES', 'Path': 'an_extended_inputs_Path', 'SPEC': 'an_extended_inputs_SPEC', 'asimov_significance': 'an_extended_inputs_asimov_significance', 'buffer_regions': 'an_extended_inputs_buffer_regions', 'candidate_id': 'an_extended_inputs_candidate_id', 'json': 'an_extended_inputs_json', 'np': 'an_extended_inputs_np', 'pd': 'an_extended_inputs_pd', 'statistics_from_regions': 'an_extended_inputs_statistics_from_regions', 'write_data_bridge': 'an_extended_inputs_write_data_bridge', 'write_mc_bridge': 'an_extended_inputs_write_mc_bridge'}, 'abcd_an_extended_inputs')
_AN_NAMESPACES['abcd_an_extended_mass'] = _ANNamespace('abcd_an_common', {'CACHE_VERSION': 'an_extended_mass_CACHE_VERSION', 'MASS_HIGH': 'an_extended_mass_MASS_HIGH', 'Path': 'an_extended_mass_Path', 'SCAN_VALUES': 'an_extended_mass_SCAN_VALUES', 'SIDM_DIR': 'an_extended_mass_SIDM_DIR', 'SPEC': 'an_extended_mass_SPEC', 'STATES': 'an_extended_mass_STATES', '_assert_no_nominal_A_selection': 'an_extended_mass__assert_no_nominal_A_selection', '_blank_statistics': 'an_extended_mass__blank_statistics', '_data_mass_key': 'an_extended_mass__data_mass_key', '_data_statistics': 'an_extended_mass__data_statistics', '_data_window_gates': 'an_extended_mass__data_window_gates', '_final_mc_scan': 'an_extended_mass__final_mc_scan', '_finish_data_tables': 'an_extended_mass__finish_data_tables', '_finish_final_tables': 'an_extended_mass__finish_final_tables', '_load_mc': 'an_extended_mass__load_mc', '_read_data': 'an_extended_mass__read_data', '_reduce_state': 'an_extended_mass__reduce_state', '_region_masks': 'an_extended_mass__region_masks', '_selection': 'an_extended_mass__selection', '_team_comparison': 'an_extended_mass__team_comparison', '_windows': 'an_extended_mass__windows', 'buffer_regions': 'an_extended_mass_buffer_regions', 'common': 'an_extended_mass_common', 'folder': 'an_extended_mass_folder', 'gc': 'an_extended_mass_gc', 'hashlib': 'an_extended_mass_hashlib', 'json': 'an_extended_mass_json', 'native': 'an_extended_mass_native', 'np': 'an_extended_mass_np', 'pd': 'an_extended_mass_pd', 'pickle': 'an_extended_mass_pickle', 'run_extended_mass_study': 'an_extended_mass_run_extended_mass_study', 'sys': 'an_extended_mass_sys'}, 'abcd_an_extended_mass')
_AN_NAMESPACES['abcd_an_extended_mass_plots'] = _ANNamespace('abcd_an_plots', {'CAUTION': 'an_extended_mass_plots_CAUTION', 'CRITERION': 'an_extended_mass_plots_CRITERION', 'FIGURE_KEYS': 'an_extended_mass_plots_FIGURE_KEYS', 'SELECTION': 'an_extended_mass_plots_SELECTION', 'SPEC': 'an_extended_mass_plots_SPEC', 'STATES': 'an_extended_mass_plots_STATES', '_candidate_reference': 'an_extended_mass_plots__candidate_reference', '_pp_ge150_gate': 'an_extended_mass_plots__pp_ge150_gate', '_reading_guides': 'an_extended_mass_plots__reading_guides', 'make_extended_mass_figures': 'an_extended_mass_plots_make_extended_mass_figures', 'np': 'an_extended_mass_plots_np', 'plt': 'an_extended_mass_plots_plt'}, 'abcd_an_extended_mass_plots')
_AN_NAMESPACES['abcd_an_extended_mc'] = _ANNamespace('abcd_an_common', {'CACHE_VERSION': 'an_extended_mc_CACHE_VERSION', 'MASS_EDGES': 'an_extended_mc_MASS_EDGES', 'MC_DD_DIAGNOSTIC_HIGH': 'an_extended_mc_MC_DD_DIAGNOSTIC_HIGH', 'PARTNER_ISO_EDGES': 'an_extended_mc_PARTNER_ISO_EDGES', 'PRIMARY_VR_HIGH': 'an_extended_mc_PRIMARY_VR_HIGH', 'Path': 'an_extended_mc_Path', 'REGIONS': 'an_extended_mc_REGIONS', 'SIDM_DIR': 'an_extended_mc_SIDM_DIR', 'SPEC': 'an_extended_mc_SPEC', 'STATES': 'an_extended_mc_STATES', '_add_prompt_compatibility': 'an_extended_mc__add_prompt_compatibility', '_candidate_moments': 'an_extended_mc__candidate_moments', '_load_all': 'an_extended_mc__load_all', '_plane': 'an_extended_mc__plane', '_set_primary_projections': 'an_extended_mc__set_primary_projections', '_store_plane': 'an_extended_mc__store_plane', '_sum_component_planes': 'an_extended_mc__sum_component_planes', '_validate_result': 'an_extended_mc__validate_result', 'common': 'an_extended_mc_common', 'folder': 'an_extended_mc_folder', 'gc': 'an_extended_mc_gc', 'hashlib': 'an_extended_mc_hashlib', 'json': 'an_extended_mc_json', 'np': 'an_extended_mc_np', 'original_mass': 'an_extended_mc_original_mass', 'original_mc': 'an_extended_mc_original_mc', 'pd': 'an_extended_mc_pd', 'pickle': 'an_extended_mc_pickle', 'run_full_mc_study': 'an_extended_mc_run_full_mc_study', 'sys': 'an_extended_mc_sys'}, 'abcd_an_extended_mc')
_AN_NAMESPACES['abcd_an_extended_primary'] = _ANNamespace('abcd_an_plots', {'AN_HELPER_DIR': 'an_extended_primary_AN_HELPER_DIR', 'PRIMARY_HIGH': 'an_extended_primary_PRIMARY_HIGH', 'PRIMARY_LABEL': 'an_extended_primary_PRIMARY_LABEL', 'Path': 'an_extended_primary_Path', '_move_reference_rectangle': 'an_extended_primary__move_reference_rectangle', '_primary_upper_bound_scan': 'an_extended_primary__primary_upper_bound_scan', '_reference_colour': 'an_extended_primary__reference_colour', 'adapt_primary_mass_figures': 'an_extended_primary_adapt_primary_mass_figures', 'adapt_primary_mass_study': 'an_extended_primary_adapt_primary_mass_study', 'asimov_significance': 'an_extended_primary_asimov_significance', 'np': 'an_extended_primary_np', 'pd': 'an_extended_primary_pd', 'plt': 'an_extended_primary_plt', 'sys': 'an_extended_primary_sys', 'to_rgba': 'an_extended_primary_to_rgba'}, 'abcd_an_extended_primary')
_AN_NAMESPACES['abcd_an_extended_report'] = _ANNamespace('abcd_an_plots', {'BASE_OUTPUT': 'an_extended_report_BASE_OUTPUT', 'BROAD_KEYS': 'an_extended_report_BROAD_KEYS', 'BUFFER_ID': 'an_extended_report_BUFFER_ID', 'Image': 'an_extended_report_Image', 'NOTEBOOK_NAME': 'an_extended_report_NOTEBOOK_NAME', 'OUTPUT_NAME': 'an_extended_report_OUTPUT_NAME', 'PRIMARY_HIGH': 'an_extended_report_PRIMARY_HIGH', 'PRIMARY_TEXT': 'an_extended_report_PRIMARY_TEXT', 'Path': 'an_extended_report_Path', 'Rectangle': 'an_extended_report_Rectangle', 'SECTION_LABELS': 'an_extended_report_SECTION_LABELS', 'SELECTION': 'an_extended_report_SELECTION', 'SPEC': 'an_extended_report_SPEC', 'SimpleNamespace': 'an_extended_report_SimpleNamespace', '_apply_primary_vr_labels': 'an_extended_report__apply_primary_vr_labels', '_apply_public_plot_labels': 'an_extended_report__apply_public_plot_labels', '_caption': 'an_extended_report__caption', '_clean_text': 'an_extended_report__clean_text', '_cleanup': 'an_extended_report__cleanup', '_current_an_definitions': 'an_extended_report__current_an_definitions', '_figure_selection': 'an_extended_report__figure_selection', '_file_hash': 'an_extended_report__file_hash', '_is_primary_figure': 'an_extended_report__is_primary_figure', '_merge': 'an_extended_report__merge', '_nominal_mc_a_data_comparison': 'an_extended_report__nominal_mc_a_data_comparison', '_note': 'an_extended_report__note', '_primary_caption_text': 'an_extended_report__primary_caption_text', '_public_plot_label': 'an_extended_report__public_plot_label', '_rationale': 'an_extended_report__rationale', '_schematic': 'an_extended_report__schematic', '_validate_primary_report': 'an_extended_report__validate_primary_report', '_vr_figures': 'an_extended_report__vr_figures', 'apply_explicit_plane_axis_labels': 'an_extended_report_apply_explicit_plane_axis_labels', 'build_report': 'an_extended_report_build_report', 'datetime': 'an_extended_report_datetime', 'figure_notebook_text': 'an_extended_report_figure_notebook_text', 'hashlib': 'an_extended_report_hashlib', 'json': 'an_extended_report_json', 'json_default': 'an_extended_report_json_default', 'np': 'an_extended_report_np', 'pd': 'an_extended_report_pd', 'plt': 'an_extended_report_plt', 're': 'an_extended_report_re', 'show_appendix': 'an_extended_report_show_appendix', 'show_feedback': 'an_extended_report_show_feedback', 'show_main': 'an_extended_report_show_main', 'timezone': 'an_extended_report_timezone'}, 'abcd_an_extended_report')
_AN_NAMESPACES['abcd_an_extended_wp_review'] = _ANNamespace('abcd_an_common', {'CACHE_VERSION': 'an_extended_wp_review_CACHE_VERSION', 'GRID': 'an_extended_wp_review_GRID', 'MASS_HIGH': 'an_extended_wp_review_MASS_HIGH', 'Path': 'an_extended_wp_review_Path', 'SPEC': 'an_extended_wp_review_SPEC', '_all_query_moments': 'an_extended_wp_review__all_query_moments', '_assert_no_nominal_A_selection': 'an_extended_wp_review__assert_no_nominal_A_selection', '_data_statistics': 'an_extended_wp_review__data_statistics', '_read_approved_data': 'an_extended_wp_review__read_approved_data', '_rectangles': 'an_extended_wp_review__rectangles', '_sum_planes': 'an_extended_wp_review__sum_planes', 'asimov_significance': 'an_extended_wp_review_asimov_significance', 'buffer_regions': 'an_extended_wp_review_buffer_regions', 'common': 'an_extended_wp_review_common', 'gc': 'an_extended_wp_review_gc', 'hashlib': 'an_extended_wp_review_hashlib', 'itertools': 'an_extended_wp_review_itertools', 'json': 'an_extended_wp_review_json', 'np': 'an_extended_wp_review_np', 'pd': 'an_extended_wp_review_pd', 'pickle': 'an_extended_wp_review_pickle', 'review_extended_working_point': 'an_extended_wp_review_review_extended_working_point'}, 'abcd_an_extended_wp_review')
_AN_NAMESPACES['abcd_an_followup'] = _ANNamespace('abcd_an_plots', {'Path': 'an_followup_Path', '_broad_surviving_signal_catalog': 'an_followup__broad_surviving_signal_catalog', 'attach_fourmu_partner_evidence': 'an_followup_attach_fourmu_partner_evidence', 'buffer_model_trace': 'an_followup_buffer_model_trace', 'fourmu_reconstruction_evidence': 'an_followup_fourmu_reconstruction_evidence', 'hashlib': 'an_followup_hashlib', 'json': 'an_followup_json', 'make_followup_figures': 'an_followup_make_followup_figures', 'make_signal_role_kinematics': 'an_followup_make_signal_role_kinematics', 'model_label': 'an_followup_model_label', 'nonclosure_scenarios': 'an_followup_nonclosure_scenarios', 'np': 'an_followup_np', 'pd': 'an_followup_pd', 'plt': 'an_followup_plt', 'rebin_comparison': 'an_followup_rebin_comparison', 'selection_summary': 'an_followup_selection_summary', 'yaml': 'an_followup_yaml'}, 'abcd_an_followup')
_AN_NAMESPACES['abcd_an_mass_data'] = _ANNamespace('abcd_an_common', {'BUFFER': 'an_mass_data_BUFFER', 'EDGES': 'an_mass_data_EDGES', 'MASS_LEAVES': 'an_mass_data_MASS_LEAVES', 'Normalize': 'an_mass_data_Normalize', 'Patch': 'an_mass_data_Patch', 'Path': 'an_mass_data_Path', 'Rectangle': 'an_mass_data_Rectangle', 'STATES': 'an_mass_data_STATES', '_assert_no_nominal_A_selection': 'an_mass_data__assert_no_nominal_A_selection', '_atomic_mc': 'an_mass_data__atomic_mc', '_blank_statistics': 'an_mass_data__blank_statistics', '_data_statistics': 'an_mass_data__data_statistics', '_figures': 'an_mass_data__figures', '_gate': 'an_mass_data__gate', '_load_direct_gate_table': 'an_mass_data__load_direct_gate_table', '_mass_policy_notes': 'an_mass_data__mass_policy_notes', '_native_window_subset': 'an_mass_data__native_window_subset', '_nominal_A_safe_mass_window': 'an_mass_data__nominal_A_safe_mass_window', '_preflight_approved': 'an_mass_data__preflight_approved', '_prior_masks': 'an_mass_data__prior_masks', '_public_basis': 'an_mass_data__public_basis', '_public_records': 'an_mass_data__public_records', '_read_approved': 'an_mass_data__read_approved', '_rectangle': 'an_mass_data__rectangle', '_region_masks': 'an_mass_data__region_masks', '_regression': 'an_mass_data__regression', '_run': 'an_mass_data__run', '_save_releases': 'an_mass_data__save_releases', '_snapshot_json_value': 'an_mass_data__snapshot_json_value', '_team_comparison': 'an_mass_data__team_comparison', '_windows': 'an_mass_data__windows', '_write_public_snapshot': 'an_mass_data__write_public_snapshot', 'gc': 'an_mass_data_gc', 'hashlib': 'an_mass_data_hashlib', 'json': 'an_mass_data_json', 'np': 'an_mass_data_np', 'pd': 'an_mass_data_pd', 'plt': 'an_mass_data_plt', 'run_detailed_mass_data': 'an_mass_data_run_detailed_mass_data', 'sys': 'an_mass_data_sys', 'threadpool_limits': 'an_mass_data_threadpool_limits'}, 'abcd_an_mass_data')
_AN_NAMESPACES['abcd_an_mass_eligible_plots'] = _ANNamespace('abcd_an_plots', {'BoundaryNorm': 'an_mass_eligible_plots_BoundaryNorm', 'FAIL_COLOR': 'an_mass_eligible_plots_FAIL_COLOR', 'ListedColormap': 'an_mass_eligible_plots_ListedColormap', 'PASS_COLOR': 'an_mass_eligible_plots_PASS_COLOR', 'Patch': 'an_mass_eligible_plots_Patch', 'REFERENCE_COLOR': 'an_mass_eligible_plots_REFERENCE_COLOR', 'Rectangle': 'an_mass_eligible_plots_Rectangle', 'STATES': 'an_mass_eligible_plots_STATES', '_stored_bool': 'an_mass_eligible_plots__stored_bool', '_window_map': 'an_mass_eligible_plots__window_map', 'make_mass_window_maps': 'an_mass_eligible_plots_make_mass_window_maps', 'np': 'an_mass_eligible_plots_np', 'pd': 'an_mass_eligible_plots_pd', 'plt': 'an_mass_eligible_plots_plt'}, 'abcd_an_mass_eligible_plots')
_AN_NAMESPACES['abcd_an_mass_final'] = _ANNamespace('abcd_an_common', {'BUFFER': 'an_mass_final_BUFFER', 'CACHE_VERSION': 'an_mass_final_CACHE_VERSION', 'MASS_HIGH': 'an_mass_final_MASS_HIGH', 'Path': 'an_mass_final_Path', 'SCAN_VALUES': 'an_mass_final_SCAN_VALUES', 'SIDM_DIR': 'an_mass_final_SIDM_DIR', 'STATES': 'an_mass_final_STATES', '_assert_no_nominal_A_selection': 'an_mass_final__assert_no_nominal_A_selection', '_blank_statistics': 'an_mass_final__blank_statistics', '_data_statistics': 'an_mass_final__data_statistics', '_final_mc_planes': 'an_mass_final__final_mc_planes', '_read_scan_data': 'an_mass_final__read_scan_data', '_scan_gates': 'an_mass_final__scan_gates', '_scan_selection': 'an_mass_final__scan_selection', '_test_nominal_guard': 'an_mass_final__test_nominal_guard', '_validate_data_provenance': 'an_mass_final__validate_data_provenance', '_validate_native_reuse': 'an_mass_final__validate_native_reuse', '_validate_result': 'an_mass_final__validate_result', 'buffer_regions': 'an_mass_final_buffer_regions', 'common': 'an_mass_final_common', 'folder': 'an_mass_final_folder', 'gc': 'an_mass_final_gc', 'hashlib': 'an_mass_final_hashlib', 'json': 'an_mass_final_json', 'np': 'an_mass_final_np', 'pd': 'an_mass_final_pd', 'pickle': 'an_mass_final_pickle', 'project_cube': 'an_mass_final_project_cube', 'run_final_mass_study': 'an_mass_final_run_final_mass_study', 'sys': 'an_mass_final_sys'}, 'abcd_an_mass_final')
_AN_NAMESPACES['abcd_an_mass_final_plots'] = _ANNamespace('abcd_an_plots', {'ANCHOR': 'an_mass_final_plots_ANCHOR', 'COLORS': 'an_mass_final_plots_COLORS', 'FIGURE_KEYS': 'an_mass_final_plots_FIGURE_KEYS', 'STATES': 'an_mass_final_plots_STATES', '_closure_scan': 'an_mass_final_plots__closure_scan', '_closure_summary': 'an_mass_final_plots__closure_summary', '_contamination_scan': 'an_mass_final_plots__contamination_scan', '_panel_title': 'an_mass_final_plots__panel_title', '_scan_label': 'an_mass_final_plots__scan_label', '_upper_contamination': 'an_mass_final_plots__upper_contamination', 'make_final_mass_figures': 'an_mass_final_plots_make_final_mass_figures', 'np': 'an_mass_final_plots_np', 'plt': 'an_mass_final_plots_plt'}, 'abcd_an_mass_final_plots')
_AN_NAMESPACES['abcd_an_mass_native_data'] = _ANNamespace('abcd_an_common', {'BUFFER': 'an_mass_native_data_BUFFER', 'DISCLOSURE_POLICY': 'an_mass_native_data_DISCLOSURE_POLICY', 'FIGURE_KEY': 'an_mass_native_data_FIGURE_KEY', 'POLICY_VERSION': 'an_mass_native_data_POLICY_VERSION', 'Path': 'an_mass_native_data_Path', 'STATES': 'an_mass_native_data_STATES', 'TABLE_PREFIX': 'an_mass_native_data_TABLE_PREFIX', '_calculate': 'an_mass_native_data__calculate', '_compare_previous': 'an_mass_native_data__compare_previous', '_compare_region_gates': 'an_mass_native_data__compare_region_gates', '_comparison_figure': 'an_mass_native_data__comparison_figure', '_dd_comparison': 'an_mass_native_data__dd_comparison', '_dd_comparison_row': 'an_mass_native_data__dd_comparison_row', '_dd_public_observations': 'an_mass_native_data__dd_public_observations', '_dd_regression': 'an_mass_native_data__dd_regression', '_fingerprint': 'an_mass_native_data__fingerprint', '_mass_status_map': 'an_mass_native_data__mass_status_map', '_mass_window_status': 'an_mass_native_data__mass_window_status', '_native_atomic': 'an_mass_native_data__native_atomic', '_native_gate_table_hash': 'an_mass_native_data__native_gate_table_hash', '_native_geometry': 'an_mass_native_data__native_geometry', '_native_mask_rank_increment': 'an_mass_native_data__native_mask_rank_increment', '_nominal_dd_a_policy': 'an_mass_native_data__nominal_dd_a_policy', '_numerical_implementation_hash': 'an_mass_native_data__numerical_implementation_hash', '_validated_native_region_gates': 'an_mass_native_data__validated_native_region_gates', 'attach_native_mass_comparison': 'an_mass_native_data_attach_native_mass_comparison', 'hashlib': 'an_mass_native_data_hashlib', 'json': 'an_mass_native_data_json', 'np': 'an_mass_native_data_np', 'pd': 'an_mass_native_data_pd', 'pickle': 'an_mass_native_data_pickle', 'plt': 'an_mass_native_data_plt', 'previous': 'an_mass_native_data_previous', 'run_native_mass_comparison': 'an_mass_native_data_run_native_mass_comparison', 'threadpool_limits': 'an_mass_native_data_threadpool_limits'}, 'abcd_an_mass_native_data')
_AN_NAMESPACES['abcd_an_mass_native_guard'] = _ANNamespace('abcd_an_common', {'AUDIT_COLUMNS': 'an_mass_native_guard_AUDIT_COLUMNS', 'NativeMassGuard': 'an_mass_native_guard_NativeMassGuard', 'OrderedDict': 'an_mass_native_guard_OrderedDict', 'np': 'an_mass_native_guard_np', 'pd': 'an_mass_native_guard_pd', 'threadpool_limits': 'an_mass_native_guard_threadpool_limits'}, 'abcd_an_mass_native_guard')
_AN_NAMESPACES['abcd_an_mass_scan'] = _ANNamespace('abcd_an_common', {'CACHE_VERSION': 'an_mass_scan_CACHE_VERSION', 'COLORS': 'an_mass_scan_COLORS', 'LogNorm': 'an_mass_scan_LogNorm', 'MASS_EDGES': 'an_mass_scan_MASS_EDGES', 'PARTNER_ISO_EDGES': 'an_mass_scan_PARTNER_ISO_EDGES', 'Path': 'an_mass_scan_Path', 'REGIONS': 'an_mass_scan_REGIONS', 'SIDM_DIR': 'an_mass_scan_SIDM_DIR', 'STATES': 'an_mass_scan_STATES', '_figures': 'an_mass_scan__figures', '_finite_median': 'an_mass_scan__finite_median', '_heatmap': 'an_mass_scan__heatmap', '_load_native': 'an_mass_scan__load_native', '_mass_key': 'an_mass_scan__mass_key', '_matrix': 'an_mass_scan__matrix', '_metadata_number': 'an_mass_scan__metadata_number', '_moments': 'an_mass_scan__moments', '_new_plane': 'an_mass_scan__new_plane', '_reduce_four_axes': 'an_mass_scan__reduce_four_axes', '_safe_ratio': 'an_mass_scan__safe_ratio', '_sum_planes': 'an_mass_scan__sum_planes', '_title': 'an_mass_scan__title', '_validate_native': 'an_mass_scan__validate_native', '_window_key': 'an_mass_scan__window_key', '_window_tables': 'an_mass_scan__window_tables', 'buffer_regions': 'an_mass_scan_buffer_regions', 'common': 'an_mass_scan_common', 'folder': 'an_mass_scan_folder', 'gc': 'an_mass_scan_gc', 'hashlib': 'an_mass_scan_hashlib', 'json': 'an_mass_scan_json', 'np': 'an_mass_scan_np', 'pd': 'an_mass_scan_pd', 'pickle': 'an_mass_scan_pickle', 'plt': 'an_mass_scan_plt', 'review': 'an_mass_scan_review', 'run_mass_scan': 'an_mass_scan_run_mass_scan', 'statistics_from_regions': 'an_mass_scan_statistics_from_regions', 'sys': 'an_mass_scan_sys'}, 'abcd_an_mass_scan')
_AN_NAMESPACES['abcd_an_mc'] = _ANNamespace('abcd_an_common', {'CACHE_VERSION': 'an_mc_CACHE_VERSION', 'COLORS': 'an_mc_COLORS', 'LogNorm': 'an_mc_LogNorm', 'Path': 'an_mc_Path', 'REGIONS': 'an_mc_REGIONS', 'SIDM_DIR': 'an_mc_SIDM_DIR', 'SPEC': 'an_mc_SPEC', 'STATES': 'an_mc_STATES', '_efficiency_table': 'an_mc__efficiency_table', '_fixed_model_scan': 'an_mc__fixed_model_scan', '_fixed_scan_figures': 'an_mc__fixed_scan_figures', '_load_projected_mc': 'an_mc__load_projected_mc', '_make_figures': 'an_mc__make_figures', '_make_tables': 'an_mc__make_tables', '_mass_figures': 'an_mc__mass_figures', '_plane_plot': 'an_mc__plane_plot', '_rebin_plane': 'an_mc__rebin_plane', '_reduce_state': 'an_mc__reduce_state', '_region_masks': 'an_mc__region_masks', '_signal_label': 'an_mc__signal_label', '_windows': 'an_mc__windows', 'buffer_regions': 'an_mc_buffer_regions', 'buffer_statistics': 'an_mc_buffer_statistics', 'common': 'an_mc_common', 'folder': 'an_mc_folder', 'gc': 'an_mc_gc', 'hashlib': 'an_mc_hashlib', 'json': 'an_mc_json', 'np': 'an_mc_np', 'pd': 'an_mc_pd', 'pickle': 'an_mc_pickle', 'plt': 'an_mc_plt', 'project_cube': 'an_mc_project_cube', 'run_mc_studies': 'an_mc_run_mc_studies', 'statistics_from_regions': 'an_mc_statistics_from_regions', 'sys': 'an_mc_sys'}, 'abcd_an_mc')
_AN_NAMESPACES['abcd_an_optimization_comparison'] = _ANNamespace('abcd_an_plots', {'Line2D': 'an_optimization_comparison_Line2D', 'Normalize': 'an_optimization_comparison_Normalize', 'Path': 'an_optimization_comparison_Path', '_AN_HELPER_DIR': 'an_optimization_comparison__AN_HELPER_DIR', '_MODEL_PARAMETERS': 'an_optimization_comparison__MODEL_PARAMETERS', '_SIGNIFICANCE_METRICS': 'an_optimization_comparison__SIGNIFICANCE_METRICS', '_check': 'an_optimization_comparison__check', '_check_close': 'an_optimization_comparison__check_close', '_model_legend': 'an_optimization_comparison__model_legend', '_model_style': 'an_optimization_comparison__model_style', '_paired_axes': 'an_optimization_comparison__paired_axes', '_plot_style': 'an_optimization_comparison__plot_style', '_prepare_version': 'an_optimization_comparison__prepare_version', '_scatter_models': 'an_optimization_comparison__scatter_models', '_significance_figure': 'an_optimization_comparison__significance_figure', '_truth': 'an_optimization_comparison__truth', '_yield_figure': 'an_optimization_comparison__yield_figure', 'asimov_significance': 'an_optimization_comparison_asimov_significance', 'make_optimization_comparison': 'an_optimization_comparison_make_optimization_comparison', 'np': 'an_optimization_comparison_np', 'pd': 'an_optimization_comparison_pd', 'plt': 'an_optimization_comparison_plt', 'sha256': 'an_optimization_comparison_sha256', 'sys': 'an_optimization_comparison_sys'}, 'abcd_an_optimization_comparison')
_AN_NAMESPACES['abcd_an_plot_notes'] = _ANNamespace('abcd_an_plots', {'PLOT_NOTES': 'an_plot_notes_PLOT_NOTES', 'notebook_figure_text': 'an_plot_notes_notebook_figure_text'}, 'abcd_an_plot_notes')
_AN_NAMESPACES['abcd_an_rebin_study'] = _ANNamespace('abcd_an_plots', {'COARSE_X': 'an_rebin_study_COARSE_X', 'COARSE_Y': 'an_rebin_study_COARSE_Y', 'FINE_X': 'an_rebin_study_FINE_X', 'FIXED_X': 'an_rebin_study_FIXED_X', 'FIXED_Y': 'an_rebin_study_FIXED_Y', 'LogNorm': 'an_rebin_study_LogNorm', 'PatchCollection': 'an_rebin_study_PatchCollection', 'REGIONS': 'an_rebin_study_REGIONS', 'Rectangle': 'an_rebin_study_Rectangle', 'SCOPES': 'an_rebin_study_SCOPES', '_audit_regions': 'an_rebin_study__audit_regions', '_cell_table': 'an_rebin_study__cell_table', '_comparison': 'an_rebin_study__comparison', '_crosses_boundary': 'an_rebin_study__crosses_boundary', '_edge_index': 'an_rebin_study__edge_index', '_fixed_blocks': 'an_rebin_study__fixed_blocks', '_full_masks': 'an_rebin_study__full_masks', '_nominal_binning_figure': 'an_rebin_study__nominal_binning_figure', '_note': 'an_rebin_study__note', '_rectangles_from_edges': 'an_rebin_study__rectangles_from_edges', '_region': 'an_rebin_study__region', '_validate_partition': 'an_rebin_study__validate_partition', 'make_nominal_binning_figures': 'an_rebin_study_make_nominal_binning_figures', 'make_rebin_study': 'an_rebin_study_make_rebin_study', 'np': 'an_rebin_study_np', 'pd': 'an_rebin_study_pd', 'plt': 'an_rebin_study_plt'}, 'abcd_an_rebin_study')
_AN_NAMESPACES['abcd_an_report'] = _ANNamespace('abcd_an_plots', {'Path': 'an_report_Path', 'SECTION_LABELS': 'an_report_SECTION_LABELS', '_update_report_inline_figures': 'an_report__update_report_inline_figures', '_with_output_png': 'an_report__with_output_png', 'an_summary_tables': 'an_report_an_summary_tables', 'appendix_sections': 'an_report_appendix_sections', 'apply_explicit_plane_axis_labels': 'an_report_apply_explicit_plane_axis_labels', 'apply_notebook09_style': 'an_report_apply_notebook09_style', 'attach_final_mass_validation': 'an_report_attach_final_mass_validation', 'build_report': 'an_report_build_report', 'compact_mass_scan_presentation': 'an_report_compact_mass_scan_presentation', 'composition_figure': 'an_report_composition_figure', 'composition_result': 'an_report_composition_result', 'datetime': 'an_report_datetime', 'feedback_placement': 'an_report_feedback_placement', 'feedback_rank': 'an_report_feedback_rank', 'feedback_status': 'an_report_feedback_status', 'figure_notebook_text': 'an_report_figure_notebook_text', 'figure_section': 'an_report_figure_section', 'file_hash': 'an_report_file_hash', 'fourmu_inventory': 'an_report_fourmu_inventory', 'full_nominal_plane': 'an_report_full_nominal_plane', 'hashlib': 'an_report_hashlib', 'json': 'an_report_json', 'json_default': 'an_report_json_default', 'main_order': 'an_report_main_order', 'main_placement': 'an_report_main_placement', 'merge_result': 'an_report_merge_result', 'np': 'an_report_np', 'pd': 'an_report_pd', 'plt': 'an_report_plt', 'rebin_summary': 'an_report_rebin_summary', 'redundant_table_aliases': 'an_report_redundant_table_aliases', 'save_report': 'an_report_save_report', 'show_appendix': 'an_report_show_appendix', 'show_feedback': 'an_report_show_feedback', 'show_figure': 'an_report_show_figure', 'show_main': 'an_report_show_main', 'show_section': 'an_report_show_section', 'timezone': 'an_report_timezone', 'update_report_figures': 'an_report_update_report_figures', 'validation_scan_summary': 'an_report_validation_scan_summary'}, 'abcd_an_report')
_AN_NAMESPACES['abcd_an_schematic'] = _ANNamespace('abcd_an_plots', {'BOUNDARY': 'an_schematic_BOUNDARY', 'BUFFER_EDGE': 'an_schematic_BUFFER_EDGE', 'BUFFER_FILL': 'an_schematic_BUFFER_FILL', 'Rectangle': 'an_schematic_Rectangle', 'SR_FILL': 'an_schematic_SR_FILL', 'SR_RED': 'an_schematic_SR_RED', 'draw_buffer_schematic': 'an_schematic_draw_buffer_schematic', 'plt': 'an_schematic_plt'}, 'abcd_an_schematic')
_AN_NAMESPACES['abcd_an_signal_groups'] = _ANNamespace('abcd_an_plots', {'BUFFER_ID': 'an_signal_groups_BUFFER_ID', 'COLORS': 'an_signal_groups_COLORS', 'GROUPS': 'an_signal_groups_GROUPS', 'GROUP_KEYS': 'an_signal_groups_GROUP_KEYS', 'LogNorm': 'an_signal_groups_LogNorm', 'Path': 'an_signal_groups_Path', 'REGIONS': 'an_signal_groups_REGIONS', '_canvas': 'an_signal_groups__canvas', '_control_argmax': 'an_signal_groups__control_argmax', '_fixed_figure': 'an_signal_groups__fixed_figure', '_group_maxima': 'an_signal_groups__group_maxima', '_legend': 'an_signal_groups__legend', '_model_label': 'an_signal_groups__model_label', '_model_statistics': 'an_signal_groups__model_statistics', '_nominal_figure': 'an_signal_groups__nominal_figure', '_purity_figure': 'an_signal_groups__purity_figure', '_sample_parameters': 'an_signal_groups__sample_parameters', '_scan_axes': 'an_signal_groups__scan_axes', '_scan_paths': 'an_signal_groups__scan_paths', '_selected_models': 'an_signal_groups__selected_models', '_signal_planes': 'an_signal_groups__signal_planes', '_statistics_figure': 'an_signal_groups__statistics_figure', '_trace_figure': 'an_signal_groups__trace_figure', '_validate_all120': 'an_signal_groups__validate_all120', 'buffer_regions': 'an_signal_groups_buffer_regions', 'make_signal_group_study': 'an_signal_groups_make_signal_group_study', 'np': 'an_signal_groups_np', 'pd': 'an_signal_groups_pd', 'plt': 'an_signal_groups_plt'}, 'abcd_an_signal_groups')
_AN_NAMESPACES['abcd_an_support_plots'] = _ANNamespace('abcd_an_plots', {'_FINALIZE_NAMESPACES': '_FINALIZE_NAMESPACES', 'finalize_iso_buffer_plots_Rectangle': 'finalize_iso_buffer_plots_Rectangle', 'finalize_iso_buffer_plots__cut': 'finalize_iso_buffer_plots__cut', 'finalize_iso_buffer_plots__overlay': 'finalize_iso_buffer_plots__overlay', 'finalize_iso_buffer_plots_np': 'finalize_iso_buffer_plots_np', 'finalize_iso_buffer_plots_patheffects': 'finalize_iso_buffer_plots_patheffects'}, 'abcd_an_support_plots')
_AN_NAMESPACES['abcd_an_vr_planes'] = _ANNamespace('abcd_an_plots', {'COARSE_X': 'an_vr_planes_COARSE_X', 'COARSE_Y': 'an_vr_planes_COARSE_Y', 'Normalize': 'an_vr_planes_Normalize', 'Patch': 'an_vr_planes_Patch', 'Path': 'an_vr_planes_Path', 'Rectangle': 'an_vr_planes_Rectangle', 'STATES': 'an_vr_planes_STATES', '_atomic_geometry': 'an_vr_planes__atomic_geometry', '_cell_integral': 'an_vr_planes__cell_integral', '_check_regions': 'an_vr_planes__check_regions', '_coarse_cell_records': 'an_vr_planes__coarse_cell_records', '_coarsen': 'an_vr_planes__coarsen', '_plane_figure': 'an_vr_planes__plane_figure', '_public_basis': 'an_vr_planes__public_basis', '_public_masks': 'an_vr_planes__public_masks', '_public_records': 'an_vr_planes__public_records', '_regions': 'an_vr_planes__regions', 'make_vr_plane_figures': 'an_vr_planes_make_vr_plane_figures', 'np': 'an_vr_planes_np', 'pd': 'an_vr_planes_pd', 'plt': 'an_vr_planes_plt', 'threadpool_limits': 'an_vr_planes_threadpool_limits', 'vr_plane_binning_edges': 'an_vr_planes_vr_plane_binning_edges'}, 'abcd_an_vr_planes')
_AN_NAMESPACES['abcd_llp_2mu2e'] = _ANNamespace('abcd_an_common', {'CASES': 'an_llp_2mu2e_CASES', 'COLORS': 'an_llp_2mu2e_COLORS', 'CURRENT': 'an_llp_2mu2e_CURRENT', 'ISO_LABEL': 'an_llp_2mu2e_ISO_LABEL', 'MODULE_DIR': 'an_llp_2mu2e_MODULE_DIR', 'Path': 'an_llp_2mu2e_Path', 'VR_HIGH': 'an_llp_2mu2e_VR_HIGH', '_baseline_table': 'an_llp_2mu2e__baseline_table', '_coarsen_isolation_tail': 'an_llp_2mu2e__coarsen_isolation_tail', '_count_fingerprint': 'an_llp_2mu2e__count_fingerprint', '_data_row': 'an_llp_2mu2e__data_row', '_existing_rectangles': 'an_llp_2mu2e__existing_rectangles', '_figures': 'an_llp_2mu2e__figures', '_gate_policy': 'an_llp_2mu2e__gate_policy', '_isolation_choice_figure': 'an_llp_2mu2e__isolation_choice_figure', '_isolation_choice_tables': 'an_llp_2mu2e__isolation_choice_tables', '_key': 'an_llp_2mu2e__key', '_moments': 'an_llp_2mu2e__moments', '_policy_data_row': 'an_llp_2mu2e__policy_data_row', '_public_angular_scan': 'an_llp_2mu2e__public_angular_scan', '_put': 'an_llp_2mu2e__put', '_read_new_data': 'an_llp_2mu2e__read_new_data', '_rectangles': 'an_llp_2mu2e__rectangles', '_register_angular_requests': 'an_llp_2mu2e__register_angular_requests', '_request_regions': 'an_llp_2mu2e__request_regions', '_resolve_data': 'an_llp_2mu2e__resolve_data', '_reuse_linear_queries': 'an_llp_2mu2e__reuse_linear_queries', '_validate_common_isolation': 'an_llp_2mu2e__validate_common_isolation', '_validate_split_uncertainties': 'an_llp_2mu2e__validate_split_uncertainties', 'asimov_significance': 'an_llp_2mu2e_asimov_significance', 'ast': 'an_llp_2mu2e_ast', 'buffer_regions': 'an_llp_2mu2e_buffer_regions', 'common': 'an_llp_2mu2e_common', 'data02': 'an_llp_2mu2e_data02', 'folder': 'an_llp_2mu2e_folder', 'gc': 'an_llp_2mu2e_gc', 'hashlib': 'an_llp_2mu2e_hashlib', 'json': 'an_llp_2mu2e_json', 'make_two_mu_evidence': 'an_llp_2mu2e_make_two_mu_evidence', 'mc02': 'an_llp_2mu2e_mc02', 'np': 'an_llp_2mu2e_np', 'pd': 'an_llp_2mu2e_pd', 'pickle': 'an_llp_2mu2e_pickle', 'plt': 'an_llp_2mu2e_plt', 'qr': 'an_llp_2mu2e_qr', 'solve_triangular': 'an_llp_2mu2e_solve_triangular', 'statistics_from_regions': 'an_llp_2mu2e_statistics_from_regions', 'sys': 'an_llp_2mu2e_sys', 'threadpool_limits': 'an_llp_2mu2e_threadpool_limits'}, 'abcd_llp_2mu2e')
_AN_NAMESPACES['abcd_llp_4mu'] = _ANNamespace('abcd_an_common', {'ANGLE_LABEL': 'an_llp_4mu_ANGLE_LABEL', 'BACKGROUND_COLORS': 'an_llp_4mu_BACKGROUND_COLORS', 'CASES': 'an_llp_4mu_CASES', 'COMMON_ANGLE_EDGES': 'an_llp_4mu_COMMON_ANGLE_EDGES', 'COMMON_ANGLE_LABEL': 'an_llp_4mu_COMMON_ANGLE_LABEL', 'COMMON_ISO_EDGES': 'an_llp_4mu_COMMON_ISO_EDGES', 'ISO_LABEL': 'an_llp_4mu_ISO_LABEL', 'Path': 'an_llp_4mu_Path', 'REGION_COLORS': 'an_llp_4mu_REGION_COLORS', 'SOURCE_SPEC': 'an_llp_4mu_SOURCE_SPEC', 'SPEC': 'an_llp_4mu_SPEC', 'STATES': 'an_llp_4mu_STATES', '_NUMERICAL_SUFFIXES': 'an_llp_4mu__NUMERICAL_SUFFIXES', '_angular_acceptance_figure': 'an_llp_4mu__angular_acceptance_figure', '_approved_review_cache': 'an_llp_4mu__approved_review_cache', '_baseline_figure': 'an_llp_4mu__baseline_figure', '_composition_figure': 'an_llp_4mu__composition_figure', '_contamination_figure': 'an_llp_4mu__contamination_figure', '_current_figures': 'an_llp_4mu__current_figures', '_load_sources': 'an_llp_4mu__load_sources', '_mass_upper_figure': 'an_llp_4mu__mass_upper_figure', '_moments': 'an_llp_4mu__moments', '_observations': 'an_llp_4mu__observations', '_prediction_ratio_figure': 'an_llp_4mu__prediction_ratio_figure', '_prepare_current_study': 'an_llp_4mu__prepare_current_study', '_projection_rows': 'an_llp_4mu__projection_rows', '_record': 'an_llp_4mu__record', '_register_point': 'an_llp_4mu__register_point', '_style': 'an_llp_4mu__style', '_support_figure': 'an_llp_4mu__support_figure', '_validate_current_tables': 'an_llp_4mu__validate_current_tables', 'base': 'an_llp_4mu_base', 'common': 'an_llp_4mu_common', 'hashlib': 'an_llp_4mu_hashlib', 'json': 'an_llp_4mu_json', 'make_four_mu_evidence': 'an_llp_4mu_make_four_mu_evidence', 'mass': 'an_llp_4mu_mass', 'np': 'an_llp_4mu_np', 'pd': 'an_llp_4mu_pd', 'pickle': 'an_llp_4mu_pickle', 'plt': 'an_llp_4mu_plt', 'style_axes': 'an_llp_4mu_style_axes', 'threadpool_limits': 'an_llp_4mu_threadpool_limits'}, 'abcd_llp_4mu')
_AN_NAMESPACES['abcd_llp_nominal_4mu'] = _ANNamespace('abcd_an_common', {'AUTHORIZATION': 'an_llp_nominal_4mu_AUTHORIZATION', 'AXES': 'an_llp_nominal_4mu_AXES', 'CACHE_NAME': 'an_llp_nominal_4mu_CACHE_NAME', 'FINALIZE_DIR': 'an_llp_nominal_4mu_FINALIZE_DIR', 'Path': 'an_llp_nominal_4mu_Path', 'SIDM_DIR': 'an_llp_nominal_4mu_SIDM_DIR', 'SPEC': 'an_llp_nominal_4mu_SPEC', '_assert_no_nominal_A_overlap': 'an_llp_nominal_4mu__assert_no_nominal_A_overlap', '_assert_query': 'an_llp_nominal_4mu__assert_query', '_axis_edges': 'an_llp_nominal_4mu__axis_edges', '_digest_object': 'an_llp_nominal_4mu__digest_object', '_gate_evidence': 'an_llp_nominal_4mu__gate_evidence', '_prediction_row': 'an_llp_nominal_4mu__prediction_row', '_query_records': 'an_llp_nominal_4mu__query_records', '_read_controls': 'an_llp_nominal_4mu__read_controls', '_reader_fingerprint': 'an_llp_nominal_4mu__reader_fingerprint', '_scalar_sum': 'an_llp_nominal_4mu__scalar_sum', '_scope_configuration': 'an_llp_nominal_4mu__scope_configuration', '_synthetic_guard_checks': 'an_llp_nominal_4mu__synthetic_guard_checks', '_validate_counts': 'an_llp_nominal_4mu__validate_counts', 'ast': 'an_llp_nominal_4mu_ast', 'common': 'an_llp_nominal_4mu_common', 'folder': 'an_llp_nominal_4mu_folder', 'gc': 'an_llp_nominal_4mu_gc', 'hashlib': 'an_llp_nominal_4mu_hashlib', 'hist': 'an_llp_nominal_4mu_hist', 'json': 'an_llp_nominal_4mu_json', 'make_nominal_four_mu_evidence': 'an_llp_nominal_4mu_make_nominal_four_mu_evidence', 'np': 'an_llp_nominal_4mu_np', 'pd': 'an_llp_nominal_4mu_pd', 'pickle': 'an_llp_nominal_4mu_pickle', 'sys': 'an_llp_nominal_4mu_sys'}, 'abcd_llp_nominal_4mu')
_AN_NAMESPACES['abcd_llp_planes'] = _ANNamespace('abcd_an_common', {'ANGLE_LABEL': 'an_llp_planes_ANGLE_LABEL', 'CASES': 'an_llp_planes_CASES', 'FOUR_MU_BENCHMARK': 'an_llp_planes_FOUR_MU_BENCHMARK', 'ISO_LABEL': 'an_llp_planes_ISO_LABEL', 'LEADING_ISO_LABEL': 'an_llp_planes_LEADING_ISO_LABEL', 'LogNorm': 'an_llp_planes_LogNorm', 'Normalize': 'an_llp_planes_Normalize', 'Patch': 'an_llp_planes_Patch', 'Path': 'an_llp_planes_Path', 'Rectangle': 'an_llp_planes_Rectangle', 'STATES': 'an_llp_planes_STATES', 'X_EDGES': 'an_llp_planes_X_EDGES', 'Y_EDGES': 'an_llp_planes_Y_EDGES', '_bounds': 'an_llp_planes__bounds', '_conservation': 'an_llp_planes__conservation', '_data_figure': 'an_llp_planes__data_figure', '_digest': 'an_llp_planes__digest', '_draw_plane': 'an_llp_planes__draw_plane', '_four_mu_absolute_union_audit': 'an_llp_planes__four_mu_absolute_union_audit', '_four_mu_complete_data_check': 'an_llp_planes__four_mu_complete_data_check', '_four_mu_reference_checks': 'an_llp_planes__four_mu_reference_checks', '_four_mu_review_counts': 'an_llp_planes__four_mu_review_counts', '_gate_cells': 'an_llp_planes__gate_cells', '_geometry': 'an_llp_planes__geometry', '_key': 'an_llp_planes__key', '_load': 'an_llp_planes__load', '_load_public_counts': 'an_llp_planes__load_public_counts', '_mask': 'an_llp_planes__mask', '_mc_figure': 'an_llp_planes__mc_figure', '_overlay': 'an_llp_planes__overlay', '_put': 'an_llp_planes__put', '_reconstruct': 'an_llp_planes__reconstruct', '_region': 'an_llp_planes__region', '_region_bounds': 'an_llp_planes__region_bounds', '_region_moments': 'an_llp_planes__region_moments', '_two_mu_absolute_union_audit': 'an_llp_planes__two_mu_absolute_union_audit', '_two_mu_additional_public_counts': 'an_llp_planes__two_mu_additional_public_counts', '_two_mu_complete_data_check': 'an_llp_planes__two_mu_complete_data_check', 'four_mu_plane_queries': 'an_llp_planes_four_mu_plane_queries', 'hashlib': 'an_llp_planes_hashlib', 'json': 'an_llp_planes_json', 'make_shared_plane_figures': 'an_llp_planes_make_shared_plane_figures', 'np': 'an_llp_planes_np', 'pd': 'an_llp_planes_pd', 'pickle': 'an_llp_planes_pickle', 'plt': 'an_llp_planes_plt', 'threadpool_limits': 'an_llp_planes_threadpool_limits', 'two_mu_plane_queries': 'an_llp_planes_two_mu_plane_queries'}, 'abcd_llp_planes')
_AN_NAMESPACES['abcd_llp_report'] = _ANNamespace('abcd_an_plots', {'ANGLE_LABEL': 'an_llp_report_ANGLE_LABEL', 'ISO_LABEL': 'an_llp_report_ISO_LABEL', 'Image': 'an_llp_report_Image', 'LEADING_ISO_LABEL': 'an_llp_report_LEADING_ISO_LABEL', 'MATCHED_FAMILIES': 'an_llp_report_MATCHED_FAMILIES', 'Markdown': 'an_llp_report_Markdown', 'OUTPUT_NAME': 'an_llp_report_OUTPUT_NAME', 'Path': 'an_llp_report_Path', 'REUSED_FIGURES': 'an_llp_report_REUSED_FIGURES', 'Rectangle': 'an_llp_report_Rectangle', 'SELECTIONS': 'an_llp_report_SELECTIONS', 'SOURCE_FOLDERS': 'an_llp_report_SOURCE_FOLDERS', '_assert_source_selections': 'an_llp_report__assert_source_selections', '_baseline_schematic': 'an_llp_report__baseline_schematic', '_boundary_schematic': 'an_llp_report__boundary_schematic', '_cleanup': 'an_llp_report__cleanup', '_first_slide': 'an_llp_report__first_slide', '_four_mu_nominal_presentation': 'an_llp_report__four_mu_nominal_presentation', '_four_mu_nominal_yield_figures': 'an_llp_report__four_mu_nominal_yield_figures', '_json_default': 'an_llp_report__json_default', '_matched_plot_families': 'an_llp_report__matched_plot_families', '_notebook_guide': 'an_llp_report__notebook_guide', '_presentation_figures': 'an_llp_report__presentation_figures', '_protected_sources': 'an_llp_report__protected_sources', '_reading_rank': 'an_llp_report__reading_rank', '_report_tables': 'an_llp_report__report_tables', '_reused_title': 'an_llp_report__reused_title', '_save_new_figures': 'an_llp_report__save_new_figures', '_scope_four_mu_evidence': 'an_llp_report__scope_four_mu_evidence', '_sha256': 'an_llp_report__sha256', '_slide_plan': 'an_llp_report__slide_plan', '_symbolic_axes': 'an_llp_report__symbolic_axes', '_validate_report': 'an_llp_report__validate_report', 'build_llp_report': 'an_llp_report_build_llp_report', 'datetime': 'an_llp_report_datetime', 'display': 'an_llp_report_display', 'hashlib': 'an_llp_report_hashlib', 'json': 'an_llp_report_json', 'np': 'an_llp_report_np', 'pd': 'an_llp_report_pd', 'plt': 'an_llp_report_plt', 'show_llp_backup': 'an_llp_report_show_llp_backup', 'show_llp_case_tables': 'an_llp_report_show_llp_case_tables', 'show_llp_figure': 'an_llp_report_show_llp_figure', 'show_llp_four_mu_case': 'an_llp_report_show_llp_four_mu_case', 'show_llp_schematics': 'an_llp_report_show_llp_schematics', 'show_llp_slide': 'an_llp_report_show_llp_slide', 'show_llp_table': 'an_llp_report_show_llp_table', 'shutil': 'an_llp_report_shutil', 'timezone': 'an_llp_report_timezone'}, 'abcd_llp_report')
_AN_NAMESPACES['abcd_llp_scan_plots'] = _ANNamespace('abcd_an_plots', {'ANGLE_LABEL': 'an_llp_scan_plots_ANGLE_LABEL', 'COMMON_ANGLE_LABEL': 'an_llp_scan_plots_COMMON_ANGLE_LABEL', 'FixedLocator': 'an_llp_scan_plots_FixedLocator', 'FuncFormatter': 'an_llp_scan_plots_FuncFormatter', 'ISO_LABEL': 'an_llp_scan_plots_ISO_LABEL', 'LEADING_ISO_LABEL': 'an_llp_scan_plots_LEADING_ISO_LABEL', 'Line2D': 'an_llp_scan_plots_Line2D', 'PREDICTION_ALPHA': 'an_llp_scan_plots_PREDICTION_ALPHA', 'PREDICTION_COLOR': 'an_llp_scan_plots_PREDICTION_COLOR', 'Patch': 'an_llp_scan_plots_Patch', 'STATES': 'an_llp_scan_plots_STATES', '_closure_scan_presentation': 'an_llp_scan_plots__closure_scan_presentation', '_format_scan_tick': 'an_llp_scan_plots__format_scan_tick', '_ratio_legend': 'an_llp_scan_plots__ratio_legend', '_ratio_moments': 'an_llp_scan_plots__ratio_moments', 'closure_scan_figure': 'an_llp_scan_plots_closure_scan_figure', 'np': 'an_llp_scan_plots_np', 'plt': 'an_llp_scan_plots_plt', 'prediction_ratio_figure': 'an_llp_scan_plots_prediction_ratio_figure', 'style_axes': 'an_llp_scan_plots_style_axes'}, 'abcd_llp_scan_plots')
_AN_NAMESPACES['abcd_llp_slide_notes'] = _ANNamespace('abcd_an_plots', {'_AN_FOUR_MU': 'an_llp_slide_notes__AN_FOUR_MU', '_AN_METHOD': 'an_llp_slide_notes__AN_METHOD', '_AN_NOMINAL': 'an_llp_slide_notes__AN_NOMINAL', '_AN_VALIDATION': 'an_llp_slide_notes__AN_VALIDATION', '_card': 'an_llp_slide_notes__card', '_data_uncertainty_note': 'an_llp_slide_notes__data_uncertainty_note', '_fourmu_current_guide': 'an_llp_slide_notes__fourmu_current_guide', '_guide_family': 'an_llp_slide_notes__guide_family', 'slide_guide': 'an_llp_slide_notes_slide_guide'}, 'abcd_llp_slide_notes')
_AN_NAMESPACES['abcd_signal_yield_safety'] = _ANNamespace('abcd_an_plots', {'CAUTION': 'an_signal_yield_safety_CAUTION', 'FancyBboxPatch': 'an_signal_yield_safety_FancyBboxPatch', 'LIFETIME_COLORS': 'an_signal_yield_safety_LIFETIME_COLORS', 'Line2D': 'an_signal_yield_safety_Line2D', 'Patch': 'an_signal_yield_safety_Patch', 'Path': 'an_signal_yield_safety_Path', 'REGIONS': 'an_signal_yield_safety_REGIONS', 'REGION_COLORS': 'an_signal_yield_safety_REGION_COLORS', 'SELECTION': 'an_signal_yield_safety_SELECTION', 'SPEC': 'an_signal_yield_safety_SPEC', 'STATES': 'an_signal_yield_safety_STATES', '_block_raw_data': 'an_signal_yield_safety__block_raw_data', '_clean_obsolete_reference_outputs': 'an_signal_yield_safety__clean_obsolete_reference_outputs', '_coarsen_review_scan': 'an_signal_yield_safety__coarsen_review_scan', '_control_max_figure': 'an_signal_yield_safety__control_max_figure', '_figure_title': 'an_signal_yield_safety__figure_title', '_guides': 'an_signal_yield_safety__guides', '_individual_figure': 'an_signal_yield_safety__individual_figure', '_masks': 'an_signal_yield_safety__masks', '_mass_bin_figure': 'an_signal_yield_safety__mass_bin_figure', '_mass_window_figure': 'an_signal_yield_safety__mass_window_figure', '_matrix_figure': 'an_signal_yield_safety__matrix_figure', '_normalization': 'an_signal_yield_safety__normalization', '_normalization_figure': 'an_signal_yield_safety__normalization_figure', '_parameters': 'an_signal_yield_safety__parameters', '_project': 'an_signal_yield_safety__project', '_record': 'an_signal_yield_safety__record', '_review_scan_evidence': 'an_signal_yield_safety__review_scan_evidence', '_review_scan_figure': 'an_signal_yield_safety__review_scan_figure', '_rule_figure': 'an_signal_yield_safety__rule_figure', '_scatter_figure': 'an_signal_yield_safety__scatter_figure', '_style': 'an_signal_yield_safety__style', '_tables': 'an_signal_yield_safety__tables', '_validate': 'an_signal_yield_safety__validate', 'build_signal_yield_safety': 'an_signal_yield_safety_build_signal_yield_safety', 'builtins': 'an_signal_yield_safety_builtins', 'contextmanager': 'an_signal_yield_safety_contextmanager', 'hashlib': 'an_signal_yield_safety_hashlib', 'io': 'an_signal_yield_safety_io', 'json': 'an_signal_yield_safety_json', 'np': 'an_signal_yield_safety_np', 'pd': 'an_signal_yield_safety_pd', 'pickle': 'an_signal_yield_safety_pickle', 'plt': 'an_signal_yield_safety_plt', 'sys': 'an_signal_yield_safety_sys', 'yaml': 'an_signal_yield_safety_yaml'}, 'abcd_signal_yield_safety')
_AN_NAMESPACES['_candidate_A_abcd_an_mc'] = _ANNamespace('abcd_an_plots', {'CACHE_VERSION': 'an__candidate_A_abcd_an_mc_CACHE_VERSION', 'COLORS': 'an__candidate_A_abcd_an_mc_COLORS', 'LogNorm': 'an__candidate_A_abcd_an_mc_LogNorm', 'ORIGINAL_SOURCE': 'an__candidate_A_abcd_an_mc_ORIGINAL_SOURCE', 'Path': 'an__candidate_A_abcd_an_mc_Path', 'REGIONS': 'an__candidate_A_abcd_an_mc_REGIONS', 'SIDM_DIR': 'an__candidate_A_abcd_an_mc_SIDM_DIR', 'SIDM_ROOT': 'an__candidate_A_abcd_an_mc_SIDM_ROOT', 'SPEC': 'an__candidate_A_abcd_an_mc_SPEC', 'STATES': 'an__candidate_A_abcd_an_mc_STATES', '_display_model_reason': 'an__candidate_A_abcd_an_mc__display_model_reason', '_efficiency_table': 'an__candidate_A_abcd_an_mc__efficiency_table', '_fixed_model_scan': 'an__candidate_A_abcd_an_mc__fixed_model_scan', '_fixed_scan_figures': 'an__candidate_A_abcd_an_mc__fixed_scan_figures', '_load_projected_mc': 'an__candidate_A_abcd_an_mc__load_projected_mc', '_make_figures': 'an__candidate_A_abcd_an_mc__make_figures', '_make_tables': 'an__candidate_A_abcd_an_mc__make_tables', '_mass_figures': 'an__candidate_A_abcd_an_mc__mass_figures', '_plane_plot': 'an__candidate_A_abcd_an_mc__plane_plot', '_primary_high': 'an__candidate_A_abcd_an_mc__primary_high', '_primary_math_label': 'an__candidate_A_abcd_an_mc__primary_math_label', '_rebin_plane': 'an__candidate_A_abcd_an_mc__rebin_plane', '_reduce_state': 'an__candidate_A_abcd_an_mc__reduce_state', '_region_masks': 'an__candidate_A_abcd_an_mc__region_masks', '_select_display_models': 'an__candidate_A_abcd_an_mc__select_display_models', '_signal_label': 'an__candidate_A_abcd_an_mc__signal_label', '_windows': 'an__candidate_A_abcd_an_mc__windows', 'buffer_regions': 'an__candidate_A_abcd_an_mc_buffer_regions', 'buffer_statistics': 'an__candidate_A_abcd_an_mc_buffer_statistics', 'candidate_source_provenance': 'an__candidate_A_abcd_an_mc_candidate_source_provenance', 'common': 'an__candidate_A_abcd_an_mc_common', 'folder': 'an__candidate_A_abcd_an_mc_folder', 'gc': 'an__candidate_A_abcd_an_mc_gc', 'hashlib': 'an__candidate_A_abcd_an_mc_hashlib', 'json': 'an__candidate_A_abcd_an_mc_json', 'np': 'an__candidate_A_abcd_an_mc_np', 'pd': 'an__candidate_A_abcd_an_mc_pd', 'pickle': 'an__candidate_A_abcd_an_mc_pickle', 'plt': 'an__candidate_A_abcd_an_mc_plt', 'project_cube': 'an__candidate_A_abcd_an_mc_project_cube', 'run_mc_studies': 'an__candidate_A_abcd_an_mc_run_mc_studies', 'statistics_from_regions': 'an__candidate_A_abcd_an_mc_statistics_from_regions', 'sys': 'an__candidate_A_abcd_an_mc_sys'}, '_candidate_A_abcd_an_mc')
_AN_NAMESPACES['_candidate_A_abcd_an_rebin_study'] = _ANNamespace('abcd_an_plots', {'COARSE_X': 'an__candidate_A_abcd_an_rebin_study_COARSE_X', 'COARSE_Y': 'an__candidate_A_abcd_an_rebin_study_COARSE_Y', 'FINE_X': 'an__candidate_A_abcd_an_rebin_study_FINE_X', 'FIXED_X': 'an__candidate_A_abcd_an_rebin_study_FIXED_X', 'FIXED_Y': 'an__candidate_A_abcd_an_rebin_study_FIXED_Y', 'LogNorm': 'an__candidate_A_abcd_an_rebin_study_LogNorm', 'ORIGINAL_SOURCE': 'an__candidate_A_abcd_an_rebin_study_ORIGINAL_SOURCE', 'PatchCollection': 'an__candidate_A_abcd_an_rebin_study_PatchCollection', 'REGIONS': 'an__candidate_A_abcd_an_rebin_study_REGIONS', 'Rectangle': 'an__candidate_A_abcd_an_rebin_study_Rectangle', 'SCOPES': 'an__candidate_A_abcd_an_rebin_study_SCOPES', 'SIDM_ROOT': 'an__candidate_A_abcd_an_rebin_study_SIDM_ROOT', '_audit_regions': 'an__candidate_A_abcd_an_rebin_study__audit_regions', '_cell_table': 'an__candidate_A_abcd_an_rebin_study__cell_table', '_comparison': 'an__candidate_A_abcd_an_rebin_study__comparison', '_crosses_boundary': 'an__candidate_A_abcd_an_rebin_study__crosses_boundary', '_edge_index': 'an__candidate_A_abcd_an_rebin_study__edge_index', '_fixed_blocks': 'an__candidate_A_abcd_an_rebin_study__fixed_blocks', '_full_masks': 'an__candidate_A_abcd_an_rebin_study__full_masks', '_nominal_binning_figure': 'an__candidate_A_abcd_an_rebin_study__nominal_binning_figure', '_note': 'an__candidate_A_abcd_an_rebin_study__note', '_primary_high': 'an__candidate_A_abcd_an_rebin_study__primary_high', '_primary_math_label': 'an__candidate_A_abcd_an_rebin_study__primary_math_label', '_rectangles_from_edges': 'an__candidate_A_abcd_an_rebin_study__rectangles_from_edges', '_region': 'an__candidate_A_abcd_an_rebin_study__region', '_region_masks': 'an__candidate_A_abcd_an_rebin_study__region_masks', '_validate_partition': 'an__candidate_A_abcd_an_rebin_study__validate_partition', 'buffer_regions': 'an__candidate_A_abcd_an_rebin_study_buffer_regions', 'buffer_statistics': 'an__candidate_A_abcd_an_rebin_study_buffer_statistics', 'candidate_source_provenance': 'an__candidate_A_abcd_an_rebin_study_candidate_source_provenance', 'make_nominal_binning_figures': 'an__candidate_A_abcd_an_rebin_study_make_nominal_binning_figures', 'make_rebin_study': 'an__candidate_A_abcd_an_rebin_study_make_rebin_study', 'np': 'an__candidate_A_abcd_an_rebin_study_np', 'pd': 'an__candidate_A_abcd_an_rebin_study_pd', 'plt': 'an__candidate_A_abcd_an_rebin_study_plt'}, '_candidate_A_abcd_an_rebin_study')
_AN_NAMESPACES['_candidate_A_abcd_an_egm_study'] = _ANNamespace('abcd_an_plots', {'Line2D': 'an__candidate_A_abcd_an_egm_study_Line2D', 'MU_STATES': 'an__candidate_A_abcd_an_egm_study_MU_STATES', 'ORIGINAL_SOURCE': 'an__candidate_A_abcd_an_egm_study_ORIGINAL_SOURCE', 'Patch': 'an__candidate_A_abcd_an_egm_study_Patch', 'Path': 'an__candidate_A_abcd_an_egm_study_Path', 'REGIONS': 'an__candidate_A_abcd_an_egm_study_REGIONS', 'SIDM_ROOT': 'an__candidate_A_abcd_an_egm_study_SIDM_ROOT', '_abcd_statistics': 'an__candidate_A_abcd_an_egm_study__abcd_statistics', '_before_after': 'an__candidate_A_abcd_an_egm_study__before_after', '_efficiency': 'an__candidate_A_abcd_an_egm_study__efficiency', '_efficiency_models': 'an__candidate_A_abcd_an_egm_study__efficiency_models', '_gains': 'an__candidate_A_abcd_an_egm_study__gains', '_inventory': 'an__candidate_A_abcd_an_egm_study__inventory', '_known_derivatives': 'an__candidate_A_abcd_an_egm_study__known_derivatives', '_known_ratio_error': 'an__candidate_A_abcd_an_egm_study__known_ratio_error', '_model_axes': 'an__candidate_A_abcd_an_egm_study__model_axes', '_neff': 'an__candidate_A_abcd_an_egm_study__neff', '_nested_ratio': 'an__candidate_A_abcd_an_egm_study__nested_ratio', '_parameters': 'an__candidate_A_abcd_an_egm_study__parameters', '_partner_axis': 'an__candidate_A_abcd_an_egm_study__partner_axis', '_partner_intermediate': 'an__candidate_A_abcd_an_egm_study__partner_intermediate', '_partner_purity': 'an__candidate_A_abcd_an_egm_study__partner_purity', '_partner_tradeoff': 'an__candidate_A_abcd_an_egm_study__partner_tradeoff', '_primary_high': 'an__candidate_A_abcd_an_egm_study__primary_high', '_primary_math_label': 'an__candidate_A_abcd_an_egm_study__primary_math_label', '_region_efficiency': 'an__candidate_A_abcd_an_egm_study__region_efficiency', '_region_masks': 'an__candidate_A_abcd_an_egm_study__region_masks', '_sensitivity_gain': 'an__candidate_A_abcd_an_egm_study__sensitivity_gain', 'asimov_significance': 'an__candidate_A_abcd_an_egm_study_asimov_significance', 'buffer_regions': 'an__candidate_A_abcd_an_egm_study_buffer_regions', 'buffer_statistics': 'an__candidate_A_abcd_an_egm_study_buffer_statistics', 'candidate_source_provenance': 'an__candidate_A_abcd_an_egm_study_candidate_source_provenance', 'hashlib': 'an__candidate_A_abcd_an_egm_study_hashlib', 'json': 'an__candidate_A_abcd_an_egm_study_json', 'make_egm_study': 'an__candidate_A_abcd_an_egm_study_make_egm_study', 'np': 'an__candidate_A_abcd_an_egm_study_np', 'pd': 'an__candidate_A_abcd_an_egm_study_pd', 'plt': 'an__candidate_A_abcd_an_egm_study_plt', 'run_partner_isolation_study': 'an__candidate_A_abcd_an_egm_study_run_partner_isolation_study'}, '_candidate_A_abcd_an_egm_study')
_AN_NAMESPACES['_candidate_A_abcd_an_signal_groups'] = _ANNamespace('abcd_an_plots', {'BUFFER_ID': 'an__candidate_A_abcd_an_signal_groups_BUFFER_ID', 'COLORS': 'an__candidate_A_abcd_an_signal_groups_COLORS', 'GROUPS': 'an__candidate_A_abcd_an_signal_groups_GROUPS', 'GROUP_KEYS': 'an__candidate_A_abcd_an_signal_groups_GROUP_KEYS', 'LogNorm': 'an__candidate_A_abcd_an_signal_groups_LogNorm', 'ORIGINAL_SOURCE': 'an__candidate_A_abcd_an_signal_groups_ORIGINAL_SOURCE', 'Path': 'an__candidate_A_abcd_an_signal_groups_Path', 'REGIONS': 'an__candidate_A_abcd_an_signal_groups_REGIONS', 'SIDM_ROOT': 'an__candidate_A_abcd_an_signal_groups_SIDM_ROOT', '_canvas': 'an__candidate_A_abcd_an_signal_groups__canvas', '_control_argmax': 'an__candidate_A_abcd_an_signal_groups__control_argmax', '_fixed_figure': 'an__candidate_A_abcd_an_signal_groups__fixed_figure', '_group_maxima': 'an__candidate_A_abcd_an_signal_groups__group_maxima', '_legend': 'an__candidate_A_abcd_an_signal_groups__legend', '_model_label': 'an__candidate_A_abcd_an_signal_groups__model_label', '_model_statistics': 'an__candidate_A_abcd_an_signal_groups__model_statistics', '_nominal_figure': 'an__candidate_A_abcd_an_signal_groups__nominal_figure', '_primary_high': 'an__candidate_A_abcd_an_signal_groups__primary_high', '_primary_math_label': 'an__candidate_A_abcd_an_signal_groups__primary_math_label', '_purity_figure': 'an__candidate_A_abcd_an_signal_groups__purity_figure', '_region_masks': 'an__candidate_A_abcd_an_signal_groups__region_masks', '_sample_parameters': 'an__candidate_A_abcd_an_signal_groups__sample_parameters', '_scan_axes': 'an__candidate_A_abcd_an_signal_groups__scan_axes', '_scan_paths': 'an__candidate_A_abcd_an_signal_groups__scan_paths', '_selected_models': 'an__candidate_A_abcd_an_signal_groups__selected_models', '_signal_planes': 'an__candidate_A_abcd_an_signal_groups__signal_planes', '_statistics_figure': 'an__candidate_A_abcd_an_signal_groups__statistics_figure', '_trace_figure': 'an__candidate_A_abcd_an_signal_groups__trace_figure', '_validate_all120': 'an__candidate_A_abcd_an_signal_groups__validate_all120', 'buffer_regions': 'an__candidate_A_abcd_an_signal_groups_buffer_regions', 'buffer_statistics': 'an__candidate_A_abcd_an_signal_groups_buffer_statistics', 'candidate_source_provenance': 'an__candidate_A_abcd_an_signal_groups_candidate_source_provenance', 'make_signal_group_study': 'an__candidate_A_abcd_an_signal_groups_make_signal_group_study', 'np': 'an__candidate_A_abcd_an_signal_groups_np', 'pd': 'an__candidate_A_abcd_an_signal_groups_pd', 'plt': 'an__candidate_A_abcd_an_signal_groups_plt'}, '_candidate_A_abcd_an_signal_groups')
_AN_NAMESPACES['_candidate_A_abcd_an_followup'] = _ANNamespace('abcd_an_plots', {'ORIGINAL_SOURCE': 'an__candidate_A_abcd_an_followup_ORIGINAL_SOURCE', 'Path': 'an__candidate_A_abcd_an_followup_Path', 'SIDM_ROOT': 'an__candidate_A_abcd_an_followup_SIDM_ROOT', '_broad_surviving_signal_catalog': 'an__candidate_A_abcd_an_followup__broad_surviving_signal_catalog', '_primary_high': 'an__candidate_A_abcd_an_followup__primary_high', '_primary_math_label': 'an__candidate_A_abcd_an_followup__primary_math_label', '_region_masks': 'an__candidate_A_abcd_an_followup__region_masks', 'attach_fourmu_partner_evidence': 'an__candidate_A_abcd_an_followup_attach_fourmu_partner_evidence', 'buffer_model_trace': 'an__candidate_A_abcd_an_followup_buffer_model_trace', 'buffer_regions': 'an__candidate_A_abcd_an_followup_buffer_regions', 'buffer_statistics': 'an__candidate_A_abcd_an_followup_buffer_statistics', 'candidate_source_provenance': 'an__candidate_A_abcd_an_followup_candidate_source_provenance', 'fourmu_reconstruction_evidence': 'an__candidate_A_abcd_an_followup_fourmu_reconstruction_evidence', 'hashlib': 'an__candidate_A_abcd_an_followup_hashlib', 'json': 'an__candidate_A_abcd_an_followup_json', 'make_followup_figures': 'an__candidate_A_abcd_an_followup_make_followup_figures', 'make_signal_role_kinematics': 'an__candidate_A_abcd_an_followup_make_signal_role_kinematics', 'model_label': 'an__candidate_A_abcd_an_followup_model_label', 'nonclosure_scenarios': 'an__candidate_A_abcd_an_followup_nonclosure_scenarios', 'np': 'an__candidate_A_abcd_an_followup_np', 'pd': 'an__candidate_A_abcd_an_followup_pd', 'plt': 'an__candidate_A_abcd_an_followup_plt', 'rebin_comparison': 'an__candidate_A_abcd_an_followup_rebin_comparison', 'selection_summary': 'an__candidate_A_abcd_an_followup_selection_summary', 'yaml': 'an__candidate_A_abcd_an_followup_yaml'}, '_candidate_A_abcd_an_followup')
_AN_NAMESPACES['_candidate_A_abcd_an_cached_plots'] = _ANNamespace('abcd_an_plots', {'ANGLE_COLORS': 'an__candidate_A_abcd_an_cached_plots_ANGLE_COLORS', 'BUFFER_ID': 'an__candidate_A_abcd_an_cached_plots_BUFFER_ID', 'COLORS': 'an__candidate_A_abcd_an_cached_plots_COLORS', 'LOOSE_ID': 'an__candidate_A_abcd_an_cached_plots_LOOSE_ID', 'LogNorm': 'an__candidate_A_abcd_an_cached_plots_LogNorm', 'MASS_LABELS': 'an__candidate_A_abcd_an_cached_plots_MASS_LABELS', 'Normalize': 'an__candidate_A_abcd_an_cached_plots_Normalize', 'ORIGINAL_SOURCE': 'an__candidate_A_abcd_an_cached_plots_ORIGINAL_SOURCE', 'Path': 'an__candidate_A_abcd_an_cached_plots_Path', 'Rectangle': 'an__candidate_A_abcd_an_cached_plots_Rectangle', 'SIDM_ROOT': 'an__candidate_A_abcd_an_cached_plots_SIDM_ROOT', 'STATES': 'an__candidate_A_abcd_an_cached_plots_STATES', '_add': 'an__candidate_A_abcd_an_cached_plots__add', '_approach_closure': 'an__candidate_A_abcd_an_cached_plots__approach_closure', '_axes': 'an__candidate_A_abcd_an_cached_plots__axes', '_background_significance_comparison': 'an__candidate_A_abcd_an_cached_plots__background_significance_comparison', '_bool': 'an__candidate_A_abcd_an_cached_plots__bool', '_boundaries': 'an__candidate_A_abcd_an_cached_plots__boundaries', '_closure_scan': 'an__candidate_A_abcd_an_cached_plots__closure_scan', '_closure_summary': 'an__candidate_A_abcd_an_cached_plots__closure_summary', '_control_counts': 'an__candidate_A_abcd_an_cached_plots__control_counts', '_data_planes': 'an__candidate_A_abcd_an_cached_plots__data_planes', '_figure_section': 'an__candidate_A_abcd_an_cached_plots__figure_section', '_gap_mc_closure': 'an__candidate_A_abcd_an_cached_plots__gap_mc_closure', '_gap_purity': 'an__candidate_A_abcd_an_cached_plots__gap_purity', '_gap_support': 'an__candidate_A_abcd_an_cached_plots__gap_support', '_loose_mc_closure': 'an__candidate_A_abcd_an_cached_plots__loose_mc_closure', '_loose_tradeoff': 'an__candidate_A_abcd_an_cached_plots__loose_tradeoff', '_modelwise_significance': 'an__candidate_A_abcd_an_cached_plots__modelwise_significance', '_nominal_contamination': 'an__candidate_A_abcd_an_cached_plots__nominal_contamination', '_prediction_table': 'an__candidate_A_abcd_an_cached_plots__prediction_table', '_primary_high': 'an__candidate_A_abcd_an_cached_plots__primary_high', '_primary_math_label': 'an__candidate_A_abcd_an_cached_plots__primary_math_label', '_region_masks': 'an__candidate_A_abcd_an_cached_plots__region_masks', '_scan_label': 'an__candidate_A_abcd_an_cached_plots__scan_label', '_scan_selected': 'an__candidate_A_abcd_an_cached_plots__scan_selected', '_schematic': 'an__candidate_A_abcd_an_cached_plots__schematic', '_selection': 'an__candidate_A_abcd_an_cached_plots__selection', '_vr_prediction': 'an__candidate_A_abcd_an_cached_plots__vr_prediction', 'buffer_regions': 'an__candidate_A_abcd_an_cached_plots_buffer_regions', 'buffer_statistics': 'an__candidate_A_abcd_an_cached_plots_buffer_statistics', 'candidate_source_provenance': 'an__candidate_A_abcd_an_cached_plots_candidate_source_provenance', 'make_cached_figures': 'an__candidate_A_abcd_an_cached_plots_make_cached_figures', 'make_nominal_yield_comparison': 'an__candidate_A_abcd_an_cached_plots_make_nominal_yield_comparison', 'np': 'an__candidate_A_abcd_an_cached_plots_np', 'pd': 'an__candidate_A_abcd_an_cached_plots_pd', 'plt': 'an__candidate_A_abcd_an_cached_plots_plt'}, '_candidate_A_abcd_an_cached_plots')
_AN_NAMESPACES['_candidate_A_abcd_an_vr_planes'] = _ANNamespace('abcd_an_plots', {'COARSE_X': 'an__candidate_A_abcd_an_vr_planes_COARSE_X', 'COARSE_Y': 'an__candidate_A_abcd_an_vr_planes_COARSE_Y', 'Normalize': 'an__candidate_A_abcd_an_vr_planes_Normalize', 'ORIGINAL_SOURCE': 'an__candidate_A_abcd_an_vr_planes_ORIGINAL_SOURCE', 'Patch': 'an__candidate_A_abcd_an_vr_planes_Patch', 'Path': 'an__candidate_A_abcd_an_vr_planes_Path', 'Rectangle': 'an__candidate_A_abcd_an_vr_planes_Rectangle', 'SIDM_ROOT': 'an__candidate_A_abcd_an_vr_planes_SIDM_ROOT', 'STATES': 'an__candidate_A_abcd_an_vr_planes_STATES', '_atomic_geometry': 'an__candidate_A_abcd_an_vr_planes__atomic_geometry', '_cell_integral': 'an__candidate_A_abcd_an_vr_planes__cell_integral', '_check_regions': 'an__candidate_A_abcd_an_vr_planes__check_regions', '_coarse_cell_records': 'an__candidate_A_abcd_an_vr_planes__coarse_cell_records', '_coarsen': 'an__candidate_A_abcd_an_vr_planes__coarsen', '_plane_figure': 'an__candidate_A_abcd_an_vr_planes__plane_figure', '_primary_high': 'an__candidate_A_abcd_an_vr_planes__primary_high', '_primary_math_label': 'an__candidate_A_abcd_an_vr_planes__primary_math_label', '_public_basis': 'an__candidate_A_abcd_an_vr_planes__public_basis', '_public_masks': 'an__candidate_A_abcd_an_vr_planes__public_masks', '_public_records': 'an__candidate_A_abcd_an_vr_planes__public_records', '_region_masks': 'an__candidate_A_abcd_an_vr_planes__region_masks', '_regions': 'an__candidate_A_abcd_an_vr_planes__regions', 'buffer_regions': 'an__candidate_A_abcd_an_vr_planes_buffer_regions', 'buffer_statistics': 'an__candidate_A_abcd_an_vr_planes_buffer_statistics', 'candidate_source_provenance': 'an__candidate_A_abcd_an_vr_planes_candidate_source_provenance', 'make_vr_plane_figures': 'an__candidate_A_abcd_an_vr_planes_make_vr_plane_figures', 'np': 'an__candidate_A_abcd_an_vr_planes_np', 'pd': 'an__candidate_A_abcd_an_vr_planes_pd', 'plt': 'an__candidate_A_abcd_an_vr_planes_plt', 'threadpool_limits': 'an__candidate_A_abcd_an_vr_planes_threadpool_limits', 'vr_plane_binning_edges': 'an__candidate_A_abcd_an_vr_planes_vr_plane_binning_edges'}, '_candidate_A_abcd_an_vr_planes')
_AN_NAMESPACES['_candidate_A_abcd_an_report'] = _ANNamespace('abcd_an_plots', {'ORIGINAL_SOURCE': 'an__candidate_A_abcd_an_report_ORIGINAL_SOURCE', 'Path': 'an__candidate_A_abcd_an_report_Path', 'SECTION_LABELS': 'an__candidate_A_abcd_an_report_SECTION_LABELS', 'SIDM_ROOT': 'an__candidate_A_abcd_an_report_SIDM_ROOT', '_primary_high': 'an__candidate_A_abcd_an_report__primary_high', '_primary_math_label': 'an__candidate_A_abcd_an_report__primary_math_label', '_region_masks': 'an__candidate_A_abcd_an_report__region_masks', '_update_report_inline_figures': 'an__candidate_A_abcd_an_report__update_report_inline_figures', '_with_output_png': 'an__candidate_A_abcd_an_report__with_output_png', 'an_summary_tables': 'an__candidate_A_abcd_an_report_an_summary_tables', 'appendix_sections': 'an__candidate_A_abcd_an_report_appendix_sections', 'apply_explicit_plane_axis_labels': 'an__candidate_A_abcd_an_report_apply_explicit_plane_axis_labels', 'apply_notebook09_style': 'an__candidate_A_abcd_an_report_apply_notebook09_style', 'attach_final_mass_validation': 'an__candidate_A_abcd_an_report_attach_final_mass_validation', 'buffer_regions': 'an__candidate_A_abcd_an_report_buffer_regions', 'buffer_statistics': 'an__candidate_A_abcd_an_report_buffer_statistics', 'build_report': 'an__candidate_A_abcd_an_report_build_report', 'candidate_source_provenance': 'an__candidate_A_abcd_an_report_candidate_source_provenance', 'compact_mass_scan_presentation': 'an__candidate_A_abcd_an_report_compact_mass_scan_presentation', 'composition_figure': 'an__candidate_A_abcd_an_report_composition_figure', 'composition_result': 'an__candidate_A_abcd_an_report_composition_result', 'datetime': 'an__candidate_A_abcd_an_report_datetime', 'feedback_placement': 'an__candidate_A_abcd_an_report_feedback_placement', 'feedback_rank': 'an__candidate_A_abcd_an_report_feedback_rank', 'feedback_status': 'an__candidate_A_abcd_an_report_feedback_status', 'figure_notebook_text': 'an__candidate_A_abcd_an_report_figure_notebook_text', 'figure_section': 'an__candidate_A_abcd_an_report_figure_section', 'file_hash': 'an__candidate_A_abcd_an_report_file_hash', 'fourmu_inventory': 'an__candidate_A_abcd_an_report_fourmu_inventory', 'full_nominal_plane': 'an__candidate_A_abcd_an_report_full_nominal_plane', 'hashlib': 'an__candidate_A_abcd_an_report_hashlib', 'json': 'an__candidate_A_abcd_an_report_json', 'json_default': 'an__candidate_A_abcd_an_report_json_default', 'main_order': 'an__candidate_A_abcd_an_report_main_order', 'main_placement': 'an__candidate_A_abcd_an_report_main_placement', 'merge_result': 'an__candidate_A_abcd_an_report_merge_result', 'np': 'an__candidate_A_abcd_an_report_np', 'pd': 'an__candidate_A_abcd_an_report_pd', 'plt': 'an__candidate_A_abcd_an_report_plt', 'rebin_summary': 'an__candidate_A_abcd_an_report_rebin_summary', 'redundant_table_aliases': 'an__candidate_A_abcd_an_report_redundant_table_aliases', 'save_report': 'an__candidate_A_abcd_an_report_save_report', 'show_appendix': 'an__candidate_A_abcd_an_report_show_appendix', 'show_feedback': 'an__candidate_A_abcd_an_report_show_feedback', 'show_figure': 'an__candidate_A_abcd_an_report_show_figure', 'show_main': 'an__candidate_A_abcd_an_report_show_main', 'show_section': 'an__candidate_A_abcd_an_report_show_section', 'timezone': 'an__candidate_A_abcd_an_report_timezone', 'update_report_figures': 'an__candidate_A_abcd_an_report_update_report_figures', 'validation_scan_summary': 'an__candidate_A_abcd_an_report_validation_scan_summary'}, '_candidate_A_abcd_an_report')
_AN_NAMESPACES['_candidate_A_abcd_an_an_reference'] = _ANNamespace('abcd_an_plots', {'COMPONENTS': 'an__candidate_A_abcd_an_an_reference_COMPONENTS', 'ORIGINAL_SOURCE': 'an__candidate_A_abcd_an_an_reference_ORIGINAL_SOURCE', 'Path': 'an__candidate_A_abcd_an_an_reference_Path', 'REFERENCE_NAME': 'an__candidate_A_abcd_an_an_reference_REFERENCE_NAME', 'REGIONS': 'an__candidate_A_abcd_an_an_reference_REGIONS', 'SIDM_ROOT': 'an__candidate_A_abcd_an_an_reference_SIDM_ROOT', '_channel_selection': 'an__candidate_A_abcd_an_an_reference__channel_selection', '_composition_inputs': 'an__candidate_A_abcd_an_an_reference__composition_inputs', '_document_crosswalk': 'an__candidate_A_abcd_an_an_reference__document_crosswalk', '_file_hash': 'an__candidate_A_abcd_an_an_reference__file_hash', '_primary_high': 'an__candidate_A_abcd_an_an_reference__primary_high', '_primary_math_label': 'an__candidate_A_abcd_an_an_reference__primary_math_label', '_reference_consistency': 'an__candidate_A_abcd_an_an_reference__reference_consistency', '_region_masks': 'an__candidate_A_abcd_an_an_reference__region_masks', '_signal_inputs': 'an__candidate_A_abcd_an_an_reference__signal_inputs', '_statistical_handoff': 'an__candidate_A_abcd_an_an_reference__statistical_handoff', 'attach_an_reference': 'an__candidate_A_abcd_an_an_reference_attach_an_reference', 'buffer_regions': 'an__candidate_A_abcd_an_an_reference_buffer_regions', 'buffer_statistics': 'an__candidate_A_abcd_an_an_reference_buffer_statistics', 'candidate_source_provenance': 'an__candidate_A_abcd_an_an_reference_candidate_source_provenance', 'hashlib': 'an__candidate_A_abcd_an_an_reference_hashlib', 'json': 'an__candidate_A_abcd_an_an_reference_json', 'np': 'an__candidate_A_abcd_an_an_reference_np', 'pd': 'an__candidate_A_abcd_an_an_reference_pd'}, '_candidate_A_abcd_an_an_reference')
abcd_4mu_loose_displacement = _AN_NAMESPACES['abcd_4mu_loose_displacement']
abcd_4mu_loose_displacement_data = _AN_NAMESPACES['abcd_4mu_loose_displacement_data']
abcd_4mu_loose_displacement_plots = _AN_NAMESPACES['abcd_4mu_loose_displacement_plots']
abcd_4mu_loose_displacement_report = _AN_NAMESPACES['abcd_4mu_loose_displacement_report']
abcd_4mu_loose_followup = _AN_NAMESPACES['abcd_4mu_loose_followup']
abcd_4mu_loose_followup_data = _AN_NAMESPACES['abcd_4mu_loose_followup_data']
abcd_4mu_loose_followup_plots = _AN_NAMESPACES['abcd_4mu_loose_followup_plots']
abcd_an_4mu = _AN_NAMESPACES['abcd_an_4mu']
abcd_an_4mu_mass = _AN_NAMESPACES['abcd_an_4mu_mass']
abcd_an_4mu_mass_plots = _AN_NAMESPACES['abcd_an_4mu_mass_plots']
abcd_an_4mu_plots = _AN_NAMESPACES['abcd_an_4mu_plots']
abcd_an_4mu_reference_plots = _AN_NAMESPACES['abcd_an_4mu_reference_plots']
abcd_an_4mu_report = _AN_NAMESPACES['abcd_an_4mu_report']
abcd_an_4mu_wp_comparison = _AN_NAMESPACES['abcd_an_4mu_wp_comparison']
abcd_an_an_reference = _AN_NAMESPACES['abcd_an_an_reference']
abcd_an_cached_plots = _AN_NAMESPACES['abcd_an_cached_plots']
abcd_an_data = _AN_NAMESPACES['abcd_an_data']
abcd_an_egm_study = _AN_NAMESPACES['abcd_an_egm_study']
abcd_an_extended_aux = _AN_NAMESPACES['abcd_an_extended_aux']
abcd_an_extended_data = _AN_NAMESPACES['abcd_an_extended_data']
abcd_an_extended_inputs = _AN_NAMESPACES['abcd_an_extended_inputs']
abcd_an_extended_mass = _AN_NAMESPACES['abcd_an_extended_mass']
abcd_an_extended_mass_plots = _AN_NAMESPACES['abcd_an_extended_mass_plots']
abcd_an_extended_mc = _AN_NAMESPACES['abcd_an_extended_mc']
abcd_an_extended_primary = _AN_NAMESPACES['abcd_an_extended_primary']
abcd_an_extended_report = _AN_NAMESPACES['abcd_an_extended_report']
abcd_an_extended_wp_review = _AN_NAMESPACES['abcd_an_extended_wp_review']
abcd_an_followup = _AN_NAMESPACES['abcd_an_followup']
abcd_an_mass_data = _AN_NAMESPACES['abcd_an_mass_data']
abcd_an_mass_eligible_plots = _AN_NAMESPACES['abcd_an_mass_eligible_plots']
abcd_an_mass_final = _AN_NAMESPACES['abcd_an_mass_final']
abcd_an_mass_final_plots = _AN_NAMESPACES['abcd_an_mass_final_plots']
abcd_an_mass_native_data = _AN_NAMESPACES['abcd_an_mass_native_data']
abcd_an_mass_native_guard = _AN_NAMESPACES['abcd_an_mass_native_guard']
abcd_an_mass_scan = _AN_NAMESPACES['abcd_an_mass_scan']
abcd_an_mc = _AN_NAMESPACES['abcd_an_mc']
abcd_an_optimization_comparison = _AN_NAMESPACES['abcd_an_optimization_comparison']
abcd_an_plot_notes = _AN_NAMESPACES['abcd_an_plot_notes']
abcd_an_rebin_study = _AN_NAMESPACES['abcd_an_rebin_study']
abcd_an_report = _AN_NAMESPACES['abcd_an_report']
abcd_an_schematic = _AN_NAMESPACES['abcd_an_schematic']
abcd_an_signal_groups = _AN_NAMESPACES['abcd_an_signal_groups']
abcd_an_support_plots = _AN_NAMESPACES['abcd_an_support_plots']
abcd_an_vr_planes = _AN_NAMESPACES['abcd_an_vr_planes']
abcd_llp_2mu2e = _AN_NAMESPACES['abcd_llp_2mu2e']
abcd_llp_4mu = _AN_NAMESPACES['abcd_llp_4mu']
abcd_llp_nominal_4mu = _AN_NAMESPACES['abcd_llp_nominal_4mu']
abcd_llp_planes = _AN_NAMESPACES['abcd_llp_planes']
abcd_llp_report = _AN_NAMESPACES['abcd_llp_report']
abcd_llp_scan_plots = _AN_NAMESPACES['abcd_llp_scan_plots']
abcd_llp_slide_notes = _AN_NAMESPACES['abcd_llp_slide_notes']
abcd_signal_yield_safety = _AN_NAMESPACES['abcd_signal_yield_safety']
_candidate_A_abcd_an_mc = _AN_NAMESPACES['_candidate_A_abcd_an_mc']
_candidate_A_abcd_an_rebin_study = _AN_NAMESPACES['_candidate_A_abcd_an_rebin_study']
_candidate_A_abcd_an_egm_study = _AN_NAMESPACES['_candidate_A_abcd_an_egm_study']
_candidate_A_abcd_an_signal_groups = _AN_NAMESPACES['_candidate_A_abcd_an_signal_groups']
_candidate_A_abcd_an_followup = _AN_NAMESPACES['_candidate_A_abcd_an_followup']
_candidate_A_abcd_an_cached_plots = _AN_NAMESPACES['_candidate_A_abcd_an_cached_plots']
_candidate_A_abcd_an_vr_planes = _AN_NAMESPACES['_candidate_A_abcd_an_vr_planes']
_candidate_A_abcd_an_report = _AN_NAMESPACES['_candidate_A_abcd_an_report']
_candidate_A_abcd_an_an_reference = _AN_NAMESPACES['_candidate_A_abcd_an_an_reference']


# BEGIN AN MODULE: abcd_an_common
"""AN-local support extracted from the validated finalization algorithms.

Only the APIs used by AN are retained. Physics function bodies are unchanged.
"""
import sys
from importlib import import_module as _finalize_import_module

class _FinalizeNamespace:
    """Forward a study API to its actual implementation, including rebinding."""

    def __init__(self, module, bindings):
        object.__setattr__(self, '_module', module)
        object.__setattr__(self, '_bindings', bindings)

    def __getattr__(self, name):
        module = _finalize_import_module(self._module)
        if name in ('__file__', '__name__'):
            return getattr(module, name)
        target = self._bindings.get(name)
        if target is None:
            raise AttributeError(name)
        return getattr(module, target)

    def __setattr__(self, name, value):
        target = self._bindings.get(name)
        if target is None:
            raise AttributeError(name)
        setattr(_finalize_import_module(self._module), target, value)
_FINALIZE_NAMESPACES = {}
_FINALIZE_NAMESPACES['abcd_4mu_final_data'] = _FinalizeNamespace('abcd_an_common', {'_atoms': 'finalize_4mu_final_data__atoms', '_basis': 'finalize_4mu_final_data__basis', '_blank_statistics': 'finalize_4mu_final_data__blank_statistics', '_bounds': 'finalize_4mu_final_data__bounds', '_public_inputs': 'finalize_4mu_final_data__public_inputs', '_public_masks': 'finalize_4mu_final_data__public_masks', '_rectangle': 'finalize_4mu_final_data__rectangle', '_statistics': 'finalize_4mu_final_data__statistics'})
_FINALIZE_NAMESPACES['abcd_4mu_final_mc'] = _FinalizeNamespace('abcd_an_common', {'_parameters': 'finalize_4mu_final_mc__parameters', 'candidate_masks': 'finalize_4mu_final_mc_candidate_masks', 'candidate_regions': 'finalize_4mu_final_mc_candidate_regions'})
_FINALIZE_NAMESPACES['abcd_finalize_common'] = _FinalizeNamespace('abcd_an_common', {'_comparison_split': '_comparison_split'})
_FINALIZE_NAMESPACES['review_mc_sr_working_points'] = _FinalizeNamespace('abcd_an_common', {'asimov_significance': 'finalize_review_mc_sr_working_points_asimov_significance'})
abcd_4mu_final_data = _FINALIZE_NAMESPACES['abcd_4mu_final_data']
abcd_4mu_final_mc = _FINALIZE_NAMESPACES['abcd_4mu_final_mc']
review_mc_sr_working_points = _FINALIZE_NAMESPACES['review_mc_sr_working_points']
from pathlib import Path as finalize_4mu_final_data_Path
import hashlib as finalize_4mu_final_data_hashlib
import json as finalize_4mu_final_data_json
import numpy as finalize_4mu_final_data_np
import pandas as finalize_4mu_final_data_pd
from scipy.linalg import qr as finalize_4mu_final_data_qr
from scipy.linalg import solve_triangular as finalize_4mu_final_data_solve_triangular
finalize_4mu_final_data_REGIONS = tuple('ABCD')
finalize_4mu_final_data_DATA_FIELDS = list(finalize_4mu_final_data_REGIONS) + ['var_' + region for region in finalize_4mu_final_data_REGIONS] + [region + '_error' for region in finalize_4mu_final_data_REGIONS] + ['pred', 'pred_error', 'kappa', 'kappa_error', 'min_data_count', 'min_sideband_count']

def finalize_4mu_final_data__public_inputs(notebook_dir):
    public, sources, checks = ({}, [], [])
    original_manifests = []
    for folder, window, low, high, states in (('02_4mu_VR1_summary_outputs', 'low', 0.0, 150.0, ('PP', 'PD', 'DP', 'DD')), ('04_4mu_VR2_summary_outputs', 'intermediate', 150.0, 300.0, ('PP', 'PD', 'DP'))):
        directory = notebook_dir / folder
        manifest = finalize_4mu_final_data_json.loads((directory / 'manifest.json').read_text())
        settings = manifest['settings']
        if (settings['topology'], settings['current_hist'], settings['mass_min'], settings['mass_max'], settings['partner_iso_low'], settings['partner_iso_high'], settings['purity_limit']) != ('4mu', 'abcd6d_4mu', low, high, 0.0, 0.5, 0.1):
            raise AssertionError('The released 4μ selection differs from the current definition.')
        grid = finalize_4mu_final_data_pd.read_csv(directory / 'grid.csv', float_precision='round_trip')
        data = grid.loc[grid.source.eq('DATA')]
        if not set(data.plane.unique()).issubset(states):
            raise AssertionError('The previous release table contains an unexpected displacement state.')
        selected = data.loc[data.approved.eq(True)]
        if not selected.signal_hypotheses.eq(120).all():
            raise AssertionError('Previously released observations also require the 120-model gate.')
        values = selected[list('ABCD')].to_numpy(float)
        variances = selected[['var_' + region for region in finalize_4mu_final_data_REGIONS]].to_numpy(float)
        if not finalize_4mu_final_data_np.isfinite(values).all() or (values < 0).any() or (not finalize_4mu_final_data_np.array_equal(values, finalize_4mu_final_data_np.rint(values))) or (not finalize_4mu_final_data_np.array_equal(values, variances)):
            raise AssertionError('Previously released data observations must have integer counts and variance equal to N.')
        for state in states:
            public[window + '_' + state] = selected.loc[selected.plane.eq(state)].to_dict('records')
        for name in ('manifest.json', 'grid.csv', 'scan.csv', 'input_manifest.csv', 'figure_manifest.csv'):
            path = directory / name
            sources.append(finalize_4mu_final_data__record(path, 'Previously released 4μ data and provenance for the same selection'))
        original = finalize_4mu_final_data_pd.read_csv(directory / 'input_manifest.csv')
        original = original.loc[original.source.eq('DATA selected VR candidates')]
        if len(original) != 68:
            raise AssertionError('The existing 4μ data production must contain 68 source files.')
        original_manifests.append(original[['path', 'size_bytes', 'sha256']].sort_values('path').reset_index(drop=True))
        checks.append(dict(scope=folder, check='Verify released data counts and the all-120 gate at the same mass, displacement and partner isolation', passed=True))
    vr1_manifest, vr2_manifest = original_manifests
    finalize_4mu_final_data_pd.testing.assert_frame_equal(vr1_manifest, vr2_manifest, check_dtype=False)
    checks.append(dict(scope='Provenance', check='02 and 04 use the same path, size and SHA256 metadata for 68 original data files without opening the files', passed=True))
    pinned = finalize_4mu_final_data_pd.read_csv(notebook_dir / '08_4mu_VR2_focused_outputs' / 'input_manifest.csv')
    for row in pinned.itertuples():
        path = _an_4mu_historical_path(notebook_dir, row.path)
        if path.suffix not in ('.csv', '.json'):
            raise AssertionError('The provenance check in 08 must not open the original data.')
        record = finalize_4mu_final_data__record(path, 'Released source hash from 04 pinned by 08')
        if (record['sha256'], record['size_bytes']) != (row.sha256, row.size_bytes):
            raise AssertionError('The released 04 cache differs from the input manifest pinned by 08.')
    primary = finalize_4mu_final_data_pd.read_csv(notebook_dir / '04_4mu_VR2_summary_outputs' / 'grid.csv', float_precision='round_trip')
    for folder, name in (('06_4mu_WP_comparison_outputs', 'shared_grid.csv'), ('08_4mu_VR2_focused_outputs', 'full_vr2_closure.csv')):
        path = notebook_dir / folder / name
        if folder == '06_4mu_WP_comparison_outputs' and (not path.is_file()):
            manifest_path = notebook_dir / folder / 'manifest.json'
            maintenance = finalize_4mu_final_data_json.loads(manifest_path.read_text()).get('export_maintenance', {})
            aliases = [row for row in maintenance.get('canonical_exports', []) if row.get('alias') == name]
            canonical = notebook_dir / '04_4mu_VR2_summary_outputs' / 'grid.csv'
            if len(aliases) != 1 or not canonical.is_file() or _an_4mu_historical_path(notebook_dir, aliases[0].get('canonical_path', '')).resolve() != canonical.resolve():
                raise AssertionError('The 06 shared grid requires an archived record of the identical canonical CSV.')
            record = finalize_4mu_final_data__record(canonical, 'Verify that the 06 shared grid matches the canonical export')
            if (record['sha256'], record['size_bytes']) != (aliases[0].get('sha256'), aliases[0].get('size_bytes')):
                raise AssertionError('The archived hash or size of the 06 shared grid differs from the canonical CSV.')
            sources.append(finalize_4mu_final_data__record(manifest_path, 'Archived canonical export record for the 06 shared grid'))
            path = canonical
        other = finalize_4mu_final_data_pd.read_csv(path, float_precision='round_trip')
        fields = ['plane', 'source', 'tx', 'ty', 'approved'] + list(finalize_4mu_final_data_REGIONS) + ['var_' + region for region in finalize_4mu_final_data_REGIONS]
        left = primary.loc[primary.source.eq('DATA'), fields].sort_values(['plane', 'tx', 'ty']).reset_index(drop=True)
        right = other.loc[other.source.eq('DATA'), fields].sort_values(['plane', 'tx', 'ty']).reset_index(drop=True)
        finalize_4mu_final_data_pd.testing.assert_frame_equal(left, right, check_dtype=False, rtol=1e-10, atol=1e-10)
        sources.append(finalize_4mu_final_data__record(path, 'Regression check of the reuse of released 04 observations in 06 and 08'))
        checks.append(dict(scope=folder, check='Regression check against the released data observations used by 04', passed=True))
    return (public, sources, checks)

def finalize_4mu_final_data__record(path, role):
    return dict(source=role, path=str(path), size_bytes=path.stat().st_size, sha256=finalize_4mu_final_data_hashlib.sha256(path.read_bytes()).hexdigest(), original_data_file=False)

def finalize_4mu_final_data__atoms(plane):
    x = finalize_4mu_final_data_np.r_[plane['xedges'], finalize_4mu_final_data_np.inf]
    y = finalize_4mu_final_data_np.r_[-finalize_4mu_final_data_np.inf, plane['yedges'], finalize_4mu_final_data_np.inf]
    return finalize_4mu_final_data_pd.DataFrame([dict(xlow=x[i], xhigh=x[i + 1], ylow=y[j], yhigh=y[j + 1]) for i in range(len(x) - 1) for j in range(len(y) - 1)])

def finalize_4mu_final_data__rectangle(atoms, xlow, xhigh, ylow, yhigh):
    return ((atoms.xlow >= xlow) & (atoms.xhigh <= xhigh) & (atoms.ylow >= ylow) & (atoms.yhigh <= yhigh)).to_numpy(bool)

def finalize_4mu_final_data__bounds(spec, region):
    low = region in 'AC'
    high = region in 'AB'
    return (0.0 if low else spec['b_iso'], spec['a_iso'] if low else finalize_4mu_final_data_np.inf, spec['a_phi'] if high else -finalize_4mu_final_data_np.inf, finalize_4mu_final_data_np.inf if high else spec['c_phi'])

def finalize_4mu_final_data__public_masks(records, atoms):
    masks, counts, seen = ([], [], {})
    for row in records:
        spec = dict(a_iso=row['tx'], b_iso=row['tx'], a_phi=row['ty'], c_phi=row['ty'])
        for region in finalize_4mu_final_data_REGIONS:
            mask = finalize_4mu_final_data__rectangle(atoms, *finalize_4mu_final_data__bounds(spec, region))
            token = finalize_4mu_final_data_np.packbits(mask).tobytes()
            value = float(row[region])
            if token in seen:
                finalize_4mu_final_data_np.testing.assert_allclose(seen[token], value, rtol=0, atol=1e-08)
            elif mask.any():
                seen[token] = value
                masks.append(mask)
                counts.append(value)
    return (masks, finalize_4mu_final_data_np.asarray(counts), set(seen))

def finalize_4mu_final_data__basis(masks, counts, width=None):
    matrix = finalize_4mu_final_data_np.asarray(masks, float)
    if not len(matrix):
        return (finalize_4mu_final_data_np.empty((0 if width is None else width, 0)), finalize_4mu_final_data_np.empty(0), 0)
    q, r, pivots = finalize_4mu_final_data_qr(matrix.T, mode='economic', pivoting=True)
    rank = int(finalize_4mu_final_data_np.count_nonzero(finalize_4mu_final_data_np.abs(finalize_4mu_final_data_np.diag(r)) > 1e-09))
    basis = q[:, :rank]
    responses = finalize_4mu_final_data_solve_triangular(r[:rank, :rank].T, counts[pivots[:rank]], lower=True)
    finalize_4mu_final_data_np.testing.assert_allclose(matrix @ basis @ responses, counts, rtol=0, atol=1e-06)
    return (basis, responses, rank)

def finalize_4mu_final_data__blank_statistics():
    return {name: finalize_4mu_final_data_np.nan for name in finalize_4mu_final_data_DATA_FIELDS}

def finalize_4mu_final_data__statistics(values):
    result = dict(values)
    for region in finalize_4mu_final_data_REGIONS:
        result['var_' + region] = values[region]
        result[region + '_error'] = finalize_4mu_final_data_np.sqrt(values[region])
    a, b, c, d = (values[region] for region in finalize_4mu_final_data_REGIONS)
    result.update(pred=finalize_4mu_final_data_np.nan, pred_error=finalize_4mu_final_data_np.nan, kappa=finalize_4mu_final_data_np.nan, kappa_error=finalize_4mu_final_data_np.nan, min_data_count=min(values.values()), min_sideband_count=min(b, c, d))
    if d <= 0:
        return result
    pred = b * c / d
    result['pred'] = pred
    if b <= 0 or c <= 0:
        return result
    variance = pred * pred * (1 / b + 1 / c + 1 / d)
    result.update(pred_error=finalize_4mu_final_data_np.sqrt(variance), kappa=a / pred, kappa_error=finalize_4mu_final_data_np.sqrt(a / pred ** 2 + a * a * variance / pred ** 4))
    return result
from pathlib import Path
import hashlib
import coffea.util
import numpy as np
if int(np.__version__.split('.')[0]) < 2:
    import numpy.core as _numpy_core
    import numpy.core.multiarray as _numpy_multiarray
    import numpy.core.numeric as _numpy_numeric
    sys.modules.setdefault('numpy._core', _numpy_core)
    sys.modules.setdefault('numpy._core.multiarray', _numpy_multiarray)
    sys.modules.setdefault('numpy._core.numeric', _numpy_numeric)
COMPARISON_VARIABLES = ('iso0', 'iso1', 'disp0', 'disp1', 'abs_dphi', 'ljlj_mass')

def _comparison_hash(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()

def _comparison_group(sample):
    if sample.startswith('QCD_'):
        return 'QCD'
    if sample.startswith('DYJetsTo'):
        return 'DY'
    if sample == 'TTJets':
        return 'TTJets'
    if sample in {'WW', 'WZ', 'ZZ'}:
        return 'Diboson'
    raise ValueError(f'Unexpected MC background sample: {sample}')

def _comparison_split(edges, threshold):
    matches = np.flatnonzero(np.isclose(edges, float(threshold), rtol=0, atol=1e-12))
    if len(matches) != 1:
        raise ValueError(f'A requested threshold is not a unique stored bin edge: {threshold}')
    return int(matches[0]) + 1

def _comparison_validate_arrays(values, variances):
    if variances is None or values.shape != variances.shape:
        raise ValueError('Weighted values and sumw2 must have the same shape.')
    if not np.isfinite(values).all() or not np.isfinite(variances).all():
        raise ValueError('The selected histogram contains nonfinite weights or sumw2.')
    if np.any(variances < 0):
        raise ValueError('The selected histogram contains negative sumw2.')

def _comparison_plane(values, variances, xedges, yedges):
    values = np.asarray(values, dtype=float).copy()
    variances = np.asarray(variances, dtype=float).copy()
    _comparison_validate_arrays(values, variances)
    xedges = np.asarray(xedges, dtype=float).copy()
    yedges = np.asarray(yedges, dtype=float).copy()
    if values.shape != (len(xedges) + 1, len(yedges) + 1):
        raise ValueError('The 2D plane must contain both numeric flow bins on each axis.')
    return dict(values=values, variances=variances, xedges=xedges, yedges=yedges)

def _comparison_add(target, incoming, component):
    if target is None:
        target = _comparison_plane(incoming['values'], incoming['variances'], incoming['xedges'], incoming['yedges'])
        target['values'][:] = 0
        target['variances'][:] = 0
        target['components'] = {}
    if not all((np.array_equal(target[key], incoming[key]) for key in ('xedges', 'yedges'))):
        raise ValueError('Cannot combine planes with different numeric bin edges.')
    target['values'] += incoming['values']
    target['variances'] += incoming['variances']
    if component not in target['components']:
        target['components'][component] = dict(values=np.zeros_like(incoming['values']), variances=np.zeros_like(incoming['variances']))
    target['components'][component]['values'] += incoming['values']
    target['components'][component]['variances'] += incoming['variances']
    return target

def _comparison_payload(path, source):
    loaded = coffea.util.load(path)
    outputs = loaded.get('out', loaded) if isinstance(loaded, dict) else None
    if outputs is None or set(outputs) != {path.stem}:
        raise ValueError(f'The payload sample identity does not match its file name: {path}')
    payload = outputs[path.stem]
    metadata = payload.get('metadata', {})
    if set(metadata.get('is_data', ())) != {False}:
        raise ValueError(f'Only explicitly identified MC backgrounds may be loaded: {path}')
    if set(metadata.get('unweighted_hist', ())) != {False}:
        raise ValueError(f'A weighted production is required: {path}')
    if {str(value) for value in metadata.get('year', ())} != {'2018'}:
        raise ValueError(f'The payload must have a unique 2018 year: {path}')
    if 'hists' not in payload or 'cutflow' not in payload:
        raise ValueError(f'Missing histograms or production cutflows: {path}')
    return (loaded, payload)

def _comparison_validate_hist(histogram, path):
    if histogram.storage_type.__name__ != 'Weight':
        raise ValueError(f'Weight storage is required: {path}')
    for axis in histogram.axes:
        if not axis.traits.discrete and (not (axis.traits.underflow and axis.traits.overflow)):
            raise ValueError(f'Numeric flow bins are required: {path}/{axis.name}')

def _comparison_current_cube(payload, path, config):
    expected_hists = {f'abcd6d_{topology}' for topology in ('2mu2e', '4mu')} | {f'abcd6d_ref_{topology}_{pair}' for topology in ('2mu2e', '4mu') for pair in ('iso0_vs_iso1', 'iso0_vs_abs_dphi', 'disp0_vs_disp1')}
    if set(payload['hists']) != expected_hists:
        raise ValueError(f'The current 6D campaign histogram schema differs: {path}')
    histogram = payload['hists'][config['current_hist']]
    _comparison_validate_hist(histogram, path)
    if tuple((axis.name for axis in histogram.axes)) != ('channel',) + COMPARISON_VARIABLES:
        raise ValueError(f'Current 6D axis order mismatch: {path}')
    channel_axis = histogram.axes['channel']
    if list(channel_axis) != [config['expected_current_channel']] or not channel_axis.traits.discrete or channel_axis.traits.underflow or channel_axis.traits.overflow:
        raise ValueError(f'Current topology channel identity/flow mismatch: {path}')
    expected_edges = {'iso0': [0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.75, 1, 2, 5], 'iso1': [0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.75, 1, 2, 5], 'disp0': np.arange(-0.5, 12, 1), 'disp1': np.arange(-0.5, 10 if config['topology'] == '2mu2e' else 12, 1), 'abs_dphi': [0, 0.5, 1, 1.5, 2, 2.2, 2.4, 2.6, 2.7, 2.8, 2.9, 3, 3.05, 3.1, np.pi], 'ljlj_mass': [0, 50, 100, 150, 200, 300, 400, 600, 800, 1000, 1500, 2500]}
    edges = {name: np.asarray(histogram.axes[name].edges, dtype=float) for name in COMPARISON_VARIABLES}
    for name in COMPARISON_VARIABLES:
        expected = np.asarray(expected_edges[name], dtype=float)
        if edges[name].shape != expected.shape or not np.allclose(edges[name], expected, rtol=0, atol=1e-12):
            raise ValueError(f'Current campaign stored bin edges differ: {path}/{name}')
    weights, variances = (histogram.values(flow=True), histogram.variances(flow=True))
    expected_shape = (1,) + tuple((len(edges[name]) + 1 for name in COMPARISON_VARIABLES))
    if variances is None or weights.shape != expected_shape or variances.shape != expected_shape:
        raise ValueError(f'Current 6D weighted values/variance shape mismatch: {path}')
    return (weights[0], variances[0], edges)

def _extension_data_payload(path):
    """Validate DATA identity without inspecting any DATA SR selection or values."""
    loaded = coffea.util.load(path)
    outputs = loaded.get('out', loaded) if isinstance(loaded, dict) else None
    if outputs is None or set(outputs) != {path.stem}:
        raise ValueError(f'DATA payload sample identity mismatch: {path}')
    payload = outputs[path.stem]
    metadata = payload.get('metadata', {})
    if set(metadata.get('is_data', [])) != {True}:
        raise ValueError(f'Explicit DATA metadata are required: {path}')
    if set(metadata.get('unweighted_hist', [])) != {False}:
        raise ValueError(f'Expected weighted DATA storage configuration: {path}')
    if {str(value) for value in metadata.get('year', [])} != {'2018'}:
        raise ValueError(f'Expected unique 2018 DATA metadata: {path}')
    return (loaded, payload)

def add_candidate(target, incoming, component):
    return dict(_comparison_add(target, incoming, component), kind='mu_dphi')

def candidate_input_record(path, source):
    return dict(source=source, path=str(path), size_bytes=path.stat().st_size, sha256=_comparison_hash(path))

def candidate_signal_paths(config):
    paths = []
    for path in sorted(config['signal_dir'].glob('*.coffea')):
        fields = path.stem.split('_')
        if len(fields) != 4 or fields[0] not in ('2Mu2E', '4Mu'):
            continue
        mass = float(fields[1].removesuffix('GeV').replace('p', '.'))
        if 200 <= mass <= 1000:
            paths.append(path)
    if len(paths) != 120 or any((sum((p.stem.startswith(decay + '_') for p in paths)) != 60 for decay in ('2Mu2E', '4Mu'))):
        raise ValueError('Expected 120 signal hypotheses across both decay topologies at 200–1000 GeV.')
    return paths
import numpy as finalize_review_mc_sr_working_points_np

def finalize_review_mc_sr_working_points_asimov_significance(signal, background, variance=None):
    """Known-background Z or the effective on/off auxiliary-count diagnostic.

    The small-s/b series integrates log(1+r)-log(1+alpha*r), where alpha is
    v/(b+v). It avoids cancellation without imposing a background floor.
    Negative signal, nonpositive background and invalid variance return NaN.
    """
    s, b = finalize_review_mc_sr_working_points_np.broadcast_arrays(finalize_review_mc_sr_working_points_np.asarray(signal, dtype=finalize_review_mc_sr_working_points_np.longdouble), finalize_review_mc_sr_working_points_np.asarray(background, dtype=finalize_review_mc_sr_working_points_np.longdouble))
    v = finalize_review_mc_sr_working_points_np.zeros_like(b) if variance is None else finalize_review_mc_sr_working_points_np.broadcast_to(finalize_review_mc_sr_working_points_np.asarray(variance, dtype=finalize_review_mc_sr_working_points_np.longdouble), b.shape)
    valid = finalize_review_mc_sr_working_points_np.isfinite(s) & finalize_review_mc_sr_working_points_np.isfinite(b) & finalize_review_mc_sr_working_points_np.isfinite(v) & (s >= 0) & (b > 0) & (v >= 0)
    result = finalize_review_mc_sr_working_points_np.full(s.shape, finalize_review_mc_sr_working_points_np.nan, dtype=finalize_review_mc_sr_working_points_np.longdouble)
    if not finalize_review_mc_sr_working_points_np.any(valid):
        return finalize_review_mc_sr_working_points_np.asarray(result, dtype=float)
    r, bv, vv = (s[valid] / b[valid], b[valid], v[valid])
    t = vv / bv
    alpha = t / (1 + t)
    small = r < finalize_review_mc_sr_working_points_np.longdouble('0.0001')
    f = finalize_review_mc_sr_working_points_np.zeros_like(r)
    for n in range(1, 9):
        coefficient = sum((alpha[small] ** k for k in range(n))) / (1 + t[small])
        f[small] += (-1) ** (n + 1) * coefficient * r[small] ** (n + 1) / (n * (n + 1))
    known = ~small & (vv == 0)
    f[known] = (1 + r[known]) * finalize_review_mc_sr_working_points_np.log1p(r[known]) - r[known]
    uncertain = ~small & (vv > 0)
    ru, tu, au = (r[uncertain], t[uncertain], alpha[uncertain])
    f[uncertain] = (1 + ru) * (finalize_review_mc_sr_working_points_np.log1p(ru) - finalize_review_mc_sr_working_points_np.log1p(au * ru)) - finalize_review_mc_sr_working_points_np.log1p(au * ru) / tu
    tolerance = 64 * finalize_review_mc_sr_working_points_np.finfo(finalize_review_mc_sr_working_points_np.longdouble).eps * finalize_review_mc_sr_working_points_np.maximum(1, r * r)
    f[(f < 0) & (f >= -tolerance)] = 0
    with finalize_review_mc_sr_working_points_np.errstate(invalid='ignore'):
        result[valid] = finalize_review_mc_sr_working_points_np.sqrt(2 * bv * f)
    return finalize_review_mc_sr_working_points_np.asarray(result, dtype=float)
import numpy as finalize_sideband_tradeoff_np
finalize_sideband_tradeoff_REGIONS = tuple('ABCD')

def finalize_sideband_tradeoff_statistics_from_regions(values, variances, min_neff=10.0):
    """Disjoint-region weighted statistics, without a denominator floor."""
    v = {r: float(values[r]) for r in finalize_sideband_tradeoff_REGIONS}
    w = {r: float(variances[r]) for r in finalize_sideband_tradeoff_REGIONS}
    if not finalize_sideband_tradeoff_np.isfinite(list(v.values()) + list(w.values())).all() or any((x < 0 for x in w.values())):
        raise ValueError('Regional yields and variances must be finite; variances nonnegative.')
    row = dict(pred=finalize_sideband_tradeoff_np.nan, pred_error=finalize_sideband_tradeoff_np.nan, kappa=finalize_sideband_tradeoff_np.nan, kappa_error=finalize_sideband_tradeoff_np.nan, pull=finalize_sideband_tradeoff_np.nan, status='UNDEFINED_PREDICTION', kappa_status='UNDEFINED_PREDICTION')
    for r in finalize_sideband_tradeoff_REGIONS:
        row.update({r: v[r], 'var_' + r: w[r], r + '_error': finalize_sideband_tradeoff_np.sqrt(w[r]), 'neff_' + r: v[r] ** 2 / w[r] if w[r] > 0 else finalize_sideband_tradeoff_np.nan})
    neffs = finalize_sideband_tradeoff_np.asarray([row['neff_' + r] for r in finalize_sideband_tradeoff_REGIONS])
    row.update(neff_min=float(neffs.min()), min_neff=float(neffs.min()), min_sideband_neff=float(neffs[1:].min()), low_stat=bool(not finalize_sideband_tradeoff_np.all(finalize_sideband_tradeoff_np.isfinite(neffs) & (neffs >= min_neff))))
    a, b, c, d = (v[r] for r in finalize_sideband_tradeoff_REGIONS)
    if d <= 0:
        row.update(status='NONPOSITIVE_D', kappa_status='NONPOSITIVE_D')
        return row
    pred = b * c / d
    vp = (c / d) ** 2 * w['B'] + (b / d) ** 2 * w['C'] + (b * c / d ** 2) ** 2 * w['D']
    row.update(pred=pred, pred_error=finalize_sideband_tradeoff_np.sqrt(vp), status='NONPOSITIVE_B_OR_C' if b <= 0 or c <= 0 else 'LOW_STAT_SIDEBAND' if not finalize_sideband_tradeoff_np.all(finalize_sideband_tradeoff_np.isfinite(neffs[1:]) & (neffs[1:] >= min_neff)) else 'OK')
    if pred > 0:
        row['kappa'] = a / pred
        if a > 0:
            row['kappa_error'] = finalize_sideband_tradeoff_np.sqrt(w['A'] / pred ** 2 + a ** 2 * vp / pred ** 4)
            row['kappa_status'] = 'LOW_STAT' if row['low_stat'] else 'OK'
        else:
            row['kappa_status'] = 'NONPOSITIVE_A_ERROR_UNDEFINED'
    else:
        row['kappa_status'] = 'NONPOSITIVE_PREDICTION'
    if w['A'] + vp > 0:
        row['pull'] = (a - pred) / finalize_sideband_tradeoff_np.sqrt(w['A'] + vp)
    return row
import numpy as finalize_4mu_final_mc_np
finalize_4mu_final_mc_common = _FINALIZE_NAMESPACES['abcd_finalize_common']

def finalize_4mu_final_mc_candidate_masks(plane, spec):
    """Disjoint rectangles with physical isolation and retained angle flows."""
    ai, ap, bi, cp = (float(spec[k]) for k in ('a_iso', 'a_phi', 'b_iso', 'c_phi'))
    if bi < ai or cp > ap:
        raise ValueError('A buffer must keep B/D outside A isolation and C/D below A angle.')
    for field, cut in (('xedges', ai), ('xedges', bi), ('yedges', ap), ('yedges', cp)):
        finalize_4mu_final_mc_common._comparison_split(plane[field], cut)
    x = finalize_4mu_final_mc_np.r_[-finalize_4mu_final_mc_np.inf, plane['xedges']][:, None]
    y = finalize_4mu_final_mc_np.r_[-finalize_4mu_final_mc_np.inf, plane['yedges']][None, :]
    return dict(A=(x >= 0) & (x < ai) & (y >= ap), B=(x >= bi) & (y >= ap), C=(x >= 0) & (x < ai) & (y < cp), D=(x >= bi) & (y < cp))

def finalize_4mu_final_mc_candidate_regions(plane, spec):
    """Exact weighted moments; no floors, clipping, or invented empty-bin errors."""
    return {r: dict(value=float(plane['values'][mask].sum()), variance=float(plane['variances'][mask].sum())) for r, mask in finalize_4mu_final_mc_candidate_masks(plane, spec).items()}

def finalize_4mu_final_mc__parameters(sample):
    decay, mass, dark, lifetime = sample.split('_')
    return dict(signal_decay=decay, matching_decay=decay == '4Mu', m_B_GeV=float(mass.removesuffix('GeV').replace('p', '.')), m_ZD_GeV=float(dark.removesuffix('GeV').replace('p', '.')), ctau_mm=float(lifetime.removesuffix('mm').replace('p', '.')))
# END AN MODULE: abcd_an_common

# BEGIN AN MODULE: abcd_4mu_loose_displacement
'''MC study for notebook 07 of the relaxed pixel-hit requirement and signal contamination in native mass windows.

Read only the original weighted 6D MC. Project the existing px<=2 and candidate px<=3 selections separately from the same input. This study excludes data, closure, WP optimization and limit calculations.
'''
from pathlib import Path as an_4mu_loose_displacement_Path
import gc as an_4mu_loose_displacement_gc
import hashlib as an_4mu_loose_displacement_hashlib
import json as an_4mu_loose_displacement_json
import pickle as an_4mu_loose_displacement_pickle
import sys as an_4mu_loose_displacement_sys
import numpy as an_4mu_loose_displacement_np
import pandas as an_4mu_loose_displacement_pd
import yaml as an_4mu_loose_displacement_yaml
an_4mu_loose_displacement_SIDM_DIR = an_4mu_loose_displacement_Path(__file__).resolve().parents[2]
an_4mu_loose_displacement_FINALIZE_DIR = _an_4mu_reference_dir()
for an_4mu_loose_displacement_folder in (an_4mu_loose_displacement_SIDM_DIR.parent, an_4mu_loose_displacement_Path(__file__).resolve().parent):
    if str(an_4mu_loose_displacement_folder) not in an_4mu_loose_displacement_sys.path:
        an_4mu_loose_displacement_sys.path.insert(0, str(an_4mu_loose_displacement_folder))
an_4mu_loose_displacement_common = _an_module('abcd_an_common')
from sidm.tools.utilities import lab_ctau as an_4mu_loose_displacement_lab_ctau
an_4mu_loose_displacement_STATES = ('PP', 'PD', 'DP', 'DD')
an_4mu_loose_displacement_REGIONS = tuple('ABCD')
an_4mu_loose_displacement_CACHE_VERSION = 1
an_4mu_loose_displacement_OUTPUT_NAME = '07_4mu_loose_displacement_outputs'

def an_4mu_loose_displacement_build_study(notebook_dir, iso=0.3, phi=2.0, partner_iso=0.5, pixel_max=3, use_cache=True, scan_mode='all_windows', mass_min=150.0):
    """Return MC contamination tables; no Data observation is requested."""
    notebook_dir = an_4mu_loose_displacement_Path(notebook_dir).resolve()
    if scan_mode not in ('all_windows', 'upper_only'):
        raise ValueError('scan_mode must be all_windows or upper_only.')
    if not isinstance(pixel_max, int) or pixel_max < 0 or pixel_max > 10:
        raise ValueError('pixel_max must be an integer representable by the stored axis.')
    selection = dict(iso=float(iso), phi=float(phi), partner_iso=float(partner_iso), pixel_maxima=list(dict.fromkeys((2, pixel_max))), mass_min=float(mass_min))
    source = an_4mu_loose_displacement_FINALIZE_DIR / '04_4mu_VR2_summary_outputs' / 'manifest.json'
    config = _an_4mu_settings()
    expected = ('4mu', 'abcd6d_4mu', 'abcd6d_inclusive_4mu_dxySpread_cosAlpha_mu_veto_eHEM')
    if tuple((config[key] for key in ('topology', 'current_hist', 'expected_current_channel'))) != expected:
        raise ValueError('Use the established reconstructed-4mu 6D production.')
    backgrounds = sorted(an_4mu_loose_displacement_Path(config['bkg_dir']).glob('*.coffea'))
    signals = an_4mu_loose_displacement_common.candidate_signal_paths(dict(config, signal_dir=an_4mu_loose_displacement_Path(config['signal_dir'])))
    if len(backgrounds) != 18:
        raise ValueError('Expected the established 18 background MC samples.')
    jobs = [(path, 'Background MC') for path in backgrounds]
    jobs += [(path, 'Signal MC') for path in signals]
    records = [dict(an_4mu_loose_displacement_common.candidate_input_record(path, role), sample=path.stem) for path, role in jobs]
    references = [source, an_4mu_loose_displacement_Path(__file__), an_4mu_loose_displacement_Path(an_4mu_loose_displacement_common.__file__), an_4mu_loose_displacement_SIDM_DIR / 'configs' / 'signal_grid.yaml', an_4mu_loose_displacement_FINALIZE_DIR.parent / 'cross_sections.yaml']
    provenance = dict(version=an_4mu_loose_displacement_CACHE_VERSION, inputs=records, selection=selection, source_sha256={str(path): an_4mu_loose_displacement_common._comparison_hash(path) for path in references})
    fingerprint = an_4mu_loose_displacement_hashlib.sha256(an_4mu_loose_displacement_json.dumps(provenance, sort_keys=True).encode()).hexdigest()
    cache = notebook_dir / an_4mu_loose_displacement_OUTPUT_NAME / 'cache' / 'mc_region_moments.pkl'
    reused, compact = (False, None)
    if use_cache and cache.is_symlink():
        raise ValueError('The compact MC cache must be a regular file.')
    if use_cache and cache.is_file():
        with cache.open('rb') as handle:
            saved = an_4mu_loose_displacement_pickle.load(handle)
        if saved.get('fingerprint') == fingerprint:
            compact, reused = (saved['compact'], True)
    if compact is None:
        compact = an_4mu_loose_displacement__load_moments(jobs, config, selection)
        if records != [dict(an_4mu_loose_displacement_common.candidate_input_record(path, role), sample=path.stem) for path, role in jobs]:
            raise AssertionError('Original MC inputs changed during projection.')
        if use_cache:
            cache.parent.mkdir(parents=True, exist_ok=True)
            temporary = cache.with_suffix('.pkl.tmp')
            with temporary.open('wb') as handle:
                an_4mu_loose_displacement_pickle.dump(dict(fingerprint=fingerprint, compact=compact), handle, protocol=an_4mu_loose_displacement_pickle.HIGHEST_PROTOCOL)
            temporary.replace(cache)
    shape = (len(jobs), len(selection['pixel_maxima']), len(an_4mu_loose_displacement_STATES), len(an_4mu_loose_displacement_REGIONS), len(compact['mass_edges']) - 1)
    if compact['values'].shape != shape or compact['variances'].shape != shape:
        raise AssertionError('Compact MC moments do not match the requested input identities.')
    tables = an_4mu_loose_displacement__window_tables(compact, selection, scan_mode)
    tables['input_manifest'] = an_4mu_loose_displacement_pd.DataFrame(records)
    tables['normalization'] = an_4mu_loose_displacement_pd.DataFrame(compact['normalization'])
    missing_xsec = tables['normalization'].loc[tables['normalization'].source.eq('Signal MC') & ~tables['normalization'].configured_xsec_available, 'sample'].tolist()
    metadata = dict(selection=selection, scan_mode=scan_mode, source_fingerprint=fingerprint, cache_reused=reused, compact_cache=str(cache) if use_cache else None, original_background_files_opened=0 if reused else 18, original_signal_files_opened=0 if reused else 120, original_DATA_files_opened=0, generated_signal_hypotheses=120, alex_comparison_hypotheses=96, gate='For each model: valid moments AND (S<1 OR (B>0 AND S/B<0.1)); AND all models', window_gate='All four ABCD regions pass independently', model_sets=dict(all120='All lifetimes; primary result', alex96='Lab Lxy>=3 cm; comparison only'), negative_or_nonfinite_moments='Invalid gate; no clipping or replacement', zero_background_policy='S<1 may pass at B=0; S/B is undefined', empty_window_policy='Empty background/signal flagged; no extra veto', empty_flag_definition='Zero weighted expectation; raw event counts are unavailable', normalization='Stored production sumw/sumw2; no additional luminosity or cross section scaling', lumi_pb=59830.0, configured_xsec_missing_samples=missing_xsec, normalization_audit_scope='Configuration availability only; original production weights retained', raw_selected_entries_available=False, nominal_DATA_A_evaluated=False, nominal_DATA_BCD_evaluated=False, DATA_window_selection_performed=False, closure_evaluated=False, working_point_optimization_performed=False, fit_or_limit_evaluated=False, source_sha256=provenance['source_sha256'])
    return dict(tables=tables, metadata=metadata, config=dict(selection, scan_mode=scan_mode))

def an_4mu_loose_displacement__load_moments(jobs, config, selection):
    values, variances, normalization, mass_edges = ([], [], [], None)
    cross_sections = an_4mu_loose_displacement_yaml.safe_load((an_4mu_loose_displacement_FINALIZE_DIR.parent / 'cross_sections.yaml').read_text())
    for index, (path, source) in enumerate(jobs, 1):
        loaded, payload = an_4mu_loose_displacement_common._comparison_payload(path, 'sixd')
        weights, sumw2, edges = an_4mu_loose_displacement_common._comparison_current_cube(payload, path, config)
        an_4mu_loose_displacement_common._comparison_validate_arrays(weights, sumw2)
        projected, projected_variance, own_edges = an_4mu_loose_displacement__project_moments(weights, sumw2, edges, selection)
        if mass_edges is not None and (not an_4mu_loose_displacement_np.array_equal(mass_edges, own_edges)):
            raise AssertionError('All input files must share the native mass edges.')
        mass_edges = own_edges
        values.append(projected)
        variances.append(projected_variance)
        denominator = payload.get('metadata', {}).get('scaled_sum_weights')
        if isinstance(denominator, an_4mu_loose_displacement_np.generic):
            denominator = denominator.item()
        normalization.append(dict(sample=path.stem, source=source, lumi_pb=59830.0, production_normalization_reused=True, scaled_sum_weights=denominator, configured_xsec_pb=cross_sections.get(path.stem, an_4mu_loose_displacement_np.nan), configured_xsec_available=path.stem in cross_sections, additional_xsec_or_lumi_applied=False))
        del loaded, payload, weights, sumw2
        an_4mu_loose_displacement_gc.collect()
        if index % 20 == 0 or index == len(jobs):
            print(f'07 MC displacement projection {index}/{len(jobs)}', flush=True)
    return dict(values=an_4mu_loose_displacement_np.asarray(values), variances=an_4mu_loose_displacement_np.asarray(variances), mass_edges=mass_edges, samples=[path.stem for path, _ in jobs], sources=[source for _, source in jobs], normalization=normalization)

def an_4mu_loose_displacement__project_moments(weights, variances, edges, selection):
    """Reduce only views of the 6D cube; retain exact flow-bin conventions."""
    split = an_4mu_loose_displacement_common._comparison_split
    iso_low, iso_cut = (split(edges['iso0'], 0.0), split(edges['iso0'], selection['iso']))
    partner_low = split(edges['iso1'], 0.0)
    partner_high = split(edges['iso1'], selection['partner_iso'])
    phi_cut = split(edges['abs_dphi'], selection['phi'])
    mass_low = split(edges['ljlj_mass'], selection['mass_min'])
    if iso_cut <= iso_low or partner_high <= partner_low or (not 0 < selection['phi'] < an_4mu_loose_displacement_np.pi):
        raise ValueError('Isolation and angle boundaries must define nonempty physical regions.')
    mass_edges = an_4mu_loose_displacement_np.r_[edges['ljlj_mass'][mass_low - 1:], an_4mu_loose_displacement_np.inf]
    projected = [an_4mu_loose_displacement_np.empty((len(selection['pixel_maxima']), 4, 4, len(mass_edges) - 1)) for _ in range(2)]
    for ipixel, maximum in enumerate(selection['pixel_maxima']):
        boundaries = [split(edges[name], maximum + 0.5) for name in ('disp0', 'disp1')]
        for istate, state in enumerate(an_4mu_loose_displacement_STATES):
            d0, d1 = [slice(cut, None) if letter == 'P' else slice(None, cut) for cut, letter in zip(boundaries, state)]
            for imoment, array in enumerate((weights, variances)):
                reduced = array[:, partner_low:partner_high, d0, d1, :, mass_low:].sum(axis=(1, 2, 3))
                slices = ((slice(iso_low, iso_cut), slice(phi_cut, None)), (slice(iso_cut, None), slice(phi_cut, None)), (slice(iso_low, iso_cut), slice(None, phi_cut)), (slice(iso_cut, None), slice(None, phi_cut)))
                for iregion, (isolation, angle) in enumerate(slices):
                    projected[imoment][ipixel, istate, iregion] = reduced[isolation, angle, :].sum(axis=(0, 1))
    return (projected[0], projected[1], mass_edges)

def an_4mu_loose_displacement__model_parameters(samples):
    rows = []
    for sample in samples:
        decay, mass, dark, ctau = sample.split('_')
        mass = float(mass.removesuffix('GeV').replace('p', '.'))
        dark = float(dark.removesuffix('GeV').replace('p', '.'))
        ctau = float(ctau.removesuffix('mm').replace('p', '.'))
        length = an_4mu_loose_displacement_lab_ctau(mass, dark, ctau)
        rows.append(dict(sample=sample, signal_decay=decay, m_B_GeV=mass, m_ZD_GeV=dark, ctau_mm=ctau, lab_Lxy_cm=length, alex96=length >= 3.0))
    return an_4mu_loose_displacement_pd.DataFrame(rows)

def an_4mu_loose_displacement__model_gate(signal, variance, background, background_variance):
    """Strict per-hypothesis OR; zero background remains eligible for S<1."""
    valid_signal = an_4mu_loose_displacement_np.isfinite(signal) & an_4mu_loose_displacement_np.isfinite(variance) & (signal >= 0) & (variance >= 0)
    valid_background = bool(an_4mu_loose_displacement_np.isfinite([background, background_variance]).all() and background >= 0 and (background_variance >= 0))
    absolute = valid_signal & (signal < 1.0)
    ratio = an_4mu_loose_displacement_np.full(an_4mu_loose_displacement_np.shape(signal), an_4mu_loose_displacement_np.nan, dtype=float)
    ratio_error = ratio.copy()
    if valid_background and background > 0:
        ratio[valid_signal] = signal[valid_signal] / background
        ratio_error[valid_signal] = an_4mu_loose_displacement_np.sqrt(variance[valid_signal] / background ** 2 + signal[valid_signal] ** 2 * background_variance / background ** 4)
    relative = valid_signal & an_4mu_loose_displacement_np.isfinite(ratio) & (ratio < 0.1)
    passed = valid_background & valid_signal & (absolute | relative)
    return dict(valid_signal=valid_signal, valid_background=valid_background, absolute_pass=absolute, relative_pass=relative, model_pass=passed, S_B=ratio, S_B_error=ratio_error)

def an_4mu_loose_displacement__window_tables(compact, selection, scan_mode):
    samples = an_4mu_loose_displacement_np.asarray(compact['samples'])
    background_mask = an_4mu_loose_displacement_np.asarray(compact['sources']) == 'Background MC'
    signal_mask = ~background_mask
    parameters = an_4mu_loose_displacement__model_parameters(samples[signal_mask])
    if len(parameters) != 120 or int(parameters.alex96.sum()) != 96:
        raise AssertionError('Expected all 120 hypotheses and the 96-model Lxy>=3 comparison.')
    values, variances = (compact['values'], compact['variances'])
    edges = compact['mass_edges']
    region_rows, window_rows, signal_frames, component_rows = ([], [], [], [])
    subsets = dict(all120=an_4mu_loose_displacement_np.ones(len(parameters), dtype=bool), alex96=parameters.alex96.to_numpy())
    for low_index in range(len(edges) - 1):
        if scan_mode == 'upper_only' and low_index:
            break
        for high_index in range(low_index + 1, len(edges)):
            low, high = (float(edges[low_index]), float(edges[high_index]))
            label = f'm{low:g}_{high:g}'
            identity = dict(window_id=label, window_kind='cumulative' if low_index == 0 else 'shifted', mass_low=low, mass_high=high)
            own = values[..., low_index:high_index].sum(axis=-1)
            own_var = variances[..., low_index:high_index].sum(axis=-1)
            for ipixel, maximum in enumerate(selection['pixel_maxima']):
                for istate, state in enumerate(an_4mu_loose_displacement_STATES):
                    selected_rows = {name: [] for name in subsets}
                    for iregion, region in enumerate(an_4mu_loose_displacement_REGIONS):
                        keys = dict(identity, pixel_max=maximum, plane=state, region=region)
                        bg_values = own[background_mask, ipixel, istate, iregion]
                        bg_variances = own_var[background_mask, ipixel, istate, iregion]
                        background, background_variance = (float(bg_values.sum()), float(bg_variances.sum()))
                        signal = own[signal_mask, ipixel, istate, iregion]
                        signal_variance = own_var[signal_mask, ipixel, istate, iregion]
                        gate = an_4mu_loose_displacement__model_gate(signal, signal_variance, background, background_variance)
                        frame = parameters.copy()
                        for key, value in keys.items():
                            frame[key] = value
                        frame['S'], frame['var_S'] = (signal, signal_variance)
                        frame['S_error'] = an_4mu_loose_displacement_np.sqrt(an_4mu_loose_displacement_np.where(signal_variance >= 0, signal_variance, an_4mu_loose_displacement_np.nan))
                        frame['neff_signal'] = an_4mu_loose_displacement_np.divide(signal ** 2, signal_variance, out=an_4mu_loose_displacement_np.full(signal.shape, an_4mu_loose_displacement_np.nan), where=signal_variance > 0)
                        frame['background'], frame['var_background'] = (background, background_variance)
                        for key in ('S_B', 'S_B_error', 'absolute_pass', 'relative_pass', 'model_pass', 'valid_signal'):
                            frame[key] = gate[key]
                        signal_frames.append(frame)
                        for sample, value, variance in zip(samples[background_mask], bg_values, bg_variances):
                            component_rows.append(dict(keys, sample=sample, process_group=an_4mu_loose_displacement_common._comparison_group(sample), background=float(value), var_background=float(variance)))
                        for model_set, mask in subsets.items():
                            model_signal, model_variance = (signal[mask], signal_variance[mask])
                            valid = gate['valid_signal'][mask]
                            worst = int(an_4mu_loose_displacement_np.argmax(an_4mu_loose_displacement_np.where(valid, model_signal, -an_4mu_loose_displacement_np.inf))) if valid.any() else None
                            signal_max = float(model_signal[worst]) if worst is not None else an_4mu_loose_displacement_np.nan
                            ratio = gate['S_B'][mask]
                            row = dict(keys, model_set=model_set, signal_hypotheses=int(mask.sum()), background=background, var_background=background_variance, background_error=an_4mu_loose_displacement_np.sqrt(background_variance) if background_variance >= 0 else an_4mu_loose_displacement_np.nan, neff_background=background ** 2 / background_variance if background_variance > 0 else an_4mu_loose_displacement_np.nan, signal_max=signal_max, signal_error=an_4mu_loose_displacement_np.sqrt(model_variance[worst]) if worst is not None else an_4mu_loose_displacement_np.nan, worst_sample=parameters.loc[mask, 'sample'].iloc[worst] if worst is not None else '', max_S_B=float(an_4mu_loose_displacement_np.nanmax(ratio)) if an_4mu_loose_displacement_np.isfinite(ratio).any() else an_4mu_loose_displacement_np.nan, max_S_B_error=float(gate['S_B_error'][mask][worst]) if worst is not None else an_4mu_loose_displacement_np.nan, all_models_pass=bool(gate['model_pass'][mask].all()), all_relative_pass=bool(gate['relative_pass'][mask].all()), all_absolute_pass=bool(gate['absolute_pass'][mask].all()), exception_count=int((gate['model_pass'][mask] & ~gate['relative_pass'][mask]).sum()), invalid_signal_models=int((~valid).sum()), valid_background=gate['valid_background'], empty_background=background == 0, empty_signal=bool(valid.all() and (model_signal == 0).all()))
                            region_rows.append(row)
                            selected_rows[model_set].append(row)
                    for model_set, rows in selected_rows.items():
                        failed = ''.join((row['region'] for row in rows if not row['all_models_pass']))
                        ratios = [row['max_S_B'] for row in rows if an_4mu_loose_displacement_np.isfinite(row['max_S_B'])]
                        neffs = [row['neff_background'] for row in rows]
                        window_rows.append(dict(identity, pixel_max=maximum, plane=state, model_set=model_set, signal_hypotheses=rows[0]['signal_hypotheses'], all_regions_pass=not failed, failed_regions=failed, undefined_ratio_regions=''.join((row['region'] for row in rows if not an_4mu_loose_displacement_np.isfinite(row['max_S_B']))), max_S_B_ABCD=max(ratios) if len(ratios) == len(an_4mu_loose_displacement_REGIONS) else an_4mu_loose_displacement_np.nan, max_signal_ABCD=max((row['signal_max'] for row in rows)), min_neff_background=min(neffs) if an_4mu_loose_displacement_np.isfinite(neffs).all() else an_4mu_loose_displacement_np.nan, background_total=sum((row['background'] for row in rows)), empty_background=all((row['empty_background'] for row in rows)), empty_signal=all((row['empty_signal'] for row in rows)), exception_count=sum((row['exception_count'] for row in rows)), **{row['region'] + '_pass': row['all_models_pass'] for row in rows}))
    components = an_4mu_loose_displacement_pd.DataFrame(component_rows)
    group_keys = ['window_id', 'window_kind', 'mass_low', 'mass_high', 'pixel_max', 'plane', 'region', 'process_group']
    groups = components.groupby(group_keys, dropna=False, as_index=False)[['background', 'var_background']].sum()
    for frame in (components, groups):
        frame['background_error'] = an_4mu_loose_displacement_np.sqrt(frame.var_background.where(frame.var_background >= 0))
        frame['neff_background'] = frame.background ** 2 / frame.var_background.where(frame.var_background > 0)
    return dict(region_summary=an_4mu_loose_displacement_pd.DataFrame(region_rows), window_summary=an_4mu_loose_displacement_pd.DataFrame(window_rows), signal_regions=an_4mu_loose_displacement_pd.concat(signal_frames, ignore_index=True), background_components=components, background_groups=groups)
# END AN MODULE: abcd_4mu_loose_displacement

# BEGIN AN MODULE: abcd_4mu_loose_displacement_data
'''Data observations in the 78 directly MC-gated mass windows for notebook 07. Protect DD at M>=150.

Apply each window's own 120-model ABCD OR gate. Follow the direct-window protocol from 04 without an additional joint gate on differences between overlapping windows. Sum only authorized storage slices without constructing the full data values array.
'''
from pathlib import Path as an_4mu_loose_displacement_data_Path
import gc as an_4mu_loose_displacement_data_gc
import hashlib as an_4mu_loose_displacement_data_hashlib
import json as an_4mu_loose_displacement_data_json
import pickle as an_4mu_loose_displacement_data_pickle
import numpy as an_4mu_loose_displacement_data_np
import pandas as an_4mu_loose_displacement_data_pd
an_4mu_loose_displacement_data_mc = _an_module('abcd_4mu_loose_displacement')
an_4mu_loose_displacement_data_common = an_4mu_loose_displacement_data_mc.common
an_4mu_loose_displacement_data_STATES = an_4mu_loose_displacement_data_mc.STATES
an_4mu_loose_displacement_data_REGIONS = an_4mu_loose_displacement_data_mc.REGIONS
an_4mu_loose_displacement_data_MASS_EDGES = an_4mu_loose_displacement_data_np.array([0.0, 50.0, 100.0, 150.0, 200.0, 300.0, 400.0, 600.0, 800.0, 1000.0, 1500.0, 2500.0, an_4mu_loose_displacement_data_np.inf])
an_4mu_loose_displacement_data_CACHE_VERSION = 1
an_4mu_loose_displacement_data_DATA_FIELDS = list(an_4mu_loose_displacement_data_REGIONS) + ['var_' + region for region in an_4mu_loose_displacement_data_REGIONS] + [region + '_error' for region in an_4mu_loose_displacement_data_REGIONS] + ['pred', 'var_pred', 'pred_error', 'kappa', 'var_kappa', 'kappa_error', 'ratio_obs_error', 'ratio_prediction_error', 'ratio_total_error', 'prediction_relative_error', 'difference', 'difference_error', 'min_data_count', 'min_sideband_count']

def an_4mu_loose_displacement_data_build_data_study(notebook_dir, mc_result, pixel_max=3, use_cache=True):
    """Read only direct-gated VR rectangles and DD windows ending at 150 GeV."""
    notebook_dir = an_4mu_loose_displacement_data_Path(notebook_dir).resolve()
    selection = mc_result['metadata']['selection']
    if selection['mass_min'] != 0.0 or pixel_max != max(selection['pixel_maxima']) or selection['partner_iso'] != 0.5:
        raise ValueError('Use all 78 native windows and the candidate pixel boundary with partner iso<0.5.')
    source = an_4mu_loose_displacement_data_mc.FINALIZE_DIR / '04_4mu_VR2_summary_outputs'
    config = _an_4mu_settings()
    paths, records = an_4mu_loose_displacement_data__data_inputs(config, source)
    windows, gates = an_4mu_loose_displacement_data__validate_gates(mc_result, pixel_max)
    frame = an_4mu_loose_displacement_data__decisions(windows, gates, selection, pixel_max)
    approved = frame.loc[frame.original_data_queried].to_dict('records')
    implementation_paths = (an_4mu_loose_displacement_data_Path(__file__), an_4mu_loose_displacement_data_Path(an_4mu_loose_displacement_data_mc.__file__), an_4mu_loose_displacement_data_Path(an_4mu_loose_displacement_data_common.__file__))
    provenance = dict(version=an_4mu_loose_displacement_data_CACHE_VERSION, MC=mc_result['metadata']['source_fingerprint'], selection=selection, pixel_max=pixel_max, data_inputs=records, implementations={p.name: an_4mu_loose_displacement_data_common._comparison_hash(p) for p in implementation_paths}, policy='DIRECT_WINDOW_ALL120_MODEL_OR; ABCD all pass; DD upper<=150; no extra joint restriction')
    fingerprint = an_4mu_loose_displacement_data_hashlib.sha256(an_4mu_loose_displacement_data_json.dumps(provenance, sort_keys=True).encode()).hexdigest()
    cache = notebook_dir / an_4mu_loose_displacement_data_mc.OUTPUT_NAME / 'cache' / 'data_mass_counts.pkl'
    if use_cache and cache.is_symlink():
        raise ValueError('The Data count cache must be a regular file.')
    if use_cache and cache.is_file():
        with cache.open('rb') as handle:
            saved = an_4mu_loose_displacement_data_pickle.load(handle)
        if saved.get('fingerprint') == fingerprint:
            result = saved['result']
            an_4mu_loose_displacement_data__validate_result(result)
            result['metadata'].update(cache_reused=True, original_DATA_files_opened=0, original_DATA_files_hashed=len(paths), selected_slices_this_run=0)
            return result
    totals, checked = an_4mu_loose_displacement_data__read_approved(config, paths, approved, selection, pixel_max)
    for index, row in frame.iterrows():
        if row.original_data_queried:
            values = totals[row.plane, row.mass_key]
            for field, value in an_4mu_loose_displacement_data__statistics(values).items():
                frame.loc[index, field] = value
            frame.loc[index, 'display_allowed'] = True
    frame['closure_computable'] = frame.display_allowed & an_4mu_loose_displacement_data_np.isfinite(frame.kappa) & an_4mu_loose_displacement_data_np.isfinite(frame.kappa_error)
    for index, row in frame.loc[frame.display_allowed].iterrows():
        frame.loc[index, 'status'] = 'DISPLAYED' if row.closure_computable else 'ZERO_D_UNDEFINED_PREDICTION' if row.D == 0 else 'ZERO_PREDICTION_UNDEFINED_CLOSURE'
    after = [an_4mu_loose_displacement_data_common.candidate_input_record(path, '07 direct-gated 4mu VR Data') for path in paths]
    if records != after:
        raise AssertionError('Original Data paths, sizes or hashes changed during evaluation.')
    audit = gates.merge(frame[['plane', 'mass_key', 'original_data_queried', 'nominal_A_protection_pass', 'display_allowed', 'status']], on=['plane', 'mass_key'], validate='many_to_one')
    metadata = dict(source_fingerprint=fingerprint, MC_source_fingerprint=provenance['MC'], selection=dict(selection), pixel_max=pixel_max, cache_reused=False, original_DATA_files_opened=len(paths) if approved else 0, generation_DATA_files_opened=len(paths) if approved else 0, original_DATA_files_hashed=len(paths), original_MC_files_opened=0, selected_slices_this_run=checked, generation_selected_slices=checked, generation_queried_windows=len(approved), native_windows_per_state=78, nominal_DATA_A_evaluated=False, nominal_DATA_BCD_evaluated=False, nominal_DD_entire_high_mass_protected=True, protected_region=f'DD at pixel<={pixel_max}, M>=150 GeV; all isolation/angle cells', disclosure_policy='DIRECT_WINDOW_ALL120_MODEL_OR; all ABCD regions pass', joint_disclosure_evaluated=False, extra_joint_disclosure_restriction_applied=False, signal_hypotheses=120, signal_models_summed=False, statistical_model='Unweighted counts, var=N; full independent first-order delta propagation', zero_control_policy='D=0: prediction undefined; B/C=0: prediction=0, closure undefined; no count veto', previous_zero_control_variance_convention_reused=False, existing_pixel2_observations_reused=False, original_data_hashes_unchanged=True, full_DATA_values_array_created=False, implementation_sha256=provenance['implementations'])
    validation = an_4mu_loose_displacement_data_pd.DataFrame([dict(check='All 312 windows have four independently rechecked all-120-model OR gates', passed=True), dict(check='Only the original 68 Data paths/sizes/SHA256 are accepted and preserved', passed=True), dict(check='DD upper>150 rejected before storage slicing, independently of gate flags', passed=True), dict(check='Storage is sliced before values/variances; only queried counts are validated', passed=True), dict(check='Selected Data values are nonnegative integers with variance=count', passed=True), dict(check='No N_eff/count veto or extra derived-window joint restriction', passed=True)])
    result = dict(tables=dict(data_mass_native_closure=frame, data_mass_region_gate=gates, data_mass_query_audit=audit, data_mass_input_manifest=an_4mu_loose_displacement_data_pd.DataFrame(records), data_mass_validation=validation), metadata=metadata)
    an_4mu_loose_displacement_data__validate_result(result)
    if use_cache:
        cache.parent.mkdir(parents=True, exist_ok=True)
        temporary = cache.with_suffix('.pkl.tmp')
        with temporary.open('wb') as handle:
            an_4mu_loose_displacement_data_pickle.dump(dict(fingerprint=fingerprint, result=result), handle, protocol=an_4mu_loose_displacement_data_pickle.HIGHEST_PROTOCOL)
        temporary.replace(cache)
    return result

def an_4mu_loose_displacement_data__data_inputs(config, source):
    paths = sorted(an_4mu_loose_displacement_data_Path(config['data_dir']).glob('*.coffea'))
    prior = an_4mu_loose_displacement_data_pd.read_csv(source / 'input_manifest.csv')
    prior = prior.loc[prior.source.eq('DATA selected VR candidates')].copy()
    prior['path'] = prior['path'].map(lambda path: str(_an_01_production_path(path)))
    prior = prior.set_index('path', verify_integrity=True)
    if len(paths) != 68 or len(prior) != 68 or prior.index.has_duplicates or (set(map(str, paths)) != set(prior.index)) or any((path.is_symlink() for path in paths)):
        raise AssertionError('Require the same 68 regular Data inputs as the established campaign.')
    records = [an_4mu_loose_displacement_data_common.candidate_input_record(path, '07 direct-gated 4mu VR Data') for path in paths]
    for row in records:
        reference = prior.loc[row['path']]
        if (row['size_bytes'], row['sha256']) != (reference.size_bytes, reference.sha256):
            raise AssertionError('Original Data provenance mismatch: ' + row['path'])
    return (paths, records)

def an_4mu_loose_displacement_data__validate_gates(mc_result, pixel_max):
    windows = mc_result['tables']['window_summary']
    windows = windows.loc[windows.pixel_max.eq(pixel_max) & windows.model_set.eq('all120')].copy()
    keys = ['plane', 'mass_low', 'mass_high']
    expected = {(state, low, high) for state in an_4mu_loose_displacement_data_STATES for i, low in enumerate(an_4mu_loose_displacement_data_MASS_EDGES[:-1]) for high in an_4mu_loose_displacement_data_MASS_EDGES[i + 1:]}
    if len(windows) != 312 or windows.duplicated(keys).any() or set(map(tuple, windows[keys].to_numpy())) != expected:
        raise AssertionError('Require all 78 native contiguous windows in each of four states.')
    signals = mc_result['tables']['signal_regions']
    signals = signals.loc[signals.pixel_max.eq(pixel_max)]
    regions = mc_result['tables']['region_summary']
    regions = regions.loc[regions.pixel_max.eq(pixel_max) & regions.model_set.eq('all120')].set_index(keys + ['region'])
    if len(regions) != 1248 or regions.index.has_duplicates:
        raise AssertionError('Require one all-120 gate for every native-window region.')
    rows, reference_models = ([], None)
    for key, frame in signals.groupby(keys + ['region'], sort=False, dropna=False):
        models = set(frame['sample'])
        if len(frame) != 120 or len(models) != 120 or (reference_models is not None and models != reference_models):
            raise AssertionError('Each region must retain the same 120 individual signal hypotheses.')
        reference_models = models
        if frame.background.nunique(dropna=False) != 1 or frame.var_background.nunique(dropna=False) != 1:
            raise AssertionError('The background moments must be common to all hypotheses in one region.')
        background, variance = (float(frame.background.iloc[0]), float(frame.var_background.iloc[0]))
        gate = an_4mu_loose_displacement_data_mc._model_gate(frame.S.to_numpy(), frame.var_S.to_numpy(), background, variance)
        passed = bool(gate['model_pass'].all())
        prior = regions.loc[key]
        if passed != bool(prior.all_models_pass) or not an_4mu_loose_displacement_data_np.array_equal(gate['model_pass'], frame.model_pass.to_numpy()):
            raise AssertionError('MC summary disagrees with the individual-model OR gate.')
        if not gate['valid_background']:
            reason = 'INVALID_BACKGROUND_MOMENTS'
        elif not gate['valid_signal'].all():
            reason = 'INVALID_SIGNAL_MOMENTS'
        elif passed:
            reason = 'ALL120_MODEL_OR_PASSED'
        elif background == 0:
            reason = 'NO_RELATIVE_SUPPORT_AND_SIGNAL_GE1'
        else:
            reason = 'RELATIVE_GE_0P10_AND_SIGNAL_GE1'
        row = prior.to_dict()
        row.update(zip(keys + ['region'], key))
        row.update(mass_key=an_4mu_loose_displacement_data__mass_key(key[1], key[2]), pixel_max=pixel_max, purity_pass=passed, signal_hypotheses=120, failure_reason=reason, models_failing_both=int((~gate['model_pass']).sum()))
        rows.append(row)
    gates = an_4mu_loose_displacement_data_pd.DataFrame(rows)
    if len(gates) != 1248:
        raise AssertionError('Missing individual-model evidence for one or more window regions.')
    for row in windows.itertuples():
        own = gates.loc[gates.plane.eq(row.plane) & gates.mass_low.eq(row.mass_low) & gates.mass_high.eq(row.mass_high)]
        if len(own) != 4 or set(own.region) != set(an_4mu_loose_displacement_data_REGIONS) or bool(own.purity_pass.all()) != row.all_regions_pass:
            raise AssertionError('Each window gate must be the conjunction of its four regional gates.')
    windows['mass_key'] = [an_4mu_loose_displacement_data__mass_key(low, high) for low, high in zip(windows.mass_low, windows.mass_high)]
    return (windows, gates)

def an_4mu_loose_displacement_data__mass_key(low, high):
    return f'm{low:g}_{high:g}'

def an_4mu_loose_displacement_data__safe_window(state, low, high):
    return bool(state in an_4mu_loose_displacement_data_STATES and low in an_4mu_loose_displacement_data_MASS_EDGES and (high in an_4mu_loose_displacement_data_MASS_EDGES) and (low < high) and (state != 'DD' or high <= 150.0))

def an_4mu_loose_displacement_data__decisions(windows, gates, selection, pixel_max):
    rows = []
    for row in windows.to_dict('records'):
        safe = an_4mu_loose_displacement_data__safe_window(row['plane'], row['mass_low'], row['mass_high'])
        passed = bool(row['all_regions_pass'])
        own = gates.loc[gates.plane.eq(row['plane']) & gates.mass_key.eq(row['mass_key'])]
        failures = ';'.join(sorted(set(own.loc[~own.purity_pass, 'failure_reason'])))
        reason = 'NOMINAL_DD_MASS_PROTECTED' if not safe else failures if not passed else 'DIRECT_MC_GATED_NEW_VR_COUNTS'
        rows.append(dict(row, pixel_max=pixel_max, source='DATA', mc_gate_pass=passed, data_gate_pass=passed, nominal_A_protection_pass=safe, display_allowed=False, closure_computable=False, original_data_queried=bool(safe and passed), reason=reason, status='NOMINAL_DD_MASS_PROTECTED' if not safe else 'MC_GATE_FAILED' if not passed else 'DATA_QUERY_PENDING', a_iso=selection['iso'], b_iso=selection['iso'], a_phi=selection['phi'], c_phi=selection['phi'], max_S_B=row['max_S_B_ABCD'], min_sideband_neff_MC=own.loc[own.region.isin(list('BCD')), 'neff_background'].min(), **dict.fromkeys(an_4mu_loose_displacement_data_DATA_FIELDS, an_4mu_loose_displacement_data_np.nan)))
    return an_4mu_loose_displacement_data_pd.DataFrame(rows)

def an_4mu_loose_displacement_data__data_histogram(payload, path, config):
    """Validate only histogram metadata; never request full Data values arrays."""
    expected_hists = {f'abcd6d_{topology}' for topology in ('2mu2e', '4mu')} | {f'abcd6d_ref_{topology}_{pair}' for topology in ('2mu2e', '4mu') for pair in ('iso0_vs_iso1', 'iso0_vs_abs_dphi', 'disp0_vs_disp1')}
    if set(payload['hists']) != expected_hists:
        raise AssertionError('The Data production histogram schema differs.')
    histogram = payload['hists'][config['current_hist']]
    an_4mu_loose_displacement_data_common._comparison_validate_hist(histogram, path)
    if tuple((axis.name for axis in histogram.axes)) != ('channel',) + an_4mu_loose_displacement_data_common.COMPARISON_VARIABLES:
        raise AssertionError('Data 6D axis order mismatch.')
    channel = histogram.axes['channel']
    if list(channel) != [config['expected_current_channel']] or not channel.traits.discrete or channel.traits.underflow or channel.traits.overflow:
        raise AssertionError('Data topology channel identity/flow mismatch.')
    expected = dict(iso0=[0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.75, 1, 2, 5], iso1=[0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.75, 1, 2, 5], disp0=an_4mu_loose_displacement_data_np.arange(-0.5, 12, 1), disp1=an_4mu_loose_displacement_data_np.arange(-0.5, 12, 1), abs_dphi=[0, 0.5, 1, 1.5, 2, 2.2, 2.4, 2.6, 2.7, 2.8, 2.9, 3, 3.05, 3.1, an_4mu_loose_displacement_data_np.pi], ljlj_mass=an_4mu_loose_displacement_data_MASS_EDGES[:-1])
    edges = {name: an_4mu_loose_displacement_data_np.asarray(histogram.axes[name].edges, dtype=float) for name in an_4mu_loose_displacement_data_common.COMPARISON_VARIABLES}
    for name, reference in expected.items():
        if len(edges[name]) != len(reference) or not an_4mu_loose_displacement_data_np.allclose(edges[name], reference, rtol=0, atol=1e-12):
            raise AssertionError('Data native axis edges differ: ' + name)
    return (histogram, edges)

def an_4mu_loose_displacement_data__selection(edges, row, region, selection, pixel_max):
    if not row['mc_gate_pass'] or not an_4mu_loose_displacement_data__safe_window(row['plane'], row['mass_low'], row['mass_high']):
        raise AssertionError('Reject unapproved or high-mass DD windows before storage access.')
    if region not in an_4mu_loose_displacement_data_REGIONS:
        raise ValueError('Unknown ABCD region.')
    split = an_4mu_loose_displacement_data_common._comparison_split
    state = row['plane']
    displacement = [slice(split(edges[name], pixel_max + 0.5), None) if letter == 'P' else slice(None, split(edges[name], pixel_max + 0.5)) for name, letter in zip(('disp0', 'disp1'), state)]
    isolation = slice(split(edges['iso0'], 0.0), split(edges['iso0'], selection['iso'])) if region in 'AC' else slice(split(edges['iso0'], selection['iso']), None)
    angle = slice(split(edges['abs_dphi'], selection['phi']), None) if region in 'AB' else slice(None, split(edges['abs_dphi'], selection['phi']))
    high = None if an_4mu_loose_displacement_data_np.isinf(row['mass_high']) else split(edges['ljlj_mass'], row['mass_high'])
    selected = (isolation, slice(split(edges['iso1'], 0.0), split(edges['iso1'], selection['partner_iso'])), *displacement, angle, slice(split(edges['ljlj_mass'], row['mass_low']), high))
    an_4mu_loose_displacement_data__assert_protected_slice(edges, selected, pixel_max)
    return selected

def an_4mu_loose_displacement_data__assert_protected_slice(edges, selected, pixel_max):
    split = an_4mu_loose_displacement_data_common._comparison_split
    protected = (slice(None), slice(None), slice(None, split(edges['disp0'], pixel_max + 0.5)), slice(None, split(edges['disp1'], pixel_max + 0.5)), slice(None), slice(split(edges['ljlj_mass'], 150.0), None))
    if len(selected) != 6 or any((not isinstance(part, slice) for part in selected)):
        raise AssertionError('An explicit six-axis Data selection is required.')
    if all((an_4mu_loose_displacement_data_np.intersect1d(an_4mu_loose_displacement_data_np.arange(len(edges[name]) + 1)[query], an_4mu_loose_displacement_data_np.arange(len(edges[name]) + 1)[hidden]).size for name, query, hidden in zip(an_4mu_loose_displacement_data_common.COMPARISON_VARIABLES, selected, protected))):
        raise AssertionError('No storage slice may overlap DD M>=150 in any isolation/angle cell.')

def an_4mu_loose_displacement_data__read_approved(config, paths, approved, selection, pixel_max):
    for row in approved:
        if not row['mc_gate_pass'] or not an_4mu_loose_displacement_data__safe_window(row['plane'], row['mass_low'], row['mass_high']):
            raise AssertionError('All queries must pass the gate and DD protection before any Data I/O.')
    totals = {(row['plane'], row['mass_key']): dict.fromkeys(an_4mu_loose_displacement_data_REGIONS, 0.0) for row in approved}
    checked = 0
    if not approved:
        return (totals, checked)
    for index, path in enumerate(paths, 1):
        loaded, payload = an_4mu_loose_displacement_data_common._extension_data_payload(path)
        histogram, edges = an_4mu_loose_displacement_data__data_histogram(payload, path, config)
        for row in approved:
            for region in an_4mu_loose_displacement_data_REGIONS:
                selected = an_4mu_loose_displacement_data__selection(edges, row, region, selection, pixel_max)
                rectangle = histogram.view(flow=True)[(0,) + selected]
                values, variance = (rectangle.value, rectangle.variance)
                if not an_4mu_loose_displacement_data_np.isfinite(values).all() or (values < 0).any() or (not an_4mu_loose_displacement_data_np.array_equal(values, an_4mu_loose_displacement_data_np.rint(values))) or (not an_4mu_loose_displacement_data_np.array_equal(values, variance)):
                    raise AssertionError('Selected Data must be finite nonnegative integer count=sumw2.')
                totals[row['plane'], row['mass_key']][region] += float(values.sum())
                checked += 1
        del loaded, payload, histogram, rectangle, values, variance
        an_4mu_loose_displacement_data_gc.collect()
        if index % 20 == 0 or index == len(paths):
            print(f'07 approved mass-window Data {index}/{len(paths)}', flush=True)
    return (totals, checked)

def an_4mu_loose_displacement_data__statistics(counts):
    a, b, c, d = (float(counts[region]) for region in an_4mu_loose_displacement_data_REGIONS)
    values = an_4mu_loose_displacement_data_np.array([a, b, c, d])
    if not an_4mu_loose_displacement_data_np.isfinite(values).all() or (values < 0).any() or (not an_4mu_loose_displacement_data_np.array_equal(values, an_4mu_loose_displacement_data_np.rint(values))):
        raise AssertionError('Closure requires the actual nonnegative integer Data counts.')
    result = dict.fromkeys(an_4mu_loose_displacement_data_DATA_FIELDS, an_4mu_loose_displacement_data_np.nan)
    for region, value in zip(an_4mu_loose_displacement_data_REGIONS, values):
        result.update({region: value, 'var_' + region: value, region + '_error': an_4mu_loose_displacement_data_np.sqrt(value)})
    result.update(min_data_count=float(values.min()), min_sideband_count=min(b, c, d))
    if d == 0:
        return result
    prediction = b * c / d
    variance = (c / d) ** 2 * b + (b / d) ** 2 * c + (b * c / d ** 2) ** 2 * d
    result.update(pred=prediction, var_pred=variance, pred_error=an_4mu_loose_displacement_data_np.sqrt(variance))
    if prediction == 0:
        return result
    var_kappa = a / prediction ** 2 + a ** 2 * variance / prediction ** 4
    result.update(kappa=a / prediction, var_kappa=var_kappa, kappa_error=an_4mu_loose_displacement_data_np.sqrt(var_kappa), ratio_obs_error=an_4mu_loose_displacement_data_np.sqrt(a) / prediction, ratio_prediction_error=a * an_4mu_loose_displacement_data_np.sqrt(variance) / prediction ** 2, ratio_total_error=an_4mu_loose_displacement_data_np.sqrt(var_kappa), prediction_relative_error=an_4mu_loose_displacement_data_np.sqrt(variance) / prediction, difference=a - prediction, difference_error=an_4mu_loose_displacement_data_np.sqrt(a + variance))
    return result

def an_4mu_loose_displacement_data__validate_result(result):
    frame = result['tables']['data_mass_native_closure']
    if len(frame) != 312 or frame.duplicated(['plane', 'mass_key']).any():
        raise AssertionError('Closure/status tables must retain all 312 native windows.')
    protected = frame.plane.eq('DD') & frame.mass_high.gt(150.0)
    if frame.loc[protected, ['display_allowed', 'original_data_queried']].to_numpy().any():
        raise AssertionError('High-mass DD must remain entirely unqueried.')
    hidden = frame.loc[~frame.display_allowed, an_4mu_loose_displacement_data_DATA_FIELDS]
    if not hidden.isna().all().all():
        raise AssertionError('Blocked Data observations must remain NaN.')
    shown = frame.loc[frame.display_allowed]
    if not shown.mc_gate_pass.all() or not shown.nominal_A_protection_pass.all():
        raise AssertionError('Displayed observations require both gate and DD protection.')
    counts = shown[list(an_4mu_loose_displacement_data_REGIONS)].to_numpy(float)
    variances = shown[['var_' + region for region in an_4mu_loose_displacement_data_REGIONS]].to_numpy(float)
    if not an_4mu_loose_displacement_data_np.isfinite(counts).all() or (counts < 0).any() or (not an_4mu_loose_displacement_data_np.array_equal(counts, variances)):
        raise AssertionError('Displayed observations must retain their Poisson count variances.')
# END AN MODULE: abcd_4mu_loose_displacement_data

# BEGIN AN MODULE: abcd_4mu_loose_displacement_report
'''Loose-selection report for notebook 07 using the common boundaries and 16-bin definition from 05 and an independent nominal BCD check.

Reuse the native cache from the original MC. Scan the data once for masses approved by the all-120 OR gate, primary common-boundary and 16-bin VRs, and fixed nominal BCD. Exclude nominal data A from storage selection and observation reconstruction.
'''
from pathlib import Path as an_4mu_loose_displacement_report_Path
from math import erf as an_4mu_loose_displacement_report_erf, sqrt as an_4mu_loose_displacement_report_sqrt
import ast as an_4mu_loose_displacement_report_ast
import gc as an_4mu_loose_displacement_report_gc
import gzip as an_4mu_loose_displacement_report_gzip
import hashlib as an_4mu_loose_displacement_report_hashlib
import json as an_4mu_loose_displacement_report_json
import pickle as an_4mu_loose_displacement_report_pickle
import sys as an_4mu_loose_displacement_report_sys
import numpy as an_4mu_loose_displacement_report_np
import pandas as an_4mu_loose_displacement_report_pd
import yaml as an_4mu_loose_displacement_report_yaml
from scipy.stats import chi2 as an_4mu_loose_displacement_report_chi2
if str(an_4mu_loose_displacement_report_Path(__file__).resolve().parent) not in an_4mu_loose_displacement_report_sys.path:
    an_4mu_loose_displacement_report_sys.path.insert(0, str(an_4mu_loose_displacement_report_Path(__file__).resolve().parent))
an_4mu_loose_displacement_report_core = _an_module('abcd_4mu_loose_displacement')
an_4mu_loose_displacement_report_data_api = _an_module('abcd_4mu_loose_displacement_data')
an_4mu_loose_displacement_report_review = _an_get('abcd_an_common', 'review_mc_sr_working_points')
an_4mu_loose_displacement_report_common = an_4mu_loose_displacement_report_core.common
an_4mu_loose_displacement_report_STATES, an_4mu_loose_displacement_report_REGIONS = (an_4mu_loose_displacement_report_core.STATES, an_4mu_loose_displacement_report_core.REGIONS)
an_4mu_loose_displacement_report_SPEC = dict(a_iso=0.3, a_phi=2.0, b_iso=0.3, c_phi=2.0)
an_4mu_loose_displacement_report_CURRENT_SPECS = dict(loose=an_4mu_loose_displacement_report_SPEC)
an_4mu_loose_displacement_report_PRIMARY_WINDOWS = dict(PP=(150.0, 600.0), PD=(150.0, 400.0), DP=(150.0, 400.0))
an_4mu_loose_displacement_report_COMMON_ISO_GRID = (0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.75, 1.0, 2.0)
an_4mu_loose_displacement_report_COMMON_PHI_GRID = (0.5, 1.0, 1.5, 2.0, 2.2, 2.4, 2.6, 2.7, 2.8, 2.9, 3.0, 3.05, 3.1, an_4mu_loose_displacement_report_np.pi)
an_4mu_loose_displacement_report_X_EDGES = an_4mu_loose_displacement_report_np.array([0.0, 0.3, 0.4, 1.0, 2.0])
an_4mu_loose_displacement_report_Y_EDGES = an_4mu_loose_displacement_report_np.array([0.0, 2.0, 2.4, 2.6, an_4mu_loose_displacement_report_np.pi])
an_4mu_loose_displacement_report_STAT_FIELDS = tuple(list(an_4mu_loose_displacement_report_REGIONS) + ['var_' + r for r in an_4mu_loose_displacement_report_REGIONS] + [r + '_error' for r in an_4mu_loose_displacement_report_REGIONS] + ['pred', 'var_pred', 'pred_error', 'kappa', 'var_kappa', 'kappa_error', 'kappa_error_full', 'ratio_obs_error', 'ratio_prediction_error', 'ratio_total_error', 'prediction_relative_error', 'difference', 'difference_error', 'pull'])

def an_4mu_loose_displacement_report__signature(names):
    tree = _an_logical_tree('abcd_4mu_loose_displacement_report')
    return an_4mu_loose_displacement_report_hashlib.sha256(an_4mu_loose_displacement_report_json.dumps([an_4mu_loose_displacement_report_ast.dump(n, include_attributes=False) for n in tree.body if isinstance(n, an_4mu_loose_displacement_report_ast.FunctionDef) and n.name in names], sort_keys=True).encode()).hexdigest()

def an_4mu_loose_displacement_report__fingerprint(value):
    return an_4mu_loose_displacement_report_hashlib.sha256(an_4mu_loose_displacement_report_json.dumps(value, sort_keys=True, default=str).encode()).hexdigest()

def an_4mu_loose_displacement_report__save_cache(path, fingerprint, payload):
    if path.is_symlink():
        raise AssertionError('Comparison caches must be regular files.')
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + '.tmp')
    with temporary.open('wb') as raw:
        with an_4mu_loose_displacement_report_gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as handle:
            an_4mu_loose_displacement_report_pickle.dump(dict(fingerprint=fingerprint, payload=payload), handle, protocol=an_4mu_loose_displacement_report_pickle.HIGHEST_PROTOCOL)
    temporary.replace(path)

def an_4mu_loose_displacement_report__native_mc(output, settings, use_cache, *, save_for_followup=False):
    expected = ('4mu', 'abcd6d_4mu', 'abcd6d_inclusive_4mu_dxySpread_cosAlpha_mu_veto_eHEM')
    if tuple((settings[k] for k in ('topology', 'current_hist', 'expected_current_channel'))) != expected:
        raise AssertionError('Use the established reconstructed-4mu 6D campaign.')
    bkg = sorted(an_4mu_loose_displacement_report_Path(settings['bkg_dir']).glob('*.coffea'))
    signals = an_4mu_loose_displacement_report_common.candidate_signal_paths(dict(settings, signal_dir=an_4mu_loose_displacement_report_Path(settings['signal_dir'])))
    if len(bkg) != 18:
        raise AssertionError('Expected eighteen background samples.')
    jobs = [(p, 'Background MC') for p in bkg] + [(p, 'Signal MC') for p in signals]
    records = [dict(an_4mu_loose_displacement_report_common.candidate_input_record(p, role), sample=p.stem) for p, role in jobs]
    # Preserve the configured cross sections recorded by the original report.
    # Histogram weights already include the production normalization.
    xs_path = _an_4mu_reference_dir().parent / 'cross_sections.yaml'
    provenance = dict(inputs=records, pixels=[2, 3], partner_iso=(0.0, 0.5), mass_min=0.0, projection_signature=an_4mu_loose_displacement_report__signature({'_native_cube'}), common_sha256=an_4mu_loose_displacement_report_common._comparison_hash(an_4mu_loose_displacement_report_Path(an_4mu_loose_displacement_report_common.__file__)), cross_sections_sha256=an_4mu_loose_displacement_report_common._comparison_hash(xs_path))
    fingerprint = an_4mu_loose_displacement_report__fingerprint(provenance)
    cache = output / 'cache/comparison_mc_native.pkl.gz'
    native, reused = (None, False)
    if use_cache and cache.is_file():
        if cache.is_symlink():
            raise AssertionError('Native MC cache must not be a symlink.')
        with an_4mu_loose_displacement_report_gzip.open(cache, 'rb') as handle:
            saved = an_4mu_loose_displacement_report_pickle.load(handle)
        if saved['fingerprint'] == fingerprint:
            native, reused = (saved['payload'], True)
    if native is None:
        values, variances, normalization, edges = ([], [], [], None)
        cross_sections = an_4mu_loose_displacement_report_yaml.safe_load(xs_path.read_text())
        for index, (path, role) in enumerate(jobs, 1):
            loaded, payload = an_4mu_loose_displacement_report_common._comparison_payload(path, 'sixd')
            w, v, own_edges = an_4mu_loose_displacement_report_common._comparison_current_cube(payload, path, settings)
            an_4mu_loose_displacement_report_common._comparison_validate_arrays(w, v)
            value, variance = an_4mu_loose_displacement_report__native_cube(w, v, own_edges)
            if edges is not None:
                for key in an_4mu_loose_displacement_report_common.COMPARISON_VARIABLES:
                    an_4mu_loose_displacement_report_np.testing.assert_array_equal(edges[key], own_edges[key])
            edges = own_edges
            values.append(value)
            variances.append(variance)
            denominator = payload.get('metadata', {}).get('scaled_sum_weights')
            if isinstance(denominator, an_4mu_loose_displacement_report_np.generic):
                denominator = denominator.item()
            normalization.append(dict(sample=path.stem, source=role, lumi_pb=59830.0, scaled_sum_weights=denominator, production_normalization_reused=True, configured_xsec_pb=cross_sections.get(path.stem, an_4mu_loose_displacement_report_np.nan), configured_xsec_available=path.stem in cross_sections, additional_xsec_or_lumi_applied=False))
            del loaded, payload, w, v
            an_4mu_loose_displacement_report_gc.collect()
            if index % 20 == 0 or index == len(jobs):
                print(f'07 comparison native MC {index}/{len(jobs)}', flush=True)
        after = [dict(an_4mu_loose_displacement_report_common.candidate_input_record(p, role), sample=p.stem) for p, role in jobs]
        if after != records:
            raise AssertionError('An original MC input changed during projection.')
        native = dict(values=an_4mu_loose_displacement_report_np.asarray(values), variances=an_4mu_loose_displacement_report_np.asarray(variances), edges=edges, samples=[p.stem for p, _ in jobs], sources=[role for _, role in jobs], records=records, normalization=normalization)
        if use_cache or save_for_followup:
            an_4mu_loose_displacement_report__save_cache(cache, fingerprint, native)
    metadata = dict(source_fingerprint=fingerprint, cache_reused=reused, cache_path=str(cache), original_background_files_opened=0 if reused else 18, original_signal_files_opened=0 if reused else 120, original_DATA_files_opened=0, generation_MC_files_opened=138, projection_provenance=provenance)
    return (native, metadata)

def an_4mu_loose_displacement_report__native_cube(weights, variances, edges):
    """Keep iso0, angle and every native physical mass bin after displacement."""
    split = an_4mu_loose_displacement_report_common._comparison_split
    partner = slice(split(edges['iso1'], 0.0), split(edges['iso1'], 0.5))
    mass = slice(split(edges['ljlj_mass'], 0.0), None)
    result = [an_4mu_loose_displacement_report_np.empty((2, 4, len(edges['iso0']) + 1, len(edges['abs_dphi']) + 1, len(edges['ljlj_mass']))) for _ in range(2)]
    for ipixel, pixel in enumerate((2, 3)):
        for istate, state in enumerate(an_4mu_loose_displacement_report_STATES):
            d0, d1 = [slice(split(edges[name], pixel + 0.5), None) if letter == 'P' else slice(None, split(edges[name], pixel + 0.5)) for name, letter in zip(('disp0', 'disp1'), state)]
            for imoment, array in enumerate((weights, variances)):
                result[imoment][ipixel, istate] = array[:, partner, d0, d1, :, mass].sum(axis=(1, 2, 3))
    return result

def an_4mu_loose_displacement_report__plane_slices(edges, spec, region):
    split = an_4mu_loose_displacement_report_common._comparison_split
    isolation = slice(split(edges['iso0'], 0.0), split(edges['iso0'], spec['a_iso'])) if region in 'AC' else slice(split(edges['iso0'], spec['b_iso']), None)
    angle = slice(split(edges['abs_dphi'], spec['a_phi']), None) if region in 'AB' else slice(None, split(edges['abs_dphi'], spec['c_phi']))
    return (isolation, angle)

def an_4mu_loose_displacement_report__compact_regions(native, spec):
    shape = (len(native['samples']), 2, 4, 4, len(native['edges']['ljlj_mass']))
    result = [an_4mu_loose_displacement_report_np.empty(shape) for _ in range(2)]
    for imoment, array in enumerate((native['values'], native['variances'])):
        for ipixel in range(2):
            for istate in range(4):
                for iregion, region in enumerate(an_4mu_loose_displacement_report_REGIONS):
                    x, y = an_4mu_loose_displacement_report__plane_slices(native['edges'], spec, region)
                    result[imoment][:, ipixel, istate, iregion] = array[:, ipixel, istate, x, y, :].sum(axis=(1, 2))
    return dict(values=result[0], variances=result[1], samples=native['samples'], sources=native['sources'], mass_edges=an_4mu_loose_displacement_report_np.r_[native['edges']['ljlj_mass'], an_4mu_loose_displacement_report_np.inf])

def an_4mu_loose_displacement_report__geometry_key(edges, selected):
    if len(selected) != 6 or any((not isinstance(s, slice) or s.step not in (None, 1) for s in selected)):
        raise AssertionError('An explicit six-axis unit-step storage selection is required.')
    return tuple((s.indices(len(edges[name]) + 1) for name, s in zip(an_4mu_loose_displacement_report_common.COMPARISON_VARIABLES, selected)))

def an_4mu_loose_displacement_report__rectangle(edges, spec, state, low, high, region):
    if state not in an_4mu_loose_displacement_report_STATES or region not in an_4mu_loose_displacement_report_REGIONS:
        raise AssertionError('Unknown state or region.')
    split = an_4mu_loose_displacement_report_common._comparison_split
    x, y = an_4mu_loose_displacement_report__plane_slices(edges, spec, region)
    d0, d1 = [slice(split(edges[name], 3.5), None) if letter == 'P' else slice(None, split(edges[name], 3.5)) for name, letter in zip(('disp0', 'disp1'), state)]
    return (x, slice(split(edges['iso1'], 0.0), split(edges['iso1'], 0.5)), d0, d1, y, slice(split(edges['ljlj_mass'], low), None if an_4mu_loose_displacement_report_np.isinf(high) else split(edges['ljlj_mass'], high)))

def an_4mu_loose_displacement_report__scope_plane(native, state, low, high, cache):
    key = (state, low, high)
    if key not in cache:
        edges = native['edges']
        lo = an_4mu_loose_displacement_report_common._comparison_split(edges['ljlj_mass'], low) - 1
        hi = None if an_4mu_loose_displacement_report_np.isinf(high) else an_4mu_loose_displacement_report_common._comparison_split(edges['ljlj_mass'], high) - 1
        istate = an_4mu_loose_displacement_report_core.STATES.index(state)
        cache[key] = tuple((array[:, 1, istate, :, :, lo:hi].sum(axis=3, dtype=an_4mu_loose_displacement_report_np.longdouble).astype(float) for array in (native['values'], native['variances'])))
    return cache[key]

def an_4mu_loose_displacement_report__rectangle_regions(planes, edges, spec):
    split = an_4mu_loose_displacement_report_common._comparison_split
    x0, ai, bi = (split(edges['iso0'], cut) for cut in (0.0, spec['a_iso'], spec['b_iso']))
    ap, cp = (split(edges['abs_dphi'], spec[key]) for key in ('a_phi', 'c_phi'))
    slices = ((slice(x0, ai), slice(ap, None)), (slice(bi, None), slice(ap, None)), (slice(x0, ai), slice(None, cp)), (slice(bi, None), slice(None, cp)))
    return tuple((an_4mu_loose_displacement_report_np.stack([array[:, x, y].sum(axis=(1, 2), dtype=an_4mu_loose_displacement_report_np.longdouble) for x, y in slices], axis=1).astype(float) for array in planes))

def an_4mu_loose_displacement_report__statistics(values, variances):
    values, variances = (an_4mu_loose_displacement_report_np.asarray(values, float), an_4mu_loose_displacement_report_np.asarray(variances, float))
    result = dict.fromkeys(an_4mu_loose_displacement_report_STAT_FIELDS, an_4mu_loose_displacement_report_np.nan)
    for region, value, variance in zip(an_4mu_loose_displacement_report_REGIONS, values, variances):
        result.update({region: value, 'var_' + region: variance, region + '_error': an_4mu_loose_displacement_report_np.sqrt(variance) if variance >= 0 else an_4mu_loose_displacement_report_np.nan})
    valid = bool(an_4mu_loose_displacement_report_np.isfinite(values).all() and an_4mu_loose_displacement_report_np.isfinite(variances).all() and (variances >= 0).all())
    result.update(closure_computable=False, status='INVALID_MOMENTS', kappa_status='INVALID_MOMENTS')
    result.update(min_data_count=float(an_4mu_loose_displacement_report_np.min(values)), min_sideband_count=float(an_4mu_loose_displacement_report_np.min(values[1:])))
    if not valid:
        return result
    a, b, c, d = values
    va, vb, vc, vd = variances
    if d <= 0:
        result.update(status='NONPOSITIVE_D', kappa_status='NONPOSITIVE_D')
        return result
    pred = b * c / d
    vp = (c / d) ** 2 * vb + (b / d) ** 2 * vc + (b * c / d ** 2) ** 2 * vd
    result.update(pred=pred, var_pred=vp, pred_error=an_4mu_loose_displacement_report_np.sqrt(vp), status='NONPOSITIVE_PREDICTION', kappa_status='NONPOSITIVE_PREDICTION', difference=a - pred, difference_error=an_4mu_loose_displacement_report_np.sqrt(va + vp))
    if va + vp > 0:
        result['pull'] = (a - pred) / an_4mu_loose_displacement_report_np.sqrt(va + vp)
    if pred <= 0:
        return result
    vk = va / pred ** 2 + a * a * vp / pred ** 4
    result.update(kappa=a / pred, var_kappa=vk, kappa_error=an_4mu_loose_displacement_report_np.sqrt(vk), kappa_error_full=an_4mu_loose_displacement_report_np.sqrt(vk), ratio_obs_error=an_4mu_loose_displacement_report_np.sqrt(va) / pred, ratio_prediction_error=abs(a) * an_4mu_loose_displacement_report_np.sqrt(vp) / pred ** 2, ratio_total_error=an_4mu_loose_displacement_report_np.sqrt(vk), prediction_relative_error=an_4mu_loose_displacement_report_np.sqrt(vp) / pred, closure_computable=True, status='OK' if (values >= 0).all() else 'NEGATIVE_WEIGHTED_REGION', kappa_status='OK' if (values >= 0).all() else 'NEGATIVE_WEIGHTED_REGION')
    return result

def an_4mu_loose_displacement_report__evaluate(plane, native, identity, parameters):
    all_values, all_variances = an_4mu_loose_displacement_report__rectangle_regions(plane, native['edges'], identity)
    background_mask = an_4mu_loose_displacement_report_np.asarray(native['sources']) == 'Background MC'
    background = all_values[background_mask].sum(axis=0)
    background_variance = all_variances[background_mask].sum(axis=0)
    signals, signal_variance = (all_values[~background_mask], all_variances[~background_mask])
    gates, models = ([], [])
    for j, region in enumerate(an_4mu_loose_displacement_report_REGIONS):
        gate = an_4mu_loose_displacement_report_core._model_gate(signals[:, j], signal_variance[:, j], background[j], background_variance[j])
        worst = int(an_4mu_loose_displacement_report_np.argmax(an_4mu_loose_displacement_report_np.where(gate['valid_signal'], signals[:, j], -an_4mu_loose_displacement_report_np.inf)))
        ratio = gate['S_B']
        passed = bool(gate['model_pass'].all())
        failure = 'INVALID_BACKGROUND_MOMENTS' if not gate['valid_background'] else 'INVALID_SIGNAL_MOMENTS' if not gate['valid_signal'].all() else 'ALL120_OR_PASSED' if passed else 'NO_RELATIVE_SUPPORT_AND_SIGNAL_GE1' if background[j] == 0 else 'RELATIVE_GE_0P10_AND_SIGNAL_GE1'
        gates.append(dict(identity, region=region, signal_hypotheses=120, background=background[j], var_background=background_variance[j], background_error=an_4mu_loose_displacement_report_np.sqrt(background_variance[j]), neff_background=background[j] ** 2 / background_variance[j] if background_variance[j] > 0 else an_4mu_loose_displacement_report_np.nan, signal_max=signals[worst, j], var_signal_max=signal_variance[worst, j], signal_error=an_4mu_loose_displacement_report_np.sqrt(signal_variance[worst, j]), worst_sample=parameters.iloc[worst]['sample'], max_S_B=float(an_4mu_loose_displacement_report_np.nanmax(ratio)) if an_4mu_loose_displacement_report_np.isfinite(ratio).any() else an_4mu_loose_displacement_report_np.nan, max_S_B_error=float(gate['S_B_error'][worst]), valid_background=gate['valid_background'], invalid_signal_models=int((~gate['valid_signal']).sum()), all_models_pass=passed, purity_pass=passed, all_relative_pass=bool(gate['relative_pass'].all()), all_absolute_pass=bool(gate['absolute_pass'].all()), exception_count=int((gate['model_pass'] & ~gate['relative_pass']).sum()), failure_reason=failure))
        frame = parameters.copy()
        for key, value in dict(identity, region=region, background=background[j], var_background=background_variance[j]).items():
            frame[key] = value
        frame['S'], frame['var_S'] = (signals[:, j], signal_variance[:, j])
        frame['S_error'] = an_4mu_loose_displacement_report_np.sqrt(signal_variance[:, j])
        for key in ('S_B', 'S_B_error', 'absolute_pass', 'relative_pass', 'model_pass', 'valid_signal'):
            frame[key] = gate[key]
        models.append(frame)
    passed = all((row['all_models_pass'] for row in gates))
    ratios = [row['max_S_B'] for row in gates]
    stats = an_4mu_loose_displacement_report__statistics(background, background_variance)
    closure = dict(identity, **stats, source='MC', mc_gate_pass=passed, display_allowed=all((r['valid_background'] for r in gates)), failed_regions=''.join((r['region'] for r in gates if not r['all_models_pass'])), max_S_B=max(ratios) if an_4mu_loose_displacement_report_np.isfinite(ratios).all() else an_4mu_loose_displacement_report_np.nan, min_sideband_neff_MC=min((r['neff_background'] for r in gates[1:])))
    return (closure, gates, an_4mu_loose_displacement_report_pd.concat(models, ignore_index=True), (all_values, all_variances))

def an_4mu_loose_displacement_report__current_closure(regions):
    rows = []
    for (method, scope), frame in regions.groupby(['method', 'scope'], sort=False):
        own = frame.set_index('region').loc[list(an_4mu_loose_displacement_report_REGIONS)]
        stats = an_4mu_loose_displacement_report__statistics(own.background.to_numpy(), own.var_background.to_numpy())
        required = own.loc[list('BCD')] if scope == 'nominal_DD' else own
        rows.append(dict(method=method, scope=scope, plane=own.plane.iloc[0], mass_low=float(own.mass_low.iloc[0]), mass_high=float(own.mass_high.iloc[0]), source='MC', mc_gate_pass=bool(required.all_models_pass.all()), display_allowed=bool(own.valid_background.all()), **an_4mu_loose_displacement_report_CURRENT_SPECS[method], **stats))
    return an_4mu_loose_displacement_report_pd.DataFrame(rows)

def an_4mu_loose_displacement_report__hash_frame(frame):
    return an_4mu_loose_displacement_report_hashlib.sha256(an_4mu_loose_displacement_report_pd.util.hash_pandas_object(frame, index=False).to_numpy().tobytes()).hexdigest()

def an_4mu_loose_displacement_report_build_loose_report(notebook_dir, use_cache=True):
    """Reproduce one loose WP, 05-style common scans/planes and fresh BCD checks."""
    notebook_dir = an_4mu_loose_displacement_report_Path(notebook_dir).resolve()
    output = notebook_dir / an_4mu_loose_displacement_report_core.OUTPUT_NAME
    source = an_4mu_loose_displacement_report_core.FINALIZE_DIR / '04_4mu_VR2_summary_outputs'
    settings = _an_4mu_settings()
    # The later follow-up section reads these projections even on a forced recomputation.
    native, mc_metadata = an_4mu_loose_displacement_report__native_mc(
        output, settings, use_cache, save_for_followup=True)
    tables = an_4mu_loose_displacement_report_core._window_tables(an_4mu_loose_displacement_report__compact_regions(native, an_4mu_loose_displacement_report_SPEC), dict(pixel_maxima=[2, 3]), 'all_windows')
    for frame in tables.values():
        frame['method'] = 'loose'
        frame['case'] = 'current'
    tables['input_manifest'] = an_4mu_loose_displacement_report_pd.DataFrame(native['records'])
    tables['normalization'] = an_4mu_loose_displacement_report_pd.DataFrame(native['normalization'])
    windows, mass_gates = an_4mu_loose_displacement_report_data_api._validate_gates(dict(tables=tables), 3)
    mass_frame = an_4mu_loose_displacement_report_data_api._decisions(windows, mass_gates, dict(iso=0.3, phi=2.0), 3)
    mass_frame['method'], mass_gates['method'] = ('loose', 'loose')
    parameters = an_4mu_loose_displacement_report_core._model_parameters(an_4mu_loose_displacement_report_np.asarray(native['samples'])[an_4mu_loose_displacement_report_np.asarray(native['sources']) == 'Signal MC'])
    plane_cache = {}
    current = an_4mu_loose_displacement_report__current_tables(native, parameters, plane_cache)
    tables.update(current['tables'])
    companion, companion_checks = an_4mu_loose_displacement_report__companion_baseline_table(native, current['benchmark'])
    tables['baseline_companion_1d'] = companion
    common_mc, common_gates, common_models = an_4mu_loose_displacement_report__common_mc(native, parameters, plane_cache)
    tables.update(common_scan_mc_closure=common_mc, common_scan_region_gate=common_gates, common_scan_signal_regions=common_models)
    folded = an_4mu_loose_displacement_report__folded_tables(native, parameters, plane_cache, current['benchmark'])
    tables.update(folded)
    data_tables, data_metadata = an_4mu_loose_displacement_report__unified_data(output, settings, source, native['edges'], tables, mass_frame, mass_gates, mc_metadata['source_fingerprint'], use_cache)
    tables.update(data_tables)
    tables['common_scan_display'] = tables['common_scan_data'].loc[tables['common_scan_data'].scan_axis.eq('common_iso') & tables['common_scan_data'].scan_value.le(0.75) | tables['common_scan_data'].scan_axis.eq('common_phi') & tables['common_scan_data'].scan_value.le(3.0)].copy()
    an_4mu_loose_displacement_report__nominal_statistics(tables)
    an_4mu_loose_displacement_report__mass_upper(tables)
    validation = an_4mu_loose_displacement_report__validate_loose(tables) + companion_checks
    tables['validation'] = an_4mu_loose_displacement_report_pd.DataFrame(validation)
    metadata = dict(method='loose', case='current', spec=an_4mu_loose_displacement_report_SPEC, pixel_max=3, baseline_pixel_max=2, partner_isolation=(0.0, 0.5), primary_windows=an_4mu_loose_displacement_report_PRIMARY_WINDOWS, reference_signal_sample=current['benchmark'], mc_inputs=mc_metadata, data_inputs=data_metadata, original_background_files_opened=mc_metadata['original_background_files_opened'], original_signal_files_opened=mc_metadata['original_signal_files_opened'], original_DATA_files_opened=data_metadata['original_DATA_files_opened'], nominal_DATA_A_evaluated=False, nominal_DATA_A_inferred=False, nominal_DATA_BCD_evaluated=True, nominal_BCD_double_checked_this_run=not data_metadata['cache_reused'], generation_nominal_BCD_double_checked=True, nominal_DATA_scope='Exact loose B/C/D; DD M>=150 only', common_iso_grid=an_4mu_loose_displacement_report_COMMON_ISO_GRID, common_phi_grid=an_4mu_loose_displacement_report_COMMON_PHI_GRID, native_common_Data_points=75, displayed_common_Data_points=60, display_tail_policy='Retain actual native boundary points through iso=.75 and phi=3.0; never sum or average scan counts', folded_plane_display_x=an_4mu_loose_displacement_report_X_EDGES.tolist(), folded_plane_display_y=an_4mu_loose_displacement_report_Y_EDGES.tolist(), folded_plane_physical_tail='Last x cell [1,infinity); angle underflow/overflow in first/last y cells', folded_cell_gate='All120 individual-model OR after full physical cell folding', gate='Each model valid S<1 OR valid S/B<.10, AND all120; full ABCD required for a VR point', model_hypotheses=120, matching_signal_hypotheses=60, all_lifetimes_retained=True, nominal_count_interval='Central Garwood at erf(1/sqrt(2)); separate from Var(N)=N propagation', statistical_adequacy_threshold_applied=False, additional_Neff_or_count_cut=False, statistical_notes_location='Notebook text and numerical tables; no statistical warning text is added to figures', baseline_companion_cuts=dict(mu_iso='abs_dphi>=2.0', abs_dphi='0<=leading_iso<0.3'), nominal_C_absolute_only_models=int(tables['nominal_statistical_summary'].set_index('region').loc['C', 'absolute_only_models']), DATA_window_selection_performed=False, native_window_DATA_queries_performed=True, working_point_optimization_performed=False, fit_or_limit_evaluated=False, normalization='Original production sumw/sumw2; no second luminosity or cross-section scaling', source_helpers_05_read_only=True, all_validation_passed=bool(tables['validation'].passed.all()), implementation_sha256={p.name: an_4mu_loose_displacement_report_common._comparison_hash(p) for p in (an_4mu_loose_displacement_report_Path(__file__), an_4mu_loose_displacement_report_Path(an_4mu_loose_displacement_report_core.__file__), an_4mu_loose_displacement_report_Path(an_4mu_loose_displacement_report_data_api.__file__), an_4mu_loose_displacement_report_Path(an_4mu_loose_displacement_report_common.__file__), an_4mu_loose_displacement_report_Path(an_4mu_loose_displacement_report_review.__file__))})
    return dict(tables=tables, planes=current['planes'], metadata=metadata, config=dict(method='loose', case='current', spec=an_4mu_loose_displacement_report_SPEC, pixel_max=3, partner_iso=0.5, iso=0.3, phi=2.0, loose_only=True, nominal_reference=(150.0, an_4mu_loose_displacement_report_np.inf), primary_windows=an_4mu_loose_displacement_report_PRIMARY_WINDOWS, reference_signal_sample=current['benchmark']))

def an_4mu_loose_displacement_report__gate_aliases(row):
    row = dict(row)
    passed = bool(row['all_models_pass'])
    relative = bool(row['all_relative_pass'])
    row.update(new_OR_pass=passed, old_strict_pass=relative, absolute_signal_pass=bool(row['all_absolute_pass']), rescued_by_signal_lt1=passed and (not relative), purity_pass=passed, all_signal_models_valid=row['invalid_signal_models'] == 0)
    return row

def an_4mu_loose_displacement_report__point_aliases(row, gates):
    row = dict(row)
    for label, subset in (('ABCD', gates), ('BCD', gates[1:])):
        relative = all((r['all_relative_pass'] for r in subset))
        absolute = all((r['all_absolute_pass'] for r in subset))
        passed = all((r['all_models_pass'] for r in subset))
        row.update({f'old_strict_pass_{label}': relative, f'absolute_signal_pass_{label}': absolute, f'new_OR_pass_{label}': passed, f'rescued_by_signal_lt1_{label}': passed and (not relative), f'max_signal_{label}': max((r['signal_max'] for r in subset))})
    row.update(old_strict_pass=row['old_strict_pass_ABCD'], new_OR_pass=row['new_OR_pass_ABCD'], absolute_signal_pass=row['absolute_signal_pass_ABCD'], rescued_by_signal_lt1=row['rescued_by_signal_lt1_ABCD'], max_S_B_ABCD=row['max_S_B'], zero_control_yield=bool(any((row[r] == 0 for r in 'BCD'))))
    return row

def an_4mu_loose_displacement_report__scope_specs():
    return [('nominal_DD', 'DD', 150.0, an_4mu_loose_displacement_report_np.inf)] + [(s, s, *an_4mu_loose_displacement_report_PRIMARY_WINDOWS[s]) for s in an_4mu_loose_displacement_report_PRIMARY_WINDOWS]

def an_4mu_loose_displacement_report__current_tables(native, parameters, cache):
    selected, signals, closures, composition = ([], [], [], [])
    planes, scope_planes = ({}, {})
    for scope, state, low, high in an_4mu_loose_displacement_report__scope_specs():
        identity = dict(method='loose', case='current', scope=scope, plane=state, mass_low=low, mass_high=high, pixel_max=3, partner_iso_low=0.0, partner_iso_high=0.5, **an_4mu_loose_displacement_report_SPEC)
        plane = an_4mu_loose_displacement_report__scope_plane(native, state, low, high, cache)
        closure, gates, models, raw = an_4mu_loose_displacement_report__evaluate(plane, native, identity, parameters)
        closures.append(an_4mu_loose_displacement_report__point_aliases(closure, gates))
        selected.extend((an_4mu_loose_displacement_report__gate_aliases(r) for r in gates))
        models['matching_decay'] = models.signal_decay.eq('4Mu')
        signals.append(models)
        scope_planes[scope] = plane
        bgmask = an_4mu_loose_displacement_report_np.asarray(native['sources']) == 'Background MC'
        names = an_4mu_loose_displacement_report_np.asarray(native['samples'])[bgmask]
        for j, region in enumerate(an_4mu_loose_displacement_report_REGIONS):
            for sample, value, variance in zip(names, raw[0][bgmask, j], raw[1][bgmask, j]):
                composition.append(dict(identity, region=region, component=an_4mu_loose_displacement_report_common._comparison_group(sample), process_group=an_4mu_loose_displacement_report_common._comparison_group(sample), sample=sample, value=float(value), variance=float(variance), background=float(value), var_background=float(variance)))
    mc_regions = an_4mu_loose_displacement_report_pd.DataFrame(selected)
    signal_regions = an_4mu_loose_displacement_report_pd.concat(signals, ignore_index=True)
    nominal = signal_regions.loc[signal_regions.scope.eq('nominal_DD') & signal_regions.region.eq('A') & signal_regions.matching_decay]
    benchmark = nominal.loc[nominal.S.idxmax(), 'sample']
    bgmask = an_4mu_loose_displacement_report_np.asarray(native['sources']) == 'Background MC'
    reference = int(an_4mu_loose_displacement_report_np.flatnonzero(an_4mu_loose_displacement_report_np.asarray(native['samples']) == benchmark)[0])
    projections = []
    for scope, plane in scope_planes.items():
        for source, sample in (('Background MC', 'Background MC'), ('Signal MC', benchmark)):
            if source == 'Background MC':
                w, v = (p[bgmask].sum(axis=0) for p in plane)
            else:
                w, v = (p[reference] for p in plane)
            native_plane = dict(values=w, variances=v, xedges=native['edges']['iso0'], yedges=native['edges']['abs_dphi'])
            planes[scope, source] = native_plane
            planes['loose', scope, source] = native_plane
            if scope == 'nominal_DD':
                for axis, variable in ((0, 'mu_iso'), (1, 'abs_dphi')):
                    values = w.sum(axis=1 - axis)
                    variances = v.sum(axis=1 - axis)
                    edges = native_plane['xedges'] if axis == 0 else native_plane['yedges']
                    bounds = an_4mu_loose_displacement_report_np.r_[-an_4mu_loose_displacement_report_np.inf, edges, an_4mu_loose_displacement_report_np.inf]
                    for low, high, value, variance in zip(bounds[:-1], bounds[1:], values, variances):
                        projections.append(dict(case='current', method='loose', sample=sample, variable=variable, low=low, high=high, value=value, variance=variance, error=an_4mu_loose_displacement_report_np.sqrt(variance), flow=not an_4mu_loose_displacement_report_np.isfinite([low, high]).all()))
    params = nominal.copy()
    a = mc_regions.loc[mc_regions.scope.eq('nominal_DD') & mc_regions.region.eq('A')].iloc[0]
    params['S_A'], params['varS_A'], params['B_A'], params['varB_A'] = (params.S, params.var_S, a.background, a.var_background)
    params['z_known_b'] = an_4mu_loose_displacement_report_review.asimov_significance(params.S_A, params.B_A)
    params['z_finite_MC'] = an_4mu_loose_displacement_report_review.asimov_significance(params.S_A, params.B_A, params.varB_A)
    params['z_known_b_ratio'] = 1.0
    params['z_finite_MC_ratio'] = 1.0
    comp = an_4mu_loose_displacement_report_pd.DataFrame(composition)
    keys = ['method', 'case', 'scope', 'plane', 'mass_low', 'mass_high', 'region', 'component', 'process_group']
    comp = comp.groupby(keys, dropna=False, as_index=False)[['value', 'variance', 'background', 'var_background']].sum()
    total = comp.groupby(['scope', 'region']).value.transform('sum')
    comp['fraction'] = comp.value / total.where(total != 0)
    return dict(benchmark=benchmark, planes=planes, tables=dict(selected_mc_regions=mc_regions, selected_signal_regions=signal_regions, current_mc_closure=an_4mu_loose_displacement_report_pd.DataFrame(closures), significance_models=params, baseline_1d=an_4mu_loose_displacement_report_pd.DataFrame(projections), composition_selected_mc=comp, angular_acceptance=an_4mu_loose_displacement_report__angular_acceptance(native, cache, benchmark)))

def an_4mu_loose_displacement_report__common_points(include_nominal=True):
    scopes = an_4mu_loose_displacement_report__scope_specs() if include_nominal else an_4mu_loose_displacement_report__scope_specs()[1:]
    rows = []
    for scope, state, low, high in scopes:
        for axis, grid in (('common_iso', an_4mu_loose_displacement_report_COMMON_ISO_GRID), ('common_phi', an_4mu_loose_displacement_report_COMMON_PHI_GRID)):
            for value in grid:
                spec = dict(an_4mu_loose_displacement_report_SPEC, a_iso=value, b_iso=value) if axis == 'common_iso' else dict(an_4mu_loose_displacement_report_SPEC, a_phi=value, c_phi=value)
                rows.append(dict(method='loose', case='current', kind='common', point_id=f'{axis}_{value:.16g}_{state}', scan_mode='common_boundary', scan_axis=axis, scan_value=value, scope=scope, plane=state, mass_low=low, mass_high=high, pixel_max=3, partner_iso_low=0.0, partner_iso_high=0.5, current_point=value == (0.3 if axis == 'common_iso' else 2.0), **spec))
    return rows

def an_4mu_loose_displacement_report__common_mc(native, parameters, cache):
    rows, gates, models = ([], [], [])
    for point in an_4mu_loose_displacement_report__common_points():
        p = an_4mu_loose_displacement_report__scope_plane(native, point['plane'], point['mass_low'], point['mass_high'], cache)
        row, regional, individual, _ = an_4mu_loose_displacement_report__evaluate(p, native, point, parameters)
        rows.append(an_4mu_loose_displacement_report__point_aliases(row, regional))
        gates.extend((an_4mu_loose_displacement_report__gate_aliases(r) for r in regional))
        models.append(individual)
    return (an_4mu_loose_displacement_report_pd.DataFrame(rows), an_4mu_loose_displacement_report_pd.DataFrame(gates), an_4mu_loose_displacement_report_pd.concat(models, ignore_index=True))

def an_4mu_loose_displacement_report__angular_acceptance(native, cache, benchmark):
    plane = an_4mu_loose_displacement_report__scope_plane(native, 'DD', 150.0, an_4mu_loose_displacement_report_np.inf, cache)
    bg = an_4mu_loose_displacement_report_np.asarray(native['sources']) == 'Background MC'
    reference = int(an_4mu_loose_displacement_report_np.flatnonzero(an_4mu_loose_displacement_report_np.asarray(native['samples']) == benchmark)[0])
    rows = []
    for phi in an_4mu_loose_displacement_report_COMMON_PHI_GRID:
        w, v = an_4mu_loose_displacement_report__rectangle_regions(plane, native['edges'], dict(an_4mu_loose_displacement_report_SPEC, a_phi=phi, c_phi=phi))
        rows.append(dict(case='current', method='loose', scan_value=phi, a_phi=phi, c_phi=phi, a_iso=0.3, b_iso=0.3, background=float(w[bg, 0].sum()), var_background=float(v[bg, 0].sum()), benchmark=benchmark, signal=float(w[reference, 0]), var_signal=float(v[reference, 0])))
    frame = an_4mu_loose_displacement_report_pd.DataFrame(rows)
    anchor = frame.loc[frame.scan_value.eq(2.0)].iloc[0]
    for index, row in frame.iterrows():
        overlap = frame.loc[frame.scan_value.eq(max(row.scan_value, 2.0))].iloc[0]
        for name in ('background', 'signal'):
            denominator = anchor[name]
            ratio = row[name] / denominator
            variance = (row['var_' + name] + ratio ** 2 * anchor['var_' + name] - 2 * ratio * overlap['var_' + name]) / denominator ** 2
            if variance < -1e-10:
                raise AssertionError('Nested retention covariance produced a negative variance.')
            frame.loc[index, name + '_retention'] = ratio
            frame.loc[index, name + '_retention_error'] = an_4mu_loose_displacement_report_np.sqrt(max(0.0, variance))
    return frame

def an_4mu_loose_displacement_report__bin_geometry():
    rows = []
    for ix, (xl, xh) in enumerate(zip(an_4mu_loose_displacement_report_X_EDGES[:-1], an_4mu_loose_displacement_report_X_EDGES[1:])):
        for iy, (yl, yh) in enumerate(zip(an_4mu_loose_displacement_report_Y_EDGES[:-1], an_4mu_loose_displacement_report_Y_EDGES[1:])):
            rows.append(dict(ix=ix, iy=iy, xlow=xl, xhigh=xh, ylow=yl, yhigh=yh, physical_xlow=xl, physical_xhigh=an_4mu_loose_displacement_report_np.inf if ix == 3 else xh, physical_ylow=-an_4mu_loose_displacement_report_np.inf if iy == 0 else yl, physical_yhigh=an_4mu_loose_displacement_report_np.inf if iy == 3 else yh, isolation_overflow_folded=ix == 3, isolation_overflow_low=2.0, is_buffer=False))
    return rows

def an_4mu_loose_displacement_report__bound_mask(edges, row):
    x = an_4mu_loose_displacement_report_np.r_[-an_4mu_loose_displacement_report_np.inf, edges['iso0']][:, None]
    y = an_4mu_loose_displacement_report_np.r_[-an_4mu_loose_displacement_report_np.inf, edges['abs_dphi']][None, :]
    return (x >= row['physical_xlow']) & (x < row['physical_xhigh']) & (y >= row['physical_ylow']) & (y < row['physical_yhigh'])

def an_4mu_loose_displacement_report__folded_tables(native, parameters, cache, benchmark):
    geometry = an_4mu_loose_displacement_report__bin_geometry()
    masks = an_4mu_loose_displacement_report_np.asarray([an_4mu_loose_displacement_report__bound_mask(native['edges'], r) for r in geometry])
    physical = (an_4mu_loose_displacement_report_np.r_[-an_4mu_loose_displacement_report_np.inf, native['edges']['iso0']][:, None] >= 0) * an_4mu_loose_displacement_report_np.ones((1, len(native['edges']['abs_dphi']) + 1), bool)
    an_4mu_loose_displacement_report_np.testing.assert_array_equal(masks.sum(axis=0), physical)
    bg = an_4mu_loose_displacement_report_np.asarray(native['sources']) == 'Background MC'
    names = an_4mu_loose_displacement_report_np.asarray(native['samples'])
    reference = int(an_4mu_loose_displacement_report_np.flatnonzero(names == benchmark)[0])
    mc_rows, gates, proofs, conservation = ([], [], [], [])
    for scope, state, low, high in an_4mu_loose_displacement_report__scope_specs():
        plane = an_4mu_loose_displacement_report__scope_plane(native, state, low, high, cache)
        folded = [an_4mu_loose_displacement_report_np.einsum('mxy,bxy->mb', p, masks, dtype=an_4mu_loose_displacement_report_np.longdouble).astype(float) for p in plane]
        for i, sample in enumerate(names):
            original = [float(p[i][physical].sum(dtype=an_4mu_loose_displacement_report_np.longdouble)) for p in plane]
            visible = [float(p[i].sum(dtype=an_4mu_loose_displacement_report_np.longdouble)) for p in folded]
            an_4mu_loose_displacement_report_np.testing.assert_allclose(original, visible, rtol=2e-12, atol=2e-12)
            conservation.append(dict(scope=scope, plane=state, sample=sample, physical_value=original[0], physical_variance=original[1], folded_value=visible[0], folded_variance=visible[1], passed=True))
        for cell, geom in enumerate(geometry):
            identity = dict(method='loose', case='current', channel='four_mu', kind='bin', point_id=f"bin_{state}_{geom['ix']}_{geom['iy']}", scope=scope, plane=state, mass_low=low, mass_high=high, pixel_max=3, partner_iso_low=0.0, partner_iso_high=0.5, region='bin', **an_4mu_loose_displacement_report_SPEC, **geom)
            b = float(folded[0][bg, cell].sum())
            vb = float(folded[1][bg, cell].sum())
            s, vs = (folded[0][~bg, cell], folded[1][~bg, cell])
            gate = an_4mu_loose_displacement_report_core._model_gate(s, vs, b, vb)
            worst = int(an_4mu_loose_displacement_report_np.argmax(an_4mu_loose_displacement_report_np.where(gate['valid_signal'], s, -an_4mu_loose_displacement_report_np.inf)))
            row = dict(identity, background=b, var_background=vb, background_error=an_4mu_loose_displacement_report_np.sqrt(vb), neff_background=b * b / vb if vb > 0 else an_4mu_loose_displacement_report_np.nan, signal_hypotheses=120, signal_max=s[worst], var_signal_max=vs[worst], signal_error=an_4mu_loose_displacement_report_np.sqrt(vs[worst]), worst_sample=parameters.iloc[worst]['sample'], max_S_B=float(an_4mu_loose_displacement_report_np.nanmax(gate['S_B'])) if an_4mu_loose_displacement_report_np.isfinite(gate['S_B']).any() else an_4mu_loose_displacement_report_np.nan, max_S_B_error=gate['S_B_error'][worst], all_models_pass=bool(gate['model_pass'].all()), all_relative_pass=bool(gate['relative_pass'].all()), all_absolute_pass=bool(gate['absolute_pass'].all()), valid_background=gate['valid_background'], invalid_signal_models=int((~gate['valid_signal']).sum()), exception_count=int((gate['model_pass'] & ~gate['relative_pass']).sum()))
            row = an_4mu_loose_displacement_report__gate_aliases(row)
            row['mc_gate_pass'] = row['all_models_pass']
            gates.append(row)
            for source, sample, value, variance in [('Background MC', 'Background MC', b, vb), ('Signal MC', benchmark, float(folded[0][reference, cell]), float(folded[1][reference, cell]))]:
                mc_rows.append(dict(row, source=source, sample=sample, value=value, variance=variance))
            proof = parameters.copy()
            for key, value in identity.items():
                proof[key] = value
            proof['S'], proof['var_S'], proof['background'], proof['var_background'] = (s, vs, b, vb)
            for name in ('S_B', 'S_B_error', 'absolute_pass', 'relative_pass', 'model_pass', 'valid_signal'):
                proof[name] = gate[name]
            proofs.append(proof)
    return dict(plane_mc_bins=an_4mu_loose_displacement_report_pd.DataFrame(mc_rows), plane_region_gate=an_4mu_loose_displacement_report_pd.DataFrame(gates), plane_signal_regions=an_4mu_loose_displacement_report_pd.concat(proofs, ignore_index=True), plane_conservation=an_4mu_loose_displacement_report_pd.DataFrame(conservation))

def an_4mu_loose_displacement_report__assert_nominal_A_disjoint(edges, selected):
    an_4mu_loose_displacement_report__geometry_key(edges, selected)
    protected = an_4mu_loose_displacement_report__rectangle(edges, an_4mu_loose_displacement_report_SPEC, 'DD', 150.0, an_4mu_loose_displacement_report_np.inf, 'A')
    if all((an_4mu_loose_displacement_report_np.intersect1d(an_4mu_loose_displacement_report_np.arange(len(edges[name]) + 1)[q], an_4mu_loose_displacement_report_np.arange(len(edges[name]) + 1)[a]).size for name, q, a in zip(an_4mu_loose_displacement_report_common.COMPARISON_VARIABLES, selected, protected))):
        raise AssertionError('The requested storage rectangle overlaps the protected loose nominal A.')

def an_4mu_loose_displacement_report__loose_selection(edges, point, region):
    if point.get('method') != 'loose' or not isinstance(point.get('mc_gate_pass'), (bool, an_4mu_loose_displacement_report_np.bool_)) or (not point['mc_gate_pass']) or (point.get('pixel_max') != 3) or (point.get('partner_iso_low') != 0.0) or (point.get('partner_iso_high') != 0.5):
        raise AssertionError('Only exact loose px3/partner<.5 queries with explicit MC approval are allowed.')
    kind = point['kind']
    state = point['plane']
    low, high = (point['mass_low'], point['mass_high'])
    if kind == 'mass':
        if region not in an_4mu_loose_displacement_report_REGIONS or any((point.get(k) != v for k, v in an_4mu_loose_displacement_report_SPEC.items())) or (not an_4mu_loose_displacement_report_data_api._safe_window(state, low, high)):
            raise AssertionError('Mass queries keep the loose WP and reject all DD upper>150 windows.')
        selected = an_4mu_loose_displacement_report__rectangle(edges, an_4mu_loose_displacement_report_SPEC, state, low, high, region)
    elif kind == 'common':
        axis, value = (point.get('scan_axis'), point.get('scan_value'))
        if state not in an_4mu_loose_displacement_report_PRIMARY_WINDOWS or (low, high) != an_4mu_loose_displacement_report_PRIMARY_WINDOWS[state] or point.get('scope') != state or (region not in an_4mu_loose_displacement_report_REGIONS):
            raise AssertionError('Common-boundary Data are limited to the three exact primary VR windows.')
        if axis == 'common_iso' and value in an_4mu_loose_displacement_report_COMMON_ISO_GRID:
            expected = dict(an_4mu_loose_displacement_report_SPEC, a_iso=value, b_iso=value)
        elif axis == 'common_phi' and value in an_4mu_loose_displacement_report_COMMON_PHI_GRID:
            expected = dict(an_4mu_loose_displacement_report_SPEC, a_phi=value, c_phi=value)
        else:
            raise AssertionError('Unknown common axis or boundary outside the declared native grid.')
        if any((point.get(k) != v for k, v in expected.items())):
            raise AssertionError('Both boundaries must move together, retaining the other common boundary.')
        selected = an_4mu_loose_displacement_report__rectangle(edges, expected, state, low, high, region)
    elif kind == 'bin':
        if state not in an_4mu_loose_displacement_report_PRIMARY_WINDOWS or (low, high) != an_4mu_loose_displacement_report_PRIMARY_WINDOWS[state] or point.get('scope') != state or (region != 'bin'):
            raise AssertionError('Only primary VR folded16 cells may query Data.')
        if any((point.get(k) != v for k, v in an_4mu_loose_displacement_report_SPEC.items())):
            raise AssertionError('Folded planes retain the fixed loose WP.')
        cell = next((r for r in an_4mu_loose_displacement_report__bin_geometry() if r['ix'] == point.get('ix') and r['iy'] == point.get('iy')), None)
        if cell is None or any((point.get(k) != v for k, v in cell.items())):
            raise AssertionError('Only the exact folded physical cell, including its flows, is allowed.')
        split = an_4mu_loose_displacement_report_common._comparison_split

        def bound(axis, value):
            return None if not an_4mu_loose_displacement_report_np.isfinite(value) else split(edges[axis], value)
        d0, d1 = [slice(split(edges[name], 3.5), None) if letter == 'P' else slice(None, split(edges[name], 3.5)) for name, letter in zip(('disp0', 'disp1'), state)]
        selected = (slice(bound('iso0', cell['physical_xlow']), bound('iso0', cell['physical_xhigh'])), slice(split(edges['iso1'], 0.0), split(edges['iso1'], 0.5)), d0, d1, slice(bound('abs_dphi', cell['physical_ylow']), bound('abs_dphi', cell['physical_yhigh'])), slice(split(edges['ljlj_mass'], low), split(edges['ljlj_mass'], high)))
    elif kind == 'nominal':
        if state != 'DD' or low != 150.0 or (not an_4mu_loose_displacement_report_np.isposinf(high)) or (region not in ('B', 'C', 'D')) or any((point.get(k) != v for k, v in an_4mu_loose_displacement_report_SPEC.items())):
            raise AssertionError('Only fixed loose nominal B/C/D at M>=150 are authorized.')
        selected = an_4mu_loose_displacement_report__rectangle(edges, an_4mu_loose_displacement_report_SPEC, 'DD', 150.0, an_4mu_loose_displacement_report_np.inf, region)
        an_4mu_loose_displacement_report__assert_nominal_A_disjoint(edges, selected)
    else:
        raise AssertionError('Unknown Data query kind.')
    if kind != 'nominal':
        an_4mu_loose_displacement_report_data_api._assert_protected_slice(edges, selected, 3)
    an_4mu_loose_displacement_report__geometry_key(edges, selected)
    return selected

def an_4mu_loose_displacement_report__loose_storage_sum(histogram, edges, point, region):
    selected = an_4mu_loose_displacement_report__loose_selection(edges, point, region)
    rectangle = histogram.view(flow=True)[(0,) + selected]
    values, variances = (rectangle.value, rectangle.variance)
    if not an_4mu_loose_displacement_report_np.isfinite(values).all() or (values < 0).any() or (not an_4mu_loose_displacement_report_np.array_equal(values, an_4mu_loose_displacement_report_np.rint(values))) or (not an_4mu_loose_displacement_report_np.array_equal(values, variances)):
        raise AssertionError('Only selected nonnegative integer Data with count=sumw2 are valid.')
    return (float(values.sum()), float(variances.sum()))

def an_4mu_loose_displacement_report__loose_read_queries(settings, paths, physical):
    totals = dict.fromkeys(physical, (0.0, 0.0))
    checked = 0
    for index, path in enumerate(paths if physical else (), 1):
        loaded, payload = an_4mu_loose_displacement_report_common._extension_data_payload(path)
        histogram, edges = an_4mu_loose_displacement_report_data_api._data_histogram(payload, path, settings)
        for key, (point, region) in physical.items():
            if an_4mu_loose_displacement_report__geometry_key(edges, an_4mu_loose_displacement_report__loose_selection(edges, point, region)) != key:
                raise AssertionError('Data axes do not match the pre-approved query geometry.')
            value, variance = an_4mu_loose_displacement_report__loose_storage_sum(histogram, edges, point, region)
            before = totals[key]
            totals[key] = (before[0] + value, before[1] + variance)
            checked += 1
        del loaded, payload, histogram
        an_4mu_loose_displacement_report_gc.collect()
        if index % 20 == 0 or index == len(paths):
            print(f'07 loose unified Data {index}/{len(paths)}', flush=True)
    return (totals, checked)

def an_4mu_loose_displacement_report__validate_point_proof(point, gates, proof, expected_regions):
    if len(gates) != len(expected_regions) or set(gates.region) != set(expected_regions) or gates.region.duplicated().any() or (len(proof) != 120 * len(expected_regions)):
        raise AssertionError('The MC gate requires exactly one summary and120 individual proofs per region.')
    reference = None
    for region in expected_regions:
        own = proof.loc[proof.region.eq(region)]
        names = set(own['sample'])
        if len(own) != 120 or len(names) != 120 or (reference is not None and names != reference):
            raise AssertionError('Every region must retain the same120 individual models.')
        reference = names
        if own.background.nunique(dropna=False) != 1 or own.var_background.nunique(dropna=False) != 1:
            raise AssertionError('Background moments must be common to the120 models.')
        row = gates.loc[gates.region.eq(region)].iloc[0]
        an_4mu_loose_displacement_report_np.testing.assert_allclose([row.background, row.var_background], [own.background.iloc[0], own.var_background.iloc[0]], rtol=0, atol=0, equal_nan=True)
        gate = an_4mu_loose_displacement_report_core._model_gate(own.S.to_numpy(), own.var_S.to_numpy(), float(row.background), float(row.var_background))
        if not an_4mu_loose_displacement_report_np.array_equal(gate['model_pass'], own.model_pass.to_numpy()) or bool(row.all_models_pass) != bool(gate['model_pass'].all()):
            raise AssertionError('Recomputed individual OR gates disagree with the regional summary.')
    if bool(point['mc_gate_pass']) != bool(gates.all_models_pass.all()):
        raise AssertionError('Query approval must equal the conjunction of its required regional gates.')

def an_4mu_loose_displacement_report__freeze_json(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + '.tmp')
    with temporary.open('wb') as raw:
        with an_4mu_loose_displacement_report_gzip.GzipFile(filename='', fileobj=raw, mode='wb', mtime=0) as handle:
            handle.write((an_4mu_loose_displacement_report_json.dumps(payload, sort_keys=True, default=str) + '\n').encode())
    temporary.replace(path)

def an_4mu_loose_displacement_report__unified_data(output, settings, source, edges, tables, mass_frame, mass_gates, mc_fingerprint, use_cache):
    paths, records = an_4mu_loose_displacement_report_data_api._data_inputs(settings, source)
    physical, logical = ({}, {})

    def register(point, regions):
        for region in regions:
            selected = an_4mu_loose_displacement_report__loose_selection(edges, point, region)
            key = an_4mu_loose_displacement_report__geometry_key(edges, selected)
            token = (point['kind'], point['point_id'], region)
            physical.setdefault(key, (point, region))
            logical[token] = key
    mass_frame = mass_frame.copy()
    mass_frame['case'] = 'current'
    mass_frame['point_id'] = ['mass_' + r.plane + '_' + r.mass_key for r in mass_frame.itertuples()]
    mass_proof = tables['signal_regions'].loc[tables['signal_regions'].pixel_max.eq(3)]
    for row in mass_frame.loc[mass_frame.original_data_queried].to_dict('records'):
        register(dict(row, kind='mass', partner_iso_low=0.0, partner_iso_high=0.5), an_4mu_loose_displacement_report_REGIONS)
    common_mc = tables['common_scan_mc_closure']
    common_data = common_mc.loc[common_mc.plane.isin(an_4mu_loose_displacement_report_PRIMARY_WINDOWS)].copy()
    common_groups = {key: frame for key, frame in tables['common_scan_region_gate'].groupby('point_id', sort=False)}
    common_models = {key: frame for key, frame in tables['common_scan_signal_regions'].groupby('point_id', sort=False)}
    for point in common_data.to_dict('records'):
        an_4mu_loose_displacement_report__validate_point_proof(point, common_groups[point['point_id']], common_models[point['point_id']], an_4mu_loose_displacement_report_REGIONS)
        if point['mc_gate_pass']:
            register(point, an_4mu_loose_displacement_report_REGIONS)
    bins = tables['plane_region_gate'].loc[tables['plane_region_gate'].plane.isin(an_4mu_loose_displacement_report_PRIMARY_WINDOWS)].copy()
    bin_models = {key: frame for key, frame in tables['plane_signal_regions'].groupby('point_id', sort=False)}
    for point in bins.to_dict('records'):
        an_4mu_loose_displacement_report__validate_point_proof(point, an_4mu_loose_displacement_report_pd.DataFrame([point]), bin_models[point['point_id']], ('bin',))
        if point['mc_gate_pass']:
            register(point, ('bin',))
    nominal_gates = mass_gates.loc[mass_gates.plane.eq('DD') & mass_gates.mass_low.eq(150.0) & an_4mu_loose_displacement_report_np.isposinf(mass_gates.mass_high) & mass_gates.region.isin(list('BCD'))].copy()
    nominal_proof = mass_proof.loc[mass_proof.plane.eq('DD') & mass_proof.mass_low.eq(150.0) & an_4mu_loose_displacement_report_np.isposinf(mass_proof.mass_high) & mass_proof.region.isin(list('BCD'))].copy()
    nominal = dict(kind='nominal', point_id='nominal_DD', method='loose', case='current', plane='DD', scope='nominal_DD', mass_low=150.0, mass_high=an_4mu_loose_displacement_report_np.inf, pixel_max=3, partner_iso_low=0.0, partner_iso_high=0.5, mc_gate_pass=bool(nominal_gates.all_models_pass.all()), **an_4mu_loose_displacement_report_SPEC)
    an_4mu_loose_displacement_report__validate_point_proof(nominal, nominal_gates, nominal_proof, tuple('BCD'))
    if not nominal['mc_gate_pass']:
        raise AssertionError('Fixed nominal B/C/D do not all pass the requested all120 OR gate.')
    register(nominal, tuple('BCD'))
    proof_hashes = {name: an_4mu_loose_displacement_report__hash_frame(frame) for name, frame in dict(mass_region_gate=mass_gates, mass_models=mass_proof, common_region_gate=tables['common_scan_region_gate'], common_models=tables['common_scan_signal_regions'], folded_cell_gate=tables['plane_region_gate'], folded_models=tables['plane_signal_regions'], nominal_models=nominal_proof).items()}
    freeze = dict(native_MC_fingerprint=mc_fingerprint, spec=an_4mu_loose_displacement_report_SPEC, primary_windows=an_4mu_loose_displacement_report_PRIMARY_WINDOWS, common_iso=an_4mu_loose_displacement_report_COMMON_ISO_GRID, common_phi=an_4mu_loose_displacement_report_COMMON_PHI_GRID, display_x=an_4mu_loose_displacement_report_X_EDGES.tolist(), display_y=an_4mu_loose_displacement_report_Y_EDGES.tolist(), data_inputs=records, proof_sha256=proof_hashes, reader_signature=an_4mu_loose_displacement_report__signature({'_loose_selection', '_rectangle', '_plane_slices', '_bin_geometry', '_geometry_key', '_assert_nominal_A_disjoint', '_loose_storage_sum', '_loose_read_queries'}), logical_queries=[str(key) for key in logical], frozen_before_any_new_Data_count_access=True, nominal_A_protected=True, nominal_BCD_fresh_double_check_requested=True)
    fingerprint = an_4mu_loose_displacement_report__fingerprint(freeze)
    cache = output / 'cache/loose_report_data.pkl.gz'
    pre_data = output / 'cache/loose_report_pre_data.json.gz'
    saved, reused = (None, False)
    if use_cache and cache.is_file():
        if cache.is_symlink():
            raise AssertionError('Loose report Data cache must be a regular file.')
        with an_4mu_loose_displacement_report_gzip.open(cache, 'rb') as handle:
            prior = an_4mu_loose_displacement_report_pickle.load(handle)
        if prior['fingerprint'] == fingerprint:
            saved, reused = (prior['payload'], True)
    if saved is None:
        if use_cache:
            an_4mu_loose_displacement_report__freeze_json(pre_data, dict(fingerprint=fingerprint, **freeze))
        totals, checked = an_4mu_loose_displacement_report__loose_read_queries(settings, paths, physical)
        after = [an_4mu_loose_displacement_report_common.candidate_input_record(p, '07 direct-gated 4mu VR Data') for p in paths]
        if records != after:
            raise AssertionError('Original Data hashes or sizes changed during the unified pass.')
        saved = dict(totals=totals, generation_selected_slices=checked, generation_DATA_files_opened=len(paths), generation_nominal_BCD_fresh_double_check=True, pre_Data_freeze=freeze)
        if use_cache:
            an_4mu_loose_displacement_report__save_cache(cache, fingerprint, saved)
    if not saved['generation_nominal_BCD_fresh_double_check']:
        raise AssertionError('The new cache must originate from a fresh nominal B/C/D projection.')
    observed = {token: saved['totals'][key] for token, key in logical.items()}
    for index, row in mass_frame.iterrows():
        if row.original_data_queried:
            values = {r: observed['mass', row.point_id, r][0] for r in an_4mu_loose_displacement_report_REGIONS}
            for name, value in an_4mu_loose_displacement_report_data_api._statistics(values).items():
                mass_frame.loc[index, name] = value
            mass_frame.loc[index, 'display_allowed'] = True
    mass_frame['closure_computable'] = mass_frame.display_allowed & an_4mu_loose_displacement_report_np.isfinite(mass_frame.kappa) & an_4mu_loose_displacement_report_np.isfinite(mass_frame.kappa_error)
    mass_frame['kappa_error_full'] = mass_frame.kappa_error
    for index, row in mass_frame.loc[mass_frame.display_allowed].iterrows():
        mass_frame.loc[index, 'status'] = 'DISPLAYED' if row.closure_computable else 'DATA_CLOSURE_UNDEFINED'
    an_4mu_loose_displacement_report_data_api._validate_result(dict(tables=dict(data_mass_native_closure=mass_frame)))
    common_rows = []
    identity_names = list(an_4mu_loose_displacement_report__common_points(False)[0])
    for point in common_data.to_dict('records'):
        identity = {key: point[key] for key in identity_names}
        allowed = bool(point['mc_gate_pass'])
        stats = dict.fromkeys(an_4mu_loose_displacement_report_STAT_FIELDS, an_4mu_loose_displacement_report_np.nan)
        if allowed:
            counts = [observed['common', point['point_id'], r][0] for r in an_4mu_loose_displacement_report_REGIONS]
            stats = an_4mu_loose_displacement_report__statistics(counts, counts)
        row = dict(identity, **stats)
        row.update(source='DATA', mc_gate_pass=allowed, display_allowed=allowed, original_data_queried=allowed, original_data_queried_this_run=allowed and (not reused), closure_computable=allowed and stats.get('closure_computable', False), status=stats.get('status', 'MC_GATE_FAILED') if allowed else 'MC_GATE_FAILED', max_S_B=point['max_S_B'], old_strict_pass=point['old_strict_pass'], new_OR_pass=point['new_OR_pass'], absolute_signal_pass=point['absolute_signal_pass'], rescued_by_signal_lt1=point['rescued_by_signal_lt1'], zero_control_yield=bool(allowed and any((stats[r] == 0 for r in 'BCD'))))
        common_rows.append(row)
    bin_rows = []
    for point in bins.to_dict('records'):
        allowed = bool(point['mc_gate_pass'])
        value, variance = observed['bin', point['point_id'], 'bin'] if allowed else (an_4mu_loose_displacement_report_np.nan, an_4mu_loose_displacement_report_np.nan)
        bin_rows.append(dict(point, data=value, var_data=variance, display_allowed=allowed, original_data_queried=allowed, original_data_queried_this_run=allowed and (not reused), mask_reason='OBSERVED' if allowed else 'MC_GATE_FAILED'))
    nominal_rows = []
    nominal_gates = nominal_gates.set_index('region')
    for region in 'BCD':
        value, variance = observed['nominal', 'nominal_DD', region]
        proof = nominal_gates.loc[region]
        nominal_rows.append(dict(method='loose', case='current', plane='DD', mass_low=150.0, mass_high=an_4mu_loose_displacement_report_np.inf, region=region, count=value, data=value, variance=variance, var_count=variance, error=an_4mu_loose_displacement_report_np.sqrt(variance), poisson_error=an_4mu_loose_displacement_report_np.sqrt(variance), original_data_queried=True, original_data_queried_this_run=not reused, mc_gate_pass=True, background=proof.background, background_MC=proof.background, var_background=proof.var_background, background_error=proof.background_error, MC_neff=proof.neff_background, signal_max=proof.signal_max, var_signal_max=proof.signal_error ** 2, signal_error=proof.signal_error, max_S_B=proof.max_S_B, max_S_B_error=proof.max_S_B_error, all_absolute_pass=proof.all_absolute_pass, all_relative_pass=proof.all_relative_pass, absolute_only_models=int(proof.exception_count), nominal_DATA_A_evaluated=False, **an_4mu_loose_displacement_report_SPEC))
    selected = []
    for state, (low, high) in an_4mu_loose_displacement_report_PRIMARY_WINDOWS.items():
        row = mass_frame.loc[mass_frame.plane.eq(state) & mass_frame.mass_low.eq(low) & mass_frame.mass_high.eq(high)].copy()
        row['scope'] = state
        selected.append(row)
    result = dict(data_mass_native_closure=mass_frame, data_mass_region_gate=mass_gates, selected_data_closure=an_4mu_loose_displacement_report_pd.concat(selected, ignore_index=True), common_scan_data=an_4mu_loose_displacement_report_pd.DataFrame(common_rows), plane_data_bins=an_4mu_loose_displacement_report_pd.DataFrame(bin_rows), nominal_control_counts=an_4mu_loose_displacement_report_pd.DataFrame(nominal_rows), nominal_control_mc_gate=nominal_gates.reset_index(), nominal_control_signal_proof=nominal_proof, data_input_manifest=an_4mu_loose_displacement_report_pd.DataFrame(records))
    metadata = dict(source_fingerprint=fingerprint, cache_reused=reused, cache_path=str(cache), pre_Data_freeze_path=str(pre_data), original_DATA_files_opened=0 if reused else saved['generation_DATA_files_opened'], original_DATA_files_hashed=len(paths), generation_DATA_files_opened=saved['generation_DATA_files_opened'], generation_selected_slices=saved['generation_selected_slices'], selected_slices_this_run=0 if reused else saved['generation_selected_slices'], generation_nominal_BCD_fresh_double_check=True, nominal_BCD_double_checked_this_run=not reused, unique_physical_rectangles=len(physical), logical_queries=len(logical), proof_sha256=proof_hashes, new_nominal_A_queries=0, nominal_A_values_accessed=False, full_DATA_values_array_created=False, original_data_hashes_unchanged=True)
    return (result, metadata)

def an_4mu_loose_displacement_report__nominal_statistics(tables):
    controls = tables['nominal_control_counts'].copy()
    counts = controls['count'].to_numpy(float)
    level = an_4mu_loose_displacement_report_erf(1 / an_4mu_loose_displacement_report_sqrt(2))
    alpha = 1 - level
    low = an_4mu_loose_displacement_report_np.zeros(len(counts))
    positive = counts > 0
    low[positive] = 0.5 * an_4mu_loose_displacement_report_chi2.ppf(alpha / 2, 2 * counts[positive])
    high = 0.5 * an_4mu_loose_displacement_report_chi2.ppf(1 - alpha / 2, 2 * (counts + 1))
    controls['poisson_CL'] = level
    controls['poisson_68_low'] = low
    controls['poisson_68_high'] = high
    controls['poisson_68_error_low'] = counts - low
    controls['poisson_68_error_high'] = high - counts
    controls['count_interval_method'] = 'Central Garwood; distinct from Var(N)=N prediction propagation'
    controls['relative_data_error'] = an_4mu_loose_displacement_report_np.sqrt(counts) / an_4mu_loose_displacement_report_np.where(counts > 0, counts, an_4mu_loose_displacement_report_np.nan)
    controls['relative_MC_error'] = controls.background_error / controls.background.where(controls.background > 0)
    controls['max_S'] = controls.signal_max
    own = controls.set_index('region')
    b, c, d = (float(own.loc[r, 'count']) for r in 'BCD')
    prediction = b * c / d if d > 0 else an_4mu_loose_displacement_report_np.nan
    terms = dict(B=(c / d) ** 2 * b, C=(b / d) ** 2 * c, D=(b * c / d ** 2) ** 2 * d) if d > 0 else dict.fromkeys('BCD', an_4mu_loose_displacement_report_np.nan)
    variance = sum(terms.values())
    relative = an_4mu_loose_displacement_report_np.sqrt(variance) / prediction if prediction > 0 else an_4mu_loose_displacement_report_np.nan
    controls['variance_contribution'] = controls.region.map(terms)
    controls['variance_contribution_fraction'] = controls.variance_contribution / variance if variance > 0 else an_4mu_loose_displacement_report_np.nan
    controls['prediction_relative_error'] = relative
    controls['statistical_adequacy_threshold_applied'] = False
    mc_a = tables['selected_mc_regions'].loc[lambda f: f.scope.eq('nominal_DD') & f.region.eq('A')].iloc[0]
    tables['nominal_control_counts'] = controls
    tables['nominal_statistical_summary'] = controls.copy()
    tables['nominal_prediction'] = an_4mu_loose_displacement_report_pd.DataFrame([dict(method='loose', case='current', B=b, C=c, D=d, var_B=b, var_C=c, var_D=d, pred=prediction, var_pred=variance, pred_error=an_4mu_loose_displacement_report_np.sqrt(variance), prediction_relative_error=relative, variance_contribution_B=terms['B'], variance_contribution_C=terms['C'], variance_contribution_D=terms['D'], MC_A=mc_a.background, var_MC_A=mc_a.var_background, Data_A=an_4mu_loose_displacement_report_np.nan, nominal_DATA_A_evaluated=False, count_intervals_are_prediction_limits=False, statistical_adequacy_threshold_applied=False, interpretation='Raw B*C/D background estimate; no nominal A observation, correction or signal subtraction')])

def an_4mu_loose_displacement_report__mass_upper(tables):
    frame = tables['region_summary']
    gates = frame.loc[frame.model_set.eq('all120') & frame.pixel_max.eq(3) & frame.plane.isin(an_4mu_loose_displacement_report_PRIMARY_WINDOWS) & frame.mass_low.eq(150.0)].copy()
    rows = []
    for (state, high), own in gates.groupby(['plane', 'mass_high'], sort=False):
        own = own.set_index('region').loc[list(an_4mu_loose_displacement_report_REGIONS)]
        statistics = an_4mu_loose_displacement_report__statistics(own.background, own.var_background)
        raw = dict(method='loose', case='current', plane=state, mass_low=150.0, mass_high=high, mc_gate_pass=bool(own.all_models_pass.all()), max_S_B=max(own.max_S_B) if an_4mu_loose_displacement_report_np.isfinite(own.max_S_B).all() else an_4mu_loose_displacement_report_np.nan, **an_4mu_loose_displacement_report_SPEC, **statistics)
        rows.append(an_4mu_loose_displacement_report__point_aliases(raw, own.reset_index().to_dict('records')))
    tables['mass_upper_scan'] = an_4mu_loose_displacement_report_pd.DataFrame(rows)
    tables['mass_upper_region_gate'] = gates

def an_4mu_loose_displacement_report__validate_loose(tables):
    controls = tables['nominal_control_counts'].set_index('region').loc[list('BCD')]
    an_4mu_loose_displacement_report_np.testing.assert_array_equal(controls['count'], [47.0, 5.0, 4.0])
    an_4mu_loose_displacement_report_np.testing.assert_array_equal(controls['variance'], controls['count'])
    prediction = tables['nominal_prediction'].iloc[0]
    an_4mu_loose_displacement_report_np.testing.assert_allclose([prediction.pred, prediction.var_pred], [58.75, 1626.640625], rtol=1e-12)
    if not an_4mu_loose_displacement_report_pd.isna(prediction.Data_A):
        raise AssertionError('Nominal Data A must remain unknown.')
    an_4mu_loose_displacement_report_data_api._validate_result(dict(tables=dict(data_mass_native_closure=tables['data_mass_native_closure'])))
    common = tables['common_scan_data']
    shown = tables['common_scan_display']
    if len(common) != 75 or len(shown) != 60:
        raise AssertionError('Require75 native common scan points and60 retained display points.')
    if not common.loc[~common.display_allowed, list(an_4mu_loose_displacement_report_STAT_FIELDS)].isna().all().all():
        raise AssertionError('Withheld common-scan Data must remain NaN, including all four observations.')
    expected = dict(PP=[182.0, 188.0, 13.0, 17.0], PD=[78.0, 77.0, 13.0, 15.0], DP=[99.0, 96.0, 13.0, 7.0])
    selected = tables['selected_data_closure'].set_index('plane')
    for state, counts in expected.items():
        an_4mu_loose_displacement_report_np.testing.assert_array_equal(selected.loc[state, list(an_4mu_loose_displacement_report_REGIONS)], counts)
    for point in common.loc[common.current_point].itertuples():
        reference = selected.loc[point.plane]
        if not point.display_allowed:
            raise AssertionError('Current common boundary must retain its approved Data anchor.')
        an_4mu_loose_displacement_report_np.testing.assert_array_equal([getattr(point, r) for r in an_4mu_loose_displacement_report_REGIONS], reference[list(an_4mu_loose_displacement_report_REGIONS)])
    cells = tables['plane_data_bins']
    if len(cells) != 48 or not cells.loc[~cells.display_allowed, ['data', 'var_data']].isna().all().all():
        raise AssertionError('Require48 VR display cells with hidden observations remaining NaN.')
    for state, frame in cells.groupby('plane'):
        if frame.display_allowed.all():
            for region in an_4mu_loose_displacement_report_REGIONS:
                low_iso = frame.ix.eq(0)
                high_phi = frame.iy.ge(1)
                mask = (low_iso if region in 'AC' else ~low_iso) & (high_phi if region in 'AB' else ~high_phi)
                an_4mu_loose_displacement_report_np.testing.assert_equal(frame.loc[mask, 'data'].sum(), selected.loc[state, region])
    if len(tables['significance_models']) != 60:
        raise AssertionError('All60 matching hypotheses and lifetimes must remain separate.')
    if not tables['plane_conservation'].passed.all():
        raise AssertionError('Folded MC moments were not conserved.')
    if 'method' in tables['selected_mc_regions'] and set(tables['selected_mc_regions'].method) != {'loose'}:
        raise AssertionError('The report must contain only the fixed loose method.')
    return [dict(check=text, passed=True) for text in ('Fresh nominal B/C/D projection reproduces47/5/4 with variance=count and exact Garwood intervals', 'Raw B*C/D=58.75 and independent variance1626.640625; no nominal A access or pseudo-count', 'Core312 mass windows retain DD upper>150 Data protection and all120 OR gates', 'Common-boundary scans move both boundaries together:75 native points,60 unchanged display points', 'MC-blocked scan/cell Data remain NaN; selected zeros remain actual observations', 'All16 folded cells conserve physical MC sumw/sumw2 for every background and signal sample', 'Shown complete folded VR cells reproduce the independent fixed-WP ABCD counts', 'Only loose WP is active; no adequacy threshold, new N_eff cut, fit or limit is applied')]

def an_4mu_loose_displacement_report__quantiles(row, prefix, values):
    values = an_4mu_loose_displacement_report_np.asarray(values, float)
    finite = values[an_4mu_loose_displacement_report_np.isfinite(values)]
    row[prefix + '_valid_models'] = len(finite)
    for suffix, quantile in (('q10', 0.1), ('median', 0.5), ('q90', 0.9)):
        row[prefix + '_' + suffix] = float(an_4mu_loose_displacement_report_np.quantile(finite, quantile)) if len(finite) else an_4mu_loose_displacement_report_np.nan

def an_4mu_loose_displacement_report__ratio(values, reference):
    return an_4mu_loose_displacement_report_np.divide(values, reference, out=an_4mu_loose_displacement_report_np.full(an_4mu_loose_displacement_report_np.shape(values), an_4mu_loose_displacement_report_np.nan), where=an_4mu_loose_displacement_report_np.isfinite(values) & an_4mu_loose_displacement_report_np.isfinite(reference) & (reference > 0))

def an_4mu_loose_displacement_report__companion_baseline_table(native, benchmark):
    """Project nominal MC with the other ABCD-variable cut, preserving flows."""
    weights, variances = an_4mu_loose_displacement_report__scope_plane(native, 'DD', 150.0, an_4mu_loose_displacement_report_np.inf, {})
    background = an_4mu_loose_displacement_report_np.asarray(native['sources']) == 'Background MC'
    samples = an_4mu_loose_displacement_report_np.asarray(native['samples'])
    reference = an_4mu_loose_displacement_report_np.flatnonzero(samples == benchmark)
    if len(reference) != 1 or not benchmark.startswith('4Mu_'):
        raise AssertionError('Use one explicitly named matching 4Mu signal benchmark.')
    groups = an_4mu_loose_displacement_report_np.asarray([an_4mu_loose_displacement_report_common._comparison_group(sample) if is_background else '' for sample, is_background in zip(samples, background)])
    processes = ('Diboson', 'TTJets', 'DY', 'QCD')
    if set(groups[background]) - set(processes):
        raise AssertionError('Unexpected background category in the companion-cut stack.')
    sources = [('Background MC', 'Background MC', background), ('Signal', benchmark, an_4mu_loose_displacement_report_np.arange(len(samples)) == reference[0])]
    sources += [(process, process, background & (groups == process)) for process in processes]
    edges = native['edges']
    split = an_4mu_loose_displacement_report_common._comparison_split
    iso_low, iso_high = (split(edges['iso0'], 0.0), split(edges['iso0'], 0.3))
    angle_start = split(edges['abs_dphi'], 2.0)
    rows = []
    for component, sample, mask in sources:
        total = tuple((array[mask].sum(axis=0, dtype=an_4mu_loose_displacement_report_np.longdouble).astype(float) for array in (weights, variances)))
        a_reference = tuple((array[iso_low:iso_high, angle_start:].sum(dtype=an_4mu_loose_displacement_report_np.longdouble) for array in total))
        for variable in ('mu_iso', 'abs_dphi'):
            if variable == 'mu_iso':
                projected = tuple((array[:, angle_start:].sum(axis=1, dtype=an_4mu_loose_displacement_report_np.longdouble).astype(float) for array in total))
                axis_edges = edges['iso0']
                last_visible = split(axis_edges, 2.0)
                a_actual = tuple((array[iso_low:iso_high].sum(dtype=an_4mu_loose_displacement_report_np.longdouble) for array in projected))
                companion_cut = 'abs_dphi >= 2.0'
            else:
                projected = tuple((array[iso_low:iso_high, :].sum(axis=0, dtype=an_4mu_loose_displacement_report_np.longdouble).astype(float) for array in total))
                axis_edges = edges['abs_dphi']
                last_visible = len(projected[0]) - 1
                a_actual = tuple((array[angle_start:].sum(dtype=an_4mu_loose_displacement_report_np.longdouble) for array in projected))
                companion_cut = '0 <= leading isolation < 0.3'
            an_4mu_loose_displacement_report_np.testing.assert_allclose(a_actual, a_reference, rtol=1e-12, atol=1e-12)
            indices = [(float(axis_edges[index - 1]), float(axis_edges[index]), slice(index, index + 1), 'visible', True) for index in range(1, last_visible)]
            indices += [(-an_4mu_loose_displacement_report_np.inf, float(axis_edges[0]), slice(0, 1), 'underflow', False), (float(axis_edges[last_visible - 1]), an_4mu_loose_displacement_report_np.inf, slice(last_visible, None), 'overflow', False)]
            own = []
            for low, high, selection, kind, displayed in indices:
                value, variance = (float(array[selection].sum(dtype=an_4mu_loose_displacement_report_np.longdouble)) for array in projected)
                width = high - low
                own.append(dict(method='loose', case='current', channel='four_mu', sample=sample, component=component, source='Signal MC' if component == 'Signal' else 'Background MC', variable=variable, low=low, high=high, kind=kind, displayed=displayed, flow=not displayed, native_bins=len(projected[0][selection]), sumw=value, sumw2=variance, error=an_4mu_loose_displacement_report_np.sqrt(variance), density=value / width if displayed else an_4mu_loose_displacement_report_np.nan, density_variance=variance / width ** 2 if displayed else an_4mu_loose_displacement_report_np.nan, mass_low=150.0, mass_high=an_4mu_loose_displacement_report_np.inf, pixel_max=3, partner_iso_low=0.0, partner_iso_high=0.5, companion_cut=companion_cut, signal_normalization='Stored model cross section; no additional scaling'))
            an_4mu_loose_displacement_report_np.testing.assert_allclose([sum((row['sumw'] for row in own)), sum((row['sumw2'] for row in own))], [array.sum(dtype=an_4mu_loose_displacement_report_np.longdouble) for array in projected], rtol=1e-12, atol=1e-12)
            rows.extend(own)
    table = an_4mu_loose_displacement_report_pd.DataFrame(rows)
    keys = ['variable', 'low', 'high', 'kind', 'displayed']
    components = table.loc[table.component.isin(processes)].groupby(keys, dropna=False)[['sumw', 'sumw2']].sum().sort_index()
    total = table.loc[table.component.eq('Background MC')].set_index(keys)[['sumw', 'sumw2']].sort_index()
    an_4mu_loose_displacement_report_np.testing.assert_allclose(components, total, rtol=1e-12, atol=1e-12)
    checks = [dict(check=description, passed=True) for description in ('Companion-cut native-bin MC projections preserve sumw and sumw2 including all displayed and flow bins', 'Companion-cut background components sum to the total without double counting samples', 'Applying both displayed variable cuts reproduces nominal A moments in both projection directions')]
    return (table, checks)
# END AN MODULE: abcd_4mu_loose_displacement_report

# BEGIN AN MODULE: abcd_4mu_loose_followup
'''Follow-up checks for notebook 07 using only saved native MC and previously released data tables.

MC support, contamination and injection bias are statistical diagnostics. They do not predict data or set expected limits. Weighted moments do not reconstruct raw event counts.
'''
from pathlib import Path as an_4mu_loose_followup_Path
import gzip as an_4mu_loose_followup_gzip
import hashlib as an_4mu_loose_followup_hashlib
import pickle as an_4mu_loose_followup_pickle
import numpy as an_4mu_loose_followup_np
import pandas as an_4mu_loose_followup_pd
an_4mu_loose_followup_report = _an_module('abcd_4mu_loose_displacement_report')
an_4mu_loose_followup_PHI_GRID = (2.0, 2.2, 2.4, 2.6, 2.8, 3.0)
an_4mu_loose_followup_ISO_GRID = (0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.75)
an_4mu_loose_followup_VR_PHI_GRID = (0.5, 1.0, 1.5, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0)
an_4mu_loose_followup_WINDOWS = (('PP_150_400', 'PP', 150.0, 400.0), ('PP_400_600', 'PP', 400.0, 600.0), ('PP_150_600', 'PP', 150.0, 600.0), ('PD_150_400', 'PD', 150.0, 400.0), ('DP_150_400', 'DP', 150.0, 400.0))

def an_4mu_loose_followup_build_followup(notebook_dir, tables=None):
    """Return the follow-up numerical evidence without creating any output/cache."""
    notebook_dir = an_4mu_loose_followup_Path(notebook_dir).resolve()
    output = notebook_dir / an_4mu_loose_followup_report.core.OUTPUT_NAME
    cache_path = output / 'cache/comparison_mc_native.pkl.gz'
    if not cache_path.is_file() or cache_path.is_symlink():
        raise AssertionError('The existing native MC cache for notebook 07 must be a regular file.')
    cache_digest = an_4mu_loose_followup_hashlib.sha256(cache_path.read_bytes()).hexdigest()
    with an_4mu_loose_followup_gzip.open(cache_path, 'rb') as handle:
        saved = an_4mu_loose_followup_pickle.load(handle)
    native = saved['payload']
    if len(native['samples']) != 138 or an_4mu_loose_followup_np.sum(an_4mu_loose_followup_np.asarray(native['sources']) == 'Background MC') != 18:
        raise AssertionError('Use only the existing 18 background and 120 signal inputs.')
    parameters = an_4mu_loose_followup_report.core._model_parameters(an_4mu_loose_followup_np.asarray(native['samples'])[an_4mu_loose_followup_np.asarray(native['sources']) == 'Signal MC'])
    plane_cache = {}
    phi_tables = an_4mu_loose_followup__phi_tables(native, parameters, plane_cache)
    mass_tables = an_4mu_loose_followup__mass_tables(native, parameters, plane_cache)
    process_tables = an_4mu_loose_followup__process_tables(native, plane_cache)
    result_tables = dict(phi_tables, **mass_tables, **process_tables)
    result_tables['signal_ac_mass_shapes'] = an_4mu_loose_followup__conditional_ac_mass_shapes(native, parameters)
    result_tables['background_ac_mass_shapes'] = an_4mu_loose_followup__background_ac_mass_shapes(native)
    result_tables['signal_abcd_mass_fractions'] = an_4mu_loose_followup__signal_abcd_mass_fractions(result_tables['signal_ac_mass_shapes'])
    result_tables.update(an_4mu_loose_followup__nominal_signal_model_tables(result_tables))
    result_tables.update(an_4mu_loose_followup__vr_phi_contamination_tables(result_tables))
    result_tables['mass_data_current'] = an_4mu_loose_followup__existing_mass_data(output, tables)
    result_tables.update(an_4mu_loose_followup__dphi_statistics_tables(result_tables, an_4mu_loose_followup__existing_nominal_data_controls(output, tables)))
    checks = an_4mu_loose_followup__validate_followup(result_tables)
    result_tables['followup_validation'] = an_4mu_loose_followup_pd.DataFrame(checks)
    metadata = dict(source_cache=str(cache_path), source_cache_sha256=cache_digest, mc_cache_sha256=cache_digest, source_fingerprint=saved['fingerprint'], nominal_spec=an_4mu_loose_followup_report.SPEC, displaced_pixel_max=3, partner_iso=(0.0, 0.5), all_signal_hypotheses=120, sensitivity_signal_hypotheses=60, signal_ac_mass_shape_grid=dict(signal_decay='4Mu', lab_Lxy_cm=30.0, m_B_GeV=[200.0, 500.0, 800.0, 1000.0], m_ZD_GeV=[0.25, 1.2, 5.0]), background_ac_mass_shape_processes=['DY', 'Diboson', 'QCD', 'TTJets'], mass_shape_regions=list('ABCD'), signal_mass_fraction_denominator='S_A+S_B+S_C+S_D within each native mass bin', integrated_signal_fraction_denominator='Selected nominal DD ABCD total at M>=150 GeV; not generated events', fixed_C_model_trace='Nominal phi=2 maximum-C-contamination hypothesis, held fixed across phi', VR_phi_contamination='Five fixed windows, six phi thresholds, all120 hypotheses; MC only', nominal_statistics_scope='Existing default-WP nominal Data B/C/D only; tighter nominal points are MC diagnostics', candidate_variance_scope='Weighted MC delta-method variance; not a forecast of Data counts or precision', tightened_control_protection='Phi>2 nominal C overlaps the held-out default A; no new nominal Data queries', original_MC_files_opened=0, original_DATA_files_opened=0, nominal_DATA_A_evaluated=False, raw_counts_inferred=False, raw_count_and_gen_matching='Excluded at user request', MC_support_is_not_a_Data_count_forecast=True, signal_injection_strength=1.0, signal_injection_scope='Same model in A/B/C/D at stored production normalization', sensitivity_scope='Known-background and finite-MC auxiliary Asimov diagnostics; no limits', mass_scope='Every window/scan point has independent all120 ABCD MC OR gates', DATA_scope='Only existing direct-gated current-WP mass-window observations', representative_window_policy='Fixed before closure; no closure-driven selection', all_validation_passed=bool(all((row['passed'] for row in checks))))
    point_columns = ['point_id', 'scope', 'plane', 'mass_low', 'mass_high', 'scan_axis', 'scan_value', 'a_iso', 'b_iso', 'a_phi', 'c_phi', 'pixel_max', 'partner_iso_low', 'partner_iso_high', 'mc_gate_pass']
    metadata['points'] = result_tables['mass_scan_mc'][point_columns].to_dict('records')
    return dict(tables=result_tables, metadata=metadata, edges=native['edges'])

def an_4mu_loose_followup__identity(scope, plane, low, high, axis, value):
    spec = dict(an_4mu_loose_followup_report.SPEC)
    if axis == 'common_phi':
        spec.update(a_phi=float(value), c_phi=float(value))
    elif axis == 'common_iso':
        spec.update(a_iso=float(value), b_iso=float(value))
    return dict(scope=scope, plane=plane, mass_low=low, mass_high=high, scan_axis=axis, scan_value=float(value), point_id=f'{scope}_{axis}_{value:g}', pixel_max=3, partner_iso_low=0.0, partner_iso_high=0.5, **spec)

def an_4mu_loose_followup__phi_tables(native, parameters, plane_cache):
    summaries, gates, models, sensitivities, injections = ([], [], [], [], [])
    baseline_signal, baseline_variance = (None, None)
    for phi in an_4mu_loose_followup_PHI_GRID:
        identity = an_4mu_loose_followup__identity('nominal_DD', 'DD', 150.0, an_4mu_loose_followup_np.inf, 'common_phi', phi)
        plane = an_4mu_loose_followup_report._scope_plane(native, 'DD', 150.0, an_4mu_loose_followup_np.inf, plane_cache)
        closure, own_gates, own_models, moments = an_4mu_loose_followup_report._evaluate(plane, native, identity, parameters)
        summary = dict(closure, BCD_gate_pass=all((row['all_models_pass'] for row in own_gates[1:])), ABCD_gate_pass=all((row['all_models_pass'] for row in own_gates)), BCD_failed_regions=''.join((row['region'] for row in own_gates[1:] if not row['all_models_pass'])), MC_relative_prediction_error=closure['prediction_relative_error'], MC_support_is_Data_forecast=False, nominal_DATA_A_evaluated=False)
        bgmask = an_4mu_loose_followup_np.asarray(native['sources']) == 'Background MC'
        signal, signal_variance = (moments[0][~bgmask], moments[1][~bgmask])
        if baseline_signal is None:
            baseline_signal, baseline_variance = (signal.copy(), signal_variance.copy())
        summaries.append(summary)
        gates.extend(own_gates)
        models.append(own_models)
        sensitivities.append(an_4mu_loose_followup__sensitivity(parameters, identity, signal[:, 0], signal_variance[:, 0], baseline_signal[:, 0], baseline_variance[:, 0], closure['A'], closure['var_A']))
        injections.append(an_4mu_loose_followup__injection(parameters, identity, signal, closure))
    return dict(phi_mc_summary=an_4mu_loose_followup_pd.DataFrame(summaries), phi_region_gate=an_4mu_loose_followup_pd.DataFrame(gates), phi_signal_models=an_4mu_loose_followup_pd.concat(models, ignore_index=True), phi_sensitivity=an_4mu_loose_followup_pd.concat(sensitivities, ignore_index=True), phi_injection_bias=an_4mu_loose_followup_pd.concat(injections, ignore_index=True))

def an_4mu_loose_followup__sensitivity(parameters, identity, signal, variance, reference, reference_variance, background, background_variance):
    matching = parameters.signal_decay.eq('4Mu').to_numpy()
    frame = parameters.loc[matching].copy()
    for key, value in identity.items():
        frame[key] = value
    frame['S_A'], frame['var_S_A'] = (signal[matching], variance[matching])
    frame['S_A_reference'] = reference[matching]
    frame['var_S_A_reference'] = reference_variance[matching]
    frame['B_A'], frame['var_B_A'] = (background, background_variance)
    frame['signal_A_retention'] = an_4mu_loose_followup_np.divide(signal[matching], reference[matching], out=an_4mu_loose_followup_np.full(matching.sum(), an_4mu_loose_followup_np.nan), where=reference[matching] > 0)
    with an_4mu_loose_followup_np.errstate(divide='ignore', invalid='ignore'):
        retention_variance = variance[matching] / reference[matching] ** 2 + signal[matching] ** 2 * reference_variance[matching] / reference[matching] ** 4 - 2 * signal[matching] * variance[matching] / reference[matching] ** 3
    frame['signal_A_retention_error'] = an_4mu_loose_followup_np.sqrt(an_4mu_loose_followup_np.maximum(retention_variance, 0.0))
    frame['z_known_b'] = an_4mu_loose_followup_report.review.asimov_significance(frame.S_A, background)
    frame['z_finite_MC'] = an_4mu_loose_followup_report.review.asimov_significance(frame.S_A, background, background_variance)
    frame['sensitivity_is_expected_limit'] = False
    return frame

def an_4mu_loose_followup__injection(parameters, identity, signal, closure):
    frame = parameters.copy()
    for key, value in identity.items():
        frame[key] = value
    for j, region in enumerate('ABCD'):
        frame['S_' + region] = signal[:, j]
    b, c, d = [closure[region] for region in 'BCD']
    injected_d = d + signal[:, 3]
    prediction = an_4mu_loose_followup_np.divide((b + signal[:, 1]) * (c + signal[:, 2]), injected_d, out=an_4mu_loose_followup_np.full(len(frame), an_4mu_loose_followup_np.nan), where=injected_d > 0)
    frame['background_BC_D'] = closure['pred']
    frame['injected_BC_D'] = prediction
    frame['injection_bias'] = prediction - closure['pred']
    frame['bias_over_signal_A'] = an_4mu_loose_followup_np.divide(frame.injection_bias, signal[:, 0], out=an_4mu_loose_followup_np.full(len(frame), an_4mu_loose_followup_np.nan), where=signal[:, 0] > 0)
    frame['remaining_signal_A'] = signal[:, 0] - frame.injection_bias
    frame['signal_C_fraction_AC'] = an_4mu_loose_followup_np.divide(signal[:, 2], signal[:, 0] + signal[:, 2], out=an_4mu_loose_followup_np.full(len(frame), an_4mu_loose_followup_np.nan), where=signal[:, 0] + signal[:, 2] > 0)
    frame['signal_C_over_A'] = an_4mu_loose_followup_np.divide(signal[:, 2], signal[:, 0], out=an_4mu_loose_followup_np.full(len(frame), an_4mu_loose_followup_np.nan), where=signal[:, 0] > 0)
    frame['signal_strength'] = 1.0
    frame['is_likelihood_fit'] = False
    return frame

def an_4mu_loose_followup__mass_tables(native, parameters, plane_cache):
    summaries, gates, models = ([], [], [])
    points = [('baseline', 0.0)] + [('common_iso', value) for value in an_4mu_loose_followup_ISO_GRID]
    points += [('common_phi', value) for value in an_4mu_loose_followup_VR_PHI_GRID]
    for scope, state, low, high in an_4mu_loose_followup_WINDOWS:
        plane = an_4mu_loose_followup_report._scope_plane(native, state, low, high, plane_cache)
        for axis, value in points:
            identity = an_4mu_loose_followup__identity(scope, state, low, high, axis, value)
            closure, own_gates, own_models, _ = an_4mu_loose_followup_report._evaluate(plane, native, identity, parameters)
            closure.update(ABCD_gate_pass=all((row['all_models_pass'] for row in own_gates)), representative_window_fixed=True, DATA_queried=False)
            summaries.append(closure)
            gates.extend(own_gates)
            models.append(own_models)
    return dict(mass_scan_mc=an_4mu_loose_followup_pd.DataFrame(summaries), mass_scan_region_gate=an_4mu_loose_followup_pd.DataFrame(gates), mass_scan_signal_models=an_4mu_loose_followup_pd.concat(models, ignore_index=True))

def an_4mu_loose_followup__process_tables(native, plane_cache):
    rows = []
    bgmask = an_4mu_loose_followup_np.asarray(native['sources']) == 'Background MC'
    samples = an_4mu_loose_followup_np.asarray(native['samples'])[bgmask]
    for scope, state, low, high in (('nominal_DD', 'DD', 150.0, an_4mu_loose_followup_np.inf), *an_4mu_loose_followup_WINDOWS):
        identity = an_4mu_loose_followup__identity(scope, state, low, high, 'baseline', 0.0)
        plane = an_4mu_loose_followup_report._scope_plane(native, state, low, high, plane_cache)
        values, variances = an_4mu_loose_followup_report._rectangle_regions(plane, native['edges'], an_4mu_loose_followup_report.SPEC)
        for sample, own, own_var in zip(samples, values[bgmask], variances[bgmask]):
            for region, value, variance in zip('ABCD', own, own_var):
                rows.append(dict(identity, sample=sample, process_group=an_4mu_loose_followup_report.common._comparison_group(sample), region=region, sumw=float(value), sumw2=float(variance)))
    sample_frame = an_4mu_loose_followup__support_moments(an_4mu_loose_followup_pd.DataFrame(rows))
    keys = ['scope', 'plane', 'mass_low', 'mass_high', 'region', 'process_group']
    groups = sample_frame.groupby(keys, as_index=False, dropna=False)[['sumw', 'sumw2']].sum()
    groups = an_4mu_loose_followup__support_moments(groups)
    total = groups.groupby(['scope', 'region']).sumw.transform('sum')
    groups['yield_fraction'] = groups.sumw / total.where(total != 0)
    return dict(process_sample_support=sample_frame, process_group_support=groups)

def an_4mu_loose_followup__support_moments(frame):
    frame['weighted_error'] = an_4mu_loose_followup_np.sqrt(frame.sumw2.where(frame.sumw2 >= 0))
    frame['neff'] = frame.sumw ** 2 / frame.sumw2.where(frame.sumw2 > 0)
    frame['relative_MC_error'] = frame.weighted_error / frame.sumw.where(frame.sumw > 0)
    frame['neff_is_raw_count'] = False
    return frame

def an_4mu_loose_followup__existing_mass_data(output, tables):
    if tables is not None and 'data_mass_native_closure' in tables:
        existing = tables['data_mass_native_closure'].copy()
    else:
        existing = an_4mu_loose_followup_pd.read_csv(output / 'tables/data_mass_native_closure.csv')
    rows = []
    for scope, state, low, high in an_4mu_loose_followup_WINDOWS:
        own = existing.loc[existing.plane.eq(state) & existing.mass_low.eq(low) & existing.mass_high.eq(high)].copy()
        if len(own) != 1:
            raise AssertionError('Each existing mass-window observation must be unique.')
        own['scope'], own['scan_axis'], own['scan_value'] = (scope, 'baseline', 0.0)
        own['existing_Data_only'] = True
        hidden = ~own.display_allowed.astype(bool)
        if not own.loc[hidden, list('ABCD') + ['pred', 'kappa']].isna().all().all():
            raise AssertionError('Blocked mass-window observations must remain absent.')
        rows.append(own)
    return an_4mu_loose_followup_pd.concat(rows, ignore_index=True)

def an_4mu_loose_followup__validate_followup(tables):
    phi = tables['phi_mc_summary']
    nominal = phi.loc[phi.scan_value.eq(2.0)].iloc[0]
    checks = [dict(check='Nominal reference MC ABCD reproduces original 07', passed=bool(an_4mu_loose_followup_np.allclose(nominal[list('ABCD')].to_numpy(float), [27.600637945177, 35.1657723995, 0.0376971325153, 2.81662526422], rtol=1e-08))), dict(check='Six phi thresholds have all120 per-region signal proofs', passed=len(tables['phi_signal_models']) == len(an_4mu_loose_followup_PHI_GRID) * 4 * 120), dict(check='Phi sensitivity preserves all60 matching4Mu hypotheses separately', passed=len(tables['phi_sensitivity']) == len(an_4mu_loose_followup_PHI_GRID) * 60), dict(check='Every mass/scan point has four independent all120 gates', passed=len(tables['mass_scan_signal_models']) == len(tables['mass_scan_mc']) * 4 * 120), dict(check='No nominal Data A or inferred raw MC count', passed=bool(not phi.nominal_DATA_A_evaluated.any() and 'raw_count' not in tables['process_sample_support'])), dict(check='PP400to600 fixed-WP Data remains blocked', passed=bool(not tables['mass_data_current'].loc[tables['mass_data_current'].scope.eq('PP_400_600'), 'display_allowed'].any())), dict(check='Phi reference retention is one for all60 models', passed=bool(an_4mu_loose_followup_np.allclose(tables['phi_sensitivity'].loc[tables['phi_sensitivity'].scan_value.eq(2.0), 'signal_A_retention'], 1.0)))]
    shapes = tables['signal_ac_mass_shapes']
    checks.append(dict(check='ABCD signal mass shapes cover the full12-model fixed-Lxy30 grid', passed=bool(shapes['sample'].nunique() == 12 and shapes.kind.eq('Signal MC').all() and an_4mu_loose_followup_np.isclose(shapes.lab_Lxy_cm, 30.0, rtol=0, atol=1e-08).all())))
    for name in ('signal_ac_mass_shapes', 'background_ac_mass_shapes'):
        shapes = tables[name]
        positive = shapes.loc[~shapes.empty_region]
        totals = positive.groupby(['sample', 'region']).fraction.sum()
        checks.append(dict(check=name + ': nonempty region fractions sum to one; empty stays NaN', passed=bool(an_4mu_loose_followup_np.allclose(totals, 1.0) and shapes.loc[shapes.empty_region, ['fraction', 'fraction_error']].isna().all().all())))
    checks.extend(an_4mu_loose_followup__validate_added_signal_diagnostics(tables))
    checks.extend(an_4mu_loose_followup__validate_dphi_statistics(tables))
    if not all((row['passed'] for row in checks)):
        raise AssertionError([row['check'] for row in checks if not row['passed']])
    return checks

def an_4mu_loose_followup__conditional_ac_mass_shapes(native, parameters):
    """ABCD mass shapes at fixed Lxy=30 cm, retaining the nominal DD selection."""
    selected = parameters.loc[parameters.signal_decay.eq('4Mu') & an_4mu_loose_followup_np.isclose(parameters.lab_Lxy_cm, 30.0, rtol=0, atol=1e-08)].sort_values(['m_B_GeV', 'm_ZD_GeV'])
    expected = {(mass, dark) for mass in (200.0, 500.0, 800.0, 1000.0) for dark in (0.25, 1.2, 5.0)}
    if len(selected) != 12 or set(zip(selected.m_B_GeV, selected.m_ZD_GeV)) != expected:
        raise AssertionError('Require all12 4Mu mass-grid models at Lxy=30 cm.')
    indices = {str(sample): i for i, sample in enumerate(native['samples'])}
    rows = []
    for identity in selected.to_dict('records'):
        index = indices[identity['sample']]
        rows.extend(an_4mu_loose_followup__ac_mass_shape_rows(native, native['values'][index, 1, 3], native['variances'][index, 1, 3], dict(identity, kind='Signal MC')))
    return an_4mu_loose_followup_pd.DataFrame(rows)

def an_4mu_loose_followup__background_ac_mass_shapes(native):
    """Separate process shapes; their per-bin moments conserve the full background."""
    processes = ('DY', 'Diboson', 'QCD', 'TTJets')
    background = an_4mu_loose_followup_np.asarray(native['sources']) == 'Background MC'
    groups = an_4mu_loose_followup_np.array([an_4mu_loose_followup_report.common._comparison_group(sample) if is_background else '' for sample, is_background in zip(native['samples'], background)])
    if set(groups[background]) != set(processes):
        raise AssertionError('Expected exactly DY, Diboson, QCD and TTJets backgrounds.')
    rows = []
    for process in processes:
        mask = background & (groups == process)
        value, variance = (array[mask, 1, 3].sum(axis=0, dtype=an_4mu_loose_followup_np.longdouble).astype(float) for array in (native['values'], native['variances']))
        rows.extend(an_4mu_loose_followup__ac_mass_shape_rows(native, value, variance, dict(sample=process, process_group=process, kind='Background MC')))
    frame = an_4mu_loose_followup_pd.DataFrame(rows)
    value, variance = (array[background, 1, 3].sum(axis=0, dtype=an_4mu_loose_followup_np.longdouble).astype(float) for array in (native['values'], native['variances']))
    reference = an_4mu_loose_followup_pd.DataFrame(an_4mu_loose_followup__ac_mass_shape_rows(native, value, variance, dict(sample='Background MC', kind='Background MC')))
    keys = ['region', 'mass_low', 'mass_high']
    combined = frame.groupby(keys, dropna=False)[['sumw', 'sumw2']].sum().sort_index()
    expected = reference.set_index(keys)[['sumw', 'sumw2']].sort_index()
    an_4mu_loose_followup_np.testing.assert_allclose(combined.to_numpy(), expected.to_numpy(), rtol=1e-12, atol=1e-14)
    return frame

def an_4mu_loose_followup__ac_mass_shape_rows(native, value, variance, identity):
    """Normalize each ABCD region independently, including bin/total covariance."""
    edges = native['edges']['ljlj_mass']
    first = an_4mu_loose_followup_report.common._comparison_split(edges, 150.0) - 1
    rows = []
    for region in 'ABCD':
        x, y = an_4mu_loose_followup_report._plane_slices(native['edges'], an_4mu_loose_followup_report.SPEC, region)
        weights = value[x, y, first:].sum(axis=(0, 1), dtype=an_4mu_loose_followup_np.longdouble).astype(float)
        errors = variance[x, y, first:].sum(axis=(0, 1), dtype=an_4mu_loose_followup_np.longdouble).astype(float)
        total, total_variance = (float(weights.sum()), float(errors.sum()))
        for index, (w, v) in enumerate(zip(weights, errors), first):
            normalized_variance = v / total ** 2 + w * w * total_variance / total ** 4 - 2 * w * v / total ** 3 if total > 0 else an_4mu_loose_followup_np.nan
            rows.append(dict(identity, region=region, mass_low=float(edges[index]), mass_high=float(edges[index + 1]) if index + 1 < len(edges) else an_4mu_loose_followup_np.inf, sumw=float(w), sumw2=float(v), region_total=total, region_sumw2=total_variance, empty_region=total <= 0, fraction=float(w / total) if total > 0 else an_4mu_loose_followup_np.nan, fraction_error=float(an_4mu_loose_followup_np.sqrt(max(normalized_variance, 0.0))) if an_4mu_loose_followup_np.isfinite(normalized_variance) else an_4mu_loose_followup_np.nan))
    return rows

def an_4mu_loose_followup__subset_fraction(numerator, numerator_variance, denominator, denominator_variance):
    """Weighted subset fraction with Cov(numerator, denominator)=Var(numerator)."""
    numerator, numerator_variance, denominator, denominator_variance = an_4mu_loose_followup_np.broadcast_arrays(an_4mu_loose_followup_np.asarray(numerator, dtype=float), an_4mu_loose_followup_np.asarray(numerator_variance, dtype=float), an_4mu_loose_followup_np.asarray(denominator, dtype=float), an_4mu_loose_followup_np.asarray(denominator_variance, dtype=float))
    valid = an_4mu_loose_followup_np.isfinite(numerator) & an_4mu_loose_followup_np.isfinite(numerator_variance) & an_4mu_loose_followup_np.isfinite(denominator) & an_4mu_loose_followup_np.isfinite(denominator_variance) & (numerator >= 0) & (numerator_variance >= 0) & (denominator > 0) & (denominator_variance >= 0)
    fraction = an_4mu_loose_followup_np.full(numerator.shape, an_4mu_loose_followup_np.nan)
    variance = fraction.copy()
    fraction[valid] = numerator[valid] / denominator[valid]
    remainder_variance = an_4mu_loose_followup_np.maximum(denominator_variance[valid] - numerator_variance[valid], 0.0)
    variance[valid] = ((1.0 - fraction[valid]) ** 2 * numerator_variance[valid] + fraction[valid] ** 2 * remainder_variance) / denominator[valid] ** 2
    return (fraction, an_4mu_loose_followup_np.sqrt(an_4mu_loose_followup_np.maximum(variance, 0.0)))

def an_4mu_loose_followup__signal_abcd_mass_fractions(shapes):
    """Compare ABCD shares within each mass bin, using one common signal denominator."""
    frame = shapes.copy()
    keys = ['sample', 'mass_low', 'mass_high']
    frame['bin_total'] = frame.groupby(keys, dropna=False).sumw.transform('sum')
    frame['bin_sumw2'] = frame.groupby(keys, dropna=False).sumw2.transform('sum')
    frame['empty_bin'] = frame.bin_total <= 0
    frame['fraction'], frame['fraction_error'] = an_4mu_loose_followup__subset_fraction(frame.sumw, frame.sumw2, frame.bin_total, frame.bin_sumw2)
    frame['total_signal'] = frame.groupby('sample').sumw.transform('sum')
    frame['total_sumw2'] = frame.groupby('sample').sumw2.transform('sum')
    frame['integrated_region_fraction'], frame['integrated_region_fraction_error'] = an_4mu_loose_followup__subset_fraction(frame.region_total, frame.region_sumw2, frame.total_signal, frame.total_sumw2)
    control = frame.loc[frame.region.isin(list('BCD'))].groupby('sample')[['sumw', 'sumw2']].sum()
    frame['control_signal'] = frame['sample'].map(control.sumw)
    frame['control_sumw2'] = frame['sample'].map(control.sumw2)
    frame['integrated_control_leakage'], frame['integrated_control_leakage_error'] = an_4mu_loose_followup__subset_fraction(frame.control_signal, frame.control_sumw2, frame.total_signal, frame.total_sumw2)
    frame['denominator'] = 'Selected nominal DD signal ABCD sum within this mass bin'
    return frame

def an_4mu_loose_followup__nominal_signal_model_tables(tables):
    """Keep the C-contamination maximum and A-plot benchmark tied to real hypotheses."""
    frame = tables['phi_injection_bias'].loc[tables['phi_injection_bias'].scan_value.eq(2.0)].copy()
    proof = tables['phi_signal_models'].loc[tables['phi_signal_models'].scan_value.eq(2.0)].copy()
    for region in 'ABCD':
        own = proof.loc[proof.region.eq(region)].set_index('sample')
        frame['var_S_' + region] = frame['sample'].map(own.var_S)
        frame['background_' + region] = frame['sample'].map(own.background)
    frame['C_background'] = frame.background_C
    frame['C_S_B'] = frame['sample'].map(proof.loc[proof.region.eq('C')].set_index('sample').S_B)
    frame['SC_over_BC'] = frame.C_S_B
    frame['C_model_pass'] = frame['sample'].map(proof.loc[proof.region.eq('C')].set_index('sample').model_pass)
    for field, original in (('C_relative_pass', 'relative_pass'), ('C_absolute_pass', 'absolute_pass'), ('C_S_B_error', 'S_B_error'), ('C_signal_error', 'S_error')):
        frame[field] = frame['sample'].map(proof.loc[proof.region.eq('C')].set_index('sample')[original])
    frame['total_signal'] = frame[['S_' + r for r in 'ABCD']].sum(axis=1)
    for region in 'ABCD':
        frame['integrated_fraction_' + region] = frame['S_' + region] / frame.total_signal.where(frame.total_signal > 0)
    frame['total_control_leakage'] = frame[['S_' + r for r in 'BCD']].sum(axis=1) / frame.total_signal.where(frame.total_signal > 0)
    valid_C = frame.loc[an_4mu_loose_followup_np.isfinite(frame.C_S_B)]
    C_worst = valid_C.loc[valid_C.C_S_B.idxmax(), 'sample']
    A_pool = frame.loc[frame.signal_decay.eq('4Mu') & an_4mu_loose_followup_np.isfinite(frame.S_A)]
    A_benchmark = A_pool.loc[A_pool.S_A.idxmax(), 'sample']
    A_max = frame.loc[frame.S_A.idxmax(), 'sample']
    frame['C_worst_flag'] = frame['sample'].eq(C_worst)
    frame['A_benchmark_flag'] = frame['sample'].eq(A_benchmark)
    frame['A_max_flag'] = frame['sample'].eq(A_max)
    frame['same_C_worst_and_A_benchmark'] = C_worst == A_benchmark
    frame['C_worst_sample'] = C_worst
    frame['A_benchmark_sample'] = A_benchmark
    trace = tables['phi_injection_bias'].loc[tables['phi_injection_bias']['sample'].eq(C_worst)].copy().sort_values('scan_value')
    C_gates = tables['phi_region_gate'].loc[tables['phi_region_gate'].region.eq('C')].set_index('scan_value')
    trace['C_background'] = trace.scan_value.map(C_gates.background)
    trace['C_S_B'] = trace.S_C / trace.C_background.where(trace.C_background > 0)
    trace['SC_over_BC'] = trace.C_S_B
    trace['C_worst_at_this_phi'] = trace.scan_value.map(C_gates.worst_sample).eq(C_worst)
    C_proof = tables['phi_signal_models'].loc[tables['phi_signal_models'].region.eq('C') & tables['phi_signal_models']['sample'].eq(C_worst)].set_index('scan_value')
    for field, original in (('C_relative_pass', 'relative_pass'), ('C_absolute_pass', 'absolute_pass'), ('C_model_pass', 'model_pass'), ('C_S_B_error', 'S_B_error')):
        trace[field] = trace.scan_value.map(C_proof[original])
    trace['total_signal'] = trace[['S_' + r for r in 'ABCD']].sum(axis=1)
    for region in 'ABCD':
        trace['integrated_fraction_' + region] = trace['S_' + region] / trace.total_signal.where(trace.total_signal > 0)
    trace['total_control_leakage'] = trace[['S_' + r for r in 'BCD']].sum(axis=1) / trace.total_signal.where(trace.total_signal > 0)
    trace['C_worst_flag'] = True
    trace['A_benchmark_flag'] = C_worst == A_benchmark
    trace['same_C_worst_and_A_benchmark'] = C_worst == A_benchmark
    return dict(nominal_signal_model_crosscheck=frame.reset_index(drop=True), nominal_worst_C_phi=trace.reset_index(drop=True))

def an_4mu_loose_followup__vr_phi_contamination_tables(tables):
    """Expose existing all120 regional proofs for tighter phi without changing any gate."""
    selected = tables['mass_scan_region_gate']
    frame = selected.loc[selected.scan_axis.eq('common_phi') & selected.scan_value.isin(an_4mu_loose_followup_PHI_GRID)].copy()
    points = tables['mass_scan_mc']
    summary = points.loc[points.scan_axis.eq('common_phi') & points.scan_value.isin(an_4mu_loose_followup_PHI_GRID)].copy()
    summary['ABCD_gate_pass'] = summary.mc_gate_pass
    C = frame.loc[frame.region.eq('C')].set_index('point_id')
    summary['C_gate_pass'] = summary.point_id.map(C.all_models_pass)
    summary['C_signal_max'] = summary.point_id.map(C.signal_max)
    summary['C_max_S_B'] = summary.point_id.map(C.max_S_B)
    frame['ABCD_gate_pass'] = frame.point_id.map(summary.set_index('point_id').ABCD_gate_pass)
    frame['new_OR_pass'] = frame.all_models_pass
    valid_fraction = frame.valid_background & frame.invalid_signal_models.eq(0) & (frame.signal_max + frame.background > 0)
    frame['signal_fraction_S_plus_B'] = frame.signal_max / (frame.signal_max + frame.background).where(valid_fraction)
    reference = tables['mass_scan_signal_models']
    reference = reference.loc[reference.scan_axis.eq('common_phi') & reference.scan_value.eq(2.0)]
    reference = reference.set_index(['scope', 'region', 'sample'])
    frame['signal_reference_same_model'] = [reference.loc[(r.scope, r.region, r.worst_sample), 'S'] for r in frame.itertuples()]
    frame['S_B_reference_same_model'] = [reference.loc[(r.scope, r.region, r.worst_sample), 'S_B'] for r in frame.itertuples()]
    return dict(vr_phi_region_contamination=frame.reset_index(drop=True), vr_phi_summary=summary.reset_index(drop=True))

def an_4mu_loose_followup__validate_added_signal_diagnostics(tables):
    """Check common denominators, unchanged gate decisions, and fixed-model identities."""
    shares = tables['signal_abcd_mass_fractions']
    groups = shares.groupby(['sample', 'mass_low', 'mass_high'], dropna=False)
    positive = shares.loc[~shares.empty_bin]
    crosscheck = tables['nominal_signal_model_crosscheck']
    trace = tables['nominal_worst_C_phi']
    gates = tables['vr_phi_region_contamination']
    points = tables['vr_phi_summary']
    zero_region = shares.loc[shares.sumw.eq(0) & ~shares.empty_bin]
    checks = [dict(check='Signal mass-bin shares retain four disjoint ABCD regions for all12 models', passed=bool(shares['sample'].nunique() == 12 and groups.size().eq(4).all())), dict(check='Signal ABCD shares sum to one within every positive mass bin', passed=bool(an_4mu_loose_followup_np.allclose(positive.groupby(['sample', 'mass_low', 'mass_high'], dropna=False).fraction.sum(), 1.0))), dict(check='Zero-total mass bins stay NaN and zero regions of positive bins stay zero', passed=bool(shares.loc[shares.empty_bin, ['fraction', 'fraction_error']].isna().all().all() and zero_region[['fraction', 'fraction_error']].eq(0.0).all().all())), dict(check='Same-model comparison keeps all120 hypotheses and single C/A reference models', passed=bool(len(crosscheck) == 120 and crosscheck['sample'].nunique() == 120 and (crosscheck.C_worst_flag.sum() == 1) and (crosscheck.A_benchmark_flag.sum() == 1))), dict(check='Worst-C trace holds the reference hypothesis fixed at all six phi thresholds', passed=bool(len(trace) == len(an_4mu_loose_followup_PHI_GRID) and trace['sample'].nunique() == 1 and (trace['sample'].iloc[0] == crosscheck.loc[crosscheck.C_worst_flag, 'sample'].iloc[0]))), dict(check='Tighter VR summary preserves all120 regional and ABCD gate decisions', passed=bool(len(gates) == 5 * len(an_4mu_loose_followup_PHI_GRID) * 4 and len(points) == 5 * len(an_4mu_loose_followup_PHI_GRID) and gates.signal_hypotheses.eq(120).all() and gates.all_models_pass.equals(gates.new_OR_pass) and an_4mu_loose_followup_np.array_equal(points.ABCD_gate_pass, points.mc_gate_pass)))]
    for name in ('signal_ac_mass_shapes', 'background_ac_mass_shapes'):
        checks.append(dict(check=name + ': all ABCD unit-area shapes remain separate from mass-bin signal shares', passed=set(tables[name].region) == set('ABCD')))
    return checks

def an_4mu_loose_followup__prediction_variance_budget(values, variances):
    """Independent B/C/D delta-method variance, without pseudo-counts or priors."""
    values, variances = (an_4mu_loose_followup_np.asarray(values, dtype=float), an_4mu_loose_followup_np.asarray(variances, dtype=float))
    result = dict(prediction=an_4mu_loose_followup_np.nan, prediction_variance=an_4mu_loose_followup_np.nan, prediction_error=an_4mu_loose_followup_np.nan, relative_prediction_error=an_4mu_loose_followup_np.nan, prediction_computable=False, relative_precision_computable=False, variance_terms=an_4mu_loose_followup_np.full(3, an_4mu_loose_followup_np.nan), variance_fractions=an_4mu_loose_followup_np.full(3, an_4mu_loose_followup_np.nan), relative_count_errors=an_4mu_loose_followup_np.full(3, an_4mu_loose_followup_np.nan), status='INVALID_MOMENTS')
    if values.shape != (3,) or variances.shape != (3,) or (not an_4mu_loose_followup_np.isfinite(values).all()) or (not an_4mu_loose_followup_np.isfinite(variances).all()) or (values < 0).any() or (variances < 0).any():
        return result
    b, c, d = values
    if d == 0:
        result['status'] = 'ZERO_D_UNDEFINED_PREDICTION'
        return result
    prediction = b * c / d
    terms = an_4mu_loose_followup_np.array([(c / d) ** 2, (b / d) ** 2, (b * c / d ** 2) ** 2]) * variances
    variance = float(terms.sum())
    result.update(prediction=float(prediction), prediction_variance=variance, prediction_error=float(an_4mu_loose_followup_np.sqrt(variance)), prediction_computable=True, variance_terms=terms, variance_fractions=terms / variance if variance > 0 else an_4mu_loose_followup_np.full(3, an_4mu_loose_followup_np.nan), relative_count_errors=an_4mu_loose_followup_np.divide(an_4mu_loose_followup_np.sqrt(variances), values, out=an_4mu_loose_followup_np.full(3, an_4mu_loose_followup_np.nan), where=values > 0), status='ZERO_PREDICTION_RELATIVE_ERROR_UNDEFINED' if prediction == 0 else 'OK')
    if prediction > 0:
        result.update(relative_prediction_error=float(an_4mu_loose_followup_np.sqrt(variance) / prediction), relative_precision_computable=True)
    return result

def an_4mu_loose_followup__existing_nominal_data_controls(output, tables):
    """Read already published default-WP Data counts, never a production Data file."""
    if tables is not None and 'nominal_statistical_summary' in tables:
        frame = tables['nominal_statistical_summary'].copy()
    else:
        frame = an_4mu_loose_followup_pd.read_csv(output / 'tables/nominal_statistical_summary.csv', float_precision='round_trip')
    frame = frame.set_index('region').loc[list('BCD')].reset_index()
    required = {'count', 'variance', 'poisson_68_low', 'poisson_68_high'}
    if len(frame) != 3 or not required.issubset(frame):
        raise AssertionError('Require the three existing default-WP Data counts and Garwood intervals.')
    if not an_4mu_loose_followup_np.isfinite(frame['count']).all() or (frame['count'] < 0).any() or (not an_4mu_loose_followup_np.array_equal(frame['count'], an_4mu_loose_followup_np.rint(frame['count']))) or (not an_4mu_loose_followup_np.array_equal(frame['count'], frame['variance'])):
        raise AssertionError('Stored nominal Data counts must be nonnegative integers with variance=count.')
    for key, value in an_4mu_loose_followup_report.SPEC.items():
        if key in frame and (not an_4mu_loose_followup_np.isclose(frame[key], value, rtol=0, atol=1e-12).all()):
            raise AssertionError('Nominal Data statistics must use only the fixed default working point.')
    if 'plane' in frame and (not frame.plane.eq('DD').all()):
        raise AssertionError('Default nominal statistics require the DD plane.')
    if 'mass_low' in frame and (not frame.mass_low.eq(150.0).all()):
        raise AssertionError('Default nominal statistics require M>=150 GeV.')
    if 'mass_high' in frame and (not an_4mu_loose_followup_np.isposinf(frame.mass_high).all()):
        raise AssertionError('Default nominal statistics have no upper mass bound.')
    return frame

def an_4mu_loose_followup__dphi_statistics_tables(tables, controls):
    """Summarize MC candidates separately from observed default-WP Data precision."""
    rows = []
    gates = tables['phi_region_gate']
    sensitivity = tables['phi_sensitivity']
    for point in tables['phi_mc_summary'].to_dict('records'):
        phi = point['scan_value']
        own = gates.loc[gates.scan_value.eq(phi)].set_index('region')
        retention = sensitivity.loc[sensitivity.scan_value.eq(phi)]
        if len(retention) != 60 or retention['sample'].nunique() != 60:
            raise AssertionError('Keep all60 matching signal hypotheses separate at each phi threshold.')
        moments = an_4mu_loose_followup__prediction_variance_budget([point[r] for r in 'BCD'], [point['var_' + r] for r in 'BCD'])
        row = dict(scan_value=phi, default_point=phi == an_4mu_loose_followup_report.SPEC['a_phi'], source='Weighted background MC', heldout_nominal_A_overlap=phi > an_4mu_loose_followup_report.SPEC['a_phi'], MC_prediction=moments['prediction'], MC_prediction_variance=moments['prediction_variance'], MC_prediction_error=moments['prediction_error'], MC_relative_prediction_error=moments['relative_prediction_error'], MC_precision_computable=moments['relative_precision_computable'], signal_A_retention_median=retention.signal_A_retention.median(), signal_A_retention_min=retention.signal_A_retention.min(), signal_A_retention_max=retention.signal_A_retention.max(), matching_signal_models=60, BCD_gate_pass=point['BCD_gate_pass'], BCD_failed_regions=point['BCD_failed_regions'], C_gate_pass=bool(own.loc['C', 'all_models_pass']), C_relative_pass_all=bool(own.loc['C', 'all_relative_pass']), C_absolute_pass_all=bool(own.loc['C', 'all_absolute_pass']), C_absolute_only_models=int(own.loc['C', 'exception_count']), C_signal_max=own.loc['C', 'signal_max'], C_max_S_B=own.loc['C', 'max_S_B'], C_worst_sample=own.loc['C', 'worst_sample'], nominal_DATA_A_evaluated=False, new_nominal_DATA_queries=0)
        for j, region in enumerate('BCD'):
            row.update({'MC_' + region: point[region], 'MC_var_' + region: point['var_' + region], 'MC_error_' + region: an_4mu_loose_followup_np.sqrt(point['var_' + region]), 'MC_neff_' + region: own.loc[region, 'neff_background'], 'MC_variance_term_' + region: moments['variance_terms'][j], 'MC_variance_fraction_' + region: moments['variance_fractions'][j], 'MC_relative_count_error_' + region: moments['relative_count_errors'][j]})
        rows.append(row)
    moments = an_4mu_loose_followup__prediction_variance_budget(controls['count'], controls['variance'])
    fields = ['region', 'count', 'variance', 'error', 'poisson_68_low', 'poisson_68_high', 'poisson_68_error_low', 'poisson_68_error_high', 'poisson_CL', 'count_interval_method']
    budget = controls[[name for name in fields if name in controls]].copy()
    budget['source'] = 'Existing default-WP nominal Data'
    budget['scan_value'] = an_4mu_loose_followup_report.SPEC['a_phi']
    budget['data_relative_count_error'] = moments['relative_count_errors']
    budget['data_variance_term'] = moments['variance_terms']
    budget['data_variance_fraction'] = moments['variance_fractions']
    reference = dict(source='Existing default-WP nominal Data', scan_value=an_4mu_loose_followup_report.SPEC['a_phi'], data_prediction=moments['prediction'], data_prediction_variance=moments['prediction_variance'], data_prediction_error=moments['prediction_error'], data_relative_prediction_error=moments['relative_prediction_error'], prediction_computable=moments['prediction_computable'], relative_precision_computable=moments['relative_precision_computable'], status=moments['status'], nominal_DATA_A_evaluated=False, new_nominal_DATA_queries=0)
    for region, count, variance in zip('BCD', controls['count'], controls['variance']):
        reference['data_' + region], reference['data_var_' + region] = (count, variance)
    for key, value in reference.items():
        if key not in budget:
            budget[key] = value
    return dict(dphi_candidate_summary=an_4mu_loose_followup_pd.DataFrame(rows), default_nominal_data_budget=budget, default_nominal_data_reference=an_4mu_loose_followup_pd.DataFrame([reference]))

def an_4mu_loose_followup__validate_dphi_statistics(tables):
    """Require explicit MC/Data scopes and the unchanged default reference counts."""
    candidates = tables['dphi_candidate_summary']
    budget = tables['default_nominal_data_budget']
    reference = tables['default_nominal_data_reference'].iloc[0]
    return [dict(check='Six MC candidate summaries preserve all60 signal models and the default-A overlap flag', passed=bool(len(candidates) == len(an_4mu_loose_followup_PHI_GRID) and candidates.matching_signal_models.eq(60).all() and an_4mu_loose_followup_np.array_equal(candidates.heldout_nominal_A_overlap, candidates.scan_value.gt(2.0)))), dict(check='MC and default Data variance budgets each sum to their own prediction variance', passed=bool(an_4mu_loose_followup_np.allclose(candidates[['MC_variance_term_' + r for r in 'BCD']].sum(axis=1), candidates.MC_prediction_variance) and an_4mu_loose_followup_np.isclose(budget.data_variance_term.sum(), reference.data_prediction_variance))), dict(check='Default nominal Data counts and prediction are reused without opening nominal A', passed=bool(an_4mu_loose_followup_np.array_equal(budget['count'].to_numpy(), [47.0, 5.0, 4.0]) and an_4mu_loose_followup_np.isclose(reference.data_prediction, 58.75) and (not candidates.nominal_DATA_A_evaluated.any()) and (not budget.nominal_DATA_A_evaluated.any())))]

def an_4mu_loose_followup_attach_vr_precision_tables(result, mass_scan_data):
    """Derive VR count precision from existing gated observations; perform no Data reads."""
    scopes = ('PP_150_600', 'PD_150_400', 'DP_150_400')
    expected = result['tables']['mass_scan_mc']
    expected = expected.loc[expected.scope.isin(scopes) & expected.scan_axis.eq('common_phi') & expected.scan_value.isin(an_4mu_loose_followup_PHI_GRID)].set_index('point_id')
    if expected.index.has_duplicates or mass_scan_data.point_id.duplicated().any():
        raise AssertionError('VR precision requires unique existing scan-point observations.')
    observed = mass_scan_data.set_index('point_id')
    rows, budgets = ([], [])
    for scope in scopes:
        own = expected.loc[expected.scope.eq(scope)].sort_values('scan_value')
        for point_id, point in own.iterrows():
            if point_id not in observed.index:
                raise AssertionError('Missing an existing gated VR observation: ' + point_id)
            data = observed.loc[point_id]
            allowed = bool(point.mc_gate_pass)
            if bool(data.display_allowed) != allowed or bool(data.nominal_DATA_A_evaluated):
                raise AssertionError('VR precision must retain the original all120 gate and nominal-A protection.')
            if not allowed and (not data[list('ABCD') + ['pred', 'kappa']].isna().all()):
                raise AssertionError('Blocked VR observations must remain NaN, never reconstructed.')
            counts = data[list('BCD')].to_numpy(float) if allowed else an_4mu_loose_followup_np.full(3, an_4mu_loose_followup_np.nan)
            variances = data[['var_' + r for r in 'BCD']].to_numpy(float) if allowed else an_4mu_loose_followup_np.full(3, an_4mu_loose_followup_np.nan)
            if allowed and (not an_4mu_loose_followup_np.array_equal(counts, an_4mu_loose_followup_np.rint(counts)) or not an_4mu_loose_followup_np.array_equal(counts, variances)):
                raise AssertionError('Existing VR Data must remain integer counts with variance=count.')
            moments = an_4mu_loose_followup__prediction_variance_budget(counts, variances)
            identity = {key: point[key] for key in ('scope', 'plane', 'mass_low', 'mass_high', 'scan_axis', 'scan_value')}
            row = dict(identity, point_id=point_id, source='Existing gated VR Data', display_allowed=allowed, mc_gate_pass=allowed, data_prediction=moments['prediction'], data_prediction_variance=moments['prediction_variance'], data_prediction_error=moments['prediction_error'], data_relative_prediction_error=moments['relative_prediction_error'], prediction_computable=moments['prediction_computable'], relative_precision_computable=moments['relative_precision_computable'], status=moments['status'] if allowed else 'MC_GATE_BLOCKED', nominal_DATA_A_evaluated=False, new_DATA_queries=0)
            for j, region in enumerate('BCD'):
                row['data_' + region], row['data_var_' + region] = (counts[j], variances[j])
                row['data_variance_term_' + region] = moments['variance_terms'][j]
                row['data_variance_fraction_' + region] = moments['variance_fractions'][j]
                budgets.append(dict(identity, point_id=point_id, region=region, source='Existing gated VR Data', display_allowed=allowed, mc_gate_pass=allowed, data_count=counts[j], data_variance=variances[j], data_relative_count_error=moments['relative_count_errors'][j], data_variance_term=moments['variance_terms'][j], data_variance_fraction=moments['variance_fractions'][j], data_prediction=moments['prediction'], data_prediction_error=moments['prediction_error'], data_relative_prediction_error=moments['relative_prediction_error'], status=row['status'], nominal_DATA_A_evaluated=False, new_DATA_queries=0))
            rows.append(row)
    summary, budget = (an_4mu_loose_followup_pd.DataFrame(rows), an_4mu_loose_followup_pd.DataFrame(budgets))
    if len(summary) != len(scopes) * len(an_4mu_loose_followup_PHI_GRID) or len(budget) != len(summary) * 3:
        raise AssertionError('Require18 VR precision points and54 regional variance-budget rows.')
    hidden = summary.loc[~summary.display_allowed]
    data_columns = [name for name in summary if name.startswith('data_')]
    if not hidden[data_columns].isna().all().all():
        raise AssertionError('Blocked VR precision values must remain entirely NaN.')
    updated = dict(result, tables=dict(result['tables']), metadata=dict(result['metadata']))
    updated['tables'].update(vr_phi_data_precision=summary, vr_phi_data_variance_budget=budget)
    updated['metadata']['VR_precision_scope'] = 'Existing gated Data only; separate cumulative points, no new queries or nominal-DD observations'
    return updated

def an_4mu_loose_followup__poisson_product_profile(counts, prediction):
    """Profile three positive Poisson counts at P=lambda_B*lambda_C/lambda_D."""
    counts = an_4mu_loose_followup_np.asarray(counts, dtype=float)
    prediction = an_4mu_loose_followup_np.asarray(prediction, dtype=float)
    if counts.shape != (3,) or not an_4mu_loose_followup_np.isfinite(counts).all() or (counts <= 0).any() or (not an_4mu_loose_followup_np.array_equal(counts, an_4mu_loose_followup_np.rint(counts))):
        raise ValueError('The default raw-product profile requires three positive integer counts.')
    if not an_4mu_loose_followup_np.isfinite(prediction).all() or (prediction <= 0).any():
        raise ValueError('Raw-product profile coordinates must be finite and positive.')
    b, c, d = counts
    discriminant = an_4mu_loose_followup_np.sqrt((b - c) ** 2 + prediction ** 2 + 2 * prediction * (b + c + 2 * d))
    t = 2 * (b * c - prediction * d) / (b + c + prediction + discriminant)
    q = 2 * (-t - b * an_4mu_loose_followup_np.log1p(-t / b) - c * an_4mu_loose_followup_np.log1p(-t / c) - d * an_4mu_loose_followup_np.log1p(t / d))
    return an_4mu_loose_followup_np.maximum(q, 0.0)

def an_4mu_loose_followup_attach_default_prediction_profile(result):
    """Attach the existing B/C/D raw-product statistical profile; never fit Data A."""
    from scipy.optimize import brentq
    from scipy.stats import chi2
    controls = result['tables']['default_nominal_data_budget'].set_index('region').loc[list('BCD')]
    counts = controls['count'].to_numpy(float)
    reference = result['tables']['default_nominal_data_reference'].iloc[0]
    estimate = float(counts[0] * counts[1] / counts[2])
    sigma = float(reference.data_prediction_error)
    nominal_68 = float(chi2.cdf(1.0, 1))
    intervals = [dict(method='Delta method', nominal_CL=nominal_68, q_threshold=1.0, estimate=estimate, lower=estimate - sigma, upper=estimate + sigma, error_low=sigma, error_high=sigma, exact_coverage_claimed=False)]
    for threshold in (1.0, float(chi2.ppf(0.9, 1))):
        objective = lambda value: float(an_4mu_loose_followup__poisson_product_profile(counts, value)) - threshold
        lower = brentq(objective, estimate * 1e-08, estimate, xtol=1e-10)
        upper_bracket = estimate * 2
        while objective(upper_bracket) < 0:
            upper_bracket *= 2
        upper = brentq(objective, estimate, upper_bracket, xtol=1e-10)
        intervals.append(dict(method='Poisson profile', nominal_CL=float(chi2.cdf(threshold, 1)), q_threshold=threshold, estimate=estimate, lower=lower, upper=upper, error_low=estimate - lower, error_high=upper - estimate, exact_coverage_claimed=False))
    intervals = an_4mu_loose_followup_pd.DataFrame(intervals)
    coordinates = an_4mu_loose_followup_np.unique(an_4mu_loose_followup_np.r_[an_4mu_loose_followup_np.geomspace(estimate * 0.001, estimate, 150), an_4mu_loose_followup_np.linspace(estimate * 0.05, float(intervals.upper.max()) * 1.1, 600), estimate, intervals.lower, intervals.upper])
    coordinates = coordinates[coordinates > 0]
    profile = an_4mu_loose_followup_pd.DataFrame(dict(prediction=coordinates, q_profile=an_4mu_loose_followup__poisson_product_profile(counts, coordinates), q_delta=((coordinates - estimate) / sigma) ** 2))
    intervals['scope'] = 'Existing default-WP raw BC/D statistical product'
    intervals['signal_in_controls_modelled'] = False
    intervals['nonclosure_modelled'] = False
    intervals['Data_A_used'] = False
    epsilon = estimate * 0.0001
    curvature = float((an_4mu_loose_followup__poisson_product_profile(counts, estimate + epsilon) + an_4mu_loose_followup__poisson_product_profile(counts, estimate - epsilon)) / epsilon ** 2)
    crossings = intervals.loc[intervals.method.eq('Poisson profile')]
    checks = [dict(check='Raw-product profile reuses only existing default B/C/D and has its MLE at BC/D', passed=bool(an_4mu_loose_followup_np.isclose(estimate, reference.data_prediction) and float(an_4mu_loose_followup__poisson_product_profile(counts, estimate)) == 0.0)), dict(check='Raw-product profile interval endpoints meet their nominal likelihood thresholds', passed=bool(all((an_4mu_loose_followup_np.allclose(an_4mu_loose_followup__poisson_product_profile(counts, [r.lower, r.upper]), r.q_threshold, rtol=1e-08, atol=1e-08) for r in crossings.itertuples())))), dict(check='Raw-product local curvature agrees with delta propagation without claiming exact coverage', passed=bool(an_4mu_loose_followup_np.isclose(curvature, 2 / sigma ** 2, rtol=1e-05) and (not intervals.exact_coverage_claimed.any()) and (not intervals.Data_A_used.any())))]
    if not all((row['passed'] for row in checks)):
        raise AssertionError([row['check'] for row in checks if not row['passed']])
    updated = dict(result, tables=dict(result['tables']), metadata=dict(result['metadata']))
    updated['tables'].update(default_prediction_profile=profile, default_prediction_intervals=intervals)
    updated['tables']['followup_validation'] = an_4mu_loose_followup_pd.concat([updated['tables']['followup_validation'], an_4mu_loose_followup_pd.DataFrame(checks)], ignore_index=True)
    updated['metadata'].update(raw_sideband_profile_evaluated=True, raw_sideband_profile=dict(model='Independent Poisson B/C/D; P=lambda_B*lambda_C/lambda_D', counts=counts.tolist(), signal_in_controls_modelled=False, nonclosure_modelled=False, exact_coverage_claimed=False, nominal_DATA_A_evaluated=False, interpretation='Observed-sideband raw-product statistical profile, not final A-background interval or expected sensitivity'), all_validation_passed=bool(updated['tables']['followup_validation'].passed.all()))
    return updated

def an_4mu_loose_followup_attach_phi_ac_ratio_tables(result):
    """Track the same matching 4Mu hypotheses through every nominal phi boundary."""
    source = result['tables']['phi_injection_bias']
    frame = source.loc[source.signal_decay.eq('4Mu')].copy().reset_index(drop=True)
    proof = result['tables']['phi_signal_models']
    for region in ('A', 'C'):
        variance = proof.loc[proof.region.eq(region)].set_index(['scan_value', 'sample']).var_S
        frame['var_S_' + region] = [variance.loc[r.scan_value, r.sample] for r in frame.itertuples()]
    valid = an_4mu_loose_followup_np.isfinite(frame.S_A) & an_4mu_loose_followup_np.isfinite(frame.S_C) & frame.S_A.ge(0) & frame.S_C.gt(0)
    frame['A_over_C'] = an_4mu_loose_followup_np.divide(frame.S_A, frame.S_C, out=an_4mu_loose_followup_np.full(len(frame), an_4mu_loose_followup_np.nan), where=valid)
    ratio_variance = an_4mu_loose_followup_np.full(len(frame), an_4mu_loose_followup_np.nan)
    ratio_variance[valid] = frame.loc[valid, 'var_S_A'] / frame.loc[valid, 'S_C'] ** 2 + frame.loc[valid, 'S_A'] ** 2 * frame.loc[valid, 'var_S_C'] / frame.loc[valid, 'S_C'] ** 4
    frame['A_over_C_error'] = an_4mu_loose_followup_np.sqrt(an_4mu_loose_followup_np.maximum(ratio_variance, 0.0))
    frame['ratio_defined'] = valid
    summary = []
    for (mass, phi), group in frame.groupby(['m_B_GeV', 'scan_value'], sort=True):
        defined = group.loc[group.ratio_defined]
        row = dict(m_B_GeV=mass, scan_value=phi, hypotheses=len(group), defined_ratios=len(defined), min_A_over_C=an_4mu_loose_followup_np.nan, median_A_over_C=an_4mu_loose_followup_np.nan, max_A_over_C=an_4mu_loose_followup_np.nan)
        if not defined.empty:
            row.update(min_A_over_C=defined.A_over_C.min(), median_A_over_C=defined.A_over_C.median(), max_A_over_C=defined.A_over_C.max())
            for label, index in (('min', defined.A_over_C.idxmin()), ('max', defined.A_over_C.idxmax())):
                point = defined.loc[index]
                row[label + '_ratio_sample'] = point['sample']
                row['S_A_at_' + label + '_ratio'] = point.S_A
                row['S_C_at_' + label + '_ratio'] = point.S_C
        summary.append(row)
    summary = an_4mu_loose_followup_pd.DataFrame(summary)
    checks = [dict(check='Phi A/C scan contains all60 matching 4Mu hypotheses at each of six boundaries', passed=bool(len(frame) == 60 * len(an_4mu_loose_followup_PHI_GRID) and frame.groupby('scan_value')['sample'].nunique().eq(60).all() and (set(frame.scan_value) == set(an_4mu_loose_followup_PHI_GRID)))), dict(check='Every mass panel retains all15 hypotheses with the same model identities across phi', passed=bool(len(summary) == 4 * len(an_4mu_loose_followup_PHI_GRID) and summary.hypotheses.eq(15).all() and frame.groupby('sample').scan_value.nunique().eq(len(an_4mu_loose_followup_PHI_GRID)).all())), dict(check='Defined A/C ratios use paired yields of the same hypothesis without discovery classification', passed=bool(an_4mu_loose_followup_np.allclose(frame.loc[valid, 'A_over_C'], frame.loc[valid, 'S_A'] / frame.loc[valid, 'S_C']) and frame.loc[~valid, ['A_over_C', 'A_over_C_error']].isna().all().all()))]
    if not all((row['passed'] for row in checks)):
        raise AssertionError([row['check'] for row in checks if not row['passed']])
    updated = dict(result, tables=dict(result['tables']), metadata=dict(result['metadata']))
    updated['tables'].update(phi_ac_signal_ratios=frame, phi_ac_ratio_summary=summary)
    updated['tables']['followup_validation'] = an_4mu_loose_followup_pd.concat([updated['tables']['followup_validation'], an_4mu_loose_followup_pd.DataFrame(checks)], ignore_index=True)
    updated['metadata'].update(phi_ac_ratio_scope='All60 matching 4Mu hypotheses, four bound-state masses, six common phi boundaries', discovery_classification_performed=False, all_validation_passed=bool(updated['tables']['followup_validation'].passed.all()))
    return updated
# END AN MODULE: abcd_4mu_loose_followup

# BEGIN AN MODULE: abcd_4mu_loose_followup_data
'Follow-up checks for notebook 07. Count directly only in VR mass windows and scans that pass their individual MC gates.'
from pathlib import Path as an_4mu_loose_followup_data_Path
import gc as an_4mu_loose_followup_data_gc
import hashlib as an_4mu_loose_followup_data_hashlib
import json as an_4mu_loose_followup_data_json
import numpy as an_4mu_loose_followup_data_np
import pandas as an_4mu_loose_followup_data_pd
an_4mu_loose_followup_data_report = _an_module('abcd_4mu_loose_displacement_report')
an_4mu_loose_followup_data_SCOPES = {'PP_150_400': ('PP', 150.0, 400.0), 'PP_400_600': ('PP', 400.0, 600.0), 'PP_150_600': ('PP', 150.0, 600.0), 'PD_150_400': ('PD', 150.0, 400.0), 'DP_150_400': ('DP', 150.0, 400.0)}

def an_4mu_loose_followup_data_build_followup_data(notebook_dir, result, output_dir, use_cache=True):
    """Freeze model-level approval before reading only exact VR storage slices."""
    notebook_dir, output = (an_4mu_loose_followup_data_Path(notebook_dir), an_4mu_loose_followup_data_Path(output_dir))
    output.mkdir(parents=True, exist_ok=True)
    points = result['tables']['mass_scan_mc']
    gates = result['tables']['mass_scan_region_gate']
    models = result['tables']['mass_scan_signal_models']
    edges = result['edges']
    source = an_4mu_loose_followup_data_report.core.FINALIZE_DIR / '04_4mu_VR2_summary_outputs'
    settings = _an_4mu_settings()
    paths, records = an_4mu_loose_followup_data_report.data_api._data_inputs(settings, source)
    physical, logical = ({}, {})
    gate_groups = dict(tuple(gates.groupby('point_id', sort=False)))
    model_groups = dict(tuple(models.groupby('point_id', sort=False)))
    for point in points.to_dict('records'):
        an_4mu_loose_followup_data__validate_geometry(point)
        an_4mu_loose_followup_data_report._validate_point_proof(point, gate_groups[point['point_id']], model_groups[point['point_id']], an_4mu_loose_followup_data_report.REGIONS)
        if not point['mc_gate_pass']:
            continue
        for region in an_4mu_loose_followup_data_report.REGIONS:
            selected = an_4mu_loose_followup_data__selection(edges, point, region)
            key = an_4mu_loose_followup_data_report._geometry_key(edges, selected)
            physical.setdefault(key, (point, region))
            logical[point['point_id'], region] = key
    freeze = dict(version=1, data_inputs=records, reader_sha256=an_4mu_loose_followup_data_report.common._comparison_hash(an_4mu_loose_followup_data_Path(__file__)), mc_cache_sha256=result['metadata']['mc_cache_sha256'], mc_gate_sha256=an_4mu_loose_followup_data_report._hash_frame(gates), individual_model_proof_sha256=an_4mu_loose_followup_data_report._hash_frame(models), points=points[['point_id', 'scope', 'plane', 'mass_low', 'mass_high', 'a_iso', 'b_iso', 'a_phi', 'c_phi', 'mc_gate_pass']].to_dict('records'), frozen_before_data=True, nominal_DD_queries=0, physical_queries=len(physical), logical_queries=len(logical), policy='Exact all120 ABCD OR gate per window and scan point; no DD queries')
    fingerprint = an_4mu_loose_followup_data_hashlib.sha256(an_4mu_loose_followup_data_json.dumps(freeze, sort_keys=True).encode()).hexdigest()
    table_path, freeze_path = (output / 'mass_scan_data.csv', output / 'pre_data_freeze.json')
    cache_path = output / 'data_provenance.json'
    if use_cache and table_path.is_file() and cache_path.is_file():
        prior = an_4mu_loose_followup_data_json.loads(cache_path.read_text())
        if prior.get('fingerprint') == fingerprint and prior.get('table_sha256') == an_4mu_loose_followup_data_report.common._comparison_hash(table_path):
            frame = an_4mu_loose_followup_data_pd.read_csv(table_path, float_precision='round_trip')
            an_4mu_loose_followup_data__validate_data(frame, points)
            return (frame, dict(prior, cache_reused=True, original_DATA_files_opened=0))
    freeze_path.write_text(an_4mu_loose_followup_data_json.dumps(freeze, ensure_ascii=False, indent=2) + '\n')
    totals = dict.fromkeys(physical, (0.0, 0.0))
    for index, path in enumerate(paths, 1):
        loaded, payload = an_4mu_loose_followup_data_report.common._extension_data_payload(path)
        histogram, own_edges = an_4mu_loose_followup_data_report.data_api._data_histogram(payload, path, settings)
        for key, (point, region) in physical.items():
            selected = an_4mu_loose_followup_data__selection(own_edges, point, region)
            if an_4mu_loose_followup_data_report._geometry_key(own_edges, selected) != key:
                raise AssertionError('Data geometry differs from the frozen MC geometry.')
            rectangle = histogram.view(flow=True)[(0,) + selected]
            values, variances = (rectangle.value, rectangle.variance)
            if not an_4mu_loose_followup_data_np.isfinite(values).all() or (values < 0).any() or (not an_4mu_loose_followup_data_np.array_equal(values, an_4mu_loose_followup_data_np.rint(values))) or (not an_4mu_loose_followup_data_np.array_equal(values, variances)):
                raise AssertionError('Selected Data must be integer counts with variance=count.')
            old = totals[key]
            totals[key] = (old[0] + float(values.sum()), old[1] + float(variances.sum()))
        del loaded, payload, histogram
        an_4mu_loose_followup_data_gc.collect()
        if index % 20 == 0 or index == len(paths):
            print(f'07 follow-up gated VR Data {index}/{len(paths)}', flush=True)
    after = [an_4mu_loose_followup_data_report.common.candidate_input_record(p, '07 direct-gated 4mu VR Data') for p in paths]
    if records != after:
        raise AssertionError('Original Data inputs changed during the follow-up pass.')
    rows = []
    for point in points.to_dict('records'):
        allowed = bool(point['mc_gate_pass'])
        stats = dict.fromkeys(an_4mu_loose_followup_data_report.STAT_FIELDS, an_4mu_loose_followup_data_np.nan)
        stats['closure_computable'] = False
        if allowed:
            observed = [totals[logical[point['point_id'], r]][0] for r in an_4mu_loose_followup_data_report.REGIONS]
            stats = an_4mu_loose_followup_data_report._statistics(observed, observed)
        identity = {k: point[k] for k in ('point_id', 'scope', 'plane', 'mass_low', 'mass_high', 'scan_axis', 'scan_value', 'a_iso', 'b_iso', 'a_phi', 'c_phi', 'mc_gate_pass')}
        rows.append(dict(identity, **stats, source='DATA', display_allowed=allowed, original_data_queried=allowed, nominal_DATA_A_evaluated=False, reason='ALL120_MODEL_OR_PASSED' if allowed else 'MC_GATE_FAILED'))
    frame = an_4mu_loose_followup_data_pd.DataFrame(rows)
    an_4mu_loose_followup_data__validate_data(frame, points)
    frame.to_csv(table_path, index=False)
    metadata = dict(fingerprint=fingerprint, cache_reused=False, data_inputs=records, table_sha256=an_4mu_loose_followup_data_report.common._comparison_hash(table_path), original_DATA_files_opened=len(paths), unique_physical_rectangles=len(physical), logical_queries=len(logical), pre_data_freeze=str(freeze_path), nominal_DD_queries=0, nominal_DATA_A_evaluated=False, full_DATA_values_array_created=False, original_data_hashes_unchanged=True)
    cache_path.write_text(an_4mu_loose_followup_data_json.dumps(metadata, ensure_ascii=False, indent=2) + '\n')
    return (frame, metadata)

def an_4mu_loose_followup_data__validate_geometry(point):
    expected = an_4mu_loose_followup_data_SCOPES.get(point['scope'])
    if expected != (point['plane'], point['mass_low'], point['mass_high']):
        raise AssertionError('Only the five declared VR mass windows are allowed.')
    if point['scan_axis'] == 'common_iso':
        valid = point['scan_value'] in an_4mu_loose_followup_data_report.COMMON_ISO_GRID and point['a_iso'] == point['b_iso'] == point['scan_value'] and (point['a_phi'] == point['c_phi'] == 2.0)
    elif point['scan_axis'] == 'common_phi':
        valid = point['scan_value'] in an_4mu_loose_followup_data_report.COMMON_PHI_GRID and point['a_phi'] == point['c_phi'] == point['scan_value'] and (point['a_iso'] == point['b_iso'] == 0.3)
    else:
        valid = point['scan_axis'] == 'baseline' and all((point[k] == v for k, v in an_4mu_loose_followup_data_report.SPEC.items()))
    if not valid:
        raise AssertionError('Only declared native common-boundary points may be queried.')

def an_4mu_loose_followup_data__selection(edges, point, region):
    an_4mu_loose_followup_data__validate_geometry(point)
    if not point['mc_gate_pass'] or region not in an_4mu_loose_followup_data_report.REGIONS:
        raise AssertionError('Blocked points must never access Data storage.')
    selected = an_4mu_loose_followup_data_report._rectangle(edges, point, point['plane'], point['mass_low'], point['mass_high'], region)
    an_4mu_loose_followup_data_report.data_api._assert_protected_slice(edges, selected, 3)
    return selected

def an_4mu_loose_followup_data__validate_data(frame, points):
    if len(frame) != len(points) or frame.point_id.duplicated().any():
        raise AssertionError('Require one Data decision per MC scan point.')
    expected = points.set_index('point_id').mc_gate_pass
    if not frame.display_allowed.to_numpy().tolist() == frame.point_id.map(expected).to_numpy().tolist():
        raise AssertionError('Data visibility must equal the pre-frozen individual-model gate.')
    hidden = frame.loc[~frame.display_allowed]
    if not hidden[list('ABCD') + ['pred', 'kappa']].isna().all().all():
        raise AssertionError('Blocked windows must remain NaN; never reconstruct from differences.')
    shown = frame.loc[frame.display_allowed]
    if not an_4mu_loose_followup_data_np.array_equal(shown[list('ABCD')].to_numpy(), an_4mu_loose_followup_data_np.rint(shown[list('ABCD')].to_numpy())):
        raise AssertionError('VR observations must remain integer counts.')
    if frame.plane.eq('DD').any() or frame.nominal_DATA_A_evaluated.any():
        raise AssertionError('No nominal DD Data are read by this follow-up.')
# END AN MODULE: abcd_4mu_loose_followup_data

# BEGIN AN MODULE: abcd_an_4mu
'4μ AN MC calculations and primary VR observations that pass the direct gate.'
from pathlib import Path as an_4mu_Path
import ast as an_4mu_ast
import gc as an_4mu_gc
import hashlib as an_4mu_hashlib
import json as an_4mu_json
import pickle as an_4mu_pickle
import sys as an_4mu_sys
import numpy as an_4mu_np
import pandas as an_4mu_pd
from threadpoolctl import threadpool_limits as an_4mu_threadpool_limits
an_4mu_SIDM_DIR = an_4mu_Path(__file__).resolve().parents[2]
an_4mu_FINALIZE_DIR = _an_4mu_reference_dir()
for an_4mu_folder in (an_4mu_SIDM_DIR.parent, an_4mu_Path(__file__).resolve().parent):
    if str(an_4mu_folder) not in an_4mu_sys.path:
        an_4mu_sys.path.insert(0, str(an_4mu_folder))
an_4mu_common = _an_module('abcd_an_common')
an_4mu_legacy_mc = _an_get('abcd_an_common', 'abcd_4mu_final_mc')
an_4mu_public_data = _an_get('abcd_an_common', 'abcd_4mu_final_data')
an_4mu_statistics_from_regions = _an_get('abcd_an_common', 'finalize_sideband_tradeoff_statistics_from_regions')
an_4mu_STATES = ('PP', 'PD', 'DP', 'DD')
an_4mu_MASS_EDGES = an_4mu_np.array([0.0, 50.0, 100.0, 150.0, 200.0, 300.0, 400.0, 600.0, 800.0, 1000.0, 1500.0, 2500.0, an_4mu_np.inf])
an_4mu_PARTNER_ISO = (0.2, 0.25, 0.3, 0.4, 0.5, 0.75, 1.0, 2.0, 5.0)
an_4mu_ISO_SCAN = (0.2, 0.25, 0.3, 0.4, 0.5)
an_4mu_PHI_SCAN = (0.5, 1.0, 1.5, 2.0, 2.2, 2.4, 2.6, 2.7, 2.8)
an_4mu_DEFAULT_SPEC = dict(a_iso=0.4, a_phi=2.0, b_iso=0.4, c_phi=2.0)
an_4mu_HIT_MARGINAL_SPEC = dict(a_iso=0.4, a_phi=2.0, partner_iso_high=0.5)
an_4mu_CACHE_VERSION = 2

def an_4mu_load_fourmu_inputs(notebook_dir):
    """Read only MC; share one native/partner cache between notebooks 03 and 04."""
    notebook_dir = an_4mu_Path(notebook_dir).resolve()
    config = _an_4mu_settings()
    if (config['topology'], config['current_hist'], config['partner_iso_low'], config['partner_iso_high']) != ('4mu', 'abcd6d_4mu', 0.0, 0.5):
        raise AssertionError('Retain the existing 4μ channel and subleading isolation selection.')
    config['signal_dir'] = an_4mu_Path(config['signal_dir'])
    backgrounds = sorted(an_4mu_Path(config['bkg_dir']).glob('*.coffea'))
    signals = an_4mu_common.candidate_signal_paths(config)
    if len(backgrounds) != 18:
        raise AssertionError('The 18 existing background MC samples are required.')
    jobs = [(p, '4mu background MC') for p in backgrounds]
    jobs += [(p, 'Generated hypothesis in reconstructed 4mu channel') for p in signals]
    records = [an_4mu_common.candidate_input_record(p, role) for p, role in jobs]
    fingerprint = an_4mu_hashlib.sha256(an_4mu_json.dumps(dict(version=an_4mu_CACHE_VERSION, inputs=records, projection_implementation=an_4mu__native_projection_signature(), common=_an_4mu_calculation_sha256()), sort_keys=True).encode()).hexdigest()
    cache = notebook_dir / '03_4MU_AN_outputs' / 'cache' / 'native_4mu.pkl'
    if cache.is_symlink():
        raise AssertionError('The 4μ cache must be a regular file.')
    if cache.is_file():
        with cache.open('rb') as handle:
            saved = an_4mu_pickle.load(handle)
        if saved.get('fingerprint') == fingerprint:
            inputs = saved['inputs']
            inputs['metadata'].update(cache_reused=True, original_MC_files_opened=0, notebook_dir=str(notebook_dir))
            an_4mu__validate_native(inputs)
            return inputs
    native_b = {(state, low, high): None for state in an_4mu_STATES for low, high in zip(an_4mu_MASS_EDGES[:-1], an_4mu_MASS_EDGES[1:])}
    native_s = {key: {} for key in native_b}
    partner_b = {(state, mass, iso): None for state in an_4mu_STATES for mass in ('nominal', 'intermediate', 'extended') for iso in an_4mu_PARTNER_ISO}
    partner_s = {key: {} for key in partner_b}
    normalization = []
    hit_rows = []
    for index, (path, role) in enumerate(jobs, 1):
        background = role == '4mu background MC'
        loaded, payload = an_4mu_common._comparison_payload(path, 'sixd')
        w, v, edges = an_4mu_common._comparison_current_cube(payload, path, config)
        split = an_4mu_common._comparison_split
        normalization.append(dict(sample=path.stem, source=role, lumi_pb=59830.0, production_normalization_reused=True, scaled_sum_weights=an_4mu__metadata_scalar(payload.get('metadata', {}).get('scaled_sum_weights'))))
        for state in an_4mu_STATES:
            d0 = slice(split(edges['disp0'], 2.5), None) if state[0] == 'P' else slice(None, split(edges['disp0'], 2.5))
            d1 = slice(split(edges['disp1'], 2.5), None) if state[1] == 'P' else slice(None, split(edges['disp1'], 2.5))
            four = [a[slice(None), slice(None), d0, d1, slice(None), slice(None)].sum(axis=(2, 3)) for a in (w, v)]
            start, stop = (split(edges['iso1'], 0.0), split(edges['iso1'], 0.5))
            reduced = [a[:, start:stop, :, :].sum(axis=1) for a in four]
            for low, high in zip(an_4mu_MASS_EDGES[:-1], an_4mu_MASS_EDGES[1:]):
                lo = split(edges['ljlj_mass'], low)
                hi = None if an_4mu_np.isinf(high) else split(edges['ljlj_mass'], high)
                plane = an_4mu_common._comparison_plane(*[a[:, :, lo:hi].sum(axis=2) for a in reduced], edges['iso0'], edges['abs_dphi'])
                an_4mu__store_plane(native_b, native_s, (state, low, high), plane, path.stem, background)
            for mass, high in (('nominal', None), ('intermediate', 300.0), ('extended', 400.0)):
                lo = split(edges['ljlj_mass'], 150.0)
                hi = None if high is None else split(edges['ljlj_mass'], high)
                for iso in an_4mu_PARTNER_ISO:
                    end = split(edges['iso1'], iso)
                    plane = an_4mu_common._comparison_plane(*[a[:, start:end, :, lo:hi].sum(axis=(1, 3)) for a in four], edges['iso0'], edges['abs_dphi'])
                    an_4mu__store_plane(partner_b, partner_s, (state, mass, iso), plane, path.stem, background)
            del four, reduced
        for leading in ('P', 'D'):
            d0 = slice(split(edges['disp0'], 2.5), None) if leading == 'P' else slice(None, split(edges['disp0'], 2.5))
            for mass, high in (('nominal', None), ('intermediate', 300.0), ('extended', 400.0)):
                selection = (slice(split(edges['iso0'], 0.0), split(edges['iso0'], an_4mu_HIT_MARGINAL_SPEC['a_iso'])), slice(split(edges['iso1'], 0.0), split(edges['iso1'], 0.5)), d0, slice(None), slice(split(edges['abs_dphi'], an_4mu_HIT_MARGINAL_SPEC['a_phi']), None), slice(split(edges['ljlj_mass'], 150.0), None if high is None else split(edges['ljlj_mass'], high)))
                hits = [a[selection].sum(axis=(0, 1, 2, 4, 5)) for a in (w, v)]
                bounds = an_4mu_np.r_[-an_4mu_np.inf, edges['disp1'], an_4mu_np.inf]
                for ibin, (value, variance) in enumerate(zip(*hits)):
                    hit_rows.append(dict(source='Background MC' if background else 'Signal MC', sample='Total background' if background else path.stem, leading_state=leading, mass_slice=mass, mass_low=150.0, mass_high=an_4mu_np.inf if high is None else high, disp1_bin=ibin, disp1_low=bounds[ibin], disp1_high=bounds[ibin + 1], value=float(value), variance=float(variance)))
        del loaded, payload, w, v
        an_4mu_gc.collect()
        if index % 20 == 0 or index == len(jobs):
            print(f'4μ native/partner MC {index}/{len(jobs)}', flush=True)
    inputs = dict(config=config, native_backgrounds=native_b, native_signals=native_s, native_mass_edges=an_4mu_MASS_EDGES.copy(), partner_backgrounds=partner_b, partner_signals=partner_s, input_records=records, normalization=normalization, hit_marginals=an_4mu_pd.DataFrame(hit_rows).groupby(['source', 'sample', 'leading_state', 'mass_slice', 'mass_low', 'mass_high', 'disp1_bin', 'disp1_low', 'disp1_high'], dropna=False, as_index=False)[['value', 'variance']].sum(), metadata=dict(source_fingerprint=fingerprint, cache_reused=False, original_MC_files_opened=138, generation_MC_files_opened=138, original_DATA_files_opened=0, nominal_DATA_A_evaluated=False, nominal_DATA_BCD_evaluated=False, signal_hypotheses=120, matching_4Mu_hypotheses=60, lj_order='leading mu-LJ first, subleading mu-LJ second', displacement_thresholds=(2.5, 2.5), partner_isolation=(0.0, 0.5), notebook_dir=str(notebook_dir), hit_marginal_spec=an_4mu_HIT_MARGINAL_SPEC, raw_selected_entries_available=False, unchanged_production_normalization=True))
    an_4mu__validate_native(inputs)
    if records != [an_4mu_common.candidate_input_record(p, role) for p, role in jobs]:
        raise AssertionError('The original inputs changed during the 4μ MC calculation.')
    cache.parent.mkdir(parents=True, exist_ok=True)
    with cache.open('wb') as handle:
        an_4mu_pickle.dump(dict(fingerprint=fingerprint, inputs=inputs), handle, protocol=an_4mu_pickle.HIGHEST_PROTOCOL)
    return inputs

def an_4mu_make_fourmu_tables(inputs, spec=None, extended=False, primary_windows=None, notebook_dir=None):
    """Calculate an explicit WP and the actual primary VR mass selections."""
    spec = dict(an_4mu_DEFAULT_SPEC if spec is None else spec)
    an_4mu__validate_spec(spec)
    scopes = {'nominal_DD': dict(plane='DD', mass_low=150.0, mass_high=an_4mu_np.inf, mass_slice='nominal')}
    windows = {state: (150.0, 300.0) for state in an_4mu_STATES[:3]}
    if primary_windows is not None:
        for state, bounds in primary_windows.items():
            if state not in an_4mu_STATES[:3] or len(bounds) != 2 or tuple(map(float, bounds)) not in ((150.0, 300.0), (150.0, 400.0)):
                raise ValueError('Specify the primary PP/PD/DP VRs as [150,300) or [150,400).')
            windows[state] = tuple(map(float, bounds))
    common_highs = {bounds[1] for bounds in windows.values()}
    dd_high = next(iter(common_highs)) if len(common_highs) == 1 else 300.0
    for state in an_4mu_STATES:
        low, high = windows.get(state, (150.0, dd_high))
        scopes['intermediate_' + state] = dict(plane=state, mass_low=low, mass_high=high, mass_slice='intermediate')
    for state in an_4mu_STATES[:3]:
        scopes['low_' + state] = dict(plane=state, mass_low=0.0, mass_high=150.0, mass_slice='low')
        scopes['all_' + state] = dict(plane=state, mass_low=0.0, mass_high=an_4mu_np.inf, mass_slice='all')
    backgrounds, signals, regional, individual, closure = ({}, {}, [], [], [])
    for scope, definition in scopes.items():
        bg, sg = an_4mu__window_planes(inputs, definition['plane'], definition['mass_low'], definition['mass_high'])
        backgrounds[scope], signals[scope] = (bg, sg)
        identity = dict(scope=scope, **definition, **spec)
        rows, models, stat = an_4mu__evaluate(bg, sg, spec, identity, keep_models=True)
        regional.extend(rows)
        individual.extend(models)
        closure.append(stat)
    region_frame, signal_frame = (an_4mu_pd.DataFrame(regional), an_4mu_pd.DataFrame(individual))
    closure_frame = an_4mu_pd.DataFrame(closure)
    boundary, boundary_regions, boundary_signals = an_4mu__boundary_scan(backgrounds['nominal_DD'], signals['nominal_DD'], spec)
    with an_4mu_threadpool_limits(limits=1, user_api='blas'):
        data, long_data, data_scan, sources, public_checks = an_4mu__public_observations(backgrounds, signals, scopes, spec)
    run_fourmu_primary_data = _an_get('abcd_an_4mu_mass', 'run_fourmu_primary_data')
    directory = an_4mu_Path(notebook_dir or inputs['metadata'].get('notebook_dir', an_4mu_Path(__file__).parent))
    primary = run_fourmu_primary_data(inputs, spec, directory, windows)
    replaced_scopes = set(primary['tables']['vr_data_yields'].scope)
    data = [row for row in data if row['scope'] not in replaced_scopes]
    data += primary['tables']['vr_data_yields'].to_dict('records')
    long_data = [row for row in long_data if row['scope'] not in replaced_scopes]
    long_data += primary['tables']['vr_data_regions'].to_dict('records')
    data_scan = primary['tables']['vr_data_scan'].to_dict('records')
    validation = list(public_checks)
    validation.extend(primary['tables']['primary_data_validation'].to_dict('records'))
    validation.extend(an_4mu__legacy_regression(region_frame, data, spec))
    tables = dict(mc_regions=region_frame, mc_signal_regions=signal_frame, mc_closure=closure_frame, vr_data_yields=an_4mu_pd.DataFrame(data), vr_data_regions=an_4mu_pd.DataFrame(long_data), vr_data_scan=an_4mu_pd.DataFrame(data_scan), boundary_scan=an_4mu_pd.DataFrame(boundary), boundary_region_gate=an_4mu_pd.DataFrame(boundary_regions), boundary_signal_regions=an_4mu_pd.DataFrame(boundary_signals), reference_models=an_4mu__reference_models(signal_frame, region_frame), nominal_signal_inputs=signal_frame.loc[signal_frame.scope.eq('nominal_DD')].copy(), input_manifest=an_4mu_pd.DataFrame(inputs['input_records']), input_normalization=an_4mu_pd.DataFrame(inputs.get('normalization', [])), public_data_sources=an_4mu_pd.DataFrame(sources), validation=an_4mu_pd.DataFrame(validation))
    bin_path = an_4mu_FINALIZE_DIR / '10_4mu_final_check_outputs' / 'tables' / 'data_bins.csv'
    public_bins = an_4mu_pd.read_csv(bin_path, float_precision='round_trip')
    tables['data_bins'] = primary['tables']['data_bins']
    tables['primary_data_validation'] = primary['tables']['primary_data_validation']
    tables['primary_data_input_manifest'] = primary['tables']['primary_data_input_manifest']
    tables['primary_data_release'] = primary['tables']['primary_data_release']
    tables['public_data_sources'] = an_4mu_pd.concat([tables['public_data_sources'], an_4mu_pd.DataFrame([an_4mu_common.candidate_input_record(bin_path, 'Previously published 4mu per-bin gated VR Data')])], ignore_index=True)
    partner = []
    primary_inputs = an_4mu_primary_partner_inputs(inputs, windows)
    for (state, mass, iso), bg in primary_inputs['partner_backgrounds'].items():
        identity = dict(scope=mass + '_' + state, plane=state, mass_slice=mass, partner_iso_high=iso, mass_low=150.0, mass_high=dd_high if mass == 'intermediate' else an_4mu_np.inf, **spec)
        rows, _, _ = an_4mu__evaluate(bg, primary_inputs['partner_signals'][state, mass, iso], spec, identity)
        partner.extend(rows)
    tables['partner_isolation_regions'] = an_4mu_pd.DataFrame(partner)
    hit_available = an_4mu_np.isclose(spec['a_iso'], an_4mu_HIT_MARGINAL_SPEC['a_iso']) and an_4mu_np.isclose(spec['a_phi'], an_4mu_HIT_MARGINAL_SPEC['a_phi'])
    if hit_available:
        hit = inputs['hit_marginals'].copy()
        desired = 'extended' if dd_high == 400.0 else 'intermediate'
        hit = hit.loc[hit.mass_slice.isin(['nominal', desired])].copy()
        hit['source_mass_slice'] = hit.mass_slice
        hit.loc[hit.mass_slice.eq(desired), 'mass_slice'] = 'intermediate'
        hit['error'] = an_4mu_np.sqrt(hit.variance)
        hit['matching_4Mu'] = hit['sample'].str.startswith('4Mu_')
        tables['subleading_hit_marginals'] = hit
    else:
        tables['subleading_hit_marginals'] = an_4mu_pd.DataFrame()
    if extended:
        mass_window_rows, gates = ([], [])
        for state in an_4mu_STATES[:3]:
            for index, low in enumerate(an_4mu_MASS_EDGES[:-1]):
                for high in an_4mu_MASS_EDGES[index + 1:]:
                    bg, sg = an_4mu__window_planes(inputs, state, low, high)
                    identity = dict(plane=state, mass_low=low, mass_high=high, scope=f'mass_{state}_{low:g}_{high:g}', **spec)
                    rows, _, stat = an_4mu__evaluate(bg, sg, spec, identity)
                    stat['data_gate_pass'] = stat['purity_pass_ABCD']
                    stat['max_S_B_ABCD'] = stat['max_S_B_ABCD']
                    mass_window_rows.append(stat)
                    gates.extend(rows)
        tables['mass_windows'] = an_4mu_pd.DataFrame(mass_window_rows)
        tables['mass_window_region_gate'] = an_4mu_pd.DataFrame(gates)
    if not tables['validation'].passed.all():
        raise AssertionError('The 4μ AN numerical validation failed.')
    return dict(config=inputs['config'], tables=tables, backgrounds=backgrounds, signals=signals, inputs=inputs, primary_inputs=primary_inputs, scopes=scopes, metadata=dict(spec=spec, extended=extended, primary_windows=primary_windows, original_DATA_files_opened=primary['metadata']['original_DATA_files_opened'], original_DATA_files_hashed=primary['metadata']['original_DATA_files_hashed'], nominal_DATA_A_evaluated=False, nominal_DATA_BCD_evaluated=False, new_DATA_queries=primary['metadata']['new_DATA_queries'], public_only=False, primary_Data=primary['metadata'], primary_windows_actual=windows, hit_marginals_available=hit_available, hit_marginals_unavailable_reason='' if hit_available else 'Cached A marginal requires I0<0.4 and |dphi|>=2.0', selected_nominal_method=None, working_point_role='User-specified WP; nominal contamination remains a separate diagnostic', source_fingerprint=inputs['metadata']['source_fingerprint'], all_validation_passed=True))

def an_4mu__metadata_scalar(value):
    if isinstance(value, (set, list, tuple)):
        return float(next(iter(value))) if len(value) == 1 else an_4mu_np.nan
    try:
        return float(value)
    except (TypeError, ValueError):
        return an_4mu_np.nan

def an_4mu__store_plane(backgrounds, signals, key, plane, sample, background):
    if background:
        backgrounds[key] = an_4mu_common.add_candidate(backgrounds[key], plane, an_4mu_common._comparison_group(sample))
    else:
        signals[key][sample] = plane

def an_4mu__sum_planes(planes):
    result = an_4mu_common._comparison_plane(sum((p['values'] for p in planes)), sum((p['variances'] for p in planes)), planes[0]['xedges'], planes[0]['yedges'])
    components = sorted(set().union(*(p.get('components', {}) for p in planes)))
    if components:
        result['components'] = {key: an_4mu_common._comparison_plane(sum((p['components'][key]['values'] for p in planes if key in p.get('components', {}))), sum((p['components'][key]['variances'] for p in planes if key in p.get('components', {}))), result['xedges'], result['yedges']) for key in components}
    return result

def an_4mu__window_planes(inputs, state, low, high):
    if state not in an_4mu_STATES or low not in an_4mu_MASS_EDGES or high not in an_4mu_MASS_EDGES or (low >= high):
        raise ValueError('Mass windows use stored native edges and explicit displacement states.')
    keys = [(state, lo, hi) for lo, hi in zip(an_4mu_MASS_EDGES[:-1], an_4mu_MASS_EDGES[1:]) if lo >= low and hi <= high]
    bg = an_4mu__sum_planes([inputs['native_backgrounds'][key] for key in keys])
    models = sorted(inputs['native_signals'][keys[0]])
    sg = {sample: an_4mu__sum_planes([inputs['native_signals'][key][sample] for key in keys]) for sample in models}
    return (bg, sg)

def an_4mu__validate_native(inputs):
    if len(inputs['native_backgrounds']) != 48 or len(inputs['partner_backgrounds']) != 108:
        raise AssertionError('Expected 4 states × 12 native mass bins and 4 states × 3 mass windows × 9 partner cuts.')
    if any((len(models) != 120 for models in inputs['native_signals'].values())):
        raise AssertionError('Every native bin requires 120 individual signal models.')
    for state in an_4mu_STATES:
        for mass, high in (('nominal', an_4mu_np.inf), ('intermediate', 300.0), ('extended', 400.0)):
            bg, sg = an_4mu__window_planes(inputs, state, 150.0, high)
            reference = inputs['partner_backgrounds'][state, mass, 0.5]
            for field in ('values', 'variances'):
                an_4mu_np.testing.assert_allclose(bg[field], reference[field], rtol=1e-10, atol=1e-10)
            for sample, plane in sg.items():
                for field in ('values', 'variances'):
                    an_4mu_np.testing.assert_allclose(plane[field], inputs['partner_signals'][state, mass, 0.5][sample][field], rtol=1e-10, atol=1e-10)
    hit = inputs['hit_marginals']
    if not an_4mu_np.isfinite(hit[['value', 'variance']]).all().all() or hit.variance.lt(0).any():
        raise AssertionError('Pixel-hit marginal moments must be finite and their variances nonnegative.')

def an_4mu__validate_spec(spec):
    if set(spec) != set(an_4mu_DEFAULT_SPEC) or not an_4mu_np.isfinite(list(spec.values())).all():
        raise ValueError('Four finite boundaries are required: a_iso, a_phi, b_iso and c_phi.')
    if spec['b_iso'] < spec['a_iso'] or spec['c_phi'] > spec['a_phi']:
        raise ValueError('ABCD boundaries must satisfy b_iso>=a_iso and c_phi<=a_phi.')
    if not all((value in (0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.75, 1.0, 2.0, 5.0) for value in (spec['a_iso'], spec['b_iso']))):
        raise ValueError('Use stored bin edges for isolation.')
    if not all((value in (0.0, *an_4mu_PHI_SCAN, 2.9, 3.0, 3.05, 3.1, an_4mu_np.pi) for value in (spec['a_phi'], spec['c_phi']))):
        raise ValueError('Use stored bin edges for Δφ.')

def an_4mu__parameters(sample):
    return an_4mu_legacy_mc._parameters(sample)

def an_4mu__evaluate(bg, sg, spec, identity, keep_models=False):
    models = sorted(sg)
    if len(models) != 120:
        raise AssertionError('Each selection must preserve 120 individual signal hypotheses.')
    masks = an_4mu_np.asarray([an_4mu_legacy_mc.candidate_masks(bg, spec)[r] for r in 'ABCD'], float)
    b = an_4mu_np.einsum('rxy,xy->r', masks, bg['values'])
    vb = an_4mu_np.einsum('rxy,xy->r', masks, bg['variances'])
    s = an_4mu_np.einsum('rxy,mxy->mr', masks, an_4mu_np.asarray([sg[name]['values'] for name in models]))
    vs = an_4mu_np.einsum('rxy,mxy->mr', masks, an_4mu_np.asarray([sg[name]['variances'] for name in models]))
    rows, individual = ([], [])
    for index, region in enumerate('ABCD'):
        valid = bool(an_4mu_np.isfinite([b[index], vb[index]]).all() and b[index] > 1e-08 and (vb[index] >= 0) and an_4mu_np.isfinite(s[:, index]).all() and (s[:, index] >= 0).all() and an_4mu_np.isfinite(vs[:, index]).all() and (vs[:, index] >= 0).all())
        worst = int(an_4mu_np.argmax(s[:, index]))
        maximum = float(s[worst, index] / b[index]) if valid else an_4mu_np.nan
        rows.append(dict(identity, source='MC', region=region, background=b[index], var_background=vb[index], background_error=an_4mu_np.sqrt(vb[index]), neff_background=b[index] ** 2 / vb[index] if vb[index] > 0 else an_4mu_np.nan, signal_max=s[worst, index], var_signal_max=vs[worst, index], signal_error=an_4mu_np.sqrt(vs[worst, index]), neff_signal_max=s[worst, index] ** 2 / vs[worst, index] if vs[worst, index] > 0 else an_4mu_np.nan, max_S_B=maximum, worst_sample=models[worst], signal_hypotheses=120, max_S_B_error=an_4mu_np.sqrt(vs[worst, index] / b[index] ** 2 + s[worst, index] ** 2 * vb[index] / b[index] ** 4) if valid else an_4mu_np.nan, valid_background=valid, purity_pass=bool(valid and maximum < 0.1)))
        if keep_models:
            for mi, model in enumerate(models):
                individual.append(dict(identity, sample=model, **an_4mu__parameters(model), region=region, S=s[mi, index], var_S=vs[mi, index], S_error=an_4mu_np.sqrt(vs[mi, index]), neff_S=s[mi, index] ** 2 / vs[mi, index] if vs[mi, index] > 0 else an_4mu_np.nan, B=b[index], var_B=vb[index], B_error=an_4mu_np.sqrt(vb[index]), S_B=s[mi, index] / b[index] if valid else an_4mu_np.nan, S_B_error=an_4mu_np.sqrt(vs[mi, index] / b[index] ** 2 + s[mi, index] ** 2 * vb[index] / b[index] ** 4) if valid else an_4mu_np.nan))
    stat = dict(identity, source='MC', **an_4mu_statistics_from_regions(dict(zip('ABCD', b)), dict(zip('ABCD', vb))))
    for label, selected in (('BCD', rows[1:]), ('ABCD', rows)):
        valid = all((r['valid_background'] for r in selected))
        worst = max(selected, key=lambda row: row['max_S_B']) if valid else next((r for r in selected if not r['valid_background']))
        stat.update({f'purity_pass_{label}': all((r['purity_pass'] for r in selected)), f'max_S_B_{label}': worst['max_S_B'], f'worst_{label}_region': worst['region'], f'worst_{label}_sample': worst['worst_sample']})
    return (rows, individual, stat)

def an_4mu__boundary_scan(bg, sg, spec):
    scan, gates, individual = ([], [], [])
    candidates = [('loose', dict(a_iso=iso, b_iso=iso, a_phi=phi, c_phi=phi)) for iso in an_4mu_ISO_SCAN for phi in an_4mu_PHI_SCAN]
    candidates += [('buffer', dict(spec, b_iso=iso, c_phi=phi)) for iso in an_4mu_ISO_SCAN for phi in an_4mu_PHI_SCAN if iso >= spec['a_iso'] and phi <= spec['a_phi']]
    for strategy, choice in candidates:
        identity = dict(scope='nominal_DD', plane='DD', mass_low=150.0, mass_high=an_4mu_np.inf, strategy=strategy, candidate_id=f"{strategy}_{choice['a_iso']:g}_{choice['a_phi']:g}_{choice['b_iso']:g}_{choice['c_phi']:g}", **choice)
        rows, models, stat = an_4mu__evaluate(bg, sg, choice, identity, keep_models=True)
        scan.append(stat)
        gates.extend(rows)
        individual.extend(models)
    return (scan, gates, individual)

def an_4mu__public_observations(backgrounds, signals, scopes, spec):
    public, sources, checks = an_4mu_public_data._public_inputs(an_4mu_FINALIZE_DIR)
    bases = {}
    for scope in public:
        if scope not in backgrounds:
            continue
        definition = scopes[scope]
        if scope.startswith('intermediate_') and (definition['mass_low'], definition['mass_high']) != (150.0, 300.0):
            continue
        atoms = an_4mu_public_data._atoms(backgrounds[scope])
        masks, counts, _ = an_4mu_public_data._public_masks(public[scope], atoms)
        basis, response, _ = an_4mu_public_data._basis(masks, counts, width=len(atoms))
        bases[scope] = (atoms, basis, response)
    rows, long, scans = ([], [], [])
    for scope, definition in scopes.items():
        if scope == 'nominal_DD' or definition['plane'] == 'DD':
            continue
        row = an_4mu__public_row(scope, definition, spec, backgrounds[scope], signals[scope], bases)
        rows.append(row)
        for region in 'ABCD':
            long.append(dict(row, region=region, value=row[region], variance=row['var_' + region], error=row[region + '_error']))
    for state in an_4mu_STATES[:3]:
        scope = 'intermediate_' + state
        definition = scopes[scope]
        for axis, values in (('a_iso', an_4mu_ISO_SCAN), ('a_phi', an_4mu_PHI_SCAN), ('b_iso', an_4mu_ISO_SCAN), ('c_phi', an_4mu_PHI_SCAN)):
            for value in values:
                choice = dict(spec, **{axis: value})
                if axis == 'a_iso':
                    choice['b_iso'] = value
                if axis == 'a_phi':
                    choice['c_phi'] = value
                if choice['b_iso'] < choice['a_iso'] or choice['c_phi'] > choice['a_phi']:
                    continue
                row = an_4mu__public_row(scope, definition, choice, backgrounds[scope], signals[scope], bases)
                scans.append(dict(row, scan_axis=axis, scan_value=value, strategy='loose' if axis.startswith('a_') else 'buffer'))
    checks.extend([dict(scope='Data protection', check='No nominal DD Data rows are selected; primary direct-gated reads are audited separately', passed=True), dict(scope='Data uncertainty', check='Observed-A and BCD-prediction ratio errors are stored separately', passed=True)])
    return (rows, long, scans, sources, checks)

def an_4mu__public_row(scope, definition, spec, bg, sg, bases):
    gates, _, stat = an_4mu__evaluate(bg, sg, spec, {})
    passed = stat['purity_pass_ABCD']
    values = {}
    if passed and scope in bases:
        atoms, basis, response = bases[scope]
        for region in 'ABCD':
            mask = an_4mu_public_data._rectangle(atoms, *an_4mu_public_data._bounds(spec, region)).astype(float)
            coefficient = basis.T @ mask
            if an_4mu_np.max(an_4mu_np.abs(mask - basis @ coefficient), initial=0.0) < 1e-08:
                value = float(coefficient @ response)
                if value < -1e-06 or not an_4mu_np.isclose(value, round(value), atol=1e-06):
                    raise AssertionError('Previously released row-space counts must be nonnegative integers.')
                values[region] = float(round(value))
    available = passed and len(values) == 4
    statistics = an_4mu_public_data._statistics(values) if available else an_4mu_public_data._blank_statistics()
    row = dict(scope=scope, **definition, **spec, source='DATA', mc_gate_pass=passed, display_allowed=available, max_S_B=stat['max_S_B_ABCD'], original_data_queried=False, new_public_linear_functionals=0, reason='EXACT_PUBLIC_ROW_SPACE_REUSE' if available else 'MC_GATE_FAILED' if not passed else 'NO_EXISTING_SAME_SCOPE_PUBLIC_COUNTS', **statistics)
    pred, error = (row.get('pred', an_4mu_np.nan), row.get('pred_error', an_4mu_np.nan))
    a = row.get('A', an_4mu_np.nan)
    valid = an_4mu_np.isfinite([pred, error, a]).all() and pred > 0
    row.update(ratio_obs_error=an_4mu_np.sqrt(a) / pred if valid else an_4mu_np.nan, ratio_prediction_error=a * error / pred ** 2 if valid else an_4mu_np.nan, ratio_total_error=row.get('kappa_error', an_4mu_np.nan), difference_error=an_4mu_np.sqrt(a + error ** 2) if valid else an_4mu_np.nan, prediction_relative_error=error / pred if valid else an_4mu_np.nan)
    for region in 'ABCD':
        row.setdefault(region, an_4mu_np.nan)
        row.setdefault('var_' + region, an_4mu_np.nan)
        row.setdefault(region + '_error', an_4mu_np.nan)
    return row

def an_4mu__legacy_regression(regions, data, spec):
    checks = []
    old = an_4mu_pd.read_csv(an_4mu_FINALIZE_DIR / '10_4mu_final_check_outputs' / 'tables' / 'mc_regions.csv', float_precision='round_trip')
    matched = old.loc[an_4mu_np.isclose(old.a_iso, spec['a_iso']) & an_4mu_np.isclose(old.a_phi, spec['a_phi']) & an_4mu_np.isclose(old.b_iso, spec['b_iso']) & an_4mu_np.isclose(old.c_phi, spec['c_phi'])]
    for row in regions.itertuples():
        prior = matched.loc[matched.scope.eq(row.scope) & matched.region.eq(row.region) & matched.mass_low.eq(row.mass_low)]
        prior = prior.loc[prior.mass_high.isna() | an_4mu_np.isinf(prior.mass_high)] if an_4mu_np.isinf(row.mass_high) else prior.loc[prior.mass_high.eq(row.mass_high)]
        if len(prior):
            an_4mu_np.testing.assert_allclose([row.background, row.var_background, row.max_S_B], prior[['background', 'var_background', 'max_S_B']].iloc[0].to_numpy(float), rtol=1e-09, atol=1e-09, equal_nan=True)
    checks.append(dict(scope='MC', check='Same-WP moments reproduce legacy10 cached scope/region results where available', passed=True))
    grid = an_4mu_pd.read_csv(an_4mu_FINALIZE_DIR / '04_4mu_VR2_summary_outputs' / 'grid.csv', float_precision='round_trip')
    for row in data:
        if row['scope'].startswith('intermediate_') and row['mass_low'] == 150.0 and (row['mass_high'] == 300.0) and row['display_allowed'] and (spec['a_iso'] == spec['b_iso']) and (spec['a_phi'] == spec['c_phi']):
            previous = grid.loc[grid.source.eq('DATA') & grid.approved.eq(True) & grid.plane.eq(row['plane']) & an_4mu_np.isclose(grid.tx, spec['a_iso']) & an_4mu_np.isclose(grid.ty, spec['a_phi'])]
            if len(previous):
                an_4mu_np.testing.assert_array_equal([row[r] for r in 'ABCD'], previous[list('ABCD')].iloc[0].to_numpy(float))
    checks.append(dict(scope='Public Data', check='Same-WP intermediate PP/PD/DP counts reproduce approved legacy04 grid', passed=True))
    return checks

def an_4mu__reference_models(signals, regions):
    central = signals.loc[signals.scope.eq('nominal_DD') & signals.region.eq('A') & signals.matching_decay]
    selected = [(central.sort_values(['S', 'sample'], ascending=[False, True]).iloc[0]['sample'], 'Maximum nominal A, matching 4Mu')]
    nominal = regions.loc[regions.scope.eq('nominal_DD') & regions.region.isin(list('BCD'))]
    worst = nominal.loc[an_4mu_np.isfinite(nominal.max_S_B)].sort_values('max_S_B', ascending=False)
    if len(worst):
        selected.append((worst.iloc[0].worst_sample, 'Worst nominal B/C/D over all 120 models'))
    for name, lifetime in [('Short lifetime', central.ctau_mm.min()), ('Long lifetime', central.ctau_mm.max())]:
        part = central.loc[central.ctau_mm.eq(lifetime)].sort_values(['S', 'sample'], ascending=[False, True])
        selected.append((part.iloc[0]['sample'], name))
    rows = []
    for sample in dict.fromkeys((sample for sample, _ in selected)):
        rows.append(dict(sample=sample, role='; '.join((role for model, role in selected if model == sample)), **an_4mu__parameters(sample)))
    return an_4mu_pd.DataFrame(rows)

def an_4mu__native_projection_signature():
    """Fingerprint only raw projection code, axes and fixed hit-marginal cuts."""
    tree = _an_logical_tree('abcd_an_4mu')
    function = next((node for node in tree.body if isinstance(node, an_4mu_ast.FunctionDef) and node.name == 'load_fourmu_inputs'))
    code, collecting = ([], False)
    for node in function.body:
        target = node.targets[0].id if isinstance(node, an_4mu_ast.Assign) and isinstance(node.targets[0], an_4mu_ast.Name) else ''
        if target == 'native_b':
            collecting = True
        if target == 'inputs':
            break
        if collecting:
            code.append(an_4mu_ast.dump(node, include_attributes=False))
    helpers = [an_4mu_ast.dump(node, include_attributes=False) for node in tree.body if isinstance(node, an_4mu_ast.FunctionDef) and node.name in ('_store_plane', '_metadata_scalar')]
    payload = dict(code=code, helpers=helpers, states=an_4mu_STATES, mass_edges=an_4mu_MASS_EDGES.tolist(), partner_iso=an_4mu_PARTNER_ISO, hit_marginal_spec=an_4mu_HIT_MARGINAL_SPEC)
    return an_4mu_hashlib.sha256(an_4mu_json.dumps(payload, sort_keys=True).encode()).hexdigest()

def an_4mu_primary_partner_inputs(inputs, windows):
    """Alias the actual common primary window for 01-style auxiliary renderers."""
    highs = {float(bounds[1]) for bounds in windows.values()}
    if len(highs) != 1 or next(iter(highs)) not in (300.0, 400.0):
        raise ValueError('The auxiliary partner study uses a common mass window of 150–300 or 150–400.')
    selected = 'extended' if next(iter(highs)) == 400.0 else 'intermediate'
    result = dict(inputs)
    for field in ('partner_backgrounds', 'partner_signals'):
        result[field] = {(state, name, iso): inputs[field][state, 'nominal' if name == 'nominal' else selected, iso] for state in an_4mu_STATES for name in ('nominal', 'intermediate') for iso in an_4mu_PARTNER_ISO}
    result['metadata'] = dict(inputs['metadata'], primary_windows=windows, primary_partner_source=selected)
    return result

def an_4mu_fourmu_binning_rectangles(plane, spec, scheme):
    """Return fixed regular-bin index rectangles; physical flow folding is separate."""
    x, y = (an_4mu_np.asarray(plane['xedges']), an_4mu_np.asarray(plane['yedges']))

    def index(edges, value):
        return an_4mu_common._comparison_split(edges, value) - 1
    if scheme == 'native':
        return [(i, i + 1, j, j + 1) for i in range(len(x) - 1) for j in range(len(y) - 1)]
    if scheme in ('coarse16', 'coarse32'):
        selected_x = [0.0, 0.2, 0.4, 0.5, 1.0, 2.0, 5.0] if scheme == 'coarse16' else [0.0, 0.1, 0.2, 0.25, 0.3, 0.4, 0.5, 0.75, 1.0, 2.0, 5.0]
        selected_x = sorted(set(selected_x + [spec['a_iso'], spec['b_iso']]))
        selected_y = sorted(set([0.0, 1.0, 2.0, 2.7, an_4mu_np.pi, spec['a_phi'], spec['c_phi']]))
        ix, iy = ([index(x, v) for v in selected_x], [index(y, v) for v in selected_y])
        return [(a, b, c, d) for a, b in zip(ix[:-1], ix[1:]) for c, d in zip(iy[:-1], iy[1:])]
    if scheme not in ('fixed42', 'fixed84', 'fixed_4_2x2', 'fixed_2_iso'):
        raise ValueError('Unknown 4μ binning: ' + scheme)

    def blocks(edges, cuts, size):
        fixed = sorted({0, len(edges) - 1, *[index(edges, v) for v in cuts]})
        return [(start, min(start + size, hi)) for lo, hi in zip(fixed[:-1], fixed[1:]) for start in range(lo, hi, size)]
    xs = blocks(x, [spec['a_iso'], spec['b_iso'], 1.0], 2)
    ys = blocks(y, [spec['a_phi'], spec['c_phi']], 1 if scheme in ('fixed84', 'fixed_2_iso') else 2)
    return [(a, b, c, d) for a, b in xs for c, d in ys]
# END AN MODULE: abcd_an_4mu

# BEGIN AN MODULE: abcd_an_4mu_mass
'''MC gates for 4μ native mass windows and integration of explicitly authorized VR data.

Apply the direct gate before querying PP/PD/DP windows and DD windows with upper mass edges at or below 150 GeV. Select no DD data at M≥150 GeV, including the A/B/C/D regions and the buffer.
'''
from pathlib import Path as an_4mu_mass_Path
import ast as an_4mu_mass_ast
import gc as an_4mu_mass_gc
import hashlib as an_4mu_mass_hashlib
import json as an_4mu_mass_json
import pickle as an_4mu_mass_pickle
import numpy as an_4mu_mass_np
import pandas as an_4mu_mass_pd
from threadpoolctl import threadpool_limits as an_4mu_mass_threadpool_limits
an_4mu_mass_base = _an_module('abcd_an_4mu')
an_4mu_mass_common = _an_module('abcd_an_common')
an_4mu_mass_public_data = _an_get('abcd_an_common', 'abcd_4mu_final_data')
an_4mu_mass_STATES = ('PP', 'PD', 'DP', 'DD')
an_4mu_mass_CACHE_VERSION = 1

def an_4mu_mass_run_fourmu_mass_study(inputs, spec, notebook_dir):
    """Return 312 directly gated windows; keep high-mass DD Data unselected."""
    spec = dict(spec)
    an_4mu_mass_base._validate_spec(spec)
    notebook_dir = an_4mu_mass_Path(notebook_dir).resolve()
    paths, records = an_4mu_mass__data_inputs(inputs)
    with an_4mu_mass_threadpool_limits(limits=1, user_api='blas'):
        observations, sources, prior_checks = an_4mu_mass__public_observations(inputs, spec)
    fingerprint = an_4mu_mass_hashlib.sha256(an_4mu_mass_json.dumps(dict(version=an_4mu_mass_CACHE_VERSION, MC=inputs['metadata']['source_fingerprint'], spec=spec, data_inputs=records, public_sources=sources, implementations={p.name: an_4mu_mass_common._comparison_hash(p) for p in (an_4mu_mass_Path(__file__), an_4mu_mass_Path(an_4mu_mass_base.__file__), an_4mu_mass_Path(an_4mu_mass_common.__file__), an_4mu_mass_Path(an_4mu_mass_public_data.__file__))}), sort_keys=True).encode()).hexdigest()
    cache = notebook_dir / '03_4MU_AN_outputs' / 'cache' / 'mass_data_4mu.pkl'
    if cache.is_symlink():
        raise AssertionError('The 4μ mass data cache must be a regular file.')
    if cache.is_file():
        with cache.open('rb') as handle:
            saved = an_4mu_mass_pickle.load(handle)
        if saved.get('fingerprint') == fingerprint:
            result = saved['result']
            an_4mu_mass__validate_result(result, observations)
            result['metadata'].update(cache_reused=True, numerical_inputs_reused=True, original_DATA_files_opened=0, original_DATA_files_hashed=len(paths), original_MC_files_opened=0, current_new_data_windows=0)
            print('4μ native mass: reusing the validated MC gate and data cache.', flush=True)
            return result
    candidates, gates = an_4mu_mass__mass_tables(inputs, spec)
    an_4mu_mass__validate_gates(candidates, gates)
    frame, approved, releases = an_4mu_mass__data_decisions(candidates, gates, observations)
    totals, selected_slices = an_4mu_mass__read_approved(inputs['config'], paths, approved, gates, spec)
    for index, row in frame.iterrows():
        if row.original_data_queried:
            values = totals[row.plane, row.mass_key]
            for field, value in an_4mu_mass__statistics(values).items():
                frame.loc[index, field] = value
            frame.loc[index, 'display_allowed'] = True
    frame['closure_computable'] = frame.display_allowed & an_4mu_mass_np.isfinite(frame.kappa) & an_4mu_mass_np.isfinite(frame.kappa_error)
    frame['status'] = an_4mu_mass_np.select([~frame.nominal_A_protection_pass, ~frame.mc_gate_pass, frame.closure_computable, frame.display_allowed], ['NOMINAL_DD_MASS_PROTECTED', 'MC_GATE_FAILED', 'DISPLAYED', 'DATA_CLOSURE_UNDEFINED'], default='DATA_NOT_EVALUATED')
    checked_records = [an_4mu_mass_common.candidate_input_record(path, 'Direct-MC-gated 4mu VR Data input') for path in paths]
    if records != checked_records:
        raise AssertionError('The SHA256 or size of an original data file changed during the 4μ native mass calculation.')
    after_sources = [an_4mu_mass_common.candidate_input_record(an_4mu_mass_Path(row['path']), row['source']) for row in sources]
    if any((any((before[field] != after[field] for field in ('path', 'size_bytes', 'sha256'))) for before, after in zip(sources, after_sources))):
        raise AssertionError('The SHA256 or size of a previously released source changed during the 4μ native mass calculation.')
    metadata = dict(source_fingerprint=fingerprint, cache_reused=False, numerical_inputs_reused=False, native_MC_inputs_reused=True, native_MC_source_fingerprint=inputs['metadata']['source_fingerprint'], original_MC_files_opened=0, original_DATA_files_opened=len(paths) if approved else 0, generation_DATA_files_opened=len(paths) if approved else 0, original_DATA_files_hashed=len(paths), nominal_DD_DATA_evaluated=False, nominal_DATA_A_evaluated=False, nominal_DATA_BCD_evaluated=False, nominal_A_protection_pass=True, nominal_DD_entire_high_mass_protected=True, protected_region='DD, M>=150 GeV, all isolation/angle cells', disclosure_policy='DIRECT_120_MODEL_ABCD_GATE; PP/PD/DP or DD mass_high<=150', joint_disclosure_evaluated=False, signal_models_summed=False, signal_hypotheses=120, matching_4Mu_hypotheses=60, gate_count=len(candidates), data_slices_checked=selected_slices, reused_public_windows=int(sum((row['reused_existing_public'] for row in releases))), new_data_windows=len(approved), data_gate_passing_windows=int(candidates.data_gate_pass.sum()), generation_new_data_windows=len(approved), current_new_data_windows=len(approved), public_source_hashes_unchanged=True, original_data_hashes_unchanged=True, spec=spec, data_scope='PP/PD/DP native windows; DD only upper<=150 and direct gate passing')
    validation = list(prior_checks) + [dict(scope='MC gate', check='All 312 windows and 1248 regional gates retain 120 individual models', passed=True), dict(scope='Data provenance', check='Same established 68 original Data paths, sizes and SHA256', passed=True), dict(scope='Data values', check='Only gated explicit 6D rectangles evaluated; selected cells are integer count=sumw2', passed=True), dict(scope='DD protection', check='All DD M>=150 slices rejected before array access; positive and negative geometry tests pass', passed=an_4mu_mass__test_guards(inputs, spec)), dict(scope='Input protection', check='All original Data hashes unchanged after evaluation', passed=True)]
    result = dict(tables=dict(mass_window_candidates=candidates, mass_window_region_gate=gates, data_mass_native_closure=frame, data_mass_native_mc_gate=gates.copy(), data_mass_validation=an_4mu_mass_pd.DataFrame(validation), data_mass_input_manifest=an_4mu_mass_pd.DataFrame(records), data_mass_release=an_4mu_mass_pd.DataFrame(releases), data_mass_public_sources=an_4mu_mass_pd.DataFrame(sources)), native_mass_edges=an_4mu_mass_base.MASS_EDGES.copy(), metadata=metadata)
    an_4mu_mass__validate_result(result, observations)
    an_4mu_mass__compare_legacy_counts(result, spec)
    cache.parent.mkdir(parents=True, exist_ok=True)
    with cache.open('wb') as handle:
        an_4mu_mass_pickle.dump(dict(fingerprint=fingerprint, result=result), handle, protocol=an_4mu_mass_pickle.HIGHEST_PROTOCOL)
    counts = frame.groupby('plane').display_allowed.sum().to_dict()
    print(f'4μ native mass: released data windows {counts}; no high-mass nominal DD queries.', flush=True)
    return result

def an_4mu_mass__data_inputs(inputs):
    config = inputs['config']
    paths = sorted(an_4mu_mass_Path(config['data_dir']).glob('*.coffea'))
    prior = an_4mu_mass_pd.read_csv(an_4mu_mass_base.FINALIZE_DIR / '04_4mu_VR2_summary_outputs' / 'input_manifest.csv')
    prior = prior.loc[prior.source.eq('DATA selected VR candidates')].copy()
    prior['path'] = prior['path'].map(lambda path: str(_an_01_production_path(path)))
    prior = prior.set_index('path', verify_integrity=True)
    if len(paths) != 68 or len(prior) != 68 or set(map(str, paths)) != set(prior.index):
        raise AssertionError('Only the 68 original data files from the existing 4μ campaign are allowed.')
    records = [an_4mu_mass_common.candidate_input_record(path, 'Direct-MC-gated 4mu VR Data input') for path in paths]
    for row in records:
        old = prior.loc[row['path']]
        if (row['sha256'], row['size_bytes']) != (old.sha256, old.size_bytes):
            raise AssertionError('Existing 4μ data provenance mismatch: ' + row['path'])
    return (paths, records)

def an_4mu_mass__public_observations(inputs, spec):
    records, sources, checks = an_4mu_mass_public_data._public_inputs(an_4mu_mass_base.FINALIZE_DIR)
    observations = {}
    for state in an_4mu_mass_STATES:
        for mass, low, high in (('low', 0.0, 150.0), ('intermediate', 150.0, 300.0)):
            scope = mass + '_' + state
            if scope not in records or not records[scope] or (not an_4mu_mass__safe_window(state, low, high)):
                continue
            bg, _ = an_4mu_mass_base._window_planes(inputs, state, low, high)
            atoms = an_4mu_mass_public_data._atoms(bg)
            masks, counts, _ = an_4mu_mass_public_data._public_masks(records[scope], atoms)
            basis, response, _ = an_4mu_mass_public_data._basis(masks, counts, width=len(atoms))
            values = {}
            for region in 'ABCD':
                mask = an_4mu_mass_public_data._rectangle(atoms, *an_4mu_mass_public_data._bounds(spec, region)).astype(float)
                coefficient = basis.T @ mask
                if an_4mu_mass_np.max(an_4mu_mass_np.abs(mask - basis @ coefficient), initial=0.0) < 1e-08:
                    value = float(coefficient @ response)
                    if value < -1e-06 or not an_4mu_mass_np.isclose(value, round(value), atol=1e-06):
                        raise AssertionError('Previously released 4μ counts must be nonnegative integers.')
                    values[region] = float(round(value))
            if len(values) == 4:
                observations[state, low, high] = values
        if (state, 0.0, 150.0) in observations and (state, 150.0, 300.0) in observations:
            observations[state, 0.0, 300.0] = {r: observations[state, 0.0, 150.0][r] + observations[state, 150.0, 300.0][r] for r in 'ABCD'}
    legacy = an_4mu_mass_base.FINALIZE_DIR / '10_4mu_final_check_outputs' / 'tables' / 'data_closure.csv'
    sources.append(an_4mu_mass_common.candidate_input_record(legacy, 'Existing same-WP 4mu public legacy10 observations'))
    return (observations, sources, checks)

def an_4mu_mass__mass_tables(inputs, spec):
    candidates, gates = ([], [])
    for state in an_4mu_mass_STATES:
        models = sorted(inputs['native_signals'][state, 0.0, 50.0])
        matching = an_4mu_mass_np.array([sample.startswith('4Mu_') for sample in models])
        if len(models) != 120 or matching.sum() != 60:
            raise AssertionError('Each window requires 120 individual signals, including 60 matching 4Mu signals.')
        references = {}
        for key, high in (('intermediate', 300.0), ('nominal', an_4mu_mass_np.inf)):
            _, sg = an_4mu_mass_base._window_planes(inputs, state, 150.0, high)
            references[key] = an_4mu_mass__signal_A(sg, spec, models)[matching]
        for start, low in enumerate(an_4mu_mass_base.MASS_EDGES[:-1]):
            for stop in range(start + 1, len(an_4mu_mass_base.MASS_EDGES)):
                high = an_4mu_mass_base.MASS_EDGES[stop]
                bg, sg = an_4mu_mass_base._window_planes(inputs, state, low, high)
                identity = dict(plane=state, mass_key=an_4mu_mass__mass_key(low, high), mass_low=low, mass_high=high, mass_bins=stop - start, **spec)
                rows, _, stat = an_4mu_mass_base._evaluate(bg, sg, spec, identity)
                signal_A = an_4mu_mass__signal_A(sg, spec, models)[matching]
                stat.update(data_gate_pass=stat['purity_pass_ABCD'], data_channel_eligible=state != 'DD', matching_signal_A_median=float(an_4mu_mass_np.median(signal_A)), matching_signal_A_retention_intermediate_median=an_4mu_mass__median_ratio(signal_A, references['intermediate']), matching_signal_A_retention_nominal_mass_median=an_4mu_mass__median_ratio(signal_A, references['nominal']), intermediate_reference_window=bool(low == 150.0 and high == 300.0), nominal_mass_reference_window=bool(low == 150.0 and an_4mu_mass_np.isinf(high)), window_kind='single_bin' if stop - start == 1 else 'cumulative_lower' if an_4mu_mass_np.isinf(high) else 'finite_window', prediction_relative_error=stat['pred_error'] / stat['pred'] if stat['pred'] > 0 else an_4mu_mass_np.nan)
                for row in rows:
                    row['background_neff'] = row['neff_background']
                candidates.append(stat)
                gates.extend(rows)
    return (an_4mu_mass_pd.DataFrame(candidates), an_4mu_mass_pd.DataFrame(gates))

def an_4mu_mass__signal_A(signals, spec, models):
    plane = signals[models[0]]
    mask = an_4mu_mass_base.legacy_mc.candidate_masks(plane, spec)['A']
    return an_4mu_mass_np.asarray([signals[model]['values'][mask].sum() for model in models])

def an_4mu_mass__median_ratio(values, reference):
    ratio = an_4mu_mass_np.divide(values, reference, out=an_4mu_mass_np.full_like(values, an_4mu_mass_np.nan), where=reference > 0)
    return float(an_4mu_mass_np.median(ratio[an_4mu_mass_np.isfinite(ratio)])) if an_4mu_mass_np.isfinite(ratio).any() else an_4mu_mass_np.nan

def an_4mu_mass__mass_key(low, high):
    return f'm{low:g}_{high:g}' if an_4mu_mass_np.isfinite(high) else f'm{low:g}_inf'

def an_4mu_mass__safe_window(state, low, high):
    return bool(state in an_4mu_mass_STATES and low in an_4mu_mass_base.MASS_EDGES and (high in an_4mu_mass_base.MASS_EDGES) and (low < high) and (state != 'DD' or high <= 150.0))

def an_4mu_mass__blank_statistics():
    return an_4mu_mass_public_data._blank_statistics()

def an_4mu_mass__statistics(values):
    result = an_4mu_mass_public_data._statistics(values)
    pred, error, a = (result['pred'], result['pred_error'], result['A'])
    good = an_4mu_mass_np.isfinite([pred, error, a]).all() and pred > 0
    result.update(ratio_obs_error=an_4mu_mass_np.sqrt(a) / pred if good else an_4mu_mass_np.nan, ratio_prediction_error=a * error / pred ** 2 if good else an_4mu_mass_np.nan, ratio_total_error=result['kappa_error'], prediction_relative_error=error / pred if good else an_4mu_mass_np.nan, difference_error=an_4mu_mass_np.sqrt(a + error ** 2) if good else an_4mu_mass_np.nan)
    return result

def an_4mu_mass__data_decisions(candidates, gates, observations):
    rows, approved, releases = ([], [], [])
    for candidate in candidates.to_dict('records'):
        state, low, high = (candidate['plane'], candidate['mass_low'], candidate['mass_high'])
        passed, safe = (bool(candidate['data_gate_pass']), an_4mu_mass__safe_window(state, low, high))
        known = observations.get((state, low, high)) if passed and safe else None
        query = bool(passed and safe and (known is None))
        own = gates.loc[gates.plane.eq(state) & gates.mass_key.eq(candidate['mass_key'])]
        identity = {key: candidate[key] for key in ('plane', 'mass_key', 'mass_low', 'mass_high', 'a_iso', 'a_phi', 'b_iso', 'c_phi')}
        row = dict(identity, source='DATA', mc_gate_pass=passed, display_allowed=bool(known), nominal_A_protection_pass=safe, nominal_DD_DATA_evaluated=False, original_data_queried=query, reused_existing_public=bool(known), max_S_B=candidate['max_S_B_ABCD'], min_background_neff=own.background_neff.min(), min_sideband_neff_MC=own.loc[own.region.isin(list('BCD')), 'background_neff'].min(), reason='NOMINAL_DD_MASS_PROTECTED' if not safe else 'MC_GATE_FAILED' if not passed else 'EXACT_EXISTING_PUBLIC_COUNTS' if known else 'DIRECT_MC_GATED_NEW_VR_COUNTS', **an_4mu_mass__statistics(known) if known else an_4mu_mass__blank_statistics())
        rows.append(row)
        if passed and safe:
            releases.append(dict(identity, mc_gate_pass=True, reused_existing_public=bool(known), original_data_queried=query, nominal_A_protection_pass=True, nominal_DD_DATA_evaluated=False, reason=row['reason']))
        if query:
            approved.append(dict(identity, mc_gate_pass=True))
    return (an_4mu_mass_pd.DataFrame(rows), approved, releases)

def an_4mu_mass__validate_gates(candidates, gates):
    if len(candidates) != 312 or len(gates) != 1248:
        raise AssertionError('All 78 native windows and complete ABCD gates are required for each of the four states.')
    if candidates.duplicated(['plane', 'mass_key']).any() or gates.duplicated(['plane', 'mass_key', 'region']).any():
        raise AssertionError('Each combination of state, mass window and region must be unique.')
    if not gates.signal_hypotheses.eq(120).all():
        raise AssertionError('Each gate must use 120 individual signal hypotheses.')
    moment = gates[['background', 'var_background', 'signal_max', 'var_signal_max']].to_numpy(float)
    if not an_4mu_mass_np.isfinite(moment).all() or (moment[:, 1:] < 0).any():
        raise AssertionError('Signal yields and variances for the MC gate must be finite and nonnegative.')
    good = gates.background.gt(1e-08) & gates.var_background.ge(0)
    ratio = an_4mu_mass_np.divide(gates.signal_max, gates.background, out=an_4mu_mass_np.full(len(gates), an_4mu_mass_np.nan), where=good)
    an_4mu_mass_np.testing.assert_allclose(ratio, gates.max_S_B, rtol=1e-10, atol=1e-10, equal_nan=True)
    an_4mu_mass_np.testing.assert_array_equal(gates.purity_pass, good & an_4mu_mass_np.isfinite(ratio) & (ratio < 0.1))
    for row in candidates.itertuples():
        own = gates.loc[gates.plane.eq(row.plane) & gates.mass_key.eq(row.mass_key)]
        if len(own) != 4 or set(own.region) != set('ABCD') or row.data_gate_pass != bool(own.purity_pass.all()):
            raise AssertionError('The full-window gate must equal the combined gates of its four ABCD regions.')

def an_4mu_mass__selection(edges, row, region, spec):
    if not row['mc_gate_pass'] or not an_4mu_mass__safe_window(row['plane'], row['mass_low'], row['mass_high']):
        raise AssertionError('Query only windows that pass the direct MC gate and the high-mass nominal DD protection.')
    split = an_4mu_mass_common._comparison_split
    state = row['plane']
    d0 = slice(split(edges['disp0'], 2.5), None) if state[0] == 'P' else slice(None, split(edges['disp0'], 2.5))
    d1 = slice(split(edges['disp1'], 2.5), None) if state[1] == 'P' else slice(None, split(edges['disp1'], 2.5))
    iso = slice(split(edges['iso0'], 0.0), split(edges['iso0'], spec['a_iso'])) if region in 'AC' else slice(split(edges['iso0'], spec['b_iso']), None)
    phi = slice(split(edges['abs_dphi'], spec['a_phi']), None) if region in 'AB' else slice(None, split(edges['abs_dphi'], spec['c_phi']))
    high = None if an_4mu_mass_np.isinf(row['mass_high']) else split(edges['ljlj_mass'], row['mass_high'])
    selected = (iso, slice(split(edges['iso1'], 0.0), split(edges['iso1'], 0.5)), d0, d1, phi, slice(split(edges['ljlj_mass'], row['mass_low']), high))
    an_4mu_mass__assert_protected_slice(edges, selected)
    return selected

def an_4mu_mass__assert_protected_slice(edges, selected):
    split = an_4mu_mass_common._comparison_split
    protected = (slice(None), slice(None), slice(None, split(edges['disp0'], 2.5)), slice(None, split(edges['disp1'], 2.5)), slice(None), slice(split(edges['ljlj_mass'], 150.0), None))
    axes = ('iso0', 'iso1', 'disp0', 'disp1', 'abs_dphi', 'ljlj_mass')
    if len(selected) != 6:
        raise AssertionError('Protecting 4μ data requires an explicit 6D slice.')
    overlap = [bool(an_4mu_mass_np.intersect1d(an_4mu_mass_np.arange(len(edges[name]) + 1)[query], an_4mu_mass_np.arange(len(edges[name]) + 1)[hidden]).size) for name, query, hidden in zip(axes, selected, protected)]
    if all(overlap):
        raise AssertionError('No data slice may be queried for DD at M>=150, including A/B/C/D.')

def an_4mu_mass__read_approved(config, paths, approved, gates, spec):
    totals = {(row['plane'], row['mass_key']): dict.fromkeys('ABCD', 0.0) for row in approved}
    for row in approved:
        own = gates.loc[gates.plane.eq(row['plane']) & gates.mass_key.eq(row['mass_key'])]
        if not an_4mu_mass__safe_window(row['plane'], row['mass_low'], row['mass_high']) or len(own) != 4 or (not own.purity_pass.all()):
            raise AssertionError("Validate each window's own four-region MC gate before data I/O.")
    checked = 0
    if not approved:
        return (totals, checked)
    for index, path in enumerate(paths, 1):
        loaded, payload = an_4mu_mass_common._extension_data_payload(path)
        w, v, edges = an_4mu_mass_common._comparison_current_cube(payload, path, config)
        for row in approved:
            for region in 'ABCD':
                selection = an_4mu_mass__selection(edges, row, region, spec)
                a, variance = (w[selection], v[selection])
                if not an_4mu_mass_np.isfinite(a).all() or (a < 0).any() or (not an_4mu_mass_np.array_equal(a, an_4mu_mass_np.rint(a))) or (not an_4mu_mass_np.array_equal(a, variance)):
                    raise AssertionError('Authorized 6D data slices must have nonnegative integer counts and sumw2=count.')
                totals[row['plane'], row['mass_key']][region] += float(a.sum())
                checked += 1
        del loaded, payload, w, v
        an_4mu_mass_gc.collect()
        if index % 20 == 0 or index == len(paths):
            print(f'4μ native mass Data {index}/{len(paths)}', flush=True)
    return (totals, checked)

def an_4mu_mass__test_guards(inputs, spec):
    plane = next(iter(inputs['native_backgrounds'].values()))
    edges = dict(iso0=plane['xedges'], iso1=plane['xedges'], abs_dphi=plane['yedges'], disp0=an_4mu_mass_np.arange(-0.5, 12, 1), disp1=an_4mu_mass_np.arange(-0.5, 12, 1), ljlj_mass=an_4mu_mass_base.MASS_EDGES[:-1])
    split = an_4mu_mass_common._comparison_split
    blocked = (slice(None), slice(None), slice(None, split(edges['disp0'], 2.5)), slice(None, split(edges['disp1'], 2.5)), slice(None), slice(split(edges['ljlj_mass'], 150.0), None))
    try:
        an_4mu_mass__assert_protected_slice(edges, blocked)
    except AssertionError:
        pass
    else:
        raise AssertionError('The deliberate high-mass DD selection was not blocked.')
    for state, low, high in [('DD', 150.0, 300.0), ('DD', 0.0, 200.0)]:
        try:
            an_4mu_mass__selection(edges, dict(plane=state, mass_low=low, mass_high=high, mc_gate_pass=True), 'D', spec)
        except AssertionError:
            pass
        else:
            raise AssertionError('A gate flag alone must not authorize high-mass or mixed-mass DD windows.')
    for state in an_4mu_mass_STATES:
        for region in 'ABCD':
            an_4mu_mass__selection(edges, dict(plane=state, mass_low=0.0, mass_high=150.0, mc_gate_pass=True), region, spec)
    return True

def an_4mu_mass__validate_result(result, observations):
    tables = result['tables']
    an_4mu_mass__validate_gates(tables['mass_window_candidates'], tables['mass_window_region_gate'])
    frame = tables['data_mass_native_closure']
    if len(frame) != 312 or frame.duplicated(['plane', 'mass_key']).any():
        raise AssertionError('The data status table must include all 78 native windows for each of the four states.')
    protected = frame.loc[frame.plane.eq('DD') & frame.mass_high.gt(150.0)]
    if protected.display_allowed.any() or protected.original_data_queried.any():
        raise AssertionError('High-mass DD data results must not be queried or released.')
    hidden = frame.loc[~frame.display_allowed]
    fields = list('ABCD') + ['var_' + r for r in 'ABCD'] + ['pred', 'pred_error', 'kappa', 'kappa_error']
    if not hidden[fields].isna().all().all():
        raise AssertionError('Blocked data must be NaN rather than zero.')
    shown = frame.loc[frame.display_allowed]
    if not shown.mc_gate_pass.all() or not shown.nominal_A_protection_pass.all():
        raise AssertionError("Releasing data requires both the window's own MC gate and DD mass protection.")
    if not an_4mu_mass_np.array_equal(shown[list('ABCD')].to_numpy(), shown[['var_' + r for r in 'ABCD']].to_numpy()):
        raise AssertionError('Released data counts must equal their variances.')
    matched = 0
    for row in shown.itertuples():
        old = observations.get((row.plane, row.mass_low, row.mass_high))
        if old is not None:
            expected = an_4mu_mass__statistics(old)
            an_4mu_mass_np.testing.assert_array_equal([getattr(row, r) for r in 'ABCD'], [old[r] for r in 'ABCD'])
            for key in ('pred', 'pred_error', 'kappa', 'kappa_error'):
                an_4mu_mass_np.testing.assert_allclose(getattr(row, key), expected[key], rtol=1e-12, atol=1e-12, equal_nan=True)
            matched += 1
    check = 'All available same-WP low/intermediate and union public counts reproduce legacy observations'
    validation = tables['data_mass_validation']
    if not validation.passed.all():
        raise AssertionError('The 4μ mass validation failed.')
    if check not in set(validation.check):
        tables['data_mass_validation'] = an_4mu_mass_pd.concat([validation, an_4mu_mass_pd.DataFrame([dict(scope='Public regression', check=check, passed=True, compared_windows=matched), dict(scope='Blinding', check='All withheld Data fields are NaN and no high-mass DD count is selected', passed=True)])], ignore_index=True)

def an_4mu_mass__compare_legacy_counts(result, spec):
    path = an_4mu_mass_base.FINALIZE_DIR / '10_4mu_final_check_outputs' / 'tables' / 'data_closure.csv'
    legacy = an_4mu_mass_pd.read_csv(path, float_precision='round_trip')
    selected = legacy.loc[legacy.display_allowed & legacy.plane.isin(['PP', 'PD', 'DP'])].copy()
    for field, value in spec.items():
        selected = selected.loc[an_4mu_mass_np.isclose(selected[field], value)]
    selected = selected.drop_duplicates(['plane', 'mass_low', 'mass_high'])
    frame = result['tables']['data_mass_native_closure']
    compared = 0
    for row in selected.itertuples():
        current = frame.loc[frame.plane.eq(row.plane) & frame.mass_low.eq(row.mass_low) & frame.mass_high.eq(row.mass_high)]
        if len(current) != 1 or not current.iloc[0].display_allowed:
            raise AssertionError('Previously released VR observations at the same WP must be preserved.')
        fields = list('ABCD') + ['pred', 'pred_error', 'kappa', 'kappa_error']
        an_4mu_mass_np.testing.assert_allclose(current[fields].iloc[0].to_numpy(float), an_4mu_mass_np.asarray([getattr(row, field) for field in fields], float), rtol=1e-12, atol=1e-12, equal_nan=True)
        compared += 1
    result['tables']['data_mass_validation'] = an_4mu_mass_pd.concat([result['tables']['data_mass_validation'], an_4mu_mass_pd.DataFrame([dict(scope='Legacy10 regression', check='Existing same-WP low/intermediate public observations reproduce unchanged legacy10 counts', passed=True, compared_windows=compared)])], ignore_index=True)

def an_4mu_mass_run_fourmu_primary_data(inputs, spec, notebook_dir, windows):
    """Gate primary regions/scans/display bins and cache exact VR rectangles."""
    an_4mu_mass_base._validate_spec(spec)
    windows = {state: tuple(map(float, windows[state])) for state in an_4mu_mass_STATES[:3]}
    if any((bounds not in ((150.0, 300.0), (150.0, 400.0)) for bounds in windows.values())):
        raise ValueError('Primary data support only PP/PD/DP in [150,300) or [150,400).')
    paths, records = an_4mu_mass__data_inputs(inputs)
    point_rows, bin_rows, queries = an_4mu_mass__primary_requests(inputs, spec, windows)
    fingerprint_payload = dict(version=1, data=records, MC=inputs['metadata']['source_fingerprint'], histogram=inputs['config']['current_hist'], common=_an_4mu_calculation_sha256(), reader=an_4mu_mass__primary_reader_signature())
    fingerprint = an_4mu_mass_hashlib.sha256(an_4mu_mass_json.dumps(fingerprint_payload, sort_keys=True).encode()).hexdigest()
    cache = an_4mu_mass_Path(notebook_dir) / '03_4MU_AN_outputs' / 'cache' / 'vr_data_4mu.pkl'
    if cache.is_symlink():
        raise AssertionError('The shared VR rectangle cache must be a regular file.')
    saved = {}
    if cache.is_file():
        with cache.open('rb') as handle:
            saved = an_4mu_mass_pickle.load(handle)
    valid_cache = saved.get('fingerprint') == fingerprint
    old_payload = dict(fingerprint_payload, reader='08d2c300618b66f0227c90c4d2aeaada6007409fef988d12fb63442cfb72d4d3')
    old_fingerprint = an_4mu_mass_hashlib.sha256(an_4mu_mass_json.dumps(old_payload, sort_keys=True).encode()).hexdigest()
    migrated = saved.get('fingerprint') == old_fingerprint and all((key[0] in an_4mu_mass_STATES[:3] and key[1] == 150.0 and (key[2] in (300.0, 400.0)) for key in saved.get('counts', {})))
    counts = dict(saved.get('counts', {})) if valid_cache or migrated else {}
    generation_passes = int(saved.get('generation_passes', 0)) if counts else 0
    prior_keys = set(counts)
    with an_4mu_mass_threadpool_limits(limits=1, user_api='blas'):
        public_sources = an_4mu_mass__reuse_primary_counts(inputs, queries, counts)
    pending = {key: row for key, row in queries.items() if key not in counts}
    selected_slices = 0
    if pending:
        raw, selected_slices = an_4mu_mass__read_primary_rectangles(inputs['config'], paths, pending)
        counts.update(raw)
        generation_passes += 1
    after = [an_4mu_mass_common.candidate_input_record(path, 'Direct-MC-gated 4mu VR Data input') for path in paths]
    if records != after:
        raise AssertionError('The SHA256 or size of an original data file changed during primary data integration.')
    for source in public_sources:
        current = an_4mu_mass_common.candidate_input_record(an_4mu_mass_Path(source['path']), source['source'])
        if any((source[field] != current[field] for field in ('path', 'size_bytes', 'sha256'))):
            raise AssertionError('The provenance of released primary observations changed during execution.')
    if set(counts) != prior_keys or saved.get('fingerprint') != fingerprint:
        cache.parent.mkdir(parents=True, exist_ok=True)
        with cache.open('wb') as handle:
            an_4mu_mass_pickle.dump(dict(fingerprint=fingerprint, counts=counts, generation_passes=generation_passes, input_records=records), handle, protocol=an_4mu_mass_pickle.HIGHEST_PROTOCOL)
    central, scans, long = ([], [], [])
    for original in point_rows:
        row = dict(original)
        keys = row.pop('_query_keys')
        available = row['mc_gate_pass'] and all((key in counts for key in keys.values()))
        row.update(display_allowed=available, original_data_queried=any((key in pending for key in keys.values())), new_public_linear_functionals=0, reason='MC_GATE_FAILED' if not row['mc_gate_pass'] else 'EXACT_GATED_VR_RECTANGLES')
        row.update(an_4mu_mass__statistics({region: counts[key] for region, key in keys.items()}) if available else an_4mu_mass__blank_statistics())
        row['closure_computable'] = bool(available and an_4mu_mass_np.isfinite(row['kappa']) and an_4mu_mass_np.isfinite(row['kappa_error']))
        if row['scan_axis'] == 'central':
            central.append(row)
            for region in 'ABCD':
                long.append(dict(row, region=region, value=row[region], variance=row['var_' + region], error=row[region + '_error']))
        else:
            scans.append(row)
    for row in bin_rows:
        key = row.pop('_query_key')
        available = row['bin_purity_pass'] and (not row['is_buffer']) and (key in counts)
        row.update(display_allowed=available, data=counts[key] if available else an_4mu_mass_np.nan, var_data=counts[key] if available else an_4mu_mass_np.nan, data_error=an_4mu_mass_np.sqrt(counts[key]) if available else an_4mu_mass_np.nan, original_data_queried=available and key in pending, reason='BUFFER_EXCLUDED' if row['is_buffer'] else 'MC_GATE_FAILED' if not row['bin_purity_pass'] else 'EXACT_GATED_VR_RECTANGLE')
    frame, bins = (an_4mu_mass_pd.DataFrame(central), an_4mu_mass_pd.DataFrame(bin_rows))
    if frame.plane.eq('DD').any() or not frame.loc[~frame.display_allowed, list('ABCD')].isna().all().all():
        raise AssertionError('Primary data are restricted to PP/PD/DP. Blocked values must be NaN.')
    if not bins.loc[~bins.display_allowed, ['data', 'var_data']].isna().all().all():
        raise AssertionError('Blocked data bins must be NaN.')
    checks = [dict(scope='Primary mass', check='Primary rows/scans carry actual 150–300/400 bounds; low/all backups retain explicit 0–150/infinity bounds', passed=True), dict(scope='Primary gate', check='All 120-model ABCD gates precede region queries; each 2D bin has its own independent gate', passed=True), dict(scope='Primary Data', check='Only PP/PD/DP explicit slices accessed; original Data hashes unchanged; count=sumw2', passed=True), dict(scope='Primary blinding', check='Entire nominal DD M>=150 protected; no primary DD query registered', passed=an_4mu_mass__test_guards(inputs, spec)), dict(scope='Primary bins', check='All display binnings partition the same physical MC moments including angle flows and iso tail', passed=True)]
    release = [dict(queries[key], query_key=repr(key), from_preexisting_rectangle=key in prior_keys, original_data_queried=key in pending, count=counts[key]) for key in queries]
    return dict(tables=dict(vr_data_yields=frame, vr_data_regions=an_4mu_mass_pd.DataFrame(long), vr_data_scan=an_4mu_mass_pd.DataFrame(scans), data_bins=bins, primary_data_validation=an_4mu_mass_pd.DataFrame(checks), primary_data_input_manifest=an_4mu_mass_pd.DataFrame(records), primary_data_release=an_4mu_mass_pd.DataFrame(release)), metadata=dict(cache_path=str(cache), cache_reused=not pending, original_DATA_files_opened=len(paths) if pending else 0, original_DATA_files_hashed=len(paths), new_DATA_queries=len(pending), generation_DATA_files_opened=68 if generation_passes else 0, generation_passes=generation_passes, selected_slices=selected_slices, nominal_DD_DATA_evaluated=False, nominal_DATA_A_evaluated=False, nominal_DATA_BCD_evaluated=False, primary_windows=windows, source_fingerprint=fingerprint, bin_gate_independent_of_integrated_gate=True))

def an_4mu_mass__primary_requests(inputs, spec, windows, include_low=True):
    points, cells, queries = ([], [], {})
    for state in an_4mu_mass_STATES[:3]:
        low, high = windows[state]
        bg, sg = an_4mu_mass_base._window_planes(inputs, state, low, high)
        mass = ('all' if an_4mu_mass_np.isinf(high) else 'low') if low == 0.0 else 'intermediate'
        identity = dict(scope=mass + '_' + state, plane=state, mass_low=low, mass_high=high, mass_slice=mass)
        candidates = [('central', an_4mu_mass_np.nan, dict(spec))]
        for axis, values in (('a_iso', an_4mu_mass_base.ISO_SCAN), ('a_phi', an_4mu_mass_base.PHI_SCAN), ('b_iso', an_4mu_mass_base.ISO_SCAN), ('c_phi', an_4mu_mass_base.PHI_SCAN)):
            if mass != 'intermediate' and axis in ('a_iso', 'a_phi'):
                continue
            for value in values:
                choice = dict(spec, **{axis: value})
                if axis == 'a_iso':
                    choice['b_iso'] = value
                if axis == 'a_phi':
                    choice['c_phi'] = value
                if choice['b_iso'] >= choice['a_iso'] and choice['c_phi'] <= choice['a_phi']:
                    candidates.append((axis, value, choice))
        for axis, value, choice in candidates:
            gates, _, stat = an_4mu_mass_base._evaluate(bg, sg, choice, {})
            passed = stat['purity_pass_ABCD']
            row = dict(identity, **choice, scan_axis=axis, scan_value=value, strategy='loose' if axis in ('central', 'a_iso', 'a_phi') else 'buffer', source='DATA', mc_gate_pass=passed, max_S_B=stat['max_S_B_ABCD'], min_sideband_neff_MC=stat['min_sideband_neff'])
            keys = {}
            for gate in gates:
                region = gate['region']
                xl, xh, yl, yh = an_4mu_mass_public_data._bounds(choice, region)
                query = dict(identity, physical_xlow=xl, physical_xhigh=xh, physical_ylow=yl, physical_yhigh=yh, mc_gate_pass=True, query_kind='ABCD', region=region)
                key = an_4mu_mass__primary_key(query)
                keys[region] = key
                if passed:
                    queries[key] = query
            row['_query_keys'] = keys
            points.append(row)
        models = sorted(sg)
        for scheme in ('native',) if mass != 'intermediate' else ('native', 'coarse16', 'coarse32', 'fixed42', 'fixed84'):
            rectangles = an_4mu_mass_base.fourmu_binning_rectangles(bg, spec, scheme)
            masks = []
            definitions = []
            for ibin, (x0, x1, y0, y1) in enumerate(rectangles):
                xl, xh, yl, yh = (bg['xedges'][x0], bg['xedges'][x1], bg['yedges'][y0], bg['yedges'][y1])
                pxh = an_4mu_mass_np.inf if x1 == len(bg['xedges']) - 1 else xh
                pyl = -an_4mu_mass_np.inf if y0 == 0 else yl
                pyh = an_4mu_mass_np.inf if y1 == len(bg['yedges']) - 1 else yh
                query = dict(identity, physical_xlow=xl, physical_xhigh=pxh, physical_ylow=pyl, physical_yhigh=pyh, mc_gate_pass=True, query_kind='2D bin', region='bin')
                definitions.append(dict(query, binning=scheme, bin_index=ibin, ix=x0, iy=y0, xlow=xl, xhigh=xh, ylow=yl, yhigh=yh, visible=bool(xl < 1.0), native_cells=(x1 - x0) * (y1 - y0)))
                masks.append(an_4mu_mass__primary_mask(bg, query))
            matrix = an_4mu_mass_np.asarray(masks, float)
            expected = an_4mu_mass_np.zeros_like(bg['values'])
            expected[1:, :] = 1.0
            an_4mu_mass_np.testing.assert_array_equal(matrix.sum(axis=0), expected)
            b = an_4mu_mass_np.einsum('rxy,xy->r', matrix, bg['values'])
            v = an_4mu_mass_np.einsum('rxy,xy->r', matrix, bg['variances'])
            s = an_4mu_mass_np.einsum('rxy,mxy->mr', matrix, an_4mu_mass_np.asarray([sg[m]['values'] for m in models]))
            sv = an_4mu_mass_np.einsum('rxy,mxy->mr', matrix, an_4mu_mass_np.asarray([sg[m]['variances'] for m in models]))
            used = an_4mu_mass_np.logical_or.reduce(list(an_4mu_mass_base.legacy_mc.candidate_masks(bg, spec).values()))
            for index, row in enumerate(definitions):
                worst = int(an_4mu_mass_np.argmax(s[:, index]))
                valid = bool(b[index] > 1e-08 and an_4mu_mass_np.isfinite([b[index], v[index]]).all() and (v[index] >= 0) and an_4mu_mass_np.isfinite(s[:, index]).all() and an_4mu_mass_np.isfinite(sv[:, index]).all() and (s[:, index] >= 0).all() and (sv[:, index] >= 0).all())
                maximum = float(s[worst, index] / b[index]) if valid else an_4mu_mass_np.nan
                passed = bool(valid and maximum < 0.1)
                is_buffer = bool(not an_4mu_mass_np.any(masks[index] & used))
                key = an_4mu_mass__primary_key(row)
                row.update(source='DATA', background=b[index], var_background=v[index], background_error=an_4mu_mass_np.sqrt(v[index]), neff_background=b[index] ** 2 / v[index] if v[index] > 0 else an_4mu_mass_np.nan, signal_max=s[worst, index], var_signal_max=sv[worst, index], signal_error=an_4mu_mass_np.sqrt(sv[worst, index]), worst_sample=models[worst], max_S_B=maximum, signal_hypotheses=120, valid_background=valid, bin_purity_pass=passed, is_buffer=is_buffer, integrated_candidate_gate_applied=False, _query_key=key)
                if passed and (not is_buffer):
                    queries[key] = {k: row[k] for k in (*identity, 'physical_xlow', 'physical_xhigh', 'physical_ylow', 'physical_yhigh', 'mc_gate_pass', 'query_kind', 'region')}
                cells.append(row)
    if include_low:
        for high in (150.0, an_4mu_mass_np.inf):
            extra_points, extra_cells, extra_queries = an_4mu_mass__primary_requests(inputs, spec, {state: (0.0, high) for state in an_4mu_mass_STATES[:3]}, include_low=False)
            points.extend(extra_points)
            cells.extend(extra_cells)
            queries.update(extra_queries)
    return (points, cells, queries)

def an_4mu_mass__primary_mask(plane, row):
    x = an_4mu_mass_np.r_[-an_4mu_mass_np.inf, plane['xedges']][:, None]
    y = an_4mu_mass_np.r_[-an_4mu_mass_np.inf, plane['yedges']][None, :]
    return (x >= row['physical_xlow']) & (x < row['physical_xhigh']) & (y >= row['physical_ylow']) & (y < row['physical_yhigh'])

def an_4mu_mass__primary_key(row):
    return (row['plane'], float(row['mass_low']), float(row['mass_high']), float(row['physical_xlow']), float(row['physical_xhigh']), float(row['physical_ylow']), float(row['physical_yhigh']))

def an_4mu_mass__reuse_primary_counts(inputs, queries, counts):
    public, sources, _ = an_4mu_mass_public_data._public_inputs(an_4mu_mass_base.FINALIZE_DIR)
    groups = {(key[0], key[1], key[2]) for key in queries if key not in counts}
    for state, low, high in groups:
        bg, _ = an_4mu_mass_base._window_planes(inputs, state, low, high)
        atoms = an_4mu_mass_public_data._atoms(bg)
        masks, observations = ([], [])
        if (low, high) == (150.0, 300.0):
            masks, observations, _ = an_4mu_mass_public_data._public_masks(public['intermediate_' + state], atoms)
            observations = list(observations)
        elif (low, high) == (0.0, 150.0):
            masks, observations, _ = an_4mu_mass_public_data._public_masks(public['low_' + state], atoms)
            observations = list(observations)
        for key, value in list(counts.items()):
            if key[:3] == (state, low, high):
                masks.append(an_4mu_mass_public_data._rectangle(atoms, *key[3:]))
                observations.append(value)
        basis, response, _ = an_4mu_mass_public_data._basis(masks, an_4mu_mass_np.asarray(observations), width=len(atoms))
        for key, row in queries.items():
            if key in counts or key[:3] != (state, low, high):
                continue
            mask = an_4mu_mass_public_data._rectangle(atoms, *key[3:]).astype(float)
            coefficient = basis.T @ mask
            if an_4mu_mass_np.max(an_4mu_mass_np.abs(mask - basis @ coefficient), initial=0.0) < 1e-08:
                value = float(coefficient @ response)
                if value < -1e-06 or not an_4mu_mass_np.isclose(value, round(value), atol=1e-06):
                    raise AssertionError('Reconstructed shared VR rectangle counts must be nonnegative integers.')
                counts[key] = float(round(value))
    return sources

def an_4mu_mass__primary_selection(edges, row):
    if row['plane'] not in an_4mu_mass_STATES[:3] or not row['mc_gate_pass'] or (not an_4mu_mass__safe_window(row['plane'], row['mass_low'], row['mass_high'])):
        raise AssertionError('Primary data queries are restricted to PP/PD/DP selections that pass the gate.')
    split = an_4mu_mass_common._comparison_split
    state = row['plane']

    def bound(axis, value, lower):
        return None if not an_4mu_mass_np.isfinite(value) else split(edges[axis], value)
    selected = (slice(bound('iso0', row['physical_xlow'], True), bound('iso0', row['physical_xhigh'], False)), slice(split(edges['iso1'], 0.0), split(edges['iso1'], 0.5)), slice(split(edges['disp0'], 2.5), None) if state[0] == 'P' else slice(None, split(edges['disp0'], 2.5)), slice(split(edges['disp1'], 2.5), None) if state[1] == 'P' else slice(None, split(edges['disp1'], 2.5)), slice(bound('abs_dphi', row['physical_ylow'], True), bound('abs_dphi', row['physical_yhigh'], False)), slice(split(edges['ljlj_mass'], row['mass_low']), None if an_4mu_mass_np.isinf(row['mass_high']) else split(edges['ljlj_mass'], row['mass_high'])))
    an_4mu_mass__assert_protected_slice(edges, selected)
    return selected

def an_4mu_mass__read_primary_rectangles(config, paths, pending):
    totals = dict.fromkeys(pending, 0.0)
    checked = 0
    for row in pending.values():
        if row['plane'] not in an_4mu_mass_STATES[:3] or not row['mc_gate_pass']:
            raise AssertionError('All primary rectangles must pass the gate before original data I/O.')
    for index, path in enumerate(paths, 1):
        loaded, payload = an_4mu_mass_common._extension_data_payload(path)
        w, v, edges = an_4mu_mass_common._comparison_current_cube(payload, path, config)
        for key, row in pending.items():
            selected = an_4mu_mass__primary_selection(edges, row)
            a, var = (w[selected], v[selected])
            if not an_4mu_mass_np.isfinite(a).all() or (a < 0).any() or (not an_4mu_mass_np.array_equal(a, an_4mu_mass_np.rint(a))) or (not an_4mu_mass_np.array_equal(a, var)):
                raise AssertionError('Authorized primary data rectangles must have integer counts equal to sumw2.')
            totals[key] += float(a.sum())
            checked += 1
        del loaded, payload, w, v
        an_4mu_mass_gc.collect()
        if index % 20 == 0 or index == len(paths):
            print(f'4μ primary gated Data {index}/{len(paths)}', flush=True)
    return (totals, checked)

def an_4mu_mass__primary_reader_signature():
    tree = _an_logical_tree('abcd_an_4mu_mass')
    names = {'_primary_selection', '_read_primary_rectangles', '_assert_protected_slice', '_safe_window', '_primary_key'}
    return an_4mu_mass_hashlib.sha256(an_4mu_mass_json.dumps([an_4mu_mass_ast.dump(node, include_attributes=False) for node in tree.body if isinstance(node, an_4mu_mass_ast.FunctionDef) and node.name in names], sort_keys=True).encode()).hexdigest()
# END AN MODULE: abcd_an_4mu_mass

# BEGIN AN MODULE: abcd_an_data
'''AN VR data validation with a direct MC gate and protection of nominal DD A.

Apply the complete 120-model gate to each fixed-WP PP/PD/DP mass window. Reuse previously released values exactly and exclude DD before reading additional VR counts. Derived rectangles and mass/prompt combinations within a VR add no release restrictions.
'''
from pathlib import Path as an_data_Path
import hashlib as an_data_hashlib
import json as an_data_json
import sys as an_data_sys
import gc as an_data_gc
import numpy as an_data_np
import pandas as an_data_pd
import matplotlib.pyplot as an_data_plt
from scipy.linalg import qr as an_data_qr, solve_triangular as an_data_solve_triangular
from threadpoolctl import threadpool_limits as an_data_threadpool_limits
an_data_BUFFER = dict(a_iso=0.2, a_phi=2.7, b_iso=0.25, c_phi=2.0)
an_data_DISCLOSURE_POLICY = 'NOMINAL_DD_A_ONLY'
an_data_STATES = ('PP', 'PD', 'DP')
an_data_MASS_LEAVES = ((0.0, 50.0), (50.0, 100.0), (100.0, 150.0), (150.0, 200.0), (200.0, 300.0), (300.0, 400.0), (400.0, 600.0), (600.0, an_data_np.inf))

def an_data__run_data_studies(source_dir, mc_result):
    """Assemble direct-gated VR observations while excluding nominal DD A."""
    source_dir = an_data_Path(source_dir).resolve()
    records, prior_sources = an_data__public_records(source_dir)
    gates, measurements, proofs, prior_summary = ([], [], [], [])
    for state in an_data_STATES:
        keys = [key for key in mc_result['windows'] if (state, key) in mc_result['backgrounds']]
        if not keys:
            continue
        reference = mc_result['backgrounds'][state, keys[0]]
        atomic = an_data__atomic_geometry(reference)
        masks, counts = an_data__public_masks(records, state, atomic)
        basis, responses, rank = an_data__public_basis(masks, counts)
        prior_summary.append(dict(plane=state, public_masks=len(masks), public_rank=rank, atomic_cells=len(atomic)))
        for key in keys:
            low, high = mc_result['windows'][key]
            high = an_data_np.inf if high is None else float(high)
            background = mc_result['backgrounds'][state, key]
            signals = mc_result['signals'][state, key]
            gate_rows = an_data__mc_gate(background, signals)
            identity = dict(plane=state, mass_key=key, mass_low=float(low), mass_high=high)
            for row in gate_rows:
                gates.append(dict(identity, **row))
            pure = all((row['purity_pass'] for row in gate_rows))
            values = {}
            for region, mask in an_data__region_masks(atomic, float(low), high).items():
                coefficients = basis.T @ mask.astype(float)
                residual = mask.astype(float) - basis @ coefficients
                known = bool(an_data_np.max(an_data_np.abs(residual), initial=0.0) < 1e-08)
                proof = dict(identity, region=region, mc_gate_pass=pure, audit_stage='EXISTING_PUBLIC_ROW_SPACE_CHECK', previously_identifiable=known, row_space_residual=float(an_data_np.max(an_data_np.abs(residual), initial=0.0)), new_public_linear_functionals=0, original_data_queried=False)
                proofs.append(proof)
                if pure and known:
                    value = float(coefficients @ responses)
                    if value < -1e-06 or not an_data_np.isclose(value, round(value), atol=1e-06):
                        raise AssertionError('Linear reconstruction of released data observations must yield nonnegative integers.')
                    values[region] = float(round(value))
            available = bool(pure and len(values) == 4)
            reason = 'EXACT_PUBLIC_ROW_SPACE_REUSE' if available else 'MC_CONTAMINATION_OR_UNSUPPORTED_BACKGROUND' if not pure else 'AWAITING_NOMINAL_A_PROTECTED_VR_READ'
            row = dict(identity, display_allowed=available, mc_gate_pass=pure, reason=reason, source='DATA', nominal_A_evaluated=False, disclosure_policy=an_data_DISCLOSURE_POLICY, nominal_A_protection_pass=True, joint_disclosure_evaluated=False, original_data_queried=False, max_S_B=max((g['max_S_B'] for g in gate_rows if an_data_np.isfinite(g['max_S_B'])), default=an_data_np.nan))
            row['reason_ko'] = 'Reconstructed exactly from released observations' if available else 'Failed the MC contamination or background statistical support requirement' if not pure else 'Passed the direct MC gate; awaiting a VR query that excludes nominal DD A'
            row.update(an_data__data_statistics(values) if available else an_data__blank_statistics())
            measurements.append(row)
    closure = an_data_pd.DataFrame(measurements)
    proof = an_data_pd.DataFrame(proofs)
    gate = an_data_pd.DataFrame(gates)
    closure, new_tables, new_metadata = an_data__new_pp_mass_data(source_dir, mc_result, records, closure)
    hidden = closure.loc[~closure.display_allowed]
    if not hidden[list('ABCD') + ['pred', 'pred_error', 'kappa', 'kappa_error']].isna().all().all():
        raise AssertionError('All data values blocked from display must be NaN.')
    figures, captions = an_data__figures(closure, gate)
    metadata = dict(nominal_A_evaluated=False, signal_hypotheses=120, data_policy='Reuse or query only PP/PD/DP selections passing the direct MC gate; exclude nominal DD A', disclosure_policy=an_data_DISCLOSURE_POLICY, nominal_A_protection_pass=True, joint_disclosure_evaluated=False, unreleased_policy="Block data when the window's own MC gate fails", mass_threshold='M>=150 follows the stored histogram edges; strict >150 requires a separate check', available_closures=int(closure.display_allowed.sum()), blocked_closures=int((~closure.display_allowed).sum()))
    metadata.update(new_metadata)
    tables = dict(data_mass_closure=closure, data_mass_mc_gate=gate, data_row_space_audit=proof, data_public_basis=an_data_pd.DataFrame(prior_summary), data_public_inputs=an_data_pd.DataFrame(prior_sources))
    tables.update(new_tables)
    return (figures, tables, captions, metadata)

def an_data__public_records(source_dir, include_prompt=False):
    base = source_dir.parent
    files = []
    for archive in ('09_20261026_reference', '09_20261027_sideband_reference', '09_20261027_iso_reference'):
        folder = base / archive
        manifest = folder / 'archive_manifest.json'
        document = an_data_json.loads(manifest.read_text())
        for relative, expected in document['files'].items():
            path = folder / relative
            if an_data_hashlib.sha256(path.read_bytes()).hexdigest() != expected:
                raise AssertionError('The SHA256 of a previously released archive has changed: ' + str(path))
        for name in ('mass_closure', 'strata_closure', 'sbvr_closure', 'sv_closure'):
            path = folder / source_dir.name / (name + '.csv')
            if path.is_file():
                files.append(path)
    files += [source_dir / (name + '.csv') for name in ('if_vr_closure', 'vd_closure1d', 'vd_bins')]
    mass_defaults = {}
    for directory, name, mass in (('01_2mu2e_VR1_summary_outputs', 'scan.csv', 'low'), ('03_2mu2e_VR2_summary_outputs', 'scan.csv', 'intermediate'), ('07_2mu2e_comprehensive_outputs', 'mass_scan.csv', 'all')):
        path = base / directory / name
        files.append(path)
        mass_defaults[path] = mass
    records, sources = ([], [])
    for path in files:
        frame = an_data_pd.read_csv(path, float_precision='round_trip')
        selected = frame.display_allowed.eq(True) if 'display_allowed' in frame else frame.approved.eq(True)
        if 'source' in frame:
            selected &= frame.source.eq('DATA')
        frame = frame.loc[selected & frame.plane.isin(an_data_STATES)]
        for row in frame.to_dict('records'):
            if not include_prompt and row.get('prompt_group', 'all') != 'all':
                continue
            if path in mass_defaults:
                row['mass_slice'] = mass_defaults[path]
            row['_table'] = path.stem
            records.append(row)
        sources.append(dict(path=str(path), sha256=an_data_hashlib.sha256(path.read_bytes()).hexdigest(), reused_rows=len(frame), original_data_file=False))
    an_records, an_sources = an_data__immutable_an_public_records(source_dir)
    records.extend(an_records)
    sources.extend(an_sources)
    return (records, sources)

def an_data__atomic_geometry(plane):
    x = an_data_np.r_[plane['xedges'], an_data_np.inf]
    y = an_data_np.r_[-an_data_np.inf, plane['yedges'], an_data_np.inf]
    return an_data_pd.DataFrame([dict(mass_low=lo, mass_high=hi, xlow=x[i], xhigh=x[i + 1], ylow=y[j], yhigh=y[j + 1]) for lo, hi in an_data_MASS_LEAVES for i in range(len(x) - 1) for j in range(len(y) - 1)])

def an_data__rectangle(atomic, low, high, xlow, xhigh, ylow, yhigh):
    return ((atomic.mass_low >= low) & (atomic.mass_high <= high) & (atomic.xlow >= xlow) & (atomic.xhigh <= xhigh) & (atomic.ylow >= ylow) & (atomic.yhigh <= yhigh)).to_numpy(bool)

def an_data__region_masks(atomic, low, high, spec=None):
    spec = an_data_BUFFER if spec is None else spec
    return dict(A=an_data__rectangle(atomic, low, high, 0.0, spec['a_iso'], spec['a_phi'], an_data_np.inf), B=an_data__rectangle(atomic, low, high, spec['b_iso'], an_data_np.inf, spec['a_phi'], an_data_np.inf), C=an_data__rectangle(atomic, low, high, 0.0, spec['a_iso'], -an_data_np.inf, spec['c_phi']), D=an_data__rectangle(atomic, low, high, spec['b_iso'], an_data_np.inf, -an_data_np.inf, spec['c_phi']))

def an_data__public_masks(records, state, atomic):
    masks, counts, seen = ([], [], {})

    def add(mask, count):
        if not mask.any() or not an_data_np.isfinite(count):
            return
        if count < 0 or not an_data_np.isclose(count, round(count), atol=1e-08):
            raise AssertionError('Previously released data must have nonnegative integer counts.')
        token = an_data_np.packbits(mask).tobytes()
        if token in seen:
            an_data_np.testing.assert_allclose(seen[token], count, rtol=0, atol=1e-08)
        else:
            seen[token] = count
            masks.append(mask)
            counts.append(float(count))
    for row in records:
        if row['plane'] != state:
            continue
        mass = row.get('mass_slice')
        if 'mass_low' in row:
            low, high = (row['mass_low'], row['mass_high'])
        else:
            low, high = {'low': (0.0, 150.0), 'intermediate': (150.0, 300.0), 'all': (0.0, an_data_np.inf)}[mass]
        if ((atomic.mass_low < low) & (low < atomic.mass_high)).any() or ((atomic.mass_low < high) & (high < atomic.mass_high)).any():
            continue
        if row['_table'] == 'vd_bins':
            mask = an_data__rectangle(atomic, low, high, row['physical_xlow'], row['physical_xhigh'], row['physical_ylow'], row['physical_yhigh'])
            add(mask, row['data'])
        else:
            spec = {name: row[name] for name in an_data_BUFFER} if 'a_iso' in row else dict(a_iso=row['tx'], b_iso=row['tx'], a_phi=row['ty'], c_phi=row['ty'])
            for region, mask in an_data__region_masks(atomic, low, high, spec).items():
                add(mask, row[region])
    return (masks, an_data_np.asarray(counts))

def an_data__public_basis(masks, counts):
    matrix = an_data_np.asarray(masks, float)
    if not len(matrix):
        raise AssertionError('No previously released observations are available.')
    with an_data_threadpool_limits(limits=1, user_api='blas'):
        q, r, pivots = an_data_qr(matrix.T, mode='economic', pivoting=True)
        rank = int(an_data_np.count_nonzero(an_data_np.abs(an_data_np.diag(r)) > 1e-09))
        basis = q[:, :rank]
        responses = an_data_solve_triangular(r[:rank, :rank].T, counts[pivots[:rank]], lower=True)
    an_data_np.testing.assert_allclose(matrix @ basis @ responses, counts, rtol=0, atol=1e-06, err_msg='Previously released observations are inconsistent.')
    return (basis, responses, rank)

def an_data__plane_masks(plane):
    x = an_data_np.r_[-an_data_np.inf, plane['xedges']][:, None]
    y = an_data_np.r_[-an_data_np.inf, plane['yedges']][None, :]
    return dict(A=(x >= 0) & (x < 0.2) & (y >= 2.7), B=(x >= 0.25) & (y >= 2.7), C=(x >= 0) & (x < 0.2) & (y < 2.0), D=(x >= 0.25) & (y < 2.0))

def an_data__mc_gate(background, signals):
    names = sorted(signals)
    if len(names) != 120:
        raise AssertionError('Each selection requires 120 separate signal hypotheses.')
    rows = []
    for region, mask in an_data__plane_masks(background).items():
        b = float(background['values'][mask].sum())
        vb = float(background['variances'][mask].sum())
        s = an_data_np.asarray([signals[name]['values'][mask].sum() for name in names])
        valid = bool(b > 1e-08 and vb >= 0 and an_data_np.isfinite([b, vb]).all() and an_data_np.isfinite(s).all() and (s >= 0).all())
        worst = int(an_data_np.argmax(s))
        maximum = float(s[worst] / b) if valid else an_data_np.nan
        rows.append(dict(region=region, background=b, var_background=vb, signal_max=float(s[worst]), background_error=an_data_np.sqrt(vb), max_S_B=maximum, worst_sample=names[worst], signal_hypotheses=120, valid_background=valid, purity_pass=bool(valid and maximum < 0.1)))
    return rows

def an_data__blank_statistics():
    return {name: an_data_np.nan for name in list('ABCD') + ['pred', 'pred_error', 'kappa', 'kappa_error']}

def an_data__data_statistics(values):
    a, b, c, d = (values[r] for r in 'ABCD')
    result = dict(values, pred=an_data_np.nan, pred_error=an_data_np.nan, kappa=an_data_np.nan, kappa_error=an_data_np.nan)
    if d <= 0:
        return result
    pred = b * c / d
    result['pred'] = pred
    if b <= 0 or c <= 0:
        return result
    variance = pred ** 2 * (1 / b + 1 / c + 1 / d)
    result.update(pred_error=an_data_np.sqrt(variance), kappa=a / pred, kappa_error=an_data_np.sqrt(a / pred ** 2 + a * a * variance / pred ** 4))
    return result

def an_data__figures(closure, gate):
    figures, captions = ([], {})
    selected = closure.loc[closure.mass_key.eq('intermediate') & closure.display_allowed]
    if len(selected):
        selected = selected.set_index('plane').reindex(an_data_STATES).dropna(subset=['kappa'])
        fig, ax = an_data_plt.subplots(figsize=(5.4, 4.0), layout='constrained')
        x = an_data_np.arange(len(selected))
        ax.axhline(1, color='0.5', linestyle='--', linewidth=1)
        ax.errorbar(x, selected.kappa, yerr=selected.kappa_error, fmt='o', color='black', capsize=3)
        ax.set(xticks=x, xticklabels=selected.index, ylabel='$\\kappa$', xlim=(-0.5, len(selected) - 0.5))
        ax.text(0.03, 0.97, '$2\\mu2e$, $150 \\leq M_{\\mathrm{LJ,LJ}} < 300$ GeV', transform=ax.transAxes, va='top', fontsize=11)
        figures.append(('data_intermediate_closure', fig))
        captions['data_intermediate_closure'] = 'Intermediate data closure at the adopted buffer WP. PP/PD/DP are ordered as μ-LJ/EGM-LJ. Errors propagate counting uncertainties; the PD nonclosure correction and treatment of the DD transfer remain open.'
    for prefix, name, xlabel in [('bin_', 'data_mass_bins_closure', '$M_{\\mathrm{LJ,LJ}}$ [GeV]'), ('ge_', 'data_mass_lower_bound_closure', '$M_{\\mathrm{LJ,LJ}}^{\\min}$ [GeV]')]:
        shown = closure.loc[closure.mass_key.str.startswith(prefix) & closure.display_allowed & an_data_np.isfinite(closure.kappa)]
        if not len(shown):
            continue
        fig, ax = an_data_plt.subplots(figsize=(6.5, 4.0), layout='constrained')
        for state, color in zip(an_data_STATES, ('black', '#0072B2', '#D55E00')):
            part = shown.loc[shown.plane.eq(state)].sort_values('mass_low')
            if len(part):
                x = part.mass_low.to_numpy()
                if prefix == 'bin_':
                    finite = an_data_np.isfinite(part.mass_high)
                    part = part.loc[finite]
                    x = (part.mass_low.to_numpy() + part.mass_high.to_numpy()) / 2
                if len(part):
                    width = (part.mass_high.to_numpy() - part.mass_low.to_numpy()) / 2 if prefix == 'bin_' else None
                    ax.errorbar(x, part.kappa, xerr=width, yerr=part.kappa_error, fmt='o', capsize=3, color=color, label=state)
        ax.axhline(1, color='0.5', linestyle='--', linewidth=1)
        ax.set(xlabel=xlabel, ylabel='$\\kappa$')
        if not ax.get_legend_handles_labels()[0]:
            an_data_plt.close(fig)
            continue
        ax.legend(frameon=False)
        figures.append((name, fig))
        captions[name] = 'Only data closure passing the MC gate is shown: either exactly reconstructed from previous releases or measured in a directly MC-gated VR excluding nominal DD A. Missing points do not denote zero. Horizontal error bars span the mass bin. ' + ('Lower-bound points share events.' if prefix == 'ge_' else 'Mass bins do not overlap.')
    nominal = gate.loc[gate.plane.eq('PP') & gate.mass_key.eq('nominal')]
    if len(nominal):
        fig, ax = an_data_plt.subplots(figsize=(5.4, 3.8), layout='constrained')
        for index, row in enumerate(nominal.itertuples()):
            if an_data_np.isfinite(row.max_S_B):
                ax.plot(index, 100 * row.max_S_B, 'o', color='black')
        ax.axhline(10, color='#D55E00', linestyle='--', linewidth=1)
        ax.set(xticks=an_data_np.arange(len(nominal)), xticklabels=nominal.region, ylabel='Max. $S/B_{\\mathrm{MC}}$ [%]')
        ax.text(0.03, 0.97, 'PP, $M_{\\mathrm{LJ,LJ}}\\geq150$ GeV', transform=ax.transAxes, va='top', fontsize=11)
        figures.append(('data_pp_ge150_mc_gate', fig))
        captions['data_pp_ge150_mc_gate'] = 'Regional MC contamination gate preceding the data closure measurement in PP at M≥150 GeV with no upper bound. Each point gives the maximum S/B across 120 models. All four ABCD regions must be below 10%, and data queries are restricted to PP/PD/DP.'
    return (figures, captions)

def an_data_run_data_studies(source_dir, mc_result):
    'Evaluate the direct MC gate, reuse of previous releases and exclusion of DD A with one BLAS thread.'
    with an_data_threadpool_limits(limits=1, user_api='blas'):
        return an_data__run_data_studies(source_dir, mc_result)

def an_data__new_pp_mass_data(source_dir, mc_result, records, closure):
    """Read pending direct-gated PP/PD/DP windows; never request DD."""
    mass_data = _an_module('abcd_an_mass_data')
    pending = closure.loc[closure.mc_gate_pass & ~closure.display_allowed].copy()
    pending = pending.sort_values(['plane', 'mass_low', 'mass_high'], kind='stable')
    approved = pending.drop_duplicates(['plane', 'mass_low', 'mass_high']).to_dict('records')
    tables = dict(data_new_mass_release=an_data_pd.DataFrame(), data_new_mass_disclosure=an_data_pd.DataFrame(), data_new_mass_exhaustive=an_data_pd.DataFrame(), data_new_mass_inputs=an_data_pd.DataFrame())
    metadata = dict(disclosure_policy=an_data_DISCLOSURE_POLICY, nominal_A_protection_pass=True, joint_disclosure_evaluated=False, original_data_files_opened=0, new_public_linear_functionals=0 if not approved else None, new_data_queries=0, new_vr_windows_queried=0, joint_audit_accepted=None, joint_audit_rejected=None, unsafe_newly_identifiable_regions=None)
    if not approved:
        return (closure, tables, metadata)
    gate_rows = []
    canonical = {(row['plane'], row['mass_low'], row['mass_high']): row['mass_key'] for row in approved}
    for row in approved:
        for gate in an_data__mc_gate(mc_result['backgrounds'][row['plane'], row['mass_key']], mc_result['signals'][row['plane'], row['mass_key']]):
            gate_rows.append(dict(plane=row['plane'], mass_low=row['mass_low'], mass_high=row['mass_high'], **gate))
    data, inputs = mass_data._read_approved(source_dir, approved, gate_table=an_data_pd.DataFrame(gate_rows))
    releases = []
    for row in pending.to_dict('records'):
        mask = closure.plane.eq(row['plane']) & closure.mass_key.eq(row['mass_key'])
        if int(mask.sum()) != 1:
            raise AssertionError('Each direct-gated VR query must be unique.')
        key = canonical[row['plane'], row['mass_low'], row['mass_high']]
        for field, value in an_data__data_statistics(data[row['plane'], key]).items():
            closure.loc[mask, field] = value
        closure.loc[mask, 'display_allowed'] = True
        closure.loc[mask, 'original_data_queried'] = True
        closure.loc[mask, 'reason'] = 'DIRECT_MC_GATE_AND_NOMINAL_A_PROTECTION_PASS'
        closure.loc[mask, 'reason_ko'] = 'Query VR data after passing the direct MC gate and excluding DD'
        releases.append(dict(plane=row['plane'], mass_key=row['mass_key'], mass_low=row['mass_low'], mass_high=row['mass_high'], mc_gate_pass=True, disclosure_policy=an_data_DISCLOSURE_POLICY, nominal_A_protection_pass=True, joint_disclosure_evaluated=False, joint_disclosure_pass=None, rank_increment=None, unsafe_regions_newly_identifiable=None, reason='DIRECT_MC_GATE_AND_NOMINAL_A_PROTECTION_PASS'))
    audit = [dict(plane=state, disclosure_policy=an_data_DISCLOSURE_POLICY, nominal_A_protection_pass=True, nominal_A_evaluated=False, joint_disclosure_evaluated=False, joint_newly_identifiable_unsafe=None, accepted_queries=sum((row['plane'] == state for row in approved))) for state in an_data_STATES]
    mass_data._save_releases(source_dir, closure, audit, inputs, mc_result, disclosure_policy=an_data_DISCLOSURE_POLICY, nominal_A_protection_pass=True, joint_disclosure_evaluated=False)
    metadata.update(original_data_files_opened=len(inputs), new_data_queries=4 * len(approved), new_vr_windows_queried=len(approved))
    tables.update(data_new_mass_release=an_data_pd.DataFrame(releases), data_new_mass_disclosure=an_data_pd.DataFrame(audit), data_new_mass_exhaustive=an_data_pd.DataFrame(audit), data_new_mass_inputs=an_data_pd.DataFrame(inputs))
    return (closure, tables, metadata)

def an_data__pp_atomic_mc(reference, mc_result):
    """Use the exact native mass and 2D bins of every PP MC hypothesis."""
    atoms = an_data__atomic_geometry(reference)
    atoms['leaf'] = [f'mass_{low:g}_{high:g}' for low, high in zip(atoms.mass_low, atoms.mass_high)]
    values, variances, signals, signal_variances = ([], [], [], [])
    names = sorted(mc_result['signals']['PP', 'all'])
    if len(names) != 120:
        raise AssertionError('The joint PP audit requires 120 distinct signal models.')
    for low, high in an_data_MASS_LEAVES:
        found = [key for key, bounds in mc_result['windows'].items() if float(bounds[0]) == low and (an_data_np.inf if bounds[1] is None else float(bounds[1])) == high and key.startswith('bin_')]
        if len(found) != 1:
            raise AssertionError('An MC projection is required for the PP native mass leaf.')
        key = found[0]
        plane = mc_result['backgrounds']['PP', key]
        models = mc_result['signals']['PP', key]
        if sorted(models) != names:
            raise AssertionError('All mass leaves must use the same signal models.')
        values.append(plane['values'][1:, :].ravel())
        variances.append(plane['variances'][1:, :].ravel())
        signals.append(an_data_np.asarray([models[name]['values'][1:, :].ravel() for name in names]))
        signal_variances.append(an_data_np.asarray([models[name]['variances'][1:, :].ravel() for name in names]))
    atomic = dict(atoms=atoms, values=an_data_np.concatenate(values), variances=an_data_np.concatenate(variances), signals=an_data_np.concatenate(signals, axis=1), signal_variances=an_data_np.concatenate(signal_variances, axis=1), signal_names=names)
    for field in ('values', 'variances'):
        an_data_np.testing.assert_allclose(atomic[field].reshape(len(an_data_MASS_LEAVES), -1).sum(axis=0), reference[field][1:, :].ravel(), rtol=1e-10, atol=1e-08)
    for index, name in enumerate(names):
        original = mc_result['signals']['PP', 'all'][name]
        for field, native in (('signals', 'values'), ('signal_variances', 'variances')):
            an_data_np.testing.assert_allclose(atomic[field][index].reshape(len(an_data_MASS_LEAVES), -1).sum(axis=0), original[native][1:, :].ravel(), rtol=1e-10, atol=1e-08)
    if not all((an_data_np.isfinite(atomic[field]).all() and (atomic[field] >= -1e-08).all() for field in ('values', 'variances', 'signals', 'signal_variances'))):
        raise AssertionError('The MC moments for the joint audit must be finite and nonnegative.')
    return atomic

def an_data__read_approved_pp(source_dir, approved):
    """Read only PP slices after every MC-only joint audit has passed."""
    common = _an_module('abcd_an_common')
    configuration = an_data_json.loads((source_dir / 'manifest.json').read_text())['configuration']
    production = _an_01_production_path(configuration['bkg_dir'])
    data_dir = production.with_name(production.name.replace('_bkg_', '_data_'))
    paths = sorted(data_dir.glob('*.coffea'))
    previous = _an_01_data_manifest(source_dir)
    if len(paths) != 68 or set(map(str, paths)) != set(previous.index):
        raise AssertionError('Only the same 68 original data files from the existing production are allowed.')
    inputs = []
    for path in paths:
        record = common.candidate_input_record(path, 'MC exhaustive-joint-audited PP native mass ABCD only')
        old = previous.loc[str(path)]
        if (record['sha256'], record['size_bytes']) != (old.sha256, old.size_bytes):
            raise AssertionError('A data input SHA256 differs from the one used for the released observations.')
        inputs.append(record)
    output = {row['mass_key']: {region: 0.0 for region in 'ABCD'} for row in approved}
    for index, path in enumerate(paths, 1):
        loaded, payload = common._extension_data_payload(path)
        weights, variances, edges = common._comparison_current_cube(payload, path, configuration)
        split = common._comparison_split
        for row in approved:
            if row['plane'] != 'PP' or not row['mc_gate_pass'] or (not row['mass_key'].startswith('bin_')):
                raise AssertionError('Data queries are restricted to authorized PP native mass selections.')
            low, high = (row['mass_low'], row['mass_high'])
            for region in 'ABCD':
                iso = slice(split(edges['iso0'], 0.0), split(edges['iso0'], 0.2)) if region in 'AC' else slice(split(edges['iso0'], 0.25), None)
                angle = slice(split(edges['abs_dphi'], 2.7), None) if region in 'AB' else slice(None, split(edges['abs_dphi'], 2.0))
                selection = (iso, slice(split(edges['iso1'], 0.0), split(edges['iso1'], 0.5)), slice(split(edges['disp0'], 2.5), None), slice(None, split(edges['disp1'], 0.5)), angle, slice(split(edges['ljlj_mass'], low), None if not an_data_np.isfinite(high) else split(edges['ljlj_mass'], high)))
                value, variance = (weights[selection], variances[selection])
                if not an_data_np.isfinite(value).all() or (value < 0).any() or (not an_data_np.array_equal(value, an_data_np.rint(value))) or (not an_data_np.array_equal(value, variance)):
                    raise AssertionError('An authorized PP data slice must have integer counts and sumw2=count.')
                output[row['mass_key']][region] += float(value.sum())
        del loaded, payload, weights, variances
        an_data_gc.collect()
        if index % 20 == 0 or index == len(paths):
            print(f'AN approved PP native mass data {index}/{len(paths)}', flush=True)
    return (output, inputs)

def an_data__immutable_an_public_records(source_dir):
    """Keep already published AN observations independent of overwritten reports."""
    reference = _an_01_reference_dir()
    files = [reference / name for name in (
        'an_public_mass_release_2f5d768f72bc5adc.json',
        'an_public_mass_release_legacy_pp50_100.json',
        'an_public_mass_release_nominal_dd_a_only.json',
    )]
    cache = an_data_Path(__file__).resolve().parent / '01_2MU2E_AN_outputs' / 'cache'
    files.extend(sorted(cache.glob('an_public_mass_release_*.json')))
    records, sources, observations = ([], [], {})
    seen_payloads = set()
    for path in files:
        document = an_data_json.loads(path.read_text())
        payload = document['payload']
        canonical = an_data_json.dumps(payload, sort_keys=True, ensure_ascii=False, separators=(',', ':'))
        if an_data_hashlib.sha256(canonical.encode()).hexdigest() != document['sha256']:
            raise AssertionError('The immutable snapshot hash of released AN observations has changed.')
        validated = an_data__validated_an_snapshot_records(payload)
        if document['sha256'] in seen_payloads:
            continue
        seen_payloads.add(document['sha256'])
        for record in validated:
            identity = an_data__snapshot_record_key(record)
            counts = tuple((record[region] for region in 'ABCD'))
            if identity in observations:
                if observations[identity] != counts:
                    raise AssertionError('The data count for the same released selection differs between snapshots.')
                continue
            observations[identity] = counts
            record['_table'] = 'immutable_an_mass_release'
            records.append(record)
        sources.append(dict(path=str(path), sha256=an_data_hashlib.sha256(path.read_bytes()).hexdigest(), reused_rows=len(payload['records']), original_data_file=False))
    return (records, sources)

def an_data__write_public_snapshot(path, payload):
    """Write a new immutable release record; an existing snapshot is never replaced."""
    canonical = an_data_json.dumps(payload, sort_keys=True, ensure_ascii=False, separators=(',', ':'))
    document = dict(payload=payload, sha256=an_data_hashlib.sha256(canonical.encode()).hexdigest())
    path.parent.mkdir(parents=True, exist_ok=True)
    try:
        with path.open('x') as handle:
            handle.write(an_data_json.dumps(document, ensure_ascii=False, indent=2) + '\n')
    except FileExistsError:
        existing = an_data_json.loads(path.read_text())
        if existing != document:
            raise AssertionError('An existing immutable release snapshot cannot be overwritten.')

def an_data__validated_an_snapshot_records(payload):
    """Validate historical joint releases or the explicitly selected current policy."""
    if payload.get('all_120_model_purity_pass') is not True or payload.get('nominal_A_evaluated') is not False:
        raise AssertionError('An AN data release snapshot must retain the full 120-model gate and protect nominal DD A.')
    policy = payload.get('disclosure_policy')
    if policy == an_data_DISCLOSURE_POLICY:
        if payload.get('nominal_A_protection_pass') is not True or payload.get('joint_disclosure_evaluated') is not False or 'joint_newly_identifiable_unsafe' not in payload or (payload['joint_newly_identifiable_unsafe'] is not None):
            raise AssertionError('The current release policy must record protection of nominal A and that no joint audit was performed.')
    elif policy is not None or payload.get('joint_newly_identifiable_unsafe') != 0:
        raise AssertionError('A prior release snapshot requires evidence of its original joint-zero audit.')
    if not isinstance(payload.get('records'), list):
        raise AssertionError('Released observation records must be a list.')
    records = []
    for item in payload['records']:
        record = dict(item)
        if record.get('plane') not in (*an_data_STATES, 'DD'):
            raise AssertionError('The AN data release snapshot contains an invalid displacement state.')
        if record.get('source') != 'DATA' or record.get('display_allowed') is not True:
            raise AssertionError('Store only data observations authorized for release in the snapshot.')
        if record.get('nominal_A_evaluated', False) is not False:
            raise AssertionError('An individual released observation must exclude nominal DD data A.')
        if not isinstance(record.get('mass_key'), str) or not record['mass_key']:
            raise AssertionError('A released mass window requires an identifier.')
        for field, boundary in an_data_BUFFER.items():
            value = float(record[field])
            if not an_data_np.isfinite(value) or not an_data_np.isclose(value, boundary, rtol=0, atol=1e-12):
                raise AssertionError('The buffer geometry in the released snapshot must match the current fixed selection.')
            record[field] = float(boundary)
        low = float(record['mass_low'])
        high = an_data_np.inf if record['mass_high'] is None else float(record['mass_high'])
        if not an_data_np.isfinite(low) or low < 0 or an_data_np.isnan(high) or (high <= low):
            raise AssertionError('Released mass windows require physical bounds with 0≤lower<upper.')
        if not an_data__nominal_A_safe_mass_window(record['plane'], low, high) or (record['plane'] == 'DD' and policy != an_data_DISCLOSURE_POLICY):
            raise AssertionError('The current policy allows DD releases only for M<150 GeV windows.')
        record.update(mass_low=low, mass_high=high)
        for region in 'ABCD':
            count = record[region]
            if isinstance(count, (bool, an_data_np.bool_)):
                raise AssertionError('Boolean values are invalid data counts.')
            count = float(count)
            if not an_data_np.isfinite(count) or count < 0 or count != an_data_np.rint(count):
                raise AssertionError('Released A/B/C/D data must have finite nonnegative integer counts.')
            record[region] = count
        records.append(record)
    return records

def an_data__snapshot_record_key(record):
    """Identify the actual observation geometry, independently of window aliases."""
    high = an_data_np.inf if record['mass_high'] is None else float(record['mass_high'])
    return (record['plane'], float(record['mass_low']), high, *(float(record[field]) for field in an_data_BUFFER))

def an_data__write_policy_snapshot(path, payload):
    """Atomically update the one active policy snapshot, preserving prior observations."""
    import os
    import re
    import tempfile
    path = an_data_Path(path).resolve()
    expected = an_data_Path(__file__).resolve().parent / '01_2MU2E_AN_outputs' / 'cache' / 'an_public_mass_release_nominal_dd_a_only.json'
    if path != expected:
        raise ValueError('The current-policy snapshot may be saved only to the fixed active file path.')
    if payload.get('disclosure_policy') != an_data_DISCLOSURE_POLICY:
        raise AssertionError('The active snapshot requires the specified current release policy.')
    new_records = an_data__validated_an_snapshot_records(payload)
    original = path.read_bytes() if path.exists() else None
    previous = {}
    if original is not None:
        document = an_data_json.loads(original)
        previous = document['payload']
        canonical = an_data_json.dumps(previous, sort_keys=True, ensure_ascii=False, separators=(',', ':'))
        if an_data_hashlib.sha256(canonical.encode()).hexdigest() != document['sha256']:
            raise AssertionError('The payload hash of the existing active release snapshot does not match.')
        if previous.get('disclosure_policy') != an_data_DISCLOSURE_POLICY:
            raise AssertionError('The release policy of the active snapshot cannot be changed.')
    old_records = an_data__validated_an_snapshot_records(previous) if previous else []
    observations, aliases = ({}, {})
    for record in old_records + new_records:
        identity = an_data__snapshot_record_key(record)
        alias = (record['plane'], record['mass_key'])
        if alias in aliases and aliases[alias] != identity:
            raise AssertionError('The geometry of a previously recorded mass-window identifier cannot be changed.')
        aliases[alias] = identity
        if identity in observations:
            if any((observations[identity][region] != record[region] for region in 'ABCD')):
                raise AssertionError('The data count for the same previously released selection cannot be changed.')
            continue
        observations[identity] = dict(record, mass_high=None if an_data_np.isinf(record['mass_high']) else record['mass_high'])
    merged = dict(previous, **payload)
    merged['records'] = list(observations.values())
    source_hashes = {}
    for field in ('data_source_sha256', 'source_sha256'):
        sources = {}
        for entries in (previous.get(field, {}), payload.get(field, {})):
            if not isinstance(entries, dict):
                raise AssertionError('Input SHA256 provenance must map paths or names to hashes.')
            for source, digest in entries.items():
                if not isinstance(digest, str) or not re.fullmatch('[0-9a-f]{64}', digest):
                    raise AssertionError('Input provenance requires a valid SHA256.')
                if source in source_hashes and source_hashes[source] != digest:
                    raise AssertionError('The SHA256 of a given source input cannot be changed.')
                source_hashes[source] = digest
                sources[source] = digest
        if sources or field in previous or field in payload:
            merged[field] = sources
    field = 'original_data_manifest_sha256'
    if field in previous and field in payload and (previous[field] != payload[field]):
        raise AssertionError('The original data manifest SHA256 cannot be changed.')
    an_data__validated_an_snapshot_records(merged)
    canonical = an_data_json.dumps(merged, sort_keys=True, ensure_ascii=False, separators=(',', ':'), allow_nan=False)
    document = dict(payload=merged, sha256=an_data_hashlib.sha256(canonical.encode()).hexdigest())
    encoded = (an_data_json.dumps(document, ensure_ascii=False, indent=2, allow_nan=False) + '\n').encode()
    if original == encoded:
        return document
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(prefix='.' + path.name + '.', suffix='.tmp', dir=path.parent, delete=False) as handle:
            temporary = an_data_Path(handle.name)
            handle.write(encoded)
        if (path.read_bytes() if path.exists() else None) != original:
            raise AssertionError('Another process updated the active release snapshot during the save.')
        os.replace(temporary, path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)
    return document

def an_data__nominal_A_safe_mass_window(plane, low, high):
    """Keep nominal DD A at M>=150 disjoint from every released mass window."""
    if not an_data_np.isfinite(low) or low < 0 or an_data_np.isnan(high) or (high <= low):
        return False
    return plane in an_data_STATES or (plane == 'DD' and an_data_np.isfinite(high) and (high <= 150.0))
# END AN MODULE: abcd_an_data

# BEGIN AN MODULE: abcd_an_mass_data
'''Mass-window data comparison at the fixed WP with a direct MC gate and protection of nominal DD A.

The 36 windows reuse results from the 78 native windows under the same policy. Window selection does not use the observed counts or κ. Leave historical joint-policy snapshots untouched.
'''
from pathlib import Path as an_mass_data_Path
import gc as an_mass_data_gc
import hashlib as an_mass_data_hashlib
import json as an_mass_data_json
import sys as an_mass_data_sys
import numpy as an_mass_data_np
import pandas as an_mass_data_pd
import matplotlib.pyplot as an_mass_data_plt
from matplotlib.colors import Normalize as an_mass_data_Normalize
from matplotlib.patches import Patch as an_mass_data_Patch, Rectangle as an_mass_data_Rectangle
from threadpoolctl import threadpool_limits as an_mass_data_threadpool_limits
an_mass_data_BUFFER, an_mass_data_STATES, an_mass_data_MASS_LEAVES, an_mass_data__public_records, an_mass_data__public_basis, an_mass_data__region_masks, an_mass_data__rectangle, an_mass_data__data_statistics, an_mass_data__blank_statistics, an_mass_data__write_public_snapshot, an_mass_data__nominal_A_safe_mass_window = (_an_get('abcd_an_data', 'BUFFER'), _an_get('abcd_an_data', 'STATES'), _an_get('abcd_an_data', 'MASS_LEAVES'), _an_get('abcd_an_data', '_public_records'), _an_get('abcd_an_data', '_public_basis'), _an_get('abcd_an_data', '_region_masks'), _an_get('abcd_an_data', '_rectangle'), _an_get('abcd_an_data', '_data_statistics'), _an_get('abcd_an_data', '_blank_statistics'), _an_get('abcd_an_data', '_write_public_snapshot'), _an_get('abcd_an_data', '_nominal_A_safe_mass_window'))
an_mass_data_EDGES = (0.0, 50.0, 100.0, 150.0, 200.0, 300.0, 400.0, 600.0)

def an_mass_data_run_detailed_mass_data(source_dir, mc_result, mass_result, native_result=None, **options):
    """Reuse the same-policy native result for the established 36-window view."""
    with an_mass_data_threadpool_limits(limits=1, user_api='blas'):
        return an_mass_data__run(source_dir, mc_result, mass_result, native_result=native_result)

def an_mass_data__run(source_dir, mc_result, mass_result, native_result=None):
    DISCLOSURE_POLICY = _an_get('abcd_an_data', 'DISCLOSURE_POLICY')
    source_dir = an_mass_data_Path(source_dir).resolve()
    if native_result is None:
        run_native_mass_comparison = _an_get('abcd_an_mass_native_data', 'run_native_mass_comparison')
        cache = an_mass_data_Path(__file__).resolve().parent / '01_2MU2E_AN_outputs' / 'cache'
        native_result = run_native_mass_comparison(source_dir, mc_result, mass_result, cache_dir=cache)
    metadata = native_result['metadata']
    if metadata.get('disclosure_policy') != DISCLOSURE_POLICY or metadata.get('nominal_A_evaluated') is not False or metadata.get('nominal_A_protection_pass') is not True or (metadata.get('joint_disclosure_evaluated') is not False):
        raise AssertionError('The 36-window view may reuse only native results verified against the current policy and protection of nominal DD A.')
    prefix = 'data_native_mass43_'
    native_tables = native_result['tables']
    windows = an_mass_data__windows()
    frame = an_mass_data__native_window_subset(native_tables[prefix + 'closure'], windows)
    if len(frame) != len(windows) * len(an_mass_data_STATES):
        raise AssertionError('The native results must include all 36 existing windows for PP/PD/DP.')
    if frame.duplicated(['plane', 'mass_low', 'mass_high']).any() or not frame.plane.isin(an_mass_data_STATES).all():
        raise AssertionError('The 36 windows must have unique PP/PD/DP state and mass geometry combinations.')
    if not frame.loc[~frame.display_allowed, list('ABCD') + ['pred', 'pred_error', 'kappa', 'kappa_error']].isna().all().all():
        raise AssertionError('Data that fail the direct MC gate must remain NaN.')
    an_mass_data__regression(frame, source_dir)
    gates = an_mass_data__native_window_subset(native_tables[prefix + 'mc_gate'], windows)
    expected = mass_result['tables']['mass_window_region_gate']
    comparison_gate = gates.merge(expected, on=['plane', 'mass_low', 'mass_high', 'region'], suffixes=('_native', '_MC'), validate='one_to_one')
    if len(comparison_gate) != len(windows) * len(an_mass_data_STATES) * 4:
        raise AssertionError('All direct ABCD MC gates are required for the 36 windows.')
    for field in ('background', 'background_error', 'max_S_B'):
        an_mass_data_np.testing.assert_allclose(comparison_gate[field + '_native'], comparison_gate[field + '_MC'], rtol=1e-10, atol=1e-10, equal_nan=True)
    if not comparison_gate.purity_pass_native.eq(comparison_gate.purity_pass_MC).all():
        raise AssertionError('The existing MC gate cannot be changed.')
    tables = dict(data_detailed_mass_closure=frame, data_detailed_mass_mc_gate=gates, data_detailed_mass_team_comparison=an_mass_data__team_comparison(frame))
    for suffix in ('release', 'disclosure', 'exhaustive', 'public_basis', 'public_inputs', 'original_inputs', 'snapshots'):
        table = native_tables.get(prefix + suffix, an_mass_data_pd.DataFrame()).copy()
        tables['data_detailed_mass_' + suffix] = an_mass_data__native_window_subset(table, windows)
    figures, captions = an_mass_data__figures(frame)
    notes = an_mass_data__mass_policy_notes(figures)
    return dict(figures=figures, captions=captions, notes=notes, tables=tables, metadata=dict(status='Direct MC gate and nominal DD A protection; 36 windows reused from the native results', disclosure_policy=DISCLOSURE_POLICY, nominal_A_evaluated=False, nominal_A_protection_pass=True, joint_disclosure_evaluated=False, joint_newly_identifiable_unsafe=None, unsafe_newly_identifiable_regions=None, original_data_files_opened=0, additional_original_data_files_opened=0, shared_native_original_data_files_opened=metadata.get('original_data_files_opened', 0), current_nominal_mass_unchanged=True, signal_hypotheses=120, windows_per_plane=len(windows), native_result_reused=True, available_closures=int(frame.display_allowed.sum()), mc_gate_failed=int((~frame.mc_gate_pass).sum()), new_joint_accepted=None, new_joint_rejected=None, new_public_linear_functionals=0, data_used_for_window_selection=False, input_provenance='Inputs and release records from the native 78-window results; this 36-window view performs no additional data I/O'))

def an_mass_data__windows():
    return [(f'm{lo:g}_{hi:g}', lo, hi) for index, lo in enumerate(an_mass_data_EDGES) for hi in an_mass_data_EDGES[index + 1:]] + [(f'm{lo:g}_inf', lo, an_mass_data_np.inf) for lo in an_mass_data_EDGES]

def an_mass_data__atomic_mc(mc_result, mass_result, state):
    reference = mc_result['backgrounds'][state, 'all']
    names = sorted(mc_result['signals'][state, 'all'])
    x = an_mass_data_np.r_[reference['xedges'], an_mass_data_np.inf]
    y = an_mass_data_np.r_[-an_mass_data_np.inf, reference['yedges'], an_mass_data_np.inf]
    geometry = an_mass_data_pd.DataFrame([dict(xlow=x[i], xhigh=x[i + 1], ylow=y[j], yhigh=y[j + 1]) for i in range(len(x) - 1) for j in range(len(y) - 1)])
    atoms, values, variances, signals, signal_variances, leaves = ([], [], [], [], [], [])
    for low, high in an_mass_data_MASS_LEAVES:
        key = f'bin_{low:g}_{high:g}' if an_mass_data_np.isfinite(high) else f'bin_{low:g}_inf'
        prompts = ('3', 'ge4') if state == 'PD' and low in (150.0, 200.0) else ('all',)
        for prompt in prompts:
            if prompt == 'all':
                background = mc_result['backgrounds'][state, key]
                models = mc_result['signals'][state, key]
            else:
                background = mass_result['prompt_backgrounds'][prompt, key]
                models = mass_result['prompt_signals'][prompt, key]
            if sorted(models) != names or len(names) != 120:
                raise AssertionError('All mass/prompt leaves require the same 120 signal models.')
            label = f'{key}_{prompt}'
            leaves.append(label)
            atoms.append(geometry.assign(mass_low=low, mass_high=high, prompt_group=prompt, leaf=label))
            values.append(background['values'][1:, :].ravel())
            variances.append(background['variances'][1:, :].ravel())
            signals.append(an_mass_data_np.array([models[name]['values'][1:, :].ravel() for name in names]))
            signal_variances.append(an_mass_data_np.array([models[name]['variances'][1:, :].ravel() for name in names]))
    result = dict(atoms=an_mass_data_pd.concat(atoms, ignore_index=True), values=an_mass_data_np.concatenate(values), variances=an_mass_data_np.concatenate(variances), signals=an_mass_data_np.concatenate(signals, axis=1), signal_variances=an_mass_data_np.concatenate(signal_variances, axis=1), signal_names=names, leaves=leaves)
    for field in ('values', 'variances'):
        an_mass_data_np.testing.assert_allclose(result[field].reshape(len(leaves), -1).sum(axis=0), reference[field][1:, :].ravel(), rtol=1e-10, atol=1e-08)
    for index, name in enumerate(names):
        original = mc_result['signals'][state, 'all'][name]
        for field, native in (('signals', 'values'), ('signal_variances', 'variances')):
            an_mass_data_np.testing.assert_allclose(result[field][index].reshape(len(leaves), -1).sum(axis=0), original[native][1:, :].ravel(), rtol=1e-10, atol=1e-08)
    if not all((an_mass_data_np.isfinite(result[field]).all() and (result[field] >= -1e-08).all() for field in ('values', 'variances', 'signals', 'signal_variances'))):
        raise AssertionError('Invalid atomic MC moments for the mass/prompt combinations.')
    return result

def an_mass_data__prior_masks(records, state, atoms):
    masks, counts, seen = ([], [], {})

    def add(mask, count):
        if not mask.any() or not an_mass_data_np.isfinite(count):
            return
        if count < 0 or not an_mass_data_np.isclose(count, round(count), atol=1e-08):
            raise AssertionError('A previous data count is not an integer.')
        token = an_mass_data_np.packbits(mask).tobytes()
        if token in seen:
            an_mass_data_np.testing.assert_allclose(seen[token], count, rtol=0, atol=1e-08)
        else:
            seen[token] = count
            masks.append(mask)
            counts.append(float(count))
    for row in records:
        if row['plane'] != state:
            continue
        if 'mass_low' in row:
            low, high = (row['mass_low'], row['mass_high'])
        else:
            low, high = {'low': (0.0, 150.0), 'intermediate': (150.0, 300.0), 'all': (0.0, an_mass_data_np.inf)}[row['mass_slice']]
        if ((atoms.mass_low < low) & (low < atoms.mass_high)).any() or ((atoms.mass_low < high) & (high < atoms.mass_high)).any():
            continue
        if row['_table'] == 'vd_bins':
            add(an_mass_data__rectangle(atoms, low, high, row['physical_xlow'], row['physical_xhigh'], row['physical_ylow'], row['physical_yhigh']), row['data'])
            continue
        spec = {name: row[name] for name in an_mass_data_BUFFER} if 'a_iso' in row else dict(a_iso=row['tx'], b_iso=row['tx'], a_phi=row['ty'], c_phi=row['ty'])
        for region, mask in an_mass_data__region_masks(atoms, low, high, spec).items():
            prompt = row.get('prompt_group', 'all')
            if prompt != 'all':
                mask = mask & atoms.prompt_group.eq(prompt).to_numpy()
            add(mask, row[region])
    return (masks, an_mass_data_np.asarray(counts))

def an_mass_data__gate(atomic, masks):
    rows, support = ([], [])
    for region, mask in masks.items():
        b = float(atomic['values'][mask].sum())
        v = float(atomic['variances'][mask].sum())
        s = atomic['signals'][:, mask].sum(axis=1)
        good = bool(b > 1e-08 and v >= 0 and an_mass_data_np.isfinite([b, v]).all() and an_mass_data_np.isfinite(s).all() and (s >= 0).all())
        worst = int(an_mass_data_np.argmax(s))
        maximum = float(s[worst] / b) if good else an_mass_data_np.nan
        neff = b * b / v if v > 0 else 0.0
        rows.append(dict(region=region, background=b, background_error=an_mass_data_np.sqrt(v), background_neff=neff, signal_max=float(s[worst]), worst_sample=atomic['signal_names'][worst], max_S_B=maximum, signal_hypotheses=120, purity_pass=bool(good and maximum < 0.1)))
        support.append(neff)
    return (rows, support)

def an_mass_data__read_approved(source_dir, approved, gate_table=None):
    approved = an_mass_data__preflight_approved(approved, gate_table=gate_table)
    if not approved:
        return ({}, [])
    source_dir = an_mass_data_Path(source_dir).resolve()
    common = _an_module('abcd_an_common')
    config = an_mass_data_json.loads((source_dir / 'manifest.json').read_text())['configuration']
    production = _an_01_production_path(config['bkg_dir'])
    paths = sorted(production.with_name(production.name.replace('_bkg_', '_data_')).glob('*.coffea'))
    previous = _an_01_data_manifest(source_dir)
    if len(paths) != 68 or set(map(str, paths)) != set(previous.index):
        raise AssertionError('The same 68 data files as in the prior release are required.')
    inputs = []
    for path in paths:
        record = common.candidate_input_record(path, 'Direct-MC-gated PP/PD/DP and DD M<150 slices; nominal DD A excluded')
        old = previous.loc[str(path)]
        if (record['sha256'], record['size_bytes']) != (old.sha256, old.size_bytes):
            raise AssertionError('A data input SHA256 differs from the one used in the prior release.')
        inputs.append(record)
    totals = {(row['plane'], row['mass_key']): {region: 0.0 for region in 'ABCD'} for row in approved}
    for index, path in enumerate(paths, 1):
        loaded, payload = common._extension_data_payload(path)
        w, v, edges = common._comparison_current_cube(payload, path, config)
        split = common._comparison_split
        for row in approved:
            state = row['plane']
            if not an_mass_data__nominal_A_safe_mass_window(state, row['mass_low'], row['mass_high']) or not row['mc_gate_pass']:
                raise AssertionError('Queries are restricted to authorized PP/PD/DP windows or DD windows with M<150.')
            d0 = slice(split(edges['disp0'], 2.5), None) if state[0] == 'P' else slice(None, split(edges['disp0'], 2.5))
            d1 = slice(None, split(edges['disp1'], 0.5)) if state[1] == 'P' else slice(split(edges['disp1'], 0.5), None)
            mass = slice(split(edges['ljlj_mass'], row['mass_low']), None if not an_mass_data_np.isfinite(row['mass_high']) else split(edges['ljlj_mass'], row['mass_high']))
            for region in 'ABCD':
                iso = slice(split(edges['iso0'], 0.0), split(edges['iso0'], 0.2)) if region in 'AC' else slice(split(edges['iso0'], 0.25), None)
                angle = slice(split(edges['abs_dphi'], 2.7), None) if region in 'AB' else slice(None, split(edges['abs_dphi'], 2.0))
                selection = (iso, slice(split(edges['iso1'], 0.0), split(edges['iso1'], 0.5)), d0, d1, angle, mass)
                an_mass_data__assert_no_nominal_A_selection(edges, selection)
                a, b = (w[selection], v[selection])
                if not an_mass_data_np.isfinite(a).all() or (a < 0).any() or (not an_mass_data_np.array_equal(a, an_mass_data_np.rint(a))) or (not an_mass_data_np.array_equal(a, b)):
                    raise AssertionError('An authorized data slice must have integer counts and sumw2=count.')
                totals[state, row['mass_key']][region] += float(a.sum())
        del loaded, payload, w, v
        an_mass_data_gc.collect()
        if index % 20 == 0 or index == len(paths):
            print(f'AN detailed mass study, approved data {index}/{len(paths)}', flush=True)
    return (totals, inputs)

def an_mass_data__regression(frame, source_dir):
    expected = an_mass_data_pd.read_csv(source_dir / 'final_comparison_vr.csv')
    expected = expected.loc[expected.source.eq('DATA') & expected.candidate_id.eq('G_i0p25_p2') & expected.selected_point.eq(True)].set_index('plane')
    fields = list('ABCD') + ['pred', 'pred_error', 'kappa', 'kappa_error']
    for state in an_mass_data_STATES:
        row = frame.loc[frame.plane.eq(state) & frame.mass_key.eq('m150_300')].iloc[0]
        if not row.display_allowed:
            raise AssertionError('The existing intermediate validation must be reproducible.')
        an_mass_data_np.testing.assert_allclose(row[fields].to_numpy(float), expected.loc[state, fields].to_numpy(float), rtol=1e-12)
    pp = frame.loc[frame.plane.eq('PP') & frame.mass_key.eq('m150_inf')].iloc[0]
    if pp.display_allowed or pp.mc_gate_pass:
        raise AssertionError('PP>=150 must fail the current 120-model MC gate.')

def an_mass_data__save_releases(source_dir, frame, exhaustive, inputs, mass_result, *, disclosure_policy=None, nominal_A_protection_pass=None, joint_disclosure_evaluated=None, public_sources=()):
    rows = frame.loc[frame.original_data_queried].copy()
    records = []
    for row in rows.to_dict('records'):
        records.append(dict(plane=row['plane'], mass_key=row['mass_key'], mass_low=row['mass_low'], mass_high=None if not an_mass_data_np.isfinite(row['mass_high']) else row['mass_high'], source='DATA', display_allowed=True, **an_mass_data_BUFFER, **{region: row[region] for region in 'ABCD'}))
    payload = dict(records=records, all_120_model_purity_pass=True, joint_newly_identifiable_unsafe=0, nominal_A_evaluated=False, exhaustive=exhaustive, data_source_sha256={row['path']: row['sha256'] for row in inputs}, mc_metadata=mass_result.get('metadata', {}))
    if public_sources:
        payload['source_sha256'] = {row['path']: row['sha256'] for row in public_sources}
    if disclosure_policy is not None:
        DISCLOSURE_POLICY, _write_policy_snapshot = (_an_get('abcd_an_data', 'DISCLOSURE_POLICY'), _an_get('abcd_an_data', '_write_policy_snapshot'))
        if disclosure_policy != DISCLOSURE_POLICY or nominal_A_protection_pass is not True or joint_disclosure_evaluated is not False:
            raise AssertionError('The current-policy snapshot must document nominal DD A protection and that no joint check was performed.')
        if not rows.mc_gate_pass.all() or not rows.display_allowed.all():
            raise AssertionError('Store only observations that pass the direct MC gate and are authorized for display.')
        payload.update(disclosure_policy=DISCLOSURE_POLICY, nominal_A_protection_pass=True, joint_disclosure_evaluated=False, joint_newly_identifiable_unsafe=None, exhaustive=None, data_used_for_window_selection=False, direct_gate_definition='Each requested fixed-WP A/B/C/D has supported MC and max S/B<0.10 over 120 separate hypotheses', original_data_manifest_sha256=an_mass_data_hashlib.sha256((an_mass_data_Path(source_dir).parent / '03_2mu2e_VR2_summary_outputs' / 'input_manifest.csv').read_bytes()).hexdigest())
        path = an_mass_data_Path(__file__).resolve().parent / '01_2MU2E_AN_outputs' / 'cache' / 'an_public_mass_release_nominal_dd_a_only.json'
        document = _write_policy_snapshot(path, an_mass_data__snapshot_json_value(payload))
        return [dict(path=str(path), sha256=an_mass_data_hashlib.sha256(path.read_bytes()).hexdigest(), observations=len(document['payload']['records']), disclosure_policy=DISCLOSURE_POLICY, nominal_A_protection_pass=True, joint_disclosure_evaluated=False)]
    canonical = an_mass_data_json.dumps(payload, sort_keys=True, ensure_ascii=False, separators=(',', ':'), default=str)
    payload = an_mass_data_json.loads(canonical)
    digest = an_mass_data_hashlib.sha256(canonical.encode()).hexdigest()
    path = an_mass_data_Path(__file__).resolve().parent / '01_2MU2E_AN_outputs' / 'cache' / f'an_public_mass_release_{digest[:16]}.json'
    an_mass_data__write_public_snapshot(path, payload)
    return [dict(path=str(path), sha256=an_mass_data_hashlib.sha256(path.read_bytes()).hexdigest(), observations=len(records))]

def an_mass_data__figures(frame):
    figures, captions = ([], {})
    finite = frame.loc[frame.display_allowed & an_mass_data_np.isfinite(frame.kappa), 'kappa']
    vmax = max(2.0, float(finite.max()) + 0.3) if len(finite) else 2.0
    highs = list(an_mass_data_EDGES[1:]) + [an_mass_data_np.inf]
    for state in an_mass_data_STATES:
        part = frame.loc[frame.plane.eq(state)]
        fig, ax = an_mass_data_plt.subplots(figsize=(7.2, 5.5), layout='constrained')
        values = an_mass_data_np.full((len(highs), len(an_mass_data_EDGES)), an_mass_data_np.nan)
        for row in part.itertuples():
            ix = list(an_mass_data_EDGES).index(row.mass_low)
            iy = highs.index(row.mass_high)
            if row.display_allowed and an_mass_data_np.isfinite(row.kappa):
                values[iy, ix] = row.kappa
            elif row.mass_high > row.mass_low:
                ax.add_patch(an_mass_data_Rectangle((ix - 0.5, iy - 0.5), 1, 1, facecolor='0.94', edgecolor='0.72', linewidth=0.2, hatch='//' if not row.mc_gate_pass else 'xx'))
        image = ax.imshow(an_mass_data_np.ma.masked_invalid(values), origin='lower', cmap='viridis', norm=an_mass_data_Normalize(0, vmax), interpolation='nearest')
        for iy, ix in an_mass_data_np.argwhere(an_mass_data_np.isfinite(values)):
            value = values[iy, ix]
            ax.text(ix, iy, f'{value:.2f}', ha='center', va='center', fontsize=9, color='white' if value / vmax < 0.45 else 'black')
        ax.set(xticks=range(len(an_mass_data_EDGES)), xticklabels=[f'{x:g}' for x in an_mass_data_EDGES], yticks=range(len(highs)), yticklabels=[f'{x:g}' if an_mass_data_np.isfinite(x) else '$\\infty$' for x in highs], xlabel='Lower mass bound [GeV]', ylabel='Upper mass bound [GeV]', title=f'Data · {state}')
        fig.colorbar(image, ax=ax, label='$\\kappa$')
        ax.legend(handles=[an_mass_data_Patch(facecolor='0.94', edgecolor='0.72', hatch='//', label='MC gate'), an_mass_data_Patch(facecolor='0.94', edgecolor='0.72', hatch='xx', label='Kappa unavailable')], frameon=False, loc='upper left', fontsize=9)
        name = 'data_detailed_mass_kappa_' + state.lower()
        figures.append((name, fig))
        captions[name] = 'Data mass-window closure at the fixed buffer WP. Each window is [lower, upper). Color and numbers indicate κ; the tables give uncertainties and yields. Hatching marks failure of the 120-model MC gate. Crosshatching marks windows that pass the direct gate but have undefined κ. No joint rectangle or mass/prompt combination checks are applied. Nominal DD A is excluded. The empty triangle has lower bounds greater than or equal to the upper bounds. Windows share events, and proximity of data κ to unity was not used to select them. The nominal DD mass selection is unchanged.'
    compare = frame.loc[frame.display_allowed & frame.mass_high.eq(300.0) & an_mass_data_np.isfinite(frame.kappa)]
    if len(compare):
        fig, axes = an_mass_data_plt.subplots(1, 3, figsize=(10.5, 3.7), sharex=True, sharey=True, layout='constrained')
        for ax, state in zip(axes, an_mass_data_STATES):
            part = compare.loc[compare.plane.eq(state)].sort_values('mass_low')
            ax.axhline(1, color='0.5', linestyle='--', linewidth=1)
            if len(part):
                ax.errorbar(part.mass_low, part.kappa, yerr=part.kappa_error, fmt='o', capsize=3, color='black')
            current = part.loc[part.mass_low.eq(150.0)]
            if len(current):
                ax.plot(current.mass_low, current.kappa, 'o', color='#D55E00')
            ax.set(title=f'Data · {state}', xlabel='Lower mass bound [GeV]')
        axes[0].set_ylabel('$\\kappa$')
        name = 'data_detailed_mass_upper300_scan'
        figures.append((name, fig))
        captions[name] = 'Lower-bound scan of data closure at a fixed 300 GeV upper edge. Orange marks the existing 150–300 GeV validation range. Only authorized points are shown. Adjacent points are correlated. The correction and DD transfer remain open.'
    available = frame.loc[frame.display_allowed & an_mass_data_np.isfinite(frame.kappa)].copy()
    if len(available):
        fig, axes = an_mass_data_plt.subplots(2, 3, figsize=(12.2, 6.0), sharex='col', layout='constrained')
        ymax = float((available.kappa + available.kappa_error).max()) * 1.08
        for column, state in enumerate(an_mass_data_STATES):
            part = available.loc[available.plane.eq(state)].sort_values(['mass_low', 'mass_high'])
            x = an_mass_data_np.arange(len(part))
            axes[0, column].errorbar(x - 0.06, part.A, yerr=an_mass_data_np.sqrt(part.A), fmt='o', color='black', capsize=3, label='Data A')
            axes[0, column].errorbar(x + 0.06, part.pred, yerr=part.pred_error, fmt='s', color='#0072B2', capsize=3, label='$BC/D$ prediction')
            axes[0, column].set(title=f'Data · {state}', ylabel='Events')
            axes[1, column].axhline(1, color='0.5', linestyle='--', linewidth=1)
            axes[1, column].errorbar(x, part.kappa, yerr=part.kappa_error, fmt='o', color='black', capsize=3)
            current = an_mass_data_np.flatnonzero(part.mass_key.eq('m150_300'))
            if len(current):
                axes[1, column].plot(current, part.iloc[current].kappa, 'o', color='#D55E00')
            labels = [f'{low:g}–{high:g}' if an_mass_data_np.isfinite(high) else f'≥{low:g}' for low, high in zip(part.mass_low, part.mass_high)]
            axes[1, column].set(xticks=x, xticklabels=labels, ylabel='$\\kappa$', xlabel='Mass window [GeV]', ylim=(0, ymax))
            axes[1, column].tick_params(axis='x', labelrotation=40, labelsize=9)
        axes[0, 0].legend(frameon=False, fontsize=10)
        name = 'data_detailed_mass_current_comparison'
        figures.append((name, fig))
        captions[name] = "Comparison of observed A, the raw BC/D prediction and κ in authorized data windows. Errors propagate counting statistics. Orange κ points show the current 150–300 GeV VR. Each window's own full 120-model MC gate was checked and queries were restricted to PP/PD/DP. No joint gate on other rectangles or mass/prompt combinations with previously released values was applied. Nominal DD A was not integrated. Windows share events. This follow-up examines mass dependence and statistics while retaining the nominal selection."
    return (figures, captions)

def an_mass_data__team_comparison(frame):
    """Compare feasible windows without ranking them by observed closure."""
    results = []
    for state in an_mass_data_STATES:
        part = frame.loc[frame.plane.eq(state)].copy()
        current = part.loc[part.mass_key.eq('m150_300')].iloc[0]
        part['is_current_validation'] = part.mass_key.eq('m150_300')
        part['mc_support_rank'] = an_mass_data_np.nan
        good = part.mc_gate_pass
        part.loc[good, 'mc_support_rank'] = part.loc[good, 'min_sideband_neff_MC'].rank(ascending=False, method='min')
        part['data_B_retained'] = part.B / current.B
        part['data_C_retained'] = part.C / current.C
        part['data_D_retained'] = part.D / current.D
        part['raw_prediction_relative_stat_error'] = part.pred_error / part.pred
        reference = 1.0 if state == 'PP' else float(current.kappa)
        part['kappa_reference'] = reference
        part['kappa_minus_reference'] = part.kappa - reference
        part['kappa_ratio_to_reference'] = part.kappa / reference
        part['all_control_counts_at_least_current'] = part.display_allowed & part.B.ge(current.B) & part.C.ge(current.C) & part.D.ge(current.D)
        part['counting_precision_better_than_current'] = part.display_allowed & part.raw_prediction_relative_stat_error.lt(current.pred_error / current.pred)
        part['candidate_only_nominal_mass_unchanged'] = True
        part['transfer_status'] = 'The correction and uncertainty for the PD offset and its transfer to DD remain open'
        part['interpretation'] = 'Candidate follow-up comparing the MC gate, support and data statistics; κ is not used to select the WP'
        results.append(part)
    return an_mass_data_pd.concat(results, ignore_index=True)

def an_mass_data__native_window_subset(table, windows):
    """Select existing observation geometries without recomputing or querying Data."""
    if not {'plane', 'mass_low', 'mass_high'}.issubset(table):
        return table.copy()
    keys = {(float(low), float(high)) for _, low, high in windows}
    keep = table.plane.isin(an_mass_data_STATES) & an_mass_data_pd.Series([(float(low), float(high)) in keys for low, high in zip(table.mass_low, table.mass_high)], index=table.index)
    return table.loc[keep].copy().reset_index(drop=True)

def an_mass_data__mass_policy_notes(figures):
    """Describe the direct-window policy outside the plot canvas."""
    return {name: dict(question='Which fixed-WP mass windows pass the direct MC gate, and what is the observed closure in the released windows?', selection='Compare the existing 36 mass windows in reconstructed 2μ2e PP/PD/DP with 0≤I_EGM<0.5 and the fixed buffer: A(.20,2.7), B/D iso≥.25 and C/D angle<2.0.', how_to_read='Data A, raw BC/D and κ are evaluated in each window. Hatching labels failure of the direct MC gate; crosshatching labels windows that pass the gate but have undefined κ. Overlapping windows are correlated.', interpretation='Each of the four ABCD regions must have a valid background and a maximum central S/B below 10% across the 120 individual models. The native 78-window results are reused without further data queries.', caution='The current policy excludes nominal DD A. No joint gate is applied to other rectangles or mass/prompt combinations formed with previously released values. Observed κ does not determine the window selection. Nonclosure and the DD transfer remain open.') for name, _ in figures}

def an_mass_data__preflight_approved(approved, gate_table=None):
    """Reject unsupported states, geometries and forged MC flags before any Data I/O."""
    rows, identities, geometries = ([], set(), set())
    for original in approved:
        row = dict(original)
        if not isinstance(row.get('mass_key'), str) or not row['mass_key']:
            raise AssertionError('Authorized data mass windows require a unique identifier.')
        low, high = (float(row['mass_low']), float(row['mass_high']))
        if not an_mass_data_np.isfinite(low) or low < 0 or an_mass_data_np.isnan(high) or (high <= low):
            raise AssertionError('Data mass windows must satisfy 0≤lower<upper.')
        if not an_mass_data__nominal_A_safe_mass_window(row.get('plane'), low, high):
            raise AssertionError('Data queries are restricted to PP/PD/DP or DD windows with M<150.')
        for field, boundary in an_mass_data_BUFFER.items():
            if field in row and (not an_mass_data_np.isfinite(float(row[field])) or not an_mass_data_np.isclose(float(row[field]), boundary, rtol=0, atol=1e-12)):
                raise AssertionError('The buffer geometry of a data query cannot be changed.')
        if not isinstance(row.get('mc_gate_pass'), (bool, an_mass_data_np.bool_)) or not bool(row['mc_gate_pass']):
            raise AssertionError('Only requests that pass the direct MC gate may read data.')
        identity = (row['plane'], row['mass_key'])
        geometry = (row['plane'], low, high)
        if identity in identities or geometry in geometries:
            raise AssertionError('The same data mass window cannot be requested twice.')
        identities.add(identity)
        geometries.add(geometry)
        rows.append(dict(row, mass_low=low, mass_high=high))
    if not rows:
        return []
    gates = an_mass_data__load_direct_gate_table() if gate_table is None else gate_table
    required = {'plane', 'mass_low', 'mass_high', 'region', 'background', 'var_background', 'signal_max', 'max_S_B', 'signal_hypotheses', 'purity_pass'}
    if not required.issubset(gates):
        raise AssertionError('Validation of the direct gate table requires regional MC moments.')
    if gates.duplicated(['plane', 'mass_low', 'mass_high', 'region']).any():
        raise AssertionError('Selection geometry must be unique in the direct gate table.')
    for row in rows:
        own = gates.loc[gates.plane.eq(row['plane']) & gates.mass_low.eq(row['mass_low']) & gates.mass_high.eq(row['mass_high'])]
        if len(own) != 4 or set(own.region) != set('ABCD') or (not own.signal_hypotheses.eq(120).all()):
            raise AssertionError('Each requested window requires MC evidence for all four ABCD regions and all 120 individual models.')
        supported = an_mass_data_np.isfinite(own.background) & own.background.gt(1e-08) & an_mass_data_np.isfinite(own.var_background) & own.var_background.ge(0) & an_mass_data_np.isfinite(own.signal_max) & own.signal_max.ge(0)
        if not supported.all():
            raise AssertionError('Invalid background or signal MC support for the requested data window.')
        ratio = own.signal_max.to_numpy(float) / own.background.to_numpy(float)
        if not an_mass_data_np.isfinite(ratio).all() or not (ratio < 0.1).all() or (not own.purity_pass.eq(True).all()):
            raise AssertionError('Each requested window must pass its own full 120-model S/B<10% gate.')
        an_mass_data_np.testing.assert_allclose(ratio, own.max_S_B, rtol=1e-12, atol=1e-12)
    return rows

def an_mass_data__load_direct_gate_table():
    """Reuse the saved fixed-WP gates only while their MC provenance is unchanged."""
    output = an_mass_data_Path(__file__).resolve().parent / '01_2MU2E_AN_outputs'
    records = an_mass_data_pd.read_csv(output / 'tables' / 'mass_scan_input_manifest.csv').to_dict('records')
    if len(records) != 138 or len({row['path'] for row in records}) != 138:
        raise AssertionError('The direct gate cache requires records for the original 18+120 MC inputs.')
    for row in records:
        path = an_mass_data_Path(row['path'])
        if not path.is_file() or path.stat().st_size != row['size_bytes'] or an_mass_data_hashlib.sha256(path.read_bytes()).hexdigest() != row['sha256']:
            raise AssertionError('The SHA256 or size of an original input to the cached MC gate does not match: ' + str(path))
    CACHE_VERSION = _an_get('abcd_an_mass_scan', 'CACHE_VERSION')
    common_file = _an_get('abcd_an_common', '__file__')
    payload = dict(version=CACHE_VERSION, inputs=records, implementation=an_mass_data_hashlib.sha256(an_mass_data_Path(__file__).with_name('abcd_an_common.py').read_bytes()).hexdigest(), common_implementation=an_mass_data_hashlib.sha256(an_mass_data_Path(common_file).read_bytes()).hexdigest())
    fingerprint = an_mass_data_hashlib.sha256(an_mass_data_json.dumps(payload, sort_keys=True).encode()).hexdigest()
    stored = an_mass_data_json.loads((output / 'manifest.json').read_text())['metadata']['mass_scan']['source_fingerprint']
    if fingerprint != stored:
        raise AssertionError('The implementation or provenance of the cached MC gate has changed.')
    return an_mass_data_pd.read_csv(output / 'tables' / 'mass_window_region_gate.csv', float_precision='round_trip')

def an_mass_data__assert_no_nominal_A_selection(edges, selection):
    """Check slice geometry before evaluating any Data element, including sentinels."""
    split = _an_get('abcd_an_common', '_comparison_split')
    axes = ('iso0', 'iso1', 'disp0', 'disp1', 'abs_dphi', 'ljlj_mass')
    protected = (slice(split(edges['iso0'], 0.0), split(edges['iso0'], 0.2)), slice(split(edges['iso1'], 0.0), split(edges['iso1'], 0.5)), slice(None, split(edges['disp0'], 2.5)), slice(split(edges['disp1'], 0.5), None), slice(split(edges['abs_dphi'], 2.7), None), slice(split(edges['ljlj_mass'], 150.0), None))
    if len(selection) != len(axes):
        raise AssertionError('Protecting nominal A requires an explicit slice of the 6D histogram.')
    overlaps = []
    for axis, requested, hidden in zip(axes, selection, protected):
        index = an_mass_data_np.arange(len(edges[axis]) + 1)
        overlaps.append(bool(an_mass_data_np.intersect1d(an_mass_data_np.atleast_1d(index[requested]), index[hidden]).size))
    if all(overlaps):
        raise AssertionError('A data slice overlapping nominal DD A cannot be integrated.')

def an_mass_data__snapshot_json_value(value):
    """Serialize numerical provenance with explicit nulls for nonfinite metadata."""
    if isinstance(value, dict):
        return {str(key): an_mass_data__snapshot_json_value(item) for key, item in value.items()}
    if isinstance(value, (list, tuple, an_mass_data_np.ndarray)):
        return [an_mass_data__snapshot_json_value(item) for item in value]
    if isinstance(value, an_mass_data_np.generic):
        return an_mass_data__snapshot_json_value(value.item())
    if isinstance(value, float) and (not an_mass_data_np.isfinite(value)):
        return None
    if isinstance(value, an_mass_data_Path):
        return str(value)
    return value
# END AN MODULE: abcd_an_mass_data

# BEGIN AN MODULE: abcd_an_mc
'''2μ2e MC reprojection and statistical diagnostics for the AN. Original data are not read.

Validate and reuse the existing 6D production, weights and flow conventions. Keep signal hypotheses separate and apply the same buffer to PP/PD/DP/DD MC.
'''
from pathlib import Path as an_mc_Path
import gc as an_mc_gc
import hashlib as an_mc_hashlib
import json as an_mc_json
import pickle as an_mc_pickle
import sys as an_mc_sys
import numpy as an_mc_np
import pandas as an_mc_pd
import matplotlib.pyplot as an_mc_plt
from matplotlib.colors import LogNorm as an_mc_LogNorm
an_mc_SIDM_DIR = an_mc_Path(__file__).resolve().parents[2]
for an_mc_folder in (an_mc_SIDM_DIR.parent, an_mc_Path(__file__).resolve().parent):
    if str(an_mc_folder) not in an_mc_sys.path:
        an_mc_sys.path.insert(0, str(an_mc_folder))
an_mc_common = _an_module('abcd_an_common')
an_mc_statistics_from_regions = _an_get('abcd_an_common', 'finalize_sideband_tradeoff_statistics_from_regions')
an_mc_STATES = ('PP', 'PD', 'DP', 'DD')
an_mc_REGIONS = tuple('ABCD')
an_mc_SPEC = dict(a_iso=0.2, a_phi=2.7, b_iso=0.25, c_phi=2.0)
an_mc_CACHE_VERSION = 2
an_mc_COLORS = {'PP': '#0072B2', 'PD': '#D55E00', 'DP': '#009E73', 'DD': '#CC79A7'}

def an_mc_run_mc_studies(source_dir, cache_dir=None):
    """Return projected MC, clean figures and exact tables; never open DATA."""
    source_dir = an_mc_Path(source_dir)
    config = an_mc_json.loads((source_dir / 'manifest.json').read_text())['configuration']
    config['bkg_dir'] = _an_01_production_path(config['bkg_dir'])
    config['signal_dir'] = config['bkg_dir'].with_name(config['bkg_dir'].name.replace('_bkg_', '_signal_'))
    bkg_paths = sorted(config['bkg_dir'].glob('*.coffea'))
    sig_paths = an_mc_common.candidate_signal_paths(config)
    if len(bkg_paths) != 18:
        raise ValueError('Expected the established 18 background samples.')
    records = [an_mc_common.candidate_input_record(path, 'Background MC' if path in bkg_paths else 'Separate signal hypothesis') for path in bkg_paths + sig_paths]
    fingerprint = an_mc_hashlib.sha256(an_mc_json.dumps(dict(version=an_mc_CACHE_VERSION, inputs=records, implementation=an_mc_common._comparison_hash(an_mc_Path(__file__)), projection_implementation=an_mc_common._comparison_hash(an_mc_Path(an_mc_common.__file__))), sort_keys=True).encode()).hexdigest()
    cache_path = None if cache_dir is None else an_mc_Path(cache_dir) / 'mc_projected.pkl'
    cached = False
    if cache_path is not None and cache_path.is_file():
        with cache_path.open('rb') as handle:
            saved = an_mc_pickle.load(handle)
        if saved.get('fingerprint') == fingerprint:
            result = saved['result']
            cached = True
    if not cached:
        result = an_mc__load_projected_mc(config, bkg_paths, sig_paths)
        result['metadata'] = dict(source_files=len(records), background_samples=len(bkg_paths), signal_hypotheses=len(sig_paths), matching_2mu2e_hypotheses=60, raw_entries_available=False, raw_entries_reason='6D histogram Weight storage: sumw/sumw2 only', electron_photon_composition_available=False, composition_reason='No electron/photon multiplicity axes in this 6D production', nominal_data_A_evaluated=False, original_DATA_files_opened=0, source_fingerprint=fingerprint)
        result['tables'] = an_mc__make_tables(result, source_dir)
        result['tables']['mc_input_manifest'] = an_mc_pd.DataFrame(records)
        if cache_path is not None:
            cache_path.parent.mkdir(parents=True, exist_ok=True)
            with cache_path.open('wb') as handle:
                an_mc_pickle.dump(dict(fingerprint=fingerprint, result=result), handle, protocol=an_mc_pickle.HIGHEST_PROTOCOL)
    result['metadata']['projected_cache_reused'] = cached
    result['figures'], result['captions'] = an_mc__make_figures(result, source_dir)
    return result

def an_mc_project_cube(weights, variances, edges, state, low=0.0, high=None):
    """Project one explicitly selected state; DATA callers must gate beforehand."""
    reduced = an_mc__reduce_state(weights, variances, edges, state)
    lo = an_mc_common._comparison_split(edges['ljlj_mass'], low)
    hi = None if high is None else an_mc_common._comparison_split(edges['ljlj_mass'], high)
    return an_mc_common._comparison_plane(reduced[0][:, :, lo:hi].sum(axis=2), reduced[1][:, :, lo:hi].sum(axis=2), edges['iso0'], edges['abs_dphi'])

def an_mc_buffer_regions(plane, b_iso=0.25, c_phi=2.0, a_iso=0.2, a_phi=2.7):
    """Disjoint buffer ABCD, iso underflow excluded and other flows retained."""
    masks = an_mc__region_masks(plane, a_iso=a_iso, a_phi=a_phi, b_iso=b_iso, c_phi=c_phi)
    return {r: dict(value=float(plane['values'][mask].sum()), variance=float(plane['variances'][mask].sum())) for r, mask in masks.items()}

def an_mc_buffer_statistics(plane, **spec):
    regions = an_mc_buffer_regions(plane, **spec)
    return an_mc_statistics_from_regions({r: x['value'] for r, x in regions.items()}, {r: x['variance'] for r, x in regions.items()})

def an_mc__region_masks(plane, a_iso=0.2, a_phi=2.7, b_iso=0.25, c_phi=2.0):
    for field, threshold in (('xedges', a_iso), ('xedges', b_iso), ('yedges', a_phi), ('yedges', c_phi)):
        an_mc_common._comparison_split(plane[field], threshold)
    x = an_mc_np.r_[-an_mc_np.inf, plane['xedges']][:, None]
    y = an_mc_np.r_[-an_mc_np.inf, plane['yedges']][None, :]
    return dict(A=(x >= 0) & (x < a_iso) & (y >= a_phi), B=(x >= b_iso) & (y >= a_phi), C=(x >= 0) & (x < a_iso) & (y < c_phi), D=(x >= b_iso) & (y < c_phi))

def an_mc__windows():
    windows = dict(low=(0.0, 150.0), intermediate=(150.0, 300.0), nominal=(150.0, None), all=(0.0, None))
    bins = [0.0, 50.0, 100.0, 150.0, 200.0, 300.0, 400.0, 600.0]
    for lo, hi in zip(bins, bins[1:] + [None]):
        windows[f'bin_{lo:g}_{hi:g}' if hi is not None else f'bin_{lo:g}_inf'] = (lo, hi)
    windows.update({f'ge_{lo:g}': (lo, None) for lo in bins})
    return windows

def an_mc__reduce_state(weights, variances, edges, state):
    if state not in an_mc_STATES:
        raise ValueError('Expected explicit PP, PD, DP or DD.')
    partner = slice(an_mc_common._comparison_split(edges['iso1'], 0.0), an_mc_common._comparison_split(edges['iso1'], 0.5))
    mu = an_mc_common._comparison_split(edges['disp0'], 2.5)
    egm = an_mc_common._comparison_split(edges['disp1'], 0.5)
    index = (slice(None), partner, slice(mu, None) if state[0] == 'P' else slice(None, mu), slice(None, egm) if state[1] == 'P' else slice(egm, None), slice(None), slice(None))
    return [a[index].sum(axis=(1, 2, 3)) for a in (weights, variances)]

def an_mc__load_projected_mc(config, bkg_paths, sig_paths):
    windows = an_mc__windows()
    backgrounds = {(state, key): None for state in an_mc_STATES for key in windows}
    signals = {(state, key): {} for state in an_mc_STATES for key in windows}
    losthits = {'background': {}, 'signals': {}}
    jobs = [(p, True) for p in bkg_paths] + [(p, False) for p in sig_paths]
    for i, (path, background) in enumerate(jobs, 1):
        loaded, payload = an_mc_common._comparison_payload(path, 'sixd')
        weights, variances, edges = an_mc_common._comparison_current_cube(payload, path, config)
        for state in an_mc_STATES:
            reduced = an_mc__reduce_state(weights, variances, edges, state)
            for key, (lo, hi) in windows.items():
                start = an_mc_common._comparison_split(edges['ljlj_mass'], lo)
                stop = None if hi is None else an_mc_common._comparison_split(edges['ljlj_mass'], hi)
                plane = an_mc_common._comparison_plane(reduced[0][:, :, start:stop].sum(axis=2), reduced[1][:, :, start:stop].sum(axis=2), edges['iso0'], edges['abs_dphi'])
                if background:
                    backgrounds[state, key] = an_mc_common.add_candidate(backgrounds[state, key], plane, an_mc_common._comparison_group(path.stem))
                else:
                    signals[state, key][path.stem] = plane
            del reduced
        for mu_state in ('P', 'D'):
            mu = an_mc_common._comparison_split(edges['disp0'], 2.5)
            index = (slice(an_mc_common._comparison_split(edges['iso0'], 0.0), an_mc_common._comparison_split(edges['iso0'], 0.2)), slice(an_mc_common._comparison_split(edges['iso1'], 0.0), an_mc_common._comparison_split(edges['iso1'], 0.5)), slice(mu, None) if mu_state == 'P' else slice(None, mu), slice(None), slice(an_mc_common._comparison_split(edges['abs_dphi'], 2.7), None), slice(an_mc_common._comparison_split(edges['ljlj_mass'], 150.0), None))
            distribution = dict(values=weights[index].sum(axis=(0, 1, 2, 4, 5)), variances=variances[index].sum(axis=(0, 1, 2, 4, 5)), edges=edges['disp1'])
            if background:
                if mu_state not in losthits['background']:
                    losthits['background'][mu_state] = distribution
                else:
                    for field in ('values', 'variances'):
                        losthits['background'][mu_state][field] += distribution[field]
            else:
                losthits['signals'][path.stem, mu_state] = distribution
        del loaded, payload, weights, variances
        an_mc_gc.collect()
        if i % 12 == 0 or i == len(jobs):
            print(f'AN MC projection: {i}/{len(jobs)}', flush=True)
    if any((len(x) != 120 for x in signals.values())):
        raise AssertionError('Every state/window must contain 120 separate signal hypotheses.')
    return dict(backgrounds=backgrounds, signals=signals, windows=windows, losthits=losthits)

def an_mc__make_tables(result, source_dir):
    stats, gates, signal_rows = ([], [], [])
    for (state, key), plane in result['backgrounds'].items():
        lo, hi = result['windows'][key]
        row = dict(plane=state, mass_key=key, mass_low=lo, mass_high=hi, **an_mc_buffer_statistics(plane))
        bg = an_mc_buffer_regions(plane)
        worst_ratio = []
        for region in an_mc_REGIONS:
            b, vb = (bg[region]['value'], bg[region]['variance'])
            good = bool(an_mc_np.isfinite([b, vb]).all() and b > 1e-08 and (vb >= 0))
            selected = []
            for sample, sp in result['signals'][state, key].items():
                item = an_mc_buffer_regions(sp)[region]
                s, vs = (item['value'], item['variance'])
                ratio = s / b if good else an_mc_np.nan
                selected.append((s, sample, vs, ratio))
                signal_rows.append(dict(plane=state, mass_key=key, mass_low=lo, mass_high=hi, region=region, sample=sample, S=s, var_S=vs, S_error=an_mc_np.sqrt(vs), neff_S=s * s / vs if vs > 0 else an_mc_np.nan, B=b, var_B=vb, S_B=ratio, raw_entries=an_mc_np.nan, raw_entries_available=False))
            s, sample, vs, ratio = max(selected)
            gates.append(dict(plane=state, mass_key=key, mass_low=lo, mass_high=hi, region=region, background=b, var_background=vb, background_error=an_mc_np.sqrt(vb), neff_background=b * b / vb if vb > 0 else an_mc_np.nan, worst_sample=sample, signal_max=s, var_signal_max=vs, max_S_B=ratio, valid_background=good, signal_hypotheses=len(selected), purity_pass=bool(good and an_mc_np.isfinite(ratio) and (ratio < 0.1))))
            worst_ratio.append(ratio)
        row['max_S_B_ABCD'] = an_mc_np.max(worst_ratio) if an_mc_np.isfinite(worst_ratio).all() else an_mc_np.nan
        row['data_gate_pass'] = bool(an_mc_np.isfinite(worst_ratio).all() and max(worst_ratio) < 0.1)
        stats.append(row)
    tables = dict(mc_closure=an_mc_pd.DataFrame(stats), mc_region_gate=an_mc_pd.DataFrame(gates), mc_signal_statistics=an_mc_pd.DataFrame(signal_rows))
    previous = an_mc_pd.read_csv(source_dir / 'gap_regions.csv')
    old = previous.loc[previous.candidate_id.eq('G_i0p25_p2')].set_index('region')
    current = tables['mc_region_gate'].query("plane == 'DD' and mass_key == 'nominal'").set_index('region')
    checks = []
    for region in an_mc_REGIONS:
        an_mc_np.testing.assert_allclose(current.loc[region, ['background', 'var_background']].to_numpy(float), old.loc[region, ['background', 'var_background']].to_numpy(float), rtol=1e-09, atol=1e-09)
        an_mc_np.testing.assert_allclose(current.loc[region, 'max_S_B'], old.loc[region, 'max_S_B'], rtol=1e-09, atol=1e-09)
        checks.append(dict(check='Nominal DD sumw/sumw2 and all-120 contamination match 09', scope=region, passed=True))
    prior_vr = an_mc_pd.read_csv(source_dir / 'vd_region_purity.csv')
    for state in ('PP', 'PD', 'DP'):
        for region in an_mc_REGIONS:
            rows = prior_vr.loc[prior_vr.candidate_id.eq('G_i0p25_p2') & prior_vr.plane.eq(state) & prior_vr.mass_slice.eq('intermediate') & prior_vr.region.eq(region)]
            if len(rows):
                old_vr = rows.iloc[0]
                new_vr = tables['mc_region_gate'].query('plane == @state and mass_key == "intermediate" and region == @region').iloc[0]
                an_mc_np.testing.assert_allclose([new_vr.background, new_vr.var_background, new_vr.max_S_B], [old_vr.background, old_vr.var_background, old_vr.max_S_B], rtol=1e-08, atol=1e-08)
                checks.append(dict(check='Intermediate VR MC regression against 09', scope=state + region, passed=True))
    native = result['backgrounds']['DD', 'nominal']
    coarse = an_mc__rebin_plane(native, [0.0, 0.2, 0.25, 0.5, 1.0, 2.0, 5.0], [0.0, 1.0, 2.0, 2.7, an_mc_np.pi])
    rebin_rows = []
    for region in an_mc_REGIONS:
        before, after = (an_mc_buffer_regions(native)[region], an_mc_buffer_regions(coarse)[region])
        an_mc_np.testing.assert_allclose(list(before.values()), list(after.values()), rtol=1e-12, atol=1e-10)
        rebin_rows.append(dict(region=region, native_sumw=before['value'], coarse_sumw=after['value'], native_sumw2=before['variance'], coarse_sumw2=after['variance'], preserved=True))
    tables['mc_rebin_audit'] = an_mc_pd.DataFrame(rebin_rows)
    checks.append(dict(check='Rebin preserves ABCD sumw/sumw2 including numeric flows', scope='DD nominal', passed=True))
    tables['mc_validation'] = an_mc_pd.DataFrame(checks)
    tables['mc_egm_efficiency'] = an_mc__efficiency_table(result)
    tables['mc_fixed_model_buffer_scan'] = an_mc__fixed_model_scan(result, previous)
    composition = []
    for (state, key), plane in result['backgrounds'].items():
        for component, part in plane.get('components', {}).items():
            selected = dict(part, xedges=plane['xedges'], yedges=plane['yedges'])
            for region, item in an_mc_buffer_regions(selected).items():
                composition.append(dict(scope=state + '_' + key, state=state, mass_key=key, region=region, component=component, **{'yield': item['value'], 'variance': item['variance']}))
    tables['background_composition'] = an_mc_pd.DataFrame(composition)
    tables['mc_input_availability'] = an_mc_pd.DataFrame([dict(quantity='Weighted yields / sumw2 / N_eff', available=True, detail='Existing 6D Weight storage'), dict(quantity='Raw selected entries', available=False, detail='No selected unweighted histogram in the schema'), dict(quantity='Electron-only / photon-only / mixed EGM composition', available=False, detail='No constituent multiplicity axes in the 6D schema; lostHits overflow is not a photon tag'), dict(quantity='Intermediate DD MC', available=True, detail='MC-only state projection')])
    return tables

def an_mc__rebin_plane(plane, xedges, yedges):
    xedges, yedges = (an_mc_np.asarray(xedges, float), an_mc_np.asarray(yedges, float))
    for name, requested in (('xedges', xedges), ('yedges', yedges)):
        for edge in requested:
            an_mc_common._comparison_split(plane[name], edge)
        an_mc_np.testing.assert_allclose(requested[[0, -1]], plane[name][[0, -1]], atol=1e-12)
    ix = an_mc_np.searchsorted(xedges, an_mc_np.r_[-an_mc_np.inf, plane['xedges']], side='right')
    iy = an_mc_np.searchsorted(yedges, an_mc_np.r_[-an_mc_np.inf, plane['yedges']], side='right')
    arrays = []
    for field in ('values', 'variances'):
        array = an_mc_np.zeros((len(xedges) + 1, len(yedges) + 1))
        an_mc_np.add.at(array, (ix[:, None], iy[None, :]), plane[field])
        an_mc_np.testing.assert_allclose(array.sum(), plane[field].sum(), rtol=1e-12, atol=1e-10)
        arrays.append(array)
    return an_mc_common._comparison_plane(*arrays, xedges, yedges)

def an_mc__efficiency_table(result):
    rows = []
    for mu in ('P', 'D'):
        pstate, dstate = (mu + 'P', mu + 'D')
        sources = [('Background MC', None)] + [(s, s) for s in result['signals'][pstate, 'nominal']]
        for label, sample in sources:
            pp = result['backgrounds'][pstate, 'nominal'] if sample is None else result['signals'][pstate, 'nominal'][sample]
            dp = result['backgrounds'][dstate, 'nominal'] if sample is None else result['signals'][dstate, 'nominal'][sample]
            for region in an_mc_REGIONS:
                p, d = (an_mc_buffer_regions(pp)[region], an_mc_buffer_regions(dp)[region])
                total = p['value'] + d['value']
                eff = d['value'] / total if total > 0 else an_mc_np.nan
                variance = (p['value'] ** 2 * d['variance'] + d['value'] ** 2 * p['variance']) / total ** 4 if total > 0 else an_mc_np.nan
                rows.append(dict(mu_state=mu, source=label, region=region, prompt_yield=p['value'], displaced_yield=d['value'], before_yield=total, efficiency=eff, efficiency_error=an_mc_np.sqrt(variance), mass_low=150.0, mass_high=an_mc_np.nan))
    return an_mc_pd.DataFrame(rows)

def an_mc__fixed_model_scan(result, previous):
    nominal = previous.loc[previous.candidate_id.eq('G_i0p25_p2') & previous.region.isin(list('BCD'))]
    chosen = nominal.loc[nominal.max_S_B.idxmax(), 'worst_sample']
    controls = previous.loc[previous.region.isin(list('BCD'))]
    extreme = controls.loc[controls.max_S_B.idxmax(), 'worst_sample']
    samples = list(dict.fromkeys([chosen, extreme]))
    rows = []
    bg = result['backgrounds']['DD', 'nominal']
    for sample in samples:
        sp = result['signals']['DD', 'nominal'][sample]
        for candidate, group in previous.groupby('candidate_id', sort=False):
            first = group.iloc[0]
            spec = {k: float(first[k]) for k in an_mc_SPEC}
            br, sr = (an_mc_buffer_regions(bg, **spec), an_mc_buffer_regions(sp, **spec))
            for region in 'BCD':
                b, s = (br[region]['value'], sr[region]['value'])
                rows.append(dict(sample=sample, candidate_id=candidate, region=region, **spec, angular_buffer_width=spec['a_phi'] - spec['c_phi'], S=s, S_error=an_mc_np.sqrt(sr[region]['variance']), B=b, B_error=an_mc_np.sqrt(br[region]['variance']), S_B=s / b if b > 1e-08 else an_mc_np.nan))
    return an_mc_pd.DataFrame(rows)

def an_mc__plane_plot(plane, title, *, neff=False):
    fig, ax = an_mc_plt.subplots(figsize=(5.4, 4.3), layout='constrained')
    values = plane['values'][1:-1, 1:-1]
    if neff:
        variance = plane['variances'][1:-1, 1:-1]
        values = an_mc_np.divide(values ** 2, variance, out=an_mc_np.full_like(values, an_mc_np.nan), where=variance > 0)
    positive = values[an_mc_np.isfinite(values) & (values > 0)]
    if not len(positive):
        ax.text(0.5, 0.5, 'No weighted MC yield\nin displayed bins', ha='center', va='center', transform=ax.transAxes, fontsize=12)
        ax.set(xlim=(0, 1.0), ylim=(0, an_mc_np.pi), xlabel='$I_\\mu$', ylabel='$|\\Delta\\phi|$ [rad]', title=title)
        ax.set_facecolor('#eeeeee')
        return fig
    norm = an_mc_LogNorm(vmin=max(positive.min(), 1e-08), vmax=max(positive.max(), positive.min() * 1.01)) if len(positive) else None
    pcm = ax.pcolormesh(plane['xedges'], plane['yedges'], an_mc_np.ma.masked_invalid(an_mc_np.where(values > 0, values, an_mc_np.nan)).T, norm=norm, cmap='viridis', shading='flat')
    fig.colorbar(pcm, ax=ax, label='$N_{\\mathrm{eff}}$ / bin' if neff else 'Expected events / bin')
    for edge in (0.2, 0.25):
        ax.axvline(edge, color='white', linestyle='--', linewidth=1.1)
    for edge in (2.0, 2.7):
        ax.axhline(edge, color='white', linestyle='--', linewidth=1.1)
    ax.set(xlim=(0, 1.0), ylim=(0, an_mc_np.pi), xlabel='$I_\\mu$', ylabel='$|\\Delta\\phi|$ [rad]', title=title)
    ax.set_facecolor('#eeeeee')
    return fig

def an_mc__signal_label(sample):
    decay, heavy, light, lifetime = sample.split('_')
    parent = heavy.removesuffix('GeV').replace('p', '.')
    daughter = light.removesuffix('GeV').replace('p', '.')
    ctau = lifetime.removesuffix('mm').replace('p', '.')
    return f'{decay}: $m_B={parent}$, $m_{{Z_D}}={daughter}$ GeV, $c\\tau={ctau}$ mm'

def an_mc__make_figures(result, source_dir):
    figures, captions = ([], {})

    def add(name, fig, caption):
        figures.append((name, fig))
        captions[name] = caption
    nominal = result['backgrounds']['DD', 'nominal']
    coarse = an_mc__rebin_plane(nominal, [0.0, 0.2, 0.25, 0.5, 1.0, 2.0, 5.0], [0.0, 1.0, 2.0, 2.7, an_mc_np.pi])
    add('mc_nominal_native', an_mc__plane_plot(nominal, 'Background MC, DD, $M_{\\mathrm{LJ,LJ}}\\geq150$ GeV'), 'Native 2D distribution of nominal DD background MC. Color gives expected events per bin. Integrals include flow bins, which are outside the displayed range. White lines mark the ABCD buffer boundaries.')
    add('mc_nominal_coarse', an_mc__plane_plot(coarse, 'Background MC, DD, $M_{\\mathrm{LJ,LJ}}\\geq150$ GeV'), 'Coarse 2D distribution preserving the ABCD and buffer edges. The sumw and sumw2 agree in every region before and after rebinning. Because bin areas vary, color gives expected events per bin rather than a density.')
    add('mc_nominal_effective_entries', an_mc__plane_plot(nominal, 'Background MC, DD', neff=True), 'Effective entries (sumw)^2/sumw2 per nominal DD bin. An empty MC bin does not establish zero background. Rebinning cannot increase the total statistics of a region.')
    for label, plane in (('native', nominal), ('coarse', coarse)):
        shape = plane['values'][1:-1, 1:-1].shape
        maximum = an_mc_np.zeros(shape)
        bg = plane['values'][1:-1, 1:-1]
        valid = an_mc_np.isfinite(bg) & (bg > 1e-08)
        for sp in result['signals']['DD', 'nominal'].values():
            selected = sp if label == 'native' else an_mc__rebin_plane(sp, coarse['xedges'], coarse['yedges'])
            an_mc_np.maximum(maximum, an_mc_np.divide(selected['values'][1:-1, 1:-1], bg, out=an_mc_np.full(shape, an_mc_np.inf), where=valid), out=maximum)
        fig, ax = an_mc_plt.subplots(figsize=(5.4, 4.3), layout='constrained')
        masked = an_mc_np.where(valid, maximum < 0.1, an_mc_np.nan)
        pcm = ax.pcolormesh(plane['xedges'], plane['yedges'], masked.T, vmin=0, vmax=1, cmap='RdYlGn', shading='flat')
        fig.colorbar(pcm, ax=ax, ticks=[0, 1], label='MC central-value $S/B<10\\%$')
        for edge in (0.2, 0.25):
            ax.axvline(edge, color='black', linestyle='--', linewidth=0.9)
        for edge in (2.0, 2.7):
            ax.axhline(edge, color='black', linestyle='--', linewidth=0.9)
        ax.set(xlim=(0, 1.0), ylim=(0, an_mc_np.pi), xlabel='$I_\\mu$', ylabel='$|\\Delta\\phi|$ [rad]', title='Background MC, DD')
        ax.set_facecolor('#d9d9d9')
        add('mc_bin_purity_' + label, fig, f'Nominal MC, {label} binning: does the maximum S/B over the 120 models fall below 10%? Gray indicates bins with no background MC support. This MC diagnostic does not authorize a new data release.')
    stats = result['tables']['mc_signal_statistics']
    nominal_signal = stats.query("plane == 'DD' and mass_key == 'nominal' and region == 'A'")
    matching = nominal_signal.loc[nominal_signal['sample'].str.startswith('2Mu2E_')]
    representative = matching.loc[matching.S.idxmax(), 'sample']
    fixed_scan = result['tables']['mc_fixed_model_buffer_scan']
    models = list(dict.fromkeys([representative, *fixed_scan['sample'].unique()]))
    result['tables']['mc_selected_signal_models'] = an_mc_pd.DataFrame([dict(sample=sample, reason='Maximum matching 2Mu2E nominal A yield' if sample == representative else 'Nominal or scan-extreme maximum contamination model') for sample in models])
    for i, sample in enumerate(models, 1):
        add(f'mc_signal_nominal_{i}', an_mc__plane_plot(result['signals']['DD', 'nominal'][sample], an_mc__signal_label(sample)), f'Individual signal hypothesis {sample}, nominal DD 2D distribution in expected events per bin. Signal hypotheses are kept separate. The mc_signal_statistics table reports regional S, statistical errors and effective entries.')
        add(f'mc_signal_lowmass_{i}', an_mc__plane_plot(result['signals']['PP', 'low'][sample], an_mc__signal_label(sample)), f'Individual signal hypothesis {sample}, low-mass PP distribution. This diagnostic examines whether a small signal yield and limited MC background increase S/B in individual bins. Raw entries cannot be recovered separately from the current Weight histogram.')
    for state in an_mc_STATES:
        add('mc_intermediate_2d_' + state.lower(), an_mc__plane_plot(result['backgrounds'][state, 'intermediate'], f'Background MC, {state}, $150\\leq M_{{\\mathrm{{LJ,LJ}}}}<300$ GeV'), f'Intermediate-mass {state} background MC. All displacement states use the same buffer WP. DD is projected only in MC; nominal data A is not read.')
    frame = result['tables']['mc_closure'].query("mass_key == 'intermediate'").set_index('plane').loc[list(an_mc_STATES)]
    fig, ax = an_mc_plt.subplots(figsize=(6.0, 4.0), layout='constrained')
    ax.axhline(1, color='.5', linestyle='--', linewidth=1)
    ax.errorbar(an_mc_np.arange(4), frame.kappa, yerr=frame.kappa_error, fmt='o', color='black', capsize=3)
    ax.set(xticks=an_mc_np.arange(4), xticklabels=an_mc_STATES, ylabel='$\\kappa$', title='Background MC, $150\\leq M_{\\mathrm{LJ,LJ}}<300$ GeV')
    add('mc_intermediate_closure', fig, 'Intermediate MC PP/PD/DP/DD closure at the same buffer WP. Uncertainties are propagated from sumw2. Sparse MC support makes large symmetric errors diagnostic approximations; they alone cannot establish the DD transfer.')
    fig, axes = an_mc_plt.subplots(1, 2, figsize=(9.0, 3.7), layout='constrained')
    for state in an_mc_STATES:
        row = frame.loc[state]
        axes[0].errorbar(an_mc_np.arange(4), [row[r] for r in an_mc_REGIONS], yerr=[row[r + '_error'] for r in an_mc_REGIONS], marker='o', capsize=2, color=an_mc_COLORS[state], label=state)
        axes[1].plot(an_mc_np.arange(4), [row['neff_' + r] for r in an_mc_REGIONS], 'o-', color=an_mc_COLORS[state], label=state)
    for ax in axes:
        ax.set_xticks(an_mc_np.arange(4), an_mc_REGIONS)
        ax.set_yscale('log')
        ax.legend(frameon=False)
    axes[0].set_ylabel('Expected events')
    axes[1].set_ylabel('$N_{\\mathrm{eff}}$')
    add('mc_intermediate_region_support', fig, 'Expected yield and effective entries in each intermediate MC ABCD region. Use the numerical tables to interpret errors and nonpositive support.')
    for cumulative in (False, True):
        an_mc__mass_figures(result, cumulative, add)
    efficiency = result['tables']['mc_egm_efficiency']
    for mu in ('P', 'D'):
        chosen = efficiency.loc[efficiency.mu_state.eq(mu) & efficiency.source.isin(['Background MC', *models])]
        fig, ax = an_mc_plt.subplots(figsize=(6.3, 4.1), layout='constrained')
        for j, (source, group) in enumerate(chosen.groupby('source', sort=False)):
            group = group.set_index('region').loc[list(an_mc_REGIONS)]
            label = 'Background MC' if source == 'Background MC' else an_mc__signal_label(source)
            ax.errorbar(an_mc_np.arange(4) + (j - len(models) / 2) * 0.06, group.efficiency, yerr=group.efficiency_error, fmt='o', capsize=2, label=label)
        ax.set(xticks=an_mc_np.arange(4), xticklabels=an_mc_REGIONS, ylabel='EGM displacement efficiency', title=f'$\\mu$-LJ: {mu}, $M_{{\\mathrm{{LJ,LJ}}}}\\geq150$ GeV')
        ax.legend(frameon=False, fontsize=8)
        add('mc_egm_efficiency_mu_' + mu.lower(), fig, f'μ-LJ {mu} state: conditional EGM displacement efficiency D/(P+D) at fixed ABCD kinematics. Error propagation includes the numerator/denominator covariance. At unit efficiency, a zero propagated error does not establish zero uncertainty with finite MC. The 6D histogram alone cannot determine electron/photon fractions or reconstruction migration.')
    for mu in ('P', 'D'):
        fig, ax = an_mc_plt.subplots(figsize=(6.5, 3.9), layout='constrained')
        groups = [('Background MC', result['losthits']['background'][mu])] + [(an_mc__signal_label(sample), result['losthits']['signals'][sample, mu]) for sample in models]
        nbin = len(groups[0][1]['values'])
        for label, group in groups:
            values = group['values'].copy()
            total = values.sum()
            if total > 0:
                ax.step(an_mc_np.arange(nbin), values / total, where='mid', label=label)
        ax.set(xticks=an_mc_np.arange(nbin), xticklabels=['UF', *[str(i) for i in range(nbin - 2)], 'OF'], ylabel='Weighted fraction', xlabel='Minimum EGM lost hits', title=f'$\\mu$-LJ: {mu}, tight kinematics')
        ax.set_yscale('log')
        ax.legend(frameon=False, fontsize=8)
        add('mc_egm_losthits_mu_' + mu.lower(), fig, 'Nominal mass and tight isolation/angle cuts: weighted distribution of minimum EGM lostHits. UF/OF are stored axis flows; photons with lostHits=999 also enter overflow. Overflow alone does not identify a photon-only LJ.')
    an_mc__fixed_scan_figures(fixed_scan, models, add)
    for _, fig in figures:
        for ax in fig.axes:
            ax.tick_params(labelsize=10)
    return (figures, captions)

def an_mc__mass_figures(result, cumulative, add):
    frame = result['tables']['mc_closure']
    prefix = 'ge_' if cumulative else 'bin_'
    frame = frame.loc[frame.mass_key.str.startswith(prefix)].copy()
    order = sorted(frame.mass_key.unique(), key=lambda key: result['windows'][key][0])
    fig, axes = an_mc_plt.subplots(2, 2, figsize=(10.0, 6.2), layout='constrained')
    x = an_mc_np.arange(len(order))
    labels = [f"{result['windows'][key][0]:g}" if cumulative else f"{result['windows'][key][0]:g}–{result['windows'][key][1]:g}" if result['windows'][key][1] is not None else f"≥{result['windows'][key][0]:g}" for key in order]
    for ax, state in zip(axes.flat, an_mc_STATES):
        group = frame.loc[frame.plane.eq(state)].set_index('mass_key').loc[order]
        valid = an_mc_np.isfinite(group.kappa) & an_mc_np.isfinite(group.kappa_error)
        ax.axhline(1, color='.5', linestyle='--', linewidth=1)
        ax.errorbar(x[valid], group.loc[valid, 'kappa'], yerr=group.loc[valid, 'kappa_error'], fmt='o', color=an_mc_COLORS[state], capsize=2)
        ax.set(title='Background MC, ' + state, xticks=x, xticklabels=labels, ylabel='$\\kappa$', xlabel='$M_{\\mathrm{LJ,LJ}}$ lower bound [GeV]' if cumulative else '$M_{\\mathrm{LJ,LJ}}$ bin [GeV]')
        ax.tick_params(axis='x', rotation=35)
    add('mc_mass_lowerbound_closure' if cumulative else 'mc_mass_binned_closure', fig, ('Cumulative lower mass bounds' if cumulative else 'Disjoint mass bins') + ': background MC κ. The tables give yields, sumw2, effective entries and 120-model contamination for each point. Cumulative points share events. Undefined κ values are omitted.')
    fig, axes = an_mc_plt.subplots(1, 2, figsize=(10.0, 4.0), layout='constrained')
    for state in an_mc_STATES:
        group = frame.loc[frame.plane.eq(state)].set_index('mass_key').loc[order]
        axes[0].plot(x, group.min_sideband_neff, 'o-', color=an_mc_COLORS[state], label=state)
        axes[1].plot(x, 100 * group.max_S_B_ABCD, 'o-', color=an_mc_COLORS[state], label=state)
    axes[1].axhline(10, color='.45', linestyle='--', linewidth=1)
    for ax in axes:
        ax.set_xticks(x, labels)
        ax.tick_params(axis='x', rotation=35)
        ax.set_yscale('log')
        ax.legend(frameon=False, fontsize=9)
    axes[0].set_ylabel('Min. B/C/D $N_{\\mathrm{eff}}$')
    axes[1].set_ylabel('Max. A/B/C/D signal / background [%]')
    fig.suptitle('Background MC and 120 signal hypotheses', fontsize=11)
    add('mc_mass_lowerbound_support' if cumulative else 'mc_mass_binned_support', fig, 'Minimum effective MC sideband entries by mass range and maximum S/B across all 120 signal models and all ABCD regions. The 10% threshold uses central values and does not independently authorize data release.')

def an_mc__fixed_scan_figures(frame, models, add):
    for i, sample in enumerate(frame['sample'].unique(), 1):
        chosen = frame.loc[frame['sample'].eq(sample) & an_mc_np.isclose(frame.b_iso, 0.25)].copy()
        fig, axes = an_mc_plt.subplots(1, 3, figsize=(11.0, 3.5), layout='constrained')
        for region, color in zip('BCD', ('#0072B2', '#D55E00', '#009E73')):
            part = chosen.loc[chosen.region.eq(region)].sort_values('c_phi')
            for ax, value, error in zip(axes, ('S', 'B', 'S_B'), ('S_error', 'B_error', None)):
                if error is None:
                    ax.plot(part.c_phi, 100 * part[value], 'o-', color=color, label=region)
                else:
                    ax.errorbar(part.c_phi, part[value], yerr=part[error], fmt='o-', color=color, capsize=2, label=region)
                ax.set_xlabel('$\\phi_L$ [rad]')
                ax.axvline(2.0, color='.6', linestyle=':', linewidth=1)
        for ax, ylabel in zip(axes, ('Signal expected events', 'Background expected events', 'Signal / background [%]')):
            ax.set_ylabel(ylabel)
            ax.set_yscale('log')
            ax.legend(frameon=False, fontsize=9)
        add(f'mc_buffer_fixed_model_{i}', fig, f'Signal hypothesis {sample} held fixed in the angular-buffer scan. S, B and S/B are shown separately for each of B/C/D to distinguish model changes on the maximum curve. I_H=0.25 and the buffer narrows to the right. Errors use sumw2.')
# END AN MODULE: abcd_an_mc

# BEGIN AN MODULE: abcd_an_extended_data
"""Direct-gated Data inputs for every candidate-A notebook-02 study.

All requests are approved from background MC and 120 separate hypotheses before
accessing their Data slices. Both notebook-01 and candidate-A nominal DD A are
protected. No nominal DD Data 2D plane is evaluated.
"""
from pathlib import Path as an_extended_data_Path
import gc as an_extended_data_gc
import hashlib as an_extended_data_hashlib
import json as an_extended_data_json
import pickle as an_extended_data_pickle
import sys as an_extended_data_sys
import numpy as an_extended_data_np
import pandas as an_extended_data_pd
an_extended_data_SIDM_DIR = an_extended_data_Path(__file__).resolve().parents[2]
for an_extended_data_folder in (an_extended_data_SIDM_DIR.parent, an_extended_data_Path(__file__).resolve().parent):
    if str(an_extended_data_folder) not in an_extended_data_sys.path:
        an_extended_data_sys.path.insert(0, str(an_extended_data_folder))
an_extended_data_common = _an_module('abcd_an_common')
an_extended_data_buffer_regions, an_extended_data__rebin_plane = (_an_get('abcd_an_mc', 'buffer_regions'), _an_get('abcd_an_mc', '_rebin_plane'))
an_extended_data__blank_statistics, an_extended_data__data_statistics = (_an_get('abcd_an_data', '_blank_statistics'), _an_get('abcd_an_data', '_data_statistics'))
an_extended_data__assert_no_nominal_A_selection = _an_get('abcd_an_mass_data', '_assert_no_nominal_A_selection')
an_extended_data_statistics_from_regions = _an_get('abcd_an_common', 'finalize_sideband_tradeoff_statistics_from_regions')
an_extended_data_SPEC = dict(a_iso=0.3, a_phi=2.6, b_iso=0.3, c_phi=2.4)
an_extended_data_CANDIDATE_ID = 'G_i0p3_p2p4'
an_extended_data_B_VALUES = (0.3, 0.4, 0.5, 0.75, 1.0)
an_extended_data_C_VALUES = (0.5, 1.0, 1.5, 2.0, 2.2, 2.4, 2.6)
an_extended_data_STATES = ('PP', 'PD', 'DP')
an_extended_data_PRIMARY_VR_HIGH = dict(PP=800.0, PD=800.0, DP=400.0)
an_extended_data_MASS_WINDOWS = dict(low=(0.0, 150.0), intermediate=(150.0, None), all=(0.0, an_extended_data_np.inf))
an_extended_data_CACHE_VERSION = 2

def _an_check_01_inputs(records, manifest):
    """Match production samples across input roots by directory, filename, size and hash."""
    import csv
    expected = {}
    with manifest.open(newline='') as handle:
        for row in csv.DictReader(handle):
            path = _an_Path(row['path'])
            key = (path.parent.name, path.name)
            if key in expected:
                raise ValueError(f'Duplicate production sample in {manifest}: {key}')
            expected[key] = (int(row['size_bytes']), row['sha256'])
    for row in records:
        path = _an_Path(row['path'])
        if expected.get((path.parent.name, path.name)) != (row['size_bytes'], row['sha256']):
            raise ValueError(f'Production input differs from notebook 01: {path}')


def an_extended_data_run_full_data_study(source_dir, mc, output_dir):
    """Return new-WP source-table equivalents and additional Data diagnostics."""
    source_dir, output_dir = (an_extended_data_Path(source_dir), an_extended_data_Path(output_dir))
    an_extended_data__validate_primary_projections(mc)
    config = an_extended_data_json.loads((source_dir / 'manifest.json').read_text())['configuration']
    bkg_dir = _an_01_production_path(config['bkg_dir'])
    data_dir = bkg_dir.with_name(bkg_dir.name.replace('_bkg_', '_data_'))
    paths = sorted(data_dir.glob('*.coffea'))
    if len(paths) != 68:
        raise AssertionError('Require the established 68 original Data files.')
    records = [an_extended_data_common.candidate_input_record(path, 'Candidate-A own-MC-gated Data') for path in paths]
    baseline = an_extended_data_Path(__file__).parent / '01_2MU2E_AN_outputs' / 'tables'
    _an_check_01_inputs(records, baseline / 'final_mass_input_manifest.csv')
    mc_inputs = mc.get('metadata', {}).get('source_fingerprint', mc.get('metadata', {}).get('numerical_fingerprint', ''))
    fingerprint = an_extended_data_hashlib.sha256(an_extended_data_json.dumps(dict(version=an_extended_data_CACHE_VERSION, inputs=records, implementation=an_extended_data_common._comparison_hash(an_extended_data_Path(__file__)), mc_implementation=an_extended_data_common._comparison_hash(an_extended_data_Path(__file__).with_name('abcd_an_common.py')), mc_fingerprint=mc_inputs, spec=an_extended_data_SPEC, b_values=an_extended_data_B_VALUES, c_values=an_extended_data_C_VALUES, primary_vr_high=an_extended_data_PRIMARY_VR_HIGH), sort_keys=True).encode()).hexdigest()
    cache = output_dir / 'cache' / 'full_data.pkl'
    if cache.is_file():
        with cache.open('rb') as handle:
            saved = an_extended_data_pickle.load(handle)
        if saved['fingerprint'] == fingerprint:
            result = saved['result']
            result['metadata']['cache_reused'] = True
            result['metadata']['original_DATA_files_opened_this_run'] = 0
            print('02 full data: reusing the numerical cache for candidate A.', flush=True)
            return result
    jobs, windows, scans = ({}, [], [])
    base_gates, path_gates = ([], [])
    nominal_rows = an_extended_data__regional_gates(mc['backgrounds']['DD', 'nominal'], mc['signals']['DD', 'nominal'], an_extended_data_SPEC)
    nominal_pass = all((row['purity_pass'] for row in nominal_rows if row['region'] in 'BCD'))
    if not nominal_pass:
        raise AssertionError('Candidate-A nominal B/C/D must pass all-120 contamination gates.')
    nominal = dict(candidate_id=an_extended_data_CANDIDATE_ID, strategy='gap', **an_extended_data_SPEC, display_label='Candidate A (.30,2.6,.30,2.4)', selection_order=1, purity_pass=True, geometry_safe=True, complementary_pass=an_extended_data_np.nan, release_eligible=True, display_allowed=True, reason='DIRECT_120_MODEL_GATED_BCD_WITH_BOTH_NOMINAL_A_BLINDED', release_reason='DIRECT_120_MODEL_GATED_BCD_WITH_BOTH_NOMINAL_A_BLINDED', max_S_B_BCD=max((row['max_S_B'] for row in nominal_rows if row['region'] in 'BCD')), new_complement_checks=0, failed_complement_checks=0, nominal_A_evaluated=False, status='POISSON_DELTA_DIAGNOSTIC', new_data_evaluated=True, historical_complement_veto_applied=False)
    nominal['_queries'] = {r: an_extended_data__request(jobs, 'DD', 150.0, an_extended_data_np.inf, an_extended_data__rectangles(an_extended_data_SPEC)[r]) for r in 'BCD'}
    for row in nominal_rows:
        row.update(candidate_id=an_extended_data_CANDIDATE_ID, strategy='gap', **an_extended_data_SPEC)
    for (state, key), background in mc['backgrounds'].items():
        if state not in an_extended_data_STATES:
            continue
        low, high = an_extended_data__mass_window(mc, state, key)
        own = an_extended_data__regional_gates(background, mc['signals'][state, key], an_extended_data_SPEC)
        identity = dict(plane=state, mass_key=key, mass_low=float(low), mass_high=high)
        base_gates.extend((dict(identity, **row) for row in own))
        approved = all((row['purity_pass'] for row in own))
        row = dict(identity, source='DATA', candidate_id=an_extended_data_CANDIDATE_ID, **an_extended_data_SPEC, display_allowed=approved, mc_gate_pass=approved, nominal_A_evaluated=False, nominal_A_protection_pass=True, disclosure_policy='NOMINAL_DD_A_ONLY', joint_disclosure_evaluated=False, original_data_queried=approved, max_S_B=an_extended_data__finite_max([r['max_S_B'] for r in own]), reason='DIRECT_120_MODEL_GATE_PASS' if approved else 'MC_GATE_FAIL', **an_extended_data__blank_statistics())
        if approved:
            row['_queries'] = {r: an_extended_data__request(jobs, state, low, high, rect) for r, rect in an_extended_data__rectangles(an_extended_data_SPEC).items()}
        windows.append(row)
    for mass in an_extended_data_MASS_WINDOWS:
        for state in an_extended_data_STATES:
            low, high = an_extended_data__mass_window(mc, state, mass)
            background, signals = (mc['backgrounds'][state, mass], mc['signals'][state, mass])
            for axis, values in (('b_iso', an_extended_data_B_VALUES), ('c_phi', an_extended_data_C_VALUES)):
                for value in values:
                    spec = dict(an_extended_data_SPEC, **{axis: value})
                    own = an_extended_data__regional_gates(background, signals, spec)
                    candidate = an_extended_data__candidate_id(spec)
                    identity = dict(candidate_id=candidate, source_candidate_id=candidate, strategy='gap', **spec, display_label=f"Candidate A controls ({spec['b_iso']:g},{spec['c_phi']:g})", scope=f'{mass}_{state}', plane=state, mass_slice=mass, mass_low=low, mass_high=high, physical_mass_slice='extended' if mass == 'intermediate' else mass, study='gap', scan_axis=axis, scan_value=value, fixed_axis='c_phi' if axis == 'b_iso' else 'b_iso', fixed_value=an_extended_data_SPEC['c_phi'] if axis == 'b_iso' else an_extended_data_SPEC['b_iso'], selected_point=bool(value == an_extended_data_SPEC[axis]), signal_hypotheses=120)
                    path_gates.extend((dict(identity, **row) for row in own))
                    approved = all((row['purity_pass'] for row in own))
                    bg_regions = {r['region']: r['background'] for r in own}
                    bg_vars = {r['region']: r['var_background'] for r in own}
                    mc_stat = an_extended_data_statistics_from_regions(bg_regions, bg_vars)
                    scans.append(dict(identity, **mc_stat, source='MC', approved=True, max_S_B=an_extended_data__finite_max([r['max_S_B'] for r in own]), display_allowed=True, release_eligible=True, reason='MC_ALWAYS_VISIBLE', new_data_evaluated=False, reused_previous_data=False, nominal_A_evaluated=False))
                    data_row = dict(identity, **an_extended_data__blank_statistics(), source='DATA', approved=approved, max_S_B=an_extended_data__finite_max([r['max_S_B'] for r in own]), display_allowed=approved, release_eligible=approved, reason='DIRECT_120_MODEL_GATE_PASS' if approved else 'MC_GATE_FAIL', new_data_evaluated=approved, reused_previous_data=False, nominal_A_evaluated=False)
                    if approved:
                        data_row['_queries'] = {r: an_extended_data__request(jobs, state, low, high, rect) for r, rect in an_extended_data__rectangles(spec).items()}
                    scans.append(data_row)
    native_cells, coarse_cells, conservation = an_extended_data__prepare_cells(mc, jobs)
    checked = an_extended_data__read_requests(config, paths, jobs)
    for row in windows + [row for row in scans if row['source'] == 'DATA']:
        an_extended_data__resolve_regions(row, jobs)
    for region, key in nominal.pop('_queries').items():
        nominal['data_' + region] = jobs[key]
        nominal['var_' + region] = jobs[key]
    stat = an_extended_data__data_statistics(dict(A=0.0, **{r: nominal['data_' + r] for r in 'BCD'}))
    nominal.update(pred=stat['pred'], pred_error=stat['pred_error'], pred_rel_error=stat['pred_error'] / stat['pred'])
    an_extended_data_np.testing.assert_array_equal([nominal['data_' + r] for r in 'BCD'], [66.0, 17.0, 29.0])
    for row in native_cells + coarse_cells:
        if '_query' in row:
            count = jobs[row.pop('_query')]
            row['data'] = count
            row['var_data'] = count
    nominal_controls = an_extended_data_pd.DataFrame([nominal])
    vd = an_extended_data_pd.DataFrame(scans)
    bins = an_extended_data_pd.DataFrame(native_cells)
    coarse = an_extended_data_pd.DataFrame(coarse_cells)
    closure = an_extended_data_pd.DataFrame(windows)
    gates = an_extended_data_pd.DataFrame(base_gates)
    region_gates = an_extended_data_pd.DataFrame(nominal_rows)
    an_extended_data__validate_primary_counts(vd)
    source_tables = dict(nominal_controls=nominal_controls, vd_closure1d=vd, vd_bins=bins)
    tables = dict(nominal_data_controls=nominal_controls, nominal_data_region_gate=region_gates, published_vr_measurements=vd, published_data_bin_masks=bins, data_mass_closure=closure, data_mass_mc_gate=gates, full_data_scan_region_gate=an_extended_data_pd.DataFrame(path_gates), vr_plane_coarse_cells=coarse, vr_plane_rebin_conservation=an_extended_data_pd.DataFrame(conservation), full_data_input_manifest=an_extended_data_pd.DataFrame(records), full_data_validation=an_extended_data_pd.DataFrame([dict(check='Nominal Data B/C/D reproduce 66/17/29 for candidate A', passed=True), dict(check='Every Data rectangle passed its own all-120 MC gate', passed=True), dict(check='Both old and new nominal DD A protected in every Data slice', passed=True), dict(check='Primary VR Data counts reproduce PP/PD150–800 and DP150–400 extended scan', passed=True), dict(check='Coarse MC regional sumw/sumw2 preserved for every signal', passed=all((r['passed'] for r in conservation)))]))
    for frame, columns in ((closure, list('ABCD') + ['pred', 'kappa']), (vd.loc[vd.source.eq('DATA')], list('ABCD') + ['pred', 'kappa']), (bins, ['data', 'var_data']), (coarse, ['data', 'var_data'])):
        assert frame.loc[~frame.display_allowed, columns].isna().all().all()
    after = [an_extended_data_common.candidate_input_record(path, 'Candidate-A own-MC-gated Data') for path in paths]
    if records != after:
        raise AssertionError('Original Data input hashes changed during evaluation.')
    schemes = an_extended_data_binning_schemes(mc['backgrounds']['PP', 'intermediate'])
    metadata = dict(candidate_spec=an_extended_data_SPEC, candidate_id=an_extended_data_CANDIDATE_ID, primary_vr_high=an_extended_data_PRIMARY_VR_HIGH, primary_vr_mass_ranges={state: [150.0, high] for state, high in an_extended_data_PRIMARY_VR_HIGH.items()}, legacy_intermediate_key_means_extended_primary=True, original_DATA_files_opened_this_run=68, generation_original_DATA_files_opened=68, nominal_data_A_evaluated=False, both_old_and_new_nominal_A_protected=True, cache_reused=False, source_fingerprint=fingerprint, guarded_data_selections=checked, unique_approved_rectangles=len(jobs), signal_hypotheses=120, direct_120_model_MC_gate=True, joint_disclosure_evaluated=False, data_policy='Own direct all-120 MC gate before each rectangle; nominal DD A union protected', candidate_selection='Exploratory after extended VR Data inspection', displayed_native_bins=int(bins.display_allowed.sum()), displayed_coarse_bins=int(coarse.display_allowed.sum()), binnings={name: dict(xedges=x.tolist(), yedges=y.tolist(), visible_bins_per_plane=int(an_extended_data_np.count_nonzero(x[:-1] < 1.0)) * (len(y) - 1)) for name, (x, y) in schemes.items()})
    result = dict(tables=tables, source_tables=source_tables, metadata=metadata)
    cache.parent.mkdir(parents=True, exist_ok=True)
    with cache.open('wb') as handle:
        an_extended_data_pickle.dump(dict(fingerprint=fingerprint, result=result), handle, protocol=an_extended_data_pickle.HIGHEST_PROTOCOL)
    return result

def an_extended_data__candidate_id(spec):
    convert = lambda value: f'{value:g}'.replace('.', 'p')
    return f"G_i{convert(spec['b_iso'])}_p{convert(spec['c_phi'])}"

def an_extended_data__rectangles(spec):
    if spec['b_iso'] < spec['a_iso'] or spec['c_phi'] > spec['a_phi']:
        raise AssertionError('Overlapping ABCD geometry is invalid.')
    return dict(A=(0.0, spec['a_iso'], spec['a_phi'], an_extended_data_np.inf), B=(spec['b_iso'], an_extended_data_np.inf, spec['a_phi'], an_extended_data_np.inf), C=(0.0, spec['a_iso'], -an_extended_data_np.inf, spec['c_phi']), D=(spec['b_iso'], an_extended_data_np.inf, -an_extended_data_np.inf, spec['c_phi']))

def an_extended_data__regional_gates(background, signals, spec):
    b = an_extended_data_buffer_regions(background, **spec)
    models = sorted(signals)
    if len(models) != 120:
        raise AssertionError('Require 120 separate signal hypotheses.')
    s = {m: an_extended_data_buffer_regions(signals[m], **spec) for m in models}
    rows = []
    for r in 'ABCD':
        row = an_extended_data__gate(b[r]['value'], b[r]['variance'], an_extended_data_np.array([s[m][r]['value'] for m in models]), an_extended_data_np.array([s[m][r]['variance'] for m in models]), models)
        rows.append(dict(region=r, **row))
    return rows

def an_extended_data__gate(b, vb, signals, variances, models):
    valid = bool(an_extended_data_np.isfinite([b, vb]).all() and b > 1e-08 and (vb >= 0) and an_extended_data_np.isfinite(signals).all() and (signals >= 0).all() and an_extended_data_np.isfinite(variances).all() and (variances >= 0).all())
    k = int(an_extended_data_np.argmax(signals))
    maximum = signals[k] / b if valid else an_extended_data_np.nan
    error = an_extended_data_np.sqrt(variances[k] / b ** 2 + signals[k] ** 2 * vb / b ** 4) if valid else an_extended_data_np.nan
    return dict(background=float(b), var_background=float(vb), background_error=float(an_extended_data_np.sqrt(vb)), neff_background=b * b / vb if vb > 0 else 0.0, background_neff=b * b / vb if vb > 0 else 0.0, signal_max=float(signals[k]), var_signal_max=float(variances[k]), max_S_B=float(maximum), max_S_B_error=float(error), worst_sample=models[k], signal_hypotheses=len(models), valid_background=valid, purity_pass=bool(valid and maximum < 0.1))

def an_extended_data__finite_max(values):
    return max((float(x) for x in values if an_extended_data_np.isfinite(x)), default=an_extended_data_np.nan)

def an_extended_data__request(jobs, state, low, high, rectangle):
    key = (state, float(low), float(high), *tuple((float(x) for x in rectangle)))
    jobs.setdefault(key, 0.0)
    return key

def an_extended_data__read_requests(config, paths, jobs):
    checked = 0
    for i, path in enumerate(paths, 1):
        loaded, payload = an_extended_data_common._extension_data_payload(path)
        weights, variances, edges = an_extended_data_common._comparison_current_cube(payload, path, config)
        for key in jobs:
            selection = an_extended_data__selection(edges, key)
            an_extended_data__protect_both_nominal_A(edges, selection)
            w, v = (weights[selection], variances[selection])
            if not an_extended_data_np.isfinite(w).all() or (w < 0).any() or (not an_extended_data_np.array_equal(w, an_extended_data_np.rint(w))) or (not an_extended_data_np.array_equal(w, v)):
                raise AssertionError('Selected Data must be nonnegative integer unit-weight counts.')
            jobs[key] += float(w.sum())
            checked += 1
        del loaded, payload, weights, variances
        an_extended_data_gc.collect()
        if i % 20 == 0 or i == len(paths):
            print(f'02 full Data: {i}/{len(paths)}, {len(jobs)} approved rectangles', flush=True)
    return checked

def an_extended_data__selection(edges, key):
    state, low, high, xlow, xhigh, ylow, yhigh = key
    split = an_extended_data_common._comparison_split
    sl = lambda name, lo, hi: slice(split(edges[name], lo) if an_extended_data_np.isfinite(lo) else None, split(edges[name], hi) if an_extended_data_np.isfinite(hi) else None)
    return (sl('iso0', xlow, xhigh), sl('iso1', 0.0, 0.5), slice(split(edges['disp0'], 2.5), None) if state[0] == 'P' else slice(None, split(edges['disp0'], 2.5)), slice(None, split(edges['disp1'], 0.5)) if state[1] == 'P' else slice(split(edges['disp1'], 0.5), None), sl('abs_dphi', ylow, yhigh), sl('ljlj_mass', low, high))

def an_extended_data__protect_both_nominal_A(edges, selection):
    an_extended_data__assert_no_nominal_A_selection(edges, selection)
    split = an_extended_data_common._comparison_split
    hidden = (slice(split(edges['iso0'], 0.0), split(edges['iso0'], an_extended_data_SPEC['a_iso'])), slice(split(edges['iso1'], 0.0), split(edges['iso1'], 0.5)), slice(None, split(edges['disp0'], 2.5)), slice(split(edges['disp1'], 0.5), None), slice(split(edges['abs_dphi'], an_extended_data_SPEC['a_phi']), None), slice(split(edges['ljlj_mass'], 150.0), None))
    if all((an_extended_data_np.intersect1d(an_extended_data_np.arange(len(edges[name]) + 1)[requested], an_extended_data_np.arange(len(edges[name]) + 1)[protected]).size for name, requested, protected in zip(an_extended_data_common.COMPARISON_VARIABLES, selection, hidden))):
        raise AssertionError('Selected Data intersects candidate-A nominal DD A.')

def an_extended_data__resolve_regions(row, jobs):
    queries = row.pop('_queries', None)
    if queries is None:
        return
    counts = {r: jobs[key] for r, key in queries.items()}
    row.update(an_extended_data__data_statistics(counts))
    for region, count in counts.items():
        row['var_' + region] = count
        row[region + '_error'] = an_extended_data_np.sqrt(count)
        row['neff_' + region] = count
    row['status'] = 'POISSON_DELTA_DIAGNOSTIC' if an_extended_data_np.isfinite(row['kappa']) else 'DATA_CLOSURE_UNDEFINED'
    row['kappa_status'] = 'DEFINED' if an_extended_data_np.isfinite(row['kappa']) else 'UNDEFINED'
    row['pull'] = (row['kappa'] - 1) / row['kappa_error'] if row['kappa_error'] > 0 else an_extended_data_np.nan

def an_extended_data_binning_schemes(plane):
    """Full-axis grids aligned to candidate-A edges; old filenames are retained."""
    coarse_x = an_extended_data_np.array([0.0, 0.15, 0.3, 0.5, 1.0, 2.0, 5.0])
    coarse_y = an_extended_data_np.array([0.0, 1.0, 2.4, 2.6, an_extended_data_np.pi])
    fine_x = an_extended_data_np.array([0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.5, 1.0, 2.0, 5.0])
    fixed = []
    for axis, breaks in (('xedges', (0.3, 1.0)), ('yedges', (2.4, 2.6))):
        edges = an_extended_data_np.asarray(plane[axis])
        points = [0] + [int(an_extended_data_np.flatnonzero(an_extended_data_np.isclose(edges, x))[0]) for x in breaks] + [len(edges) - 1]
        selected = []
        for lo, hi in zip(points[:-1], points[1:]):
            selected.extend(range(lo, hi, 2))
            selected.append(hi)
        fixed.append(edges[sorted(set(selected))])
    return dict(coarse16=(coarse_x, coarse_y), coarse32=(fine_x, coarse_y), fixed42=tuple(fixed))

def an_extended_data__integral(plane, rect):
    xl, xh, yl, yh = rect
    sl = lambda edges, lo, hi: slice(an_extended_data_common._comparison_split(edges, lo) if an_extended_data_np.isfinite(lo) else None, an_extended_data_common._comparison_split(edges, hi) if an_extended_data_np.isfinite(hi) else None)
    selection = (sl(plane['xedges'], xl, xh), sl(plane['yedges'], yl, yh))
    return (float(plane['values'][selection].sum()), float(plane['variances'][selection].sum()))

def an_extended_data__prepare_cells(mc, jobs):
    native, coarse, checks = ([], [], [])
    for state in an_extended_data_STATES:
        for mass in an_extended_data_MASS_WINDOWS:
            low, high = an_extended_data__mass_window(mc, state, mass)
            bg = mc['backgrounds'][state, mass]
            signals = mc['signals'][state, mass]
            models = sorted(signals)
            schemes = dict(native=(an_extended_data_np.asarray(bg['xedges']), an_extended_data_np.asarray(bg['yedges'])))
            if mass == 'intermediate':
                schemes.update(an_extended_data_binning_schemes(bg))
            for binning, (xedges, yedges) in schemes.items():
                for ix, (xl, xh) in enumerate(zip(xedges[:-1], xedges[1:])):
                    for iy, (yl, yh) in enumerate(zip(yedges[:-1], yedges[1:])):
                        physical = (xl, xh, -an_extended_data_np.inf if iy == 0 else yl, an_extended_data_np.inf if iy == len(yedges) - 2 else yh)
                        b, vb = an_extended_data__integral(bg, physical)
                        moments = [an_extended_data__integral(signals[m], physical) for m in models]
                        gate = an_extended_data__gate(b, vb, an_extended_data_np.array([x[0] for x in moments]), an_extended_data_np.array([x[1] for x in moments]), models)
                        excluded = bool(yl >= an_extended_data_SPEC['c_phi'] and yh <= an_extended_data_SPEC['a_phi'])
                        allowed = bool(gate['purity_pass'] and (not excluded))
                        row = dict(scope=f'{mass}_{state}', plane=state, mass_slice=mass, physical_mass_slice='extended' if mass == 'intermediate' else mass, mass_low=low, mass_high=high, ix=ix, iy=iy, xlow=xl, xhigh=xh, ylow=yl, yhigh=yh, physical_xlow=physical[0], physical_xhigh=physical[1], physical_ylow=physical[2], physical_yhigh=physical[3], **gate, bin_purity_pass=gate['purity_pass'], previously_displayed=False, complementary_pass=an_extended_data_np.nan, release_eligible=allowed, display_allowed=allowed, reason='EXCLUDED_ANGLE_BUFFER' if excluded else 'DIRECT_120_MODEL_BIN_GATE_PASS' if allowed else 'MC_GATE_FAIL', data=an_extended_data_np.nan, var_data=an_extended_data_np.nan, release_provenance='DIRECT_MC_GATED_CURRENT_WP', joint_release_pass=an_extended_data_np.nan, already_identifiable=an_extended_data_np.nan, rank_increment=an_extended_data_np.nan, public_identifiable=an_extended_data_np.nan, row_space_residual=an_extended_data_np.nan, original_data_queried=allowed, new_public_linear_functionals=an_extended_data_np.nan, buffer_excluded=excluded, binning=binning)
                        if allowed:
                            row['_query'] = an_extended_data__request(jobs, state, low, high, physical)
                        (native if binning == 'native' else coarse).append(row)
                if binning != 'native':
                    for model, plane in [('Background', bg)] + [(m, signals[m]) for m in models]:
                        rebinned = an_extended_data__rebin_plane(plane, xedges, yedges)
                        before, after = (an_extended_data_buffer_regions(plane, **an_extended_data_SPEC), an_extended_data_buffer_regions(rebinned, **an_extended_data_SPEC))
                        for region in 'ABCD':
                            for field, quantity in (('value', 'sumw'), ('variance', 'sumw2')):
                                a, b = (before[region][field], after[region][field])
                                checks.append(dict(plane=state, mass_low=low, mass_high=high, sample=model, region=region, binning=binning, quantity=quantity, before=a, after=b, passed=bool(an_extended_data_np.isclose(a, b, rtol=1e-10, atol=1e-09))))
    return (native, coarse, checks)

def an_extended_data__mass_window(mc, state, key):
    """Resolve the legacy presentation key to an explicit physical mass window."""
    state_window = mc.get('state_windows', {}).get((state, key))
    if state_window is not None:
        low, high = state_window
        high = an_extended_data_np.inf if high is None else float(high)
        if key == 'intermediate' and state in an_extended_data_PRIMARY_VR_HIGH:
            an_extended_data_np.testing.assert_allclose([low, high], [150.0, an_extended_data_PRIMARY_VR_HIGH[state]], rtol=0, atol=0)
        return (float(low), high)
    if key == 'intermediate' and state in an_extended_data_PRIMARY_VR_HIGH:
        return (150.0, an_extended_data_PRIMARY_VR_HIGH[state])
    low, high = mc['windows'][key]
    return (float(low), an_extended_data_np.inf if high is None else float(high))

def an_extended_data__validate_primary_projections(mc):
    """Refuse an old intermediate projection even if its dictionary key matches."""
    _mass_key = _an_get('abcd_an_mass_scan', '_mass_key')
    native = mc['native_result']
    edges = an_extended_data_np.asarray(native['native_mass_edges'])
    models = sorted(native['native_signals']['PP', _mass_key(edges[0], edges[1])])
    for state, high in an_extended_data_PRIMARY_VR_HIGH.items():
        keys = [_mass_key(low, upper) for low, upper in zip(edges[:-1], edges[1:]) if low >= 150.0 and upper <= high]
        primary = mc['backgrounds'][state, 'intermediate']
        for field in ('values', 'variances'):
            an_extended_data_np.testing.assert_allclose(primary[field], sum((native['native_backgrounds'][state, key][field] for key in keys)), rtol=1e-12, atol=1e-09, err_msg=f'{state} primary VR projection must cover [150,{high:g})')
        for model in models:
            for field in ('values', 'variances'):
                an_extended_data_np.testing.assert_allclose(mc['signals'][state, 'intermediate'][model][field], sum((native['native_signals'][state, key][model][field] for key in keys)), rtol=1e-12, atol=1e-10)

def an_extended_data__validate_primary_counts(scan):
    """Regress central Data counts against the previously requested extended scan."""
    expected = {'PP': [807.0, 1251.0, 225.0, 352.0], 'PD': [1303.0, 1121.0, 387.0, 389.0], 'DP': [35.0, 47.0, 16.0, 20.0]}
    chosen = scan.loc[scan.source.eq('DATA') & scan.mass_slice.eq('intermediate') & scan.scan_axis.eq('b_iso') & scan.selected_point]
    if len(chosen) != 3 or not chosen.display_allowed.all():
        raise AssertionError('Three primary extended VR central counts must be available.')
    for row in chosen.itertuples(index=False):
        an_extended_data_np.testing.assert_array_equal([getattr(row, r) for r in 'ABCD'], expected[row.plane])
        an_extended_data_np.testing.assert_allclose([row.mass_low, row.mass_high], [150.0, an_extended_data_PRIMARY_VR_HIGH[row.plane]])
# END AN MODULE: abcd_an_extended_data

# BEGIN AN MODULE: abcd_an_extended_inputs
"""Current-WP numerical bridge for the original AN plotting schemas.

Every value is recomputed from candidate-A projections or directly gated Data;
no notebook-01 measured yield is relabelled as a candidate-A measurement.
"""
from pathlib import Path as an_extended_inputs_Path
import json as an_extended_inputs_json
import numpy as an_extended_inputs_np
import pandas as an_extended_inputs_pd
an_extended_inputs_buffer_regions = _an_get('abcd_an_mc', 'buffer_regions')
an_extended_inputs_statistics_from_regions = _an_get('abcd_an_common', 'finalize_sideband_tradeoff_statistics_from_regions')
an_extended_inputs_asimov_significance = _an_get('abcd_an_common', 'finalize_review_mc_sr_working_points_asimov_significance')
an_extended_inputs_SPEC = dict(a_iso=0.3, a_phi=2.6, b_iso=0.3, c_phi=2.4)
an_extended_inputs_BUFFER_ID = 'G_i0p3_p2p4'
an_extended_inputs_B_VALUES = (0.3, 0.4, 0.5, 0.75, 1.0)
an_extended_inputs_C_VALUES = (0.5, 1.0, 1.5, 2.0, 2.2, 2.4, 2.6)

def an_extended_inputs_candidate_id(b_iso, c_phi):
    return 'G_i' + f'{b_iso:g}'.replace('.', 'p') + '_p' + f'{c_phi:g}'.replace('.', 'p')

def an_extended_inputs_write_mc_bridge(original_source, destination, mc):
    """Write freshly integrated nominal scans and current-WP VR regression inputs."""
    original_source, destination = (an_extended_inputs_Path(original_source), an_extended_inputs_Path(destination))
    destination.mkdir(parents=True, exist_ok=True)
    document = an_extended_inputs_json.loads((original_source / 'manifest.json').read_text())
    document['configuration']['final_buffer'] = dict(an_extended_inputs_SPEC, candidate_id=an_extended_inputs_BUFFER_ID, strategy='gap')
    document['configuration']['active_working_point'] = an_extended_inputs_SPEC
    document['configuration']['primary_vr_windows'] = mc['primary_vr_windows']
    document['configuration']['notebook02_virtual_source'] = True
    (destination / 'manifest.json').write_text(an_extended_inputs_json.dumps(document, indent=2))
    bg = mc['backgrounds']['DD', 'nominal']
    models = sorted(mc['signals']['DD', 'nominal'])
    signals = mc['signals']['DD', 'nominal']
    selected = an_extended_inputs_np.array([s.startswith('2Mu2E_') for s in models])
    scans, regions, signal_rows = ([], [], [])
    for bi in an_extended_inputs_B_VALUES:
        for cp in an_extended_inputs_C_VALUES:
            spec = dict(an_extended_inputs_SPEC, b_iso=bi, c_phi=cp)
            cid = an_extended_inputs_candidate_id(bi, cp)
            identity = dict(candidate_id=cid, id=cid, strategy='gap', **spec, display_label=f'Candidate A controls ({bi:g},{cp:g})', native_steps=0)
            br = an_extended_inputs_buffer_regions(bg, **spec)
            sr = [an_extended_inputs_buffer_regions(signals[s], **spec) for s in models]
            stat = an_extended_inputs_statistics_from_regions({r: br[r]['value'] for r in 'ABCD'}, {r: br[r]['variance'] for r in 'ABCD'})
            own = []
            for r in 'ABCD':
                b, vb = (br[r]['value'], br[r]['variance'])
                sw = an_extended_inputs_np.array([x[r]['value'] for x in sr])
                sv = an_extended_inputs_np.array([x[r]['variance'] for x in sr])
                valid = bool(an_extended_inputs_np.isfinite([b, vb]).all() and b > 1e-08 and (vb >= 0))
                k = int(an_extended_inputs_np.argmax(sw))
                ratio = sw[k] / b if valid else an_extended_inputs_np.nan
                item = dict(identity, region=r, background=b, var_background=vb, background_error=an_extended_inputs_np.sqrt(vb), neff_background=b * b / vb if vb > 0 else 0.0, max_S_B=ratio, max_S_B_error=an_extended_inputs_np.sqrt(sv[k] / b ** 2 + sw[k] ** 2 * vb / b ** 4) if valid else an_extended_inputs_np.nan, worst_sample=models[k], signal_max=sw[k], var_signal_max=sv[k], valid_background=valid, signal_hypotheses=120, purity_pass=bool(valid and ratio < 0.1), overlap_original_A=r == 'A', overlap_protected_A=r == 'A', nominal_data_evaluated=False)
                own.append(item)
            regions.extend(own)
            controls = own[1:]
            worst = max(controls, key=lambda x: x['max_S_B'] if an_extended_inputs_np.isfinite(x['max_S_B']) else an_extended_inputs_np.inf)
            a = an_extended_inputs_np.array([x['A']['value'] for x in sr])
            av = an_extended_inputs_np.array([x['A']['variance'] for x in sr])
            known = an_extended_inputs_asimov_significance(a, stat['A'])
            finite = an_extended_inputs_asimov_significance(a, stat['A'], stat['var_A'])
            leak = []
            for idx, model in enumerate(models):
                ratios = {r: sr[idx][r]['value'] / br[r]['value'] if br[r]['value'] > 1e-08 else an_extended_inputs_np.nan for r in 'BCD'}
                leak.append((1 + ratios['B']) * (1 + ratios['C']) / (1 + ratios['D']) - 1)
                signal_rows.append(dict(identity, sample=model, matching_decay=bool(selected[idx]), **{f'S_{r}': sr[idx][r]['value'] for r in 'ABCD'}, **{f'var_S_{r}': sr[idx][r]['variance'] for r in 'ABCD'}, z_known_b=known[idx], z_mc_stat_diagnostic=finite[idx]))
            row = dict(identity, **stat, source='MC', signal_hypotheses=120, max_S_B_BCD=worst['max_S_B'], worst_BCD_region=worst['region'], worst_BCD_sample=worst['worst_sample'], purity_pass=all((x['purity_pass'] for x in controls)), geometry_safe=True, operational_pass=all((x['purity_pass'] for x in controls)), positive_BCD=all((x['valid_background'] for x in controls)), nominal_data_evaluated=False, background_retention_WP2=1.0, background_retention_reference=1.0, prediction_relative_error=stat['pred_error'] / stat['pred'] if stat['pred'] > 0 else an_extended_inputs_np.nan, sideband_effective_precision=stat['pred'] ** 2 / stat['pred_error'] ** 2 if stat['pred_error'] > 0 else an_extended_inputs_np.nan, leakage_bias_max=an_extended_inputs_np.nanmax(leak), leakage_bias_min=an_extended_inputs_np.nanmin(leak), purity_margin=0.1 - worst['max_S_B'], **{f'max_S_B_{r}': own[j]['max_S_B'] for j, r in enumerate('ABCD')})
            for name, values in [('z_known_b', known[selected]), ('z_mc_stat_diagnostic', finite[selected]), ('signal_retention_WP2', an_extended_inputs_np.ones(60)), ('signal_retention_reference', an_extended_inputs_np.ones(60)), ('z_known_b_ratio_WP2', an_extended_inputs_np.ones(60)), ('z_mc_stat_diagnostic_ratio_WP2', an_extended_inputs_np.ones(60))]:
                good = an_extended_inputs_np.asarray(values)[an_extended_inputs_np.isfinite(values)]
                row.update({name + '_valid': len(good), name + '_median': an_extended_inputs_np.median(good), name + '_q10': an_extended_inputs_np.quantile(good, 0.1), name + '_q90': an_extended_inputs_np.quantile(good, 0.9)})
            row['gate_reason'] = 'PURITY_PASS' if row['purity_pass'] else 'CONTAMINATION_OR_SUPPORT_FAILURE'
            scans.append(row)
    tables = dict(gap_scan=an_extended_inputs_pd.DataFrame(scans), gap_regions=an_extended_inputs_pd.DataFrame(regions), gap_signals=an_extended_inputs_pd.DataFrame(signal_rows))
    tables['if_scan'] = tables['gap_scan'].copy()
    regression = []
    for (state, key), plane in mc['backgrounds'].items():
        if key not in ('low', 'intermediate', 'all'):
            continue
        br = an_extended_inputs_buffer_regions(plane, **an_extended_inputs_SPEC)
        sp = mc['signals'][state, key]
        for r in 'ABCD':
            s = an_extended_inputs_np.array([an_extended_inputs_buffer_regions(sp[m], **an_extended_inputs_SPEC)[r]['value'] for m in models])
            b, v = (br[r]['value'], br[r]['variance'])
            i = int(an_extended_inputs_np.argmax(s))
            valid = an_extended_inputs_np.isfinite([b, v]).all() and b > 1e-08 and (v >= 0)
            low, high = mc['state_windows'][state, key]
            regression.append(dict(study='gap', candidate_id=an_extended_inputs_BUFFER_ID, **an_extended_inputs_SPEC, display_label='Candidate A', scope=state + '_' + key, plane=state, mass_slice=key, region=r, mass_low=low, mass_high=high, physical_mass_slice='extended' if key == 'intermediate' else key, background=b, var_background=v, max_S_B=s[i] / b if valid else an_extended_inputs_np.nan, worst_sample=models[i], signal_hypotheses=120, purity_pass=bool(valid and s[i] / b < 0.1), closure_gate=False, closure_gate_reason='Per-window direct MC gate'))
    tables['vd_region_purity'] = an_extended_inputs_pd.DataFrame(regression)
    for name, table in tables.items():
        table.to_csv(destination / (name + '.csv'), index=False)
    return tables

def an_extended_inputs_write_data_bridge(destination, mc, data_result):
    """Attach actual gated counts and per-model current-WP significance inputs."""
    destination = an_extended_inputs_Path(destination)
    for name, table in data_result['source_tables'].items():
        table.to_csv(destination / (name + '.csv'), index=False)
    controls = data_result['source_tables']['nominal_controls']
    row = controls.loc[controls.candidate_id.eq(an_extended_inputs_BUFFER_ID)].iloc[0]
    counts = {r: float(row['data_' + r]) for r in 'BCD'}
    b = float(row.pred)
    v = float(row.pred_error) ** 2
    bg = an_extended_inputs_buffer_regions(mc['backgrounds']['DD', 'nominal'], **an_extended_inputs_SPEC)['A']
    direct, side = ([], [])
    for index, model in enumerate(sorted((m for m in mc['signals']['DD', 'nominal'] if m.startswith('2Mu2E_'))), 1):
        signal = an_extended_inputs_buffer_regions(mc['signals']['DD', 'nominal'][model], **an_extended_inputs_SPEC)['A']
        _, parent, daughter, lifetime = model.split('_')
        params = dict(parent_mass_GeV=float(parent.removesuffix('GeV').replace('p', '.')), daughter_mass_GeV=float(daughter.removesuffix('GeV').replace('p', '.')), ctau_mm=float(lifetime.removesuffix('mm').replace('p', '.')))
        identity = dict(approach='gap', final_candidate_id=an_extended_inputs_BUFFER_ID, source_A_candidate_id=an_extended_inputs_BUFFER_ID, sample=model, model_index=index, **params, S_A=signal['value'], var_S_A=signal['variance'])
        s = signal['value']
        direct.append(dict(identity, b=bg['value'], var_b=bg['variance'], s_sqrt_s_plus_b=s / an_extended_inputs_np.sqrt(s + bg['value']), z_known_b=float(an_extended_inputs_asimov_significance(s, bg['value'])), z_mc_stat_diagnostic=float(an_extended_inputs_asimov_significance(s, bg['value'], bg['variance']))))
        side.append(dict(identity, **{'data_' + r: counts[r] for r in 'BCD'}, background_data_abcd=b, variance_background_counting=v, background_counting_error=an_extended_inputs_np.sqrt(v), s_sqrt_s_plus_p=s / an_extended_inputs_np.sqrt(s + b), z_data_b_fixed=float(an_extended_inputs_asimov_significance(s, b)), z_data_b_counting=float(an_extended_inputs_asimov_significance(s, b, v)), nominal_A_evaluated=False, closure_correction_applied=False, control_signal_subtraction_applied=False, new_data_evaluated=True))
    direct, side = (an_extended_inputs_pd.DataFrame(direct), an_extended_inputs_pd.DataFrame(side))
    direct.to_csv(destination / 'final_comparison_signals.csv', index=False)
    side.to_csv(destination / 'data_expected_signals.csv', index=False)
    direct.to_csv(destination / 'model_significance_direct_mc.csv', index=False)
    side.to_csv(destination / 'model_significance_data_sidebands.csv', index=False)
    closure = data_result['source_tables']['vd_closure1d']
    closure.loc[closure.candidate_id.eq(an_extended_inputs_BUFFER_ID)].to_csv(destination / 'final_comparison_vr.csv', index=False)
    return dict(model_significance_direct_mc=direct, model_significance_data_sidebands=side)
# END AN MODULE: abcd_an_extended_inputs

# BEGIN AN MODULE: abcd_an_mass_scan
'''Fixed-buffer 2μ2e MC validation inputs and plots across all native mass edges.

No original data are read. Finite mass windows are validation ranges and do not optimize the nominal signal selection. Include 4Mu signals to check contamination in the 2μ2e channel without projecting the 4μ channel.
'''
from pathlib import Path as an_mass_scan_Path
import gc as an_mass_scan_gc
import hashlib as an_mass_scan_hashlib
import json as an_mass_scan_json
import pickle as an_mass_scan_pickle
import sys as an_mass_scan_sys
import numpy as an_mass_scan_np
import pandas as an_mass_scan_pd
import matplotlib.pyplot as an_mass_scan_plt
from matplotlib.colors import LogNorm as an_mass_scan_LogNorm
an_mass_scan_SIDM_DIR = an_mass_scan_Path(__file__).resolve().parents[2]
for an_mass_scan_folder in (an_mass_scan_SIDM_DIR.parent, an_mass_scan_Path(__file__).resolve().parent):
    if str(an_mass_scan_folder) not in an_mass_scan_sys.path:
        an_mass_scan_sys.path.insert(0, str(an_mass_scan_folder))
an_mass_scan_common = _an_module('abcd_an_common')
an_mass_scan_review = _an_get('abcd_an_common', 'review_mc_sr_working_points')
an_mass_scan_statistics_from_regions = _an_get('abcd_an_common', 'finalize_sideband_tradeoff_statistics_from_regions')
an_mass_scan_buffer_regions = _an_get('abcd_an_mc', 'buffer_regions')
an_mass_scan_STATES = ('PP', 'PD', 'DP', 'DD')
an_mass_scan_REGIONS = tuple('ABCD')
an_mass_scan_MASS_EDGES = an_mass_scan_np.array([0.0, 50.0, 100.0, 150.0, 200.0, 300.0, 400.0, 600.0, 800.0, 1000.0, 1500.0, 2500.0, an_mass_scan_np.inf])
an_mass_scan_PARTNER_ISO_EDGES = (0.2, 0.25, 0.3, 0.4, 0.5, 0.75, 1.0, 2.0, 5.0)
an_mass_scan_CACHE_VERSION = 1
an_mass_scan_COLORS = {'PP': '#0072B2', 'PD': '#D55E00', 'DP': '#009E73', 'DD': '#CC79A7'}

def an_mass_scan_run_mass_scan(source_dir, cache_dir=None):
    """Read validated MC once; return all 78 native windows and 120-model gates."""
    source_dir = an_mass_scan_Path(source_dir)
    config = an_mass_scan_json.loads((source_dir / 'manifest.json').read_text())['configuration']
    config['bkg_dir'] = _an_01_production_path(config['bkg_dir'])
    config['signal_dir'] = config['bkg_dir'].with_name(config['bkg_dir'].name.replace('_bkg_', '_signal_'))
    bkg_paths = sorted(config['bkg_dir'].glob('*.coffea'))
    sig_paths = an_mass_scan_common.candidate_signal_paths(config)
    if len(bkg_paths) != 18:
        raise ValueError('Expected 18 background samples.')
    records = [an_mass_scan_common.candidate_input_record(p, 'Background MC' if p in bkg_paths else 'Individual signal hypothesis') for p in bkg_paths + sig_paths]
    fingerprint = an_mass_scan_hashlib.sha256(an_mass_scan_json.dumps(dict(version=an_mass_scan_CACHE_VERSION, inputs=records, implementation=an_mass_scan_common._comparison_hash(an_mass_scan_Path(__file__)), common_implementation=an_mass_scan_common._comparison_hash(an_mass_scan_Path(an_mass_scan_common.__file__))), sort_keys=True).encode()).hexdigest()
    cache_path = None if cache_dir is None else an_mass_scan_Path(cache_dir) / 'mass_scan_native.pkl'
    reused = False
    if cache_path is not None and cache_path.is_file():
        with cache_path.open('rb') as handle:
            saved = an_mass_scan_pickle.load(handle)
        if saved.get('fingerprint') == fingerprint:
            result = saved['result']
            reused = True
    if not reused:
        result = an_mass_scan__load_native(config, bkg_paths, sig_paths)
        result['metadata'] = dict(background_samples=18, signal_hypotheses=120, matching_2mu2e_hypotheses=60, topology='2mu2e', mass_edges=an_mass_scan_MASS_EDGES.tolist(), mass_window_count=78, native_precision_only=True, nominal_DD_DATA_evaluated=False, original_DATA_files_opened=0, source_fingerprint=fingerprint, signal_mass_symbol='m_B', mediator_mass_available_in_filename=False, raw_selected_entries_available=False, selection='Fixed I_mu A<0.20, B/D>=0.25; angle A/B>=2.7, C/D<2.0; I_EGM<0.5')
        result['tables'] = an_mass_scan__window_tables(result)
        result['tables']['mass_scan_input_manifest'] = an_mass_scan_pd.DataFrame(records)
        result['tables']['mass_scan_validation'] = an_mass_scan__validate_native(result, source_dir)
        if cache_path is not None:
            cache_path.parent.mkdir(parents=True, exist_ok=True)
            with cache_path.open('wb') as handle:
                an_mass_scan_pickle.dump(dict(fingerprint=fingerprint, result=result), handle, protocol=an_mass_scan_pickle.HIGHEST_PROTOCOL)
    result['metadata']['cache_reused'] = reused
    result['figures'], result['captions'] = an_mass_scan__figures(result)
    return result

def an_mass_scan__mass_key(lo, hi):
    return f'bin_{lo:g}_{hi:g}' if an_mass_scan_np.isfinite(hi) else f'bin_{lo:g}_inf'

def an_mass_scan__window_key(lo, hi):
    return f'mass_{lo:g}_{hi:g}' if an_mass_scan_np.isfinite(hi) else f'mass_{lo:g}_inf'

def an_mass_scan__new_plane(values, variances, edges):
    return an_mass_scan_common._comparison_plane(values, variances, edges['iso0'], edges['abs_dphi'])

def an_mass_scan__reduce_four_axes(weights, variances, edges, state, prompt='all'):
    mu = an_mass_scan_common._comparison_split(edges['disp0'], 2.5)
    egm = an_mass_scan_common._comparison_split(edges['disp1'], 0.5)
    first = slice(mu, None) if state[0] == 'P' else slice(None, mu)
    if prompt != 'all':
        if state != 'PD' or prompt not in ('3', 'ge4'):
            raise ValueError('Prompt subgroups are only defined for PD.')
        split = an_mass_scan_common._comparison_split(edges['disp0'], 3.5)
        first = slice(mu, split) if prompt == '3' else slice(split, None)
    second = slice(None, egm) if state[1] == 'P' else slice(egm, None)
    index = (slice(None), slice(None), first, second, slice(None), slice(None))
    return [a[index].sum(axis=(2, 3)) for a in (weights, variances)]

def an_mass_scan__load_native(config, bkg_paths, sig_paths):
    keys = [an_mass_scan__mass_key(lo, hi) for lo, hi in zip(an_mass_scan_MASS_EDGES[:-1], an_mass_scan_MASS_EDGES[1:])]
    backgrounds = {(s, k): None for s in an_mass_scan_STATES for k in keys}
    signals = {(s, k): {} for s in an_mass_scan_STATES for k in keys}
    prompt_backgrounds = {(g, k): None for g in ('3', 'ge4') for k in keys}
    prompt_signals = {(g, k): {} for g in ('3', 'ge4') for k in keys}
    partner_rows = []
    normalization = []
    jobs = [(p, True) for p in bkg_paths] + [(p, False) for p in sig_paths]
    for index, (path, background) in enumerate(jobs, 1):
        loaded, payload = an_mass_scan_common._comparison_payload(path, 'sixd')
        w, v, edges = an_mass_scan_common._comparison_current_cube(payload, path, config)
        meta = payload.get('metadata', {})
        normalization.append(dict(sample=path.stem, source='Background MC' if background else 'Signal MC', scaled_sum_weights=an_mass_scan__metadata_number(meta.get('scaled_sum_weights')), n_evts=an_mass_scan__metadata_number(meta.get('n_evts')), year=str(meta.get('year', '')), lumi_pb=59830.0, xsec_pb=an_mass_scan_np.nan, production_tag=path.parent.name, xsec_source='Resolve production sidecar; no new normalization applied', normalization_applied_in_this_module=False))
        an_mass_scan_np.testing.assert_allclose(edges['ljlj_mass'], an_mass_scan_MASS_EDGES[:-1], rtol=0, atol=1e-12)
        iso_low = an_mass_scan_common._comparison_split(edges['iso1'], 0.0)
        iso_high = an_mass_scan_common._comparison_split(edges['iso1'], 0.5)
        for state in an_mass_scan_STATES:
            four = an_mass_scan__reduce_four_axes(w, v, edges, state)
            reduced = [a[:, iso_low:iso_high, :, :].sum(axis=1) for a in four]
            for key, lo, hi in zip(keys, an_mass_scan_MASS_EDGES[:-1], an_mass_scan_MASS_EDGES[1:]):
                m0 = an_mass_scan_common._comparison_split(edges['ljlj_mass'], lo)
                m1 = None if an_mass_scan_np.isinf(hi) else an_mass_scan_common._comparison_split(edges['ljlj_mass'], hi)
                plane = an_mass_scan__new_plane(reduced[0][:, :, m0:m1].sum(axis=2), reduced[1][:, :, m0:m1].sum(axis=2), edges)
                if background:
                    backgrounds[state, key] = an_mass_scan_common.add_candidate(backgrounds[state, key], plane, an_mass_scan_common._comparison_group(path.stem))
                else:
                    signals[state, key][path.stem] = plane
            lo, hi = (150.0, None) if state == 'DD' else (150.0, 300.0)
            m0 = an_mass_scan_common._comparison_split(edges['ljlj_mass'], lo)
            m1 = None if hi is None else an_mass_scan_common._comparison_split(edges['ljlj_mass'], hi)
            mass_selected = [a[:, :, :, m0:m1].sum(axis=3) for a in four]
            for iso in an_mass_scan_PARTNER_ISO_EDGES:
                stop = an_mass_scan_common._comparison_split(edges['iso1'], iso)
                plane = an_mass_scan__new_plane(mass_selected[0][:, iso_low:stop, :].sum(axis=1), mass_selected[1][:, iso_low:stop, :].sum(axis=1), edges)
                for region, item in an_mass_scan_buffer_regions(plane).items():
                    partner_rows.append(dict(source='Background MC' if background else path.stem, scope='nominal_DD' if state == 'DD' else 'intermediate_' + state, state=state, mass_low=lo, mass_high=hi, partner_iso_high=iso, region=region, value=item['value'], variance=item['variance']))
            del four, reduced, mass_selected
        for group in ('3', 'ge4'):
            four = an_mass_scan__reduce_four_axes(w, v, edges, 'PD', prompt=group)
            reduced = [a[:, iso_low:iso_high, :, :].sum(axis=1) for a in four]
            for key, lo, hi in zip(keys, an_mass_scan_MASS_EDGES[:-1], an_mass_scan_MASS_EDGES[1:]):
                m0 = an_mass_scan_common._comparison_split(edges['ljlj_mass'], lo)
                m1 = None if an_mass_scan_np.isinf(hi) else an_mass_scan_common._comparison_split(edges['ljlj_mass'], hi)
                plane = an_mass_scan__new_plane(reduced[0][:, :, m0:m1].sum(axis=2), reduced[1][:, :, m0:m1].sum(axis=2), edges)
                if background:
                    prompt_backgrounds[group, key] = an_mass_scan_common.add_candidate(prompt_backgrounds[group, key], plane, an_mass_scan_common._comparison_group(path.stem))
                else:
                    prompt_signals[group, key][path.stem] = plane
            del four, reduced
        del loaded, payload, w, v
        an_mass_scan_gc.collect()
        if index % 12 == 0 or index == len(jobs):
            print(f'AN native mass / partner-isolation MC: {index}/{len(jobs)}', flush=True)
    group_columns = ['source', 'scope', 'state', 'mass_low', 'mass_high', 'partner_iso_high', 'region']
    partner = an_mass_scan_pd.DataFrame(partner_rows).groupby(group_columns, dropna=False, sort=False)[['value', 'variance']].sum().reset_index()
    windows = {an_mass_scan__window_key(lo, hi): (lo, None if an_mass_scan_np.isinf(hi) else hi) for i, lo in enumerate(an_mass_scan_MASS_EDGES[:-1]) for hi in an_mass_scan_MASS_EDGES[i + 1:]}
    result = dict(native_backgrounds=backgrounds, native_signals=signals, native_mass_edges=an_mass_scan_MASS_EDGES.copy(), windows=windows, prompt_backgrounds=prompt_backgrounds, prompt_signals=prompt_signals, partner_isolation_moments=partner, input_normalization=an_mass_scan_pd.DataFrame(normalization))
    for group in ('3', 'ge4'):
        for key, lo, hi in [('intermediate', 150.0, 300.0), ('bin_600_inf', 600.0, an_mass_scan_np.inf)]:
            selected = [k for k, low, high in zip(keys, an_mass_scan_MASS_EDGES[:-1], an_mass_scan_MASS_EDGES[1:]) if low >= lo and high <= hi]
            result['prompt_backgrounds'][group, key] = an_mass_scan__sum_planes([prompt_backgrounds[group, k] for k in selected])
            result['prompt_signals'][group, key] = {sample: an_mass_scan__sum_planes([prompt_signals[group, k][sample] for k in selected]) for sample in signals['PP', keys[0]]}
    result['native_mass_moments'] = an_mass_scan__moments(result)
    return result

def an_mass_scan__sum_planes(planes):
    if not planes:
        raise ValueError('At least one native plane is required.')
    first = planes[0]
    return an_mass_scan_common._comparison_plane(sum((p['values'] for p in planes)), sum((p['variances'] for p in planes)), first['xedges'], first['yedges'])

def an_mass_scan__moments(result):
    keys = [an_mass_scan__mass_key(lo, hi) for lo, hi in zip(an_mass_scan_MASS_EDGES[:-1], an_mass_scan_MASS_EDGES[1:])]
    models = sorted(result['native_signals']['PP', keys[0]])
    bv = an_mass_scan_np.empty((4, 12, 4))
    bvar = an_mass_scan_np.empty_like(bv)
    sv = an_mass_scan_np.empty((120, 4, 12, 4))
    svar = an_mass_scan_np.empty_like(sv)
    for i, state in enumerate(an_mass_scan_STATES):
        for j, key in enumerate(keys):
            br = an_mass_scan_buffer_regions(result['native_backgrounds'][state, key])
            bv[i, j] = [br[r]['value'] for r in an_mass_scan_REGIONS]
            bvar[i, j] = [br[r]['variance'] for r in an_mass_scan_REGIONS]
            for k, model in enumerate(models):
                sr = an_mass_scan_buffer_regions(result['native_signals'][state, key][model])
                sv[k, i, j] = [sr[r]['value'] for r in an_mass_scan_REGIONS]
                svar[k, i, j] = [sr[r]['variance'] for r in an_mass_scan_REGIONS]
    return dict(states=an_mass_scan_STATES, mass_edges=an_mass_scan_MASS_EDGES.copy(), signal_models=models, background_values=bv, background_variances=bvar, signal_values=sv, signal_variances=svar)

def an_mass_scan__safe_ratio(values, denominator):
    return an_mass_scan_np.divide(values, denominator, out=an_mass_scan_np.full_like(an_mass_scan_np.asarray(values, float), an_mass_scan_np.nan), where=an_mass_scan_np.asarray(denominator) > 0)

def an_mass_scan__window_tables(result):
    moment = result['native_mass_moments']
    models = an_mass_scan_np.asarray(moment['signal_models'])
    matching = an_mass_scan_np.array([m.startswith('2Mu2E_') for m in models])
    summaries, gates, retention = ([], [], [])
    bv, bvar, sv, svar = (moment[k] for k in ['background_values', 'background_variances', 'signal_values', 'signal_variances'])
    i150, i300 = (list(an_mass_scan_MASS_EDGES).index(150.0), list(an_mass_scan_MASS_EDGES).index(300.0))
    for i, state in enumerate(an_mass_scan_STATES):
        reference_intermediate = sv[:, i, i150:i300, 0].sum(axis=1)
        reference_nominal = sv[:, i, i150:, 0].sum(axis=1)
        ref_b_intermediate = bv[i, i150:i300, 0].sum()
        ref_b_nominal = bv[i, i150:, 0].sum()
        ref_z_intermediate = an_mass_scan_review.asimov_significance(reference_intermediate, ref_b_intermediate)
        ref_z_nominal = an_mass_scan_review.asimov_significance(reference_nominal, ref_b_nominal)
        for start in range(12):
            for stop in range(start + 1, 13):
                low, high = (an_mass_scan_MASS_EDGES[start], an_mass_scan_MASS_EDGES[stop])
                key = an_mass_scan__window_key(low, high)
                b, vb = (bv[i, start:stop].sum(axis=0), bvar[i, start:stop].sum(axis=0))
                s, vs = (sv[:, i, start:stop].sum(axis=1), svar[:, i, start:stop].sum(axis=1))
                stat = an_mass_scan_statistics_from_regions(dict(zip(an_mass_scan_REGIONS, b)), dict(zip(an_mass_scan_REGIONS, vb)))
                ratio = an_mass_scan__safe_ratio(s, b)
                valid = an_mass_scan_np.isfinite(b) & (b > 1e-08) & an_mass_scan_np.isfinite(vb) & (vb >= 0)
                maxes, worst_models = ([], [])
                for rindex, region in enumerate(an_mass_scan_REGIONS):
                    worst = int(an_mass_scan_np.argmax(s[:, rindex]))
                    maximum = ratio[worst, rindex] if valid[rindex] else an_mass_scan_np.nan
                    maxes.append(maximum)
                    worst_models.append(models[worst])
                    gates.append(dict(plane=state, mass_key=key, mass_low=low, mass_high=high, region=region, background=b[rindex], var_background=vb[rindex], background_error=an_mass_scan_np.sqrt(vb[rindex]), neff_background=b[rindex] ** 2 / vb[rindex] if vb[rindex] > 0 else an_mass_scan_np.nan, worst_sample=models[worst], signal_max=s[worst, rindex], var_signal_max=vs[worst, rindex], max_S_B=maximum, valid_background=bool(valid[rindex]), signal_hypotheses=120, purity_pass=bool(valid[rindex] and an_mass_scan_np.isfinite(maximum) and (maximum < 0.1))))
                maxes = an_mass_scan_np.array(maxes)
                valid_all = an_mass_scan_np.isfinite(maxes).all() and valid.all()
                worst_region = int(an_mass_scan_np.argmax(maxes)) if valid_all else None
                gate = bool(valid_all and maxes.max() < 0.1)
                row = dict(plane=state, mass_key=key, mass_low=low, mass_high=high, mass_bins=stop - start, window_kind='single_bin' if stop - start == 1 else 'lower_bound' if stop == 12 else 'finite_window', max_S_B_ABCD=float(maxes.max()) if valid_all else an_mass_scan_np.nan, worst_region=an_mass_scan_REGIONS[worst_region] if worst_region is not None else '', worst_sample=worst_models[worst_region] if worst_region is not None else '', data_gate_pass=gate, data_channel_eligible=state in ('PP', 'PD', 'DP'), candidate_scope='Validation range' if state != 'DD' else 'MC-only DD diagnostic', raw_DATA_evaluated=False, **stat)
                row['prediction_relative_error'] = stat['pred_error'] / stat['pred'] if stat['pred'] > 0 else an_mass_scan_np.nan
                row['intermediate_reference_window'] = bool(low == 150 and high == 300)
                row['nominal_mass_reference_window'] = bool(low == 150 and an_mass_scan_np.isinf(high))
                a = s[matching, 0]
                row['matching_signal_A_median'] = float(an_mass_scan_np.median(a))
                row['matching_signal_A_retention_intermediate_median'] = an_mass_scan__finite_median(an_mass_scan__safe_ratio(a, reference_intermediate[matching]))
                row['matching_signal_A_retention_nominal_mass_median'] = an_mass_scan__finite_median(an_mass_scan__safe_ratio(a, reference_nominal[matching]))
                z_all = an_mass_scan_review.asimov_significance(s[:, 0], b[0])
                zv_all = an_mass_scan_review.asimov_significance(s[:, 0], b[0], vb[0])
                row['matching_signal_MC_A_known_b_Z_median'] = an_mass_scan__finite_median(z_all[matching])
                row['matching_signal_MC_A_finite_stat_Z_median'] = an_mass_scan__finite_median(zv_all[matching])
                summaries.append(row)
                for model_idx in an_mass_scan_np.flatnonzero(matching):
                    sample = models[model_idx]
                    decay, heavy, light, lifetime = sample.split('_')
                    retention.append(dict(plane=state, mass_key=key, mass_low=low, mass_high=high, sample=sample, signal_decay=decay, m_B_GeV=float(heavy.removesuffix('GeV').replace('p', '.')), m_ZD_GeV=float(light.removesuffix('GeV').replace('p', '.')), ctau_mm=float(lifetime.removesuffix('mm').replace('p', '.')), S_A=s[model_idx, 0], var_S_A=vs[model_idx, 0], B_A=b[0], var_B_A=vb[0], MC_A_known_b_Z=z_all[model_idx], MC_A_finite_stat_Z=zv_all[model_idx], MC_A_known_b_Z_intermediate_reference=ref_z_intermediate[model_idx], MC_A_known_b_Z_nominal_mass_reference=ref_z_nominal[model_idx], S_A_intermediate_reference=reference_intermediate[model_idx], S_A_nominal_mass_reference=reference_nominal[model_idx], retention_vs_intermediate=s[model_idx, 0] / reference_intermediate[model_idx] if reference_intermediate[model_idx] > 0 else an_mass_scan_np.nan, retention_vs_nominal_mass=s[model_idx, 0] / reference_nominal[model_idx] if reference_nominal[model_idx] > 0 else an_mass_scan_np.nan, diagnostic_only=True, nominal_sensitivity_optimization=False))
    summaries = an_mass_scan_pd.DataFrame(summaries)
    shortlist = summaries.loc[summaries.data_channel_eligible & summaries.data_gate_pass & summaries.mass_low.ge(150)].sort_values(['plane', 'min_sideband_neff', 'max_S_B_ABCD'], ascending=[True, False, True]).groupby('plane').head(10).copy()
    shortlist['support_rank'] = shortlist.groupby('plane').cumcount() + 1
    shortlist['ranking_rule'] = 'MC sideband N_eff descending, contamination ascending; no kappa ranking'
    native_rows = []
    for i, state in enumerate(an_mass_scan_STATES):
        for j, (lo, hi) in enumerate(zip(an_mass_scan_MASS_EDGES[:-1], an_mass_scan_MASS_EDGES[1:])):
            for rindex, region in enumerate(an_mass_scan_REGIONS):
                native_rows.append(dict(source='Background MC', plane=state, mass_low=lo, mass_high=hi, region=region, value=bv[i, j, rindex], variance=bvar[i, j, rindex]))
                for model_idx, model in enumerate(models):
                    native_rows.append(dict(source=model, plane=state, mass_low=lo, mass_high=hi, region=region, value=sv[model_idx, i, j, rindex], variance=svar[model_idx, i, j, rindex]))
    return dict(mass_window_candidates=summaries, mass_window_region_gate=an_mass_scan_pd.DataFrame(gates), mass_model_retention=an_mass_scan_pd.DataFrame(retention), mass_validation_candidate_support=shortlist, mass_native_region_moments=an_mass_scan_pd.DataFrame(native_rows), partner_isolation_moments=result['partner_isolation_moments'].copy(), mass_input_normalization=result['input_normalization'].copy())

def an_mass_scan__validate_native(result, source_dir):
    checks = []
    moment = result['native_mass_moments']
    assert moment['signal_values'].shape == (120, 4, 12, 4)
    assert an_mass_scan_np.isfinite(moment['background_values']).all() and an_mass_scan_np.isfinite(moment['signal_values']).all()
    assert (moment['background_variances'] >= 0).all() and (moment['signal_variances'] >= 0).all()
    checks.append(dict(check='Exactly 120 separate models and all 12 stored mass leaves', passed=True))
    old = an_mass_scan_pd.read_csv(source_dir / 'gap_regions.csv')
    old = old.loc[old.candidate_id.eq('G_i0p25_p2')].set_index('region')
    gate = result['tables']['mass_window_region_gate'].query("plane == 'DD' and mass_key == 'mass_150_inf'").set_index('region')
    for r in an_mass_scan_REGIONS:
        an_mass_scan_np.testing.assert_allclose(gate.loc[r, ['background', 'var_background', 'max_S_B']].to_numpy(float), old.loc[r, ['background', 'var_background', 'max_S_B']].to_numpy(float), rtol=1e-09, atol=1e-09)
    checks.append(dict(check='DD >=150 reproduces notebook09 ABCD sumw/sumw2 and contamination', passed=True))
    old_vr = an_mass_scan_pd.read_csv(source_dir / 'vd_region_purity.csv')
    for state in ('PP', 'PD', 'DP'):
        for region in an_mass_scan_REGIONS:
            previous = old_vr.loc[old_vr.candidate_id.eq('G_i0p25_p2') & old_vr.plane.eq(state) & old_vr.mass_slice.eq('intermediate') & old_vr.region.eq(region)]
            if len(previous):
                previous = previous.iloc[0]
                actual = result['tables']['mass_window_region_gate'].query('plane == @state and mass_key == "mass_150_300" and region == @region').iloc[0]
                an_mass_scan_np.testing.assert_allclose([actual.background, actual.var_background, actual.max_S_B], [previous.background, previous.var_background, previous.max_S_B], rtol=1e-08, atol=1e-08)
    checks.append(dict(check='Intermediate PP/PD/DP mass moments reproduce notebook09', passed=True))
    for lo, hi in zip(an_mass_scan_MASS_EDGES[:-1], an_mass_scan_MASS_EDGES[1:]):
        key = an_mass_scan__mass_key(lo, hi)
        for field in ('values', 'variances'):
            an_mass_scan_np.testing.assert_allclose(result['native_backgrounds']['PD', key][field], result['prompt_backgrounds']['3', key][field] + result['prompt_backgrounds']['ge4', key][field], rtol=1e-10, atol=1e-09)
            for model in moment['signal_models']:
                an_mass_scan_np.testing.assert_allclose(result['native_signals']['PD', key][model][field], result['prompt_signals']['3', key][model][field] + result['prompt_signals']['ge4', key][model][field], rtol=1e-10, atol=1e-09)
    checks.append(dict(check='PD prompt3 plus ge4 exactly partitions each native mass leaf and every model', passed=True))
    partner = result['partner_isolation_moments']
    for state in an_mass_scan_STATES:
        key = 'mass_150_inf' if state == 'DD' else 'mass_150_300'
        for region in an_mass_scan_REGIONS:
            expected = result['tables']['mass_window_region_gate'].query('plane == @state and mass_key == @key and region == @region').iloc[0]
            actual = partner.loc[partner.source.eq('Background MC') & partner.state.eq(state) & an_mass_scan_np.isclose(partner.partner_iso_high, 0.5) & partner.region.eq(region)].iloc[0]
            an_mass_scan_np.testing.assert_allclose([actual.value, actual.variance], [expected.background, expected.var_background], rtol=1e-09, atol=1e-09)
    checks.append(dict(check='Partner isolation<0.5 matches fixed-selection native moments', passed=True))
    assert len(result['windows']) == 78 and len(result['tables']['mass_window_candidates']) == 312
    checks.append(dict(check='78 native contiguous windows per displacement state, no interpolated cut', passed=True))
    return an_mass_scan_pd.DataFrame(checks)

def an_mass_scan__title(state):
    return f'Background MC, {state}'

def an_mass_scan__matrix(frame, state, value):
    selected = frame.loc[frame.plane.eq(state)]
    array = an_mass_scan_np.full((12, 12), an_mass_scan_np.nan)
    for row in selected.itertuples():
        lower = int(an_mass_scan_np.flatnonzero(an_mass_scan_MASS_EDGES == row.mass_low)[0])
        upper = int(an_mass_scan_np.flatnonzero(an_mass_scan_MASS_EDGES == row.mass_high)[0]) - 1
        array[lower, upper] = getattr(row, value)
    return array

def an_mass_scan__heatmap(frame, state, value, colorlabel, *, percent=False, gate=False):
    array = an_mass_scan__matrix(frame, state, value)
    if percent:
        array *= 100
    fig, ax = an_mass_scan_plt.subplots(figsize=(6.8, 5.6), layout='constrained')
    positive = array[an_mass_scan_np.isfinite(array) & (array > 0)]
    if gate:
        pcm = ax.imshow(array, origin='lower', cmap='RdYlGn', vmin=0, vmax=1)
    else:
        limits = an_mass_scan_LogNorm(vmin=max(positive.min(), 1e-08), vmax=max(positive.max(), positive.min() * 1.01)) if len(positive) else None
        pcm = ax.imshow(an_mass_scan_np.ma.masked_invalid(an_mass_scan_np.where(array > 0, array, an_mass_scan_np.nan)), origin='lower', cmap='viridis', norm=limits)
    lower_labels = [f'{x:g}' for x in an_mass_scan_MASS_EDGES[:-1]]
    upper_labels = [f'{x:g}' if an_mass_scan_np.isfinite(x) else '∞' for x in an_mass_scan_MASS_EDGES[1:]]
    ax.set(xticks=an_mass_scan_np.arange(12), xticklabels=upper_labels, yticks=an_mass_scan_np.arange(12), yticklabels=lower_labels, xlabel='Upper $M_{\\mathrm{LJ,LJ}}$ edge [GeV]', ylabel='Lower $M_{\\mathrm{LJ,LJ}}$ edge [GeV]', title=an_mass_scan__title(state))
    ax.tick_params(axis='x', rotation=45, labelsize=9)
    ax.tick_params(axis='y', labelsize=9)
    ax.set_facecolor('#eeeeee')
    ax.plot([4], [3], marker='s', markersize=11, markerfacecolor='none', markeredgecolor='#D55E00', markeredgewidth=1.7)
    fig.colorbar(pcm, ax=ax, label=colorlabel, ticks=[0, 1] if gate else None)
    return fig

def an_mass_scan__figures(result):
    figures, captions = ([], {})
    frame = result['tables']['mass_window_candidates']

    def add(name, fig, caption):
        figures.append((name, fig))
        captions[name] = caption
    for state in ('PP', 'PD', 'DP'):
        add('mass_native_gate_' + state.lower(), an_mass_scan__heatmap(frame, state, 'data_gate_pass', 'MC regional contamination gate', gate=True), f'2μ2e {state}: MC contamination gate for all 78 contiguous mass windows formed by stored native mass edges. Each ABCD region requires a valid positive background and S/B<10% for all 120 signal hypotheses. The orange outline marks 150–300 GeV. Passing the gate alone does not authorize data release, and κ is not used to select a window.')
        add('mass_native_contamination_' + state.lower(), an_mass_scan__heatmap(frame, state, 'max_S_B_ABCD', 'Max. A/B/C/D signal / background [%]', percent=True), f'2μ2e {state}: maximum signal/background for each native mass window. The mass_window_region_gate table gives the maximizing model and region, S, B and their errors. Finite upper edges define validation windows and do not establish improved nominal sensitivity.')
        add('mass_native_support_' + state.lower(), an_mass_scan__heatmap(frame, state, 'min_sideband_neff', 'Min. B/C/D $N_{\\mathrm{eff}}$'), f'2μ2e {state} mass windows: minimum effective entries across MC sidebands. Sumw and sumw2 are integrated exactly over stored mass bins. Large errors and empty bins are not grounds for selecting κ≈1.')
    single = frame.loc[frame.mass_bins.eq(1)].copy().sort_values('mass_low')
    fig, axes = an_mass_scan_plt.subplots(2, 2, figsize=(11.1, 6.6), layout='constrained')
    labels = [f'{lo:g}–{hi:g}' if an_mass_scan_np.isfinite(hi) else f'≥{lo:g}' for lo, hi in zip(an_mass_scan_MASS_EDGES[:-1], an_mass_scan_MASS_EDGES[1:])]
    for ax, state in zip(axes.flat, an_mass_scan_STATES):
        group = single.loc[single.plane.eq(state)].sort_values('mass_low')
        valid = an_mass_scan_np.isfinite(group.kappa) & an_mass_scan_np.isfinite(group.kappa_error)
        ax.errorbar(an_mass_scan_np.arange(12)[valid], group.loc[valid, 'kappa'], yerr=group.loc[valid, 'kappa_error'], fmt='o', capsize=2, color=an_mass_scan_COLORS[state], markersize=4)
        ax.axhline(1, color='.5', linestyle='--', linewidth=1)
        ax.set(xticks=an_mass_scan_np.arange(12), xticklabels=labels, ylabel='$\\kappa$', title=an_mass_scan__title(state))
        ax.tick_params(axis='x', rotation=55, labelsize=8)
    add('mass_native_binned_mc_closure', fig, 'Background MC closure in 12 disjoint native mass bins. DD shows MC only. There is no interpolation beyond the stored mass resolution, and undefined κ values are omitted. Large errors reflect limited MC statistics rather than final uncertainty intervals.')
    for bound in ('lower', 'upper'):
        selected = frame.loc[an_mass_scan_np.isinf(frame.mass_high)] if bound == 'lower' else frame.loc[frame.mass_low.eq(150) & an_mass_scan_np.isfinite(frame.mass_high)]
        fig, axes = an_mass_scan_plt.subplots(1, 3, figsize=(11.0, 3.8), layout='constrained')
        xfield = 'mass_low' if bound == 'lower' else 'mass_high'
        for ax, state in zip(axes, ('PP', 'PD', 'DP')):
            group = selected.loc[selected.plane.eq(state)].sort_values(xfield)
            valid = an_mass_scan_np.isfinite(group.kappa) & an_mass_scan_np.isfinite(group.kappa_error)
            ax.errorbar(group.loc[valid, xfield], group.loc[valid, 'kappa'], yerr=group.loc[valid, 'kappa_error'], fmt='o', capsize=2, color=an_mass_scan_COLORS[state], markersize=4)
            ax.axhline(1, color='.5', linestyle='--', linewidth=1)
            ax.set(xlabel=('Lower' if bound == 'lower' else 'Upper') + ' $M_{\\mathrm{LJ,LJ}}$ edge [GeV]', ylabel='$\\kappa$', title=an_mass_scan__title(state))
        add('mass_native_mc_' + bound + '_scan', fig, ('Cumulative lower bounds without an upper bound' if bound == 'lower' else 'Finite upper bounds with the lower edge fixed at 150 GeV') + ': background MC closure. Adjacent points share events. Data results are displayed separately; authorization for data release follows the separate gate and joint release audit.')
    reference = frame.loc[frame.mass_low.eq(150)].sort_values('mass_high')
    fig, axes = an_mass_scan_plt.subplots(1, 2, figsize=(10.4, 4.0), layout='constrained')
    for state in ('PP', 'PD', 'DP'):
        group = reference.loc[reference.plane.eq(state) & an_mass_scan_np.isfinite(reference.mass_high)]
        axes[0].plot(group.mass_high, group.matching_signal_A_retention_intermediate_median, 'o-', color=an_mass_scan_COLORS[state], label=state)
        axes[1].plot(group.mass_high, group.matching_signal_A_retention_nominal_mass_median, 'o-', color=an_mass_scan_COLORS[state], label=state)
    for ax in axes:
        ax.set_xlabel('Upper $M_{\\mathrm{LJ,LJ}}$ edge [GeV]')
        ax.legend(frameon=False)
        ax.set_title('Signal MC, 60 matching hypotheses', fontsize=11)
    axes[0].set_ylabel('Median A yield / 150–300 GeV A yield')
    axes[1].set_ylabel('Median A yield / ≥150 GeV A yield')
    add('mass_native_signal_retention', fig, 'Median of the region A yield ratios calculated separately for all 60 2Mu2E models. The denominator uses the same displacement state and either the existing 150–300 GeV VR (left) or the unbounded ≥150 GeV window (right). Retention in a finite VR does not optimize nominal sensitivity.')
    return (figures, captions)

def an_mass_scan__metadata_number(value):
    if value is None:
        return an_mass_scan_np.nan
    if isinstance(value, (int, float, an_mass_scan_np.number)):
        return float(value)
    try:
        values = list(value)
        return float(values[0]) if len(values) == 1 else an_mass_scan_np.nan
    except (TypeError, ValueError):
        return an_mass_scan_np.nan

def an_mass_scan__finite_median(values):
    values = an_mass_scan_np.asarray(values, float)
    values = values[an_mass_scan_np.isfinite(values)]
    return float(an_mass_scan_np.median(values)) if len(values) else an_mass_scan_np.nan
# END AN MODULE: abcd_an_mass_scan

# BEGIN AN MODULE: abcd_an_extended_mass
"""Notebook 02-only candidate-A mass diagnostics, with direct per-window MC gates.

Original notebook 01 and nominal DD Data A are read-only/protected. The selected
candidate is exploratory, including its previous inspection of extended VR Data.
"""
from pathlib import Path as an_extended_mass_Path
import gc as an_extended_mass_gc
import hashlib as an_extended_mass_hashlib
import json as an_extended_mass_json
import pickle as an_extended_mass_pickle
import sys as an_extended_mass_sys
import numpy as an_extended_mass_np
import pandas as an_extended_mass_pd
an_extended_mass_SIDM_DIR = an_extended_mass_Path(__file__).resolve().parents[2]
for an_extended_mass_folder in (an_extended_mass_SIDM_DIR.parent, an_extended_mass_Path(__file__).resolve().parent):
    if str(an_extended_mass_folder) not in an_extended_mass_sys.path:
        an_extended_mass_sys.path.insert(0, str(an_extended_mass_folder))
an_extended_mass_common = _an_module('abcd_an_common')
an_extended_mass_native = _an_module('abcd_an_mass_scan')
an_extended_mass__reduce_state, an_extended_mass__region_masks, an_extended_mass_buffer_regions = (_an_get('abcd_an_mc', '_reduce_state'), _an_get('abcd_an_mc', '_region_masks'), _an_get('abcd_an_mc', 'buffer_regions'))
an_extended_mass__blank_statistics, an_extended_mass__data_statistics = (_an_get('abcd_an_data', '_blank_statistics'), _an_get('abcd_an_data', '_data_statistics'))
an_extended_mass__assert_no_nominal_A_selection, an_extended_mass__windows, an_extended_mass__team_comparison = (_an_get('abcd_an_mass_data', '_assert_no_nominal_A_selection'), _an_get('abcd_an_mass_data', '_windows'), _an_get('abcd_an_mass_data', '_team_comparison'))
an_extended_mass_SPEC = dict(a_iso=0.3, a_phi=2.6, b_iso=0.3, c_phi=2.4)
an_extended_mass_SCAN_VALUES = dict(b_iso=(0.3, 0.4, 0.5), c_phi=(0.5, 1.0, 1.5, 2.0, 2.2, 2.4, 2.6))
an_extended_mass_MASS_HIGH = dict(PP=800.0, PD=800.0, DP=400.0)
an_extended_mass_STATES = ('PP', 'PD', 'DP', 'DD')
an_extended_mass_CACHE_VERSION = 1

def an_extended_mass_run_extended_mass_study(source_dir, output_dir):
    """Regenerate only the nineteen mass-feedback figures' numerical inputs."""
    source_dir, output_dir = (an_extended_mass_Path(source_dir), an_extended_mass_Path(output_dir))
    config = an_extended_mass_json.loads((source_dir / 'manifest.json').read_text())['configuration']
    config['bkg_dir'] = _an_01_production_path(config['bkg_dir'])
    config['signal_dir'] = config['bkg_dir'].with_name(config['bkg_dir'].name.replace('_bkg_', '_signal_'))
    backgrounds = sorted(config['bkg_dir'].glob('*.coffea'))
    signals = an_extended_mass_common.candidate_signal_paths(config)
    data_dir = config['bkg_dir'].with_name(config['bkg_dir'].name.replace('_bkg_', '_data_'))
    data_paths = sorted(data_dir.glob('*.coffea'))
    assert (len(backgrounds), len(signals), len(data_paths)) == (18, 120, 68)
    records = [an_extended_mass_common.candidate_input_record(path, role) for paths, role in ((backgrounds, 'Background MC'), (signals, 'Separate signal hypothesis'), (data_paths, 'Direct-MC-gated candidate-A mass Data')) for path in paths]
    reference_dir = an_extended_mass_Path(__file__).parent / '01_2MU2E_AN_outputs' / 'tables'
    _an_check_01_inputs(records, reference_dir / 'final_mass_input_manifest.csv')
    implementation = [an_extended_mass_Path(__file__), an_extended_mass_Path(an_extended_mass_common.__file__), an_extended_mass_Path(an_extended_mass_native.__file__), an_extended_mass_Path(__file__).with_name('abcd_an_common.py'), an_extended_mass_Path(__file__).with_name('abcd_an_common.py'), an_extended_mass_Path(__file__).with_name('abcd_an_common.py')]
    references = [reference_dir / name for name in ('mass_input_normalization.csv', 'partner_isolation_moments.csv')]
    provenance = dict(version=an_extended_mass_CACHE_VERSION, inputs=records, spec=an_extended_mass_SPEC, scan=an_extended_mass_SCAN_VALUES, mass_high=an_extended_mass_MASS_HIGH, implementations={p.name: an_extended_mass_common._comparison_hash(p) for p in implementation}, references={p.name: an_extended_mass_common._comparison_hash(p) for p in references})
    fingerprint = an_extended_mass_hashlib.sha256(an_extended_mass_json.dumps(provenance, sort_keys=True).encode()).hexdigest()
    cache = output_dir / 'cache' / 'extended_mass.pkl'
    if cache.is_file():
        with cache.open('rb') as handle:
            saved = an_extended_mass_pickle.load(handle)
        if saved['fingerprint'] == fingerprint:
            result = saved['result']
            result['metadata']['cache_reused'] = True
            result['metadata']['original_DATA_files_opened_this_run'] = 0
            print('02 MJJ: reusing the validated numerical cache for candidate A.', flush=True)
            return result
    moments, extended_backgrounds, extended_signals = an_extended_mass__load_mc(config, backgrounds, signals)
    mass = dict(native_mass_moments=moments, partner_isolation_moments=an_extended_mass_pd.read_csv(references[1]), input_normalization=an_extended_mass_pd.read_csv(references[0]))
    mass['tables'] = an_extended_mass_native._window_tables(mass)
    mass['tables'].pop('partner_isolation_moments')
    mass['tables'].pop('mass_input_normalization')
    for frame in mass['tables'].values():
        for key, value in an_extended_mass_SPEC.items():
            frame[key] = value
    final = an_extended_mass__final_mc_scan(extended_backgrounds, extended_signals)
    data = an_extended_mass__data_window_gates(mass)
    an_extended_mass__read_data(config, data_paths, data, final)
    an_extended_mass__finish_data_tables(data, mass)
    an_extended_mass__finish_final_tables(final)
    checks = an_extended_mass_pd.DataFrame([dict(check='18 background and 120 separate signal files match notebook01 SHA256', passed=True), dict(check='68 Data files match notebook01 SHA256', passed=True), dict(check='78 native mass windows per state; no interpolation', passed=True), dict(check='Data read only after own all-120 ABCD gate; DD mass upper<=150', passed=True), dict(check='All Data selections tested against original nominal DD A geometry', passed=True), dict(check='Final scan geometry: b_iso>=a_iso and c_phi<=a_phi', passed=True)])
    mass['tables']['mass_scan_validation'] = checks.copy()
    final['tables']['final_mass_validation'] = checks.copy()
    tables = {**mass['tables'], **data['tables'], **final['tables']}
    tables['mass_scan_input_manifest'] = an_extended_mass_pd.DataFrame(records[:138])
    tables['final_mass_input_manifest'] = an_extended_mass_pd.DataFrame(records)
    tables['extended_mass_input_manifest'] = an_extended_mass_pd.DataFrame(records)
    after = [an_extended_mass_common.candidate_input_record(an_extended_mass_Path(record['path']), record['source']) for record in records]
    assert records == after, 'Original input changed during evaluation.'
    result = dict(mass_result=mass, data_result=data, final_result=final, tables=tables, metadata=dict(candidate='A', candidate_spec=an_extended_mass_SPEC, candidate_selection='Exploratory after extended VR Data inspection', analysis_channel='2mu2e', contamination_models=120, sensitivity_models=60, cache_reused=False, original_DATA_files_opened_this_run=68, generation_original_MC_files_opened=138, generation_original_DATA_files_opened=68, nominal_data_A_evaluated=False, nominal_DD_DATA_evaluated=False, input_sha256_unchanged=True, native_mass_window_count=78, guarded_data_selections=data['guarded_selections'], scope='Only notebook02 meeting-feedback mass figures; all other studies remain notebook01', isolation_buffer=False, angle_buffer=[2.4, 2.6], extended_mass_high=an_extended_mass_MASS_HIGH, extended_mass_range_selection='Previously specified comparison windows, not reselected for unity closure', final_scan_values=an_extended_mass_SCAN_VALUES, nonclosure_correction='UNDECIDED', final_likelihood_evaluated=False, numerical_fingerprint=fingerprint))
    cache.parent.mkdir(parents=True, exist_ok=True)
    with cache.open('wb') as handle:
        an_extended_mass_pickle.dump(dict(fingerprint=fingerprint, result=result), handle, protocol=an_extended_mass_pickle.HIGHEST_PROTOCOL)
    return result

def an_extended_mass__load_mc(config, backgrounds, signals):
    models = sorted((path.stem for path in signals))
    bv = an_extended_mass_np.zeros((4, 12, 4))
    bvar = an_extended_mass_np.zeros_like(bv)
    sv = an_extended_mass_np.zeros((120, 4, 12, 4))
    svar = an_extended_mass_np.zeros_like(sv)
    ext_bg = {state: None for state in an_extended_mass_MASS_HIGH}
    ext_sig = {state: {} for state in an_extended_mass_MASS_HIGH}
    jobs = [(p, True) for p in backgrounds] + [(p, False) for p in signals]
    for index, (path, background) in enumerate(jobs, 1):
        loaded, payload = an_extended_mass_common._comparison_payload(path, 'sixd')
        w, v, edges = an_extended_mass_common._comparison_current_cube(payload, path, config)
        for i, state in enumerate(an_extended_mass_STATES):
            reduced = an_extended_mass__reduce_state(w, v, edges, state)
            plane = an_extended_mass_common._comparison_plane(reduced[0][:, :, 0], reduced[1][:, :, 0], edges['iso0'], edges['abs_dphi'])
            masks = an_extended_mass__region_masks(plane, **an_extended_mass_SPEC)
            values = an_extended_mass_np.stack([reduced[0][masks[r]].sum(axis=0)[1:] for r in 'ABCD'], axis=-1)
            variances = an_extended_mass_np.stack([reduced[1][masks[r]].sum(axis=0)[1:] for r in 'ABCD'], axis=-1)
            if background:
                bv[i] += values
                bvar[i] += variances
            else:
                k = models.index(path.stem)
                sv[k, i] = values
                svar[k, i] = variances
            if state in an_extended_mass_MASS_HIGH:
                low = an_extended_mass_common._comparison_split(edges['ljlj_mass'], 150.0)
                high = an_extended_mass_common._comparison_split(edges['ljlj_mass'], an_extended_mass_MASS_HIGH[state])
                ep = an_extended_mass_common._comparison_plane(reduced[0][:, :, low:high].sum(axis=2), reduced[1][:, :, low:high].sum(axis=2), edges['iso0'], edges['abs_dphi'])
                if background:
                    ext_bg[state] = an_extended_mass_common.add_candidate(ext_bg[state], ep, an_extended_mass_common._comparison_group(path.stem))
                else:
                    ext_sig[state][path.stem] = ep
            del reduced
        del loaded, payload, w, v
        an_extended_mass_gc.collect()
        if index % 20 == 0 or index == len(jobs):
            print(f'02 candidate A MC: {index}/{len(jobs)}', flush=True)
    assert an_extended_mass_np.isfinite(bv).all() and an_extended_mass_np.isfinite(sv).all()
    assert (bvar >= 0).all() and (svar >= 0).all()
    return (dict(states=an_extended_mass_STATES, mass_edges=an_extended_mass_native.MASS_EDGES.copy(), signal_models=models, background_values=bv, background_variances=bvar, signal_values=sv, signal_variances=svar), ext_bg, ext_sig)

def an_extended_mass__final_mc_scan(backgrounds, signals):
    rows, gates = ([], [])
    for state in an_extended_mass_MASS_HIGH:
        models = sorted(signals[state])
        for axis, values in an_extended_mass_SCAN_VALUES.items():
            for value in values:
                spec = dict(an_extended_mass_SPEC, **{axis: value})
                assert spec['b_iso'] >= spec['a_iso'] and spec['c_phi'] <= spec['a_phi']
                identity = dict(plane=state, mass_low=150.0, mass_high=an_extended_mass_MASS_HIGH[state], scan_axis=axis, scan_value=value, **spec)
                br = an_extended_mass_buffer_regions(backgrounds[state], **spec)
                sr = {model: an_extended_mass_buffer_regions(signals[state][model], **spec) for model in models}
                own = []
                for region in 'ABCD':
                    b, vb = (br[region]['value'], br[region]['variance'])
                    weights = an_extended_mass_np.array([sr[m][region]['value'] for m in models])
                    variances = an_extended_mass_np.array([sr[m][region]['variance'] for m in models])
                    valid = bool(an_extended_mass_np.isfinite([b, vb]).all() and b > 1e-08 and (vb >= 0) and an_extended_mass_np.isfinite(weights).all() and (weights >= 0).all() and an_extended_mass_np.isfinite(variances).all() and (variances >= 0).all())
                    k = int(an_extended_mass_np.argmax(weights))
                    maximum = weights[k] / b if valid else an_extended_mass_np.nan
                    own.append(dict(identity, region=region, background=b, var_background=vb, background_error=an_extended_mass_np.sqrt(vb), neff_background=b * b / vb if vb > 0 else 0.0, signal_max=weights[k], var_signal_max=variances[k], signal_error=an_extended_mass_np.sqrt(variances[k]), max_S_B=maximum, worst_sample=models[k], signal_hypotheses=120, valid_background=valid, purity_pass=bool(valid and maximum < 0.1)))
                passed = all((r['purity_pass'] for r in own))
                worst = max(own, key=lambda r: r['max_S_B'] if an_extended_mass_np.isfinite(r['max_S_B']) else an_extended_mass_np.inf)
                rows.append(dict(identity, mc_gate_pass=passed, display_allowed=False, max_S_B=worst['max_S_B'], worst_region=worst['region'], worst_sample=worst['worst_sample'], min_sideband_neff_MC=min((r['neff_background'] for r in own if r['region'] in 'BCD')), **an_extended_mass__blank_statistics(), status='AWAITING_DATA' if passed else 'MC_GATE_FAILED'))
                gates.extend(own)
    return dict(tables=dict(final_mass_scan=an_extended_mass_pd.DataFrame(rows), final_mass_region_gate=an_extended_mass_pd.DataFrame(gates)))

def an_extended_mass__data_window_gates(mass):
    source = mass['tables']['mass_window_candidates']
    gates = mass['tables']['mass_window_region_gate'].copy()
    gates['mass_key'] = [an_extended_mass__data_mass_key(lo, hi) for lo, hi in zip(gates.mass_low, gates.mass_high)]
    gates['background_neff'] = gates.neff_background.fillna(0.0)
    rows = []
    for row in source.itertuples(index=False):
        safe = row.plane != 'DD' or row.mass_high <= 150.0
        passed = bool(row.data_gate_pass)
        rows.append(dict(plane=row.plane, mass_key=an_extended_mass__data_mass_key(row.mass_low, row.mass_high), mass_low=row.mass_low, mass_high=row.mass_high, source='DATA', mc_gate_pass=passed, display_allowed=bool(safe and passed), original_data_queried=bool(safe and passed), new_public_linear_functionals=an_extended_mass_np.nan if safe and passed else 0, direct_regional_queries=4 if safe and passed else 0, nominal_A_evaluated=False, disclosure_policy='NOMINAL_DD_A_ONLY', nominal_A_protection_pass=safe, nominal_A_protection_basis='Upper mass<=150' if row.plane == 'DD' else 'PP/PD/DP displacement disjoint from DD', joint_disclosure_evaluated=False, joint_disclosure_pass=an_extended_mass_np.nan, max_S_B=row.max_S_B_ABCD, min_background_neff=row.min_neff, min_sideband_neff_MC=row.min_sideband_neff, reason='DIRECT_120_MODEL_GATE_AND_NOMINAL_DD_A_PROTECTION_PASS' if safe and passed else 'NOMINAL_DD_A_PROTECTED' if not safe else 'MC_CONTAMINATION_OR_UNSUPPORTED_BACKGROUND', **an_extended_mass__blank_statistics(), **an_extended_mass_SPEC))
    frame = an_extended_mass_pd.DataFrame(rows)
    return dict(tables=dict(data_native_mass43_closure=frame.loc[frame.plane.ne('DD')].reset_index(drop=True), data_native_mass43_dd_closure=frame.loc[frame.plane.eq('DD')].reset_index(drop=True), data_native_mass43_mc_gate=gates.loc[gates.plane.ne('DD')].reset_index(drop=True), data_native_mass43_dd_mc_gate=gates.loc[gates.plane.eq('DD')].reset_index(drop=True)))

def an_extended_mass__data_mass_key(low, high):
    return f'm{low:g}_{high:g}' if an_extended_mass_np.isfinite(high) else f'm{low:g}_inf'

def an_extended_mass__read_data(config, paths, data, final):
    frames = [data['tables']['data_native_mass43_closure'], data['tables']['data_native_mass43_dd_closure'], final['tables']['final_mass_scan']]
    jobs = []
    for frame in frames:
        for index, row in frame.iterrows():
            approved = row.mc_gate_pass if 'scan_axis' in frame else row.display_allowed
            if approved:
                jobs.append((frame, index, row.to_dict(), dict.fromkeys('ABCD', 0.0)))
    checked = 0
    for number, path in enumerate(paths, 1):
        loaded, payload = an_extended_mass_common._extension_data_payload(path)
        w, v, edges = an_extended_mass_common._comparison_current_cube(payload, path, config)
        for frame, index, row, counts in jobs:
            for region in 'ABCD':
                selection = an_extended_mass__selection(edges, row, region)
                an_extended_mass__assert_no_nominal_A_selection(edges, selection)
                selected, variance = (w[selection], v[selection])
                assert an_extended_mass_np.isfinite(selected).all() and (selected >= 0).all()
                assert an_extended_mass_np.array_equal(selected, an_extended_mass_np.rint(selected)) and an_extended_mass_np.array_equal(selected, variance)
                counts[region] += float(selected.sum())
                checked += 1
        del loaded, payload, w, v
        an_extended_mass_gc.collect()
        if number % 20 == 0 or number == len(paths):
            print(f'02 candidate A Data: {number}/{len(paths)}', flush=True)
    for frame, index, row, counts in jobs:
        stat = an_extended_mass__data_statistics(counts)
        for name, value in stat.items():
            frame.loc[index, name] = value
        frame.loc[index, 'display_allowed'] = True
    data['guarded_selections'] = checked

def an_extended_mass__selection(edges, row, region):
    split = an_extended_mass_common._comparison_split
    state = row['plane']
    assert row['mc_gate_pass']
    assert state != 'DD' or row['mass_high'] <= 150.0
    iso = slice(split(edges['iso0'], 0.0), split(edges['iso0'], row['a_iso'])) if region in 'AC' else slice(split(edges['iso0'], row['b_iso']), None)
    phi = slice(split(edges['abs_dphi'], row['a_phi']), None) if region in 'AB' else slice(None, split(edges['abs_dphi'], row['c_phi']))
    return (iso, slice(split(edges['iso1'], 0.0), split(edges['iso1'], 0.5)), slice(split(edges['disp0'], 2.5), None) if state[0] == 'P' else slice(None, split(edges['disp0'], 2.5)), slice(None, split(edges['disp1'], 0.5)) if state[1] == 'P' else slice(split(edges['disp1'], 0.5), None), phi, slice(split(edges['ljlj_mass'], row['mass_low']), split(edges['ljlj_mass'], row['mass_high']) if an_extended_mass_np.isfinite(row['mass_high']) else None))

def an_extended_mass__finish_data_tables(data, mass):
    tables = data['tables']
    for key in ('data_native_mass43_closure', 'data_native_mass43_dd_closure'):
        frame = tables[key]
        frame['closure_computable'] = frame.display_allowed & an_extended_mass_np.isfinite(frame.kappa)
        frame['status'] = an_extended_mass_np.where(~frame.mc_gate_pass, 'MC_GATE_FAILED', an_extended_mass_np.where(~frame.display_allowed, 'NOMINAL_DD_A_PROTECTED', an_extended_mass_np.where(frame.closure_computable, 'DISPLAYED', 'DATA_CLOSURE_UNDEFINED')))
    frame = tables['data_native_mass43_closure']
    tables['data_native_mass43_summary'] = frame.groupby('plane', as_index=False).agg(reviewed=('display_allowed', 'size'), mc_gate_pass=('mc_gate_pass', 'sum'), data_allowed=('display_allowed', 'sum'), displayed=('closure_computable', 'sum'))
    dd = tables['data_native_mass43_dd_closure']
    tables['data_native_mass43_dd_summary'] = an_extended_mass_pd.DataFrame([dict(plane='DD', reviewed=len(dd), mc_gate_pass=int(dd.mc_gate_pass.sum()), nominal_A_blocked=int((dd.mc_gate_pass & ~dd.nominal_A_protection_pass).sum()), data_allowed=int(dd.display_allowed.sum()), displayed=int(dd.closure_computable.sum()), original_data_queried=int(dd.original_data_queried.sum()), reused_existing_public=0)])
    disclosures = an_extended_mass_pd.DataFrame([dict(plane=state, audit_kind='NOMINAL_DD_A_PROTECTION_ONLY', approved=True, reason='STATE_DISJOINT_FROM_NOMINAL_DD_A', disclosure_policy='NOMINAL_DD_A_ONLY', nominal_A_protection_pass=True, joint_disclosure_evaluated=False) for state in an_extended_mass_MASS_HIGH])
    tables['data_native_mass43_disclosure'] = disclosures
    windows = {(float(lo), float(hi)) for _, lo, hi in an_extended_mass__windows()}
    selected = an_extended_mass_np.array([(float(lo), float(hi)) in windows for lo, hi in zip(frame.mass_low, frame.mass_high)])
    detailed = frame.loc[selected].reset_index(drop=True)
    assert len(detailed) == 108
    tables['data_detailed_mass_closure'] = detailed
    tables['data_detailed_mass_mc_gate'] = tables['data_native_mass43_mc_gate'].merge(detailed[['plane', 'mass_key']], on=['plane', 'mass_key'], validate='many_to_one')
    tables['data_detailed_mass_team_comparison'] = an_extended_mass__team_comparison(detailed)
    tables['data_detailed_mass_team_comparison']['interpretation'] = 'Exploratory candidate A after extended Data inspection; nominal WP unchanged'
    tables['data_detailed_mass_exhaustive'] = disclosures.copy()
    tables['data_detailed_mass_exhaustive']['complete'] = False
    tables['data_detailed_mass_exhaustive']['description'] = 'Direct per-window MC gates and nominal-A protection only; no joint audit'

def an_extended_mass__finish_final_tables(final):
    scan = final['tables']['final_mass_scan']
    scan['status'] = an_extended_mass_np.where(~scan.mc_gate_pass, 'MC_GATE_FAILED', an_extended_mass_np.where(an_extended_mass_np.isfinite(scan.kappa), 'DISPLAYED', 'DATA_CLOSURE_UNDEFINED'))
    central = scan.loc[scan.scan_axis.eq('b_iso') & an_extended_mass_np.isclose(scan.scan_value, an_extended_mass_SPEC['b_iso'])].copy()
    final['tables']['final_mass_summary'] = central.drop(columns=['scan_axis', 'scan_value']).reset_index(drop=True)
    assert len(central) == 3 and central.mc_gate_pass.all()
    other = scan.loc[scan.scan_axis.eq('c_phi') & an_extended_mass_np.isclose(scan.scan_value, an_extended_mass_SPEC['c_phi'])]
    an_extended_mass_np.testing.assert_array_equal(central.sort_values('plane')[list('ABCD')], other.sort_values('plane')[list('ABCD')])
# END AN MODULE: abcd_an_extended_mass

# BEGIN AN MODULE: abcd_an_extended_mc
"""Read-only MC inputs for notebook 02's common candidate-A working point.

All projections retain native flow bins, production weights and 120 separate
signal hypotheses. No DATA input is opened and no notebook-01 artifact changes.
"""
from pathlib import Path as an_extended_mc_Path
import gc as an_extended_mc_gc
import hashlib as an_extended_mc_hashlib
import json as an_extended_mc_json
import pickle as an_extended_mc_pickle
import sys as an_extended_mc_sys
import numpy as an_extended_mc_np
import pandas as an_extended_mc_pd
an_extended_mc_SIDM_DIR = an_extended_mc_Path(__file__).resolve().parents[2]
for an_extended_mc_folder in (an_extended_mc_SIDM_DIR.parent, an_extended_mc_Path(__file__).resolve().parent):
    if str(an_extended_mc_folder) not in an_extended_mc_sys.path:
        an_extended_mc_sys.path.insert(0, str(an_extended_mc_folder))
an_extended_mc_common = _an_module('abcd_an_common')
an_extended_mc_original_mc = _an_module('abcd_an_mc')
an_extended_mc_original_mass = _an_module('abcd_an_mass_scan')
an_extended_mc_SPEC = dict(a_iso=0.3, a_phi=2.6, b_iso=0.3, c_phi=2.4)
an_extended_mc_STATES = ('PP', 'PD', 'DP', 'DD')
an_extended_mc_REGIONS = tuple('ABCD')
an_extended_mc_MASS_EDGES = an_extended_mc_original_mass.MASS_EDGES.copy()
an_extended_mc_PARTNER_ISO_EDGES = an_extended_mc_original_mass.PARTNER_ISO_EDGES
an_extended_mc_PRIMARY_VR_HIGH = dict(PP=800.0, PD=800.0, DP=400.0)
an_extended_mc_MC_DD_DIAGNOSTIC_HIGH = None
an_extended_mc_CACHE_VERSION = 2

def an_extended_mc_run_full_mc_study(source_dir, output_dir):
    """Return projected MC and native mass inputs for the complete 02 report."""
    source_dir, output_dir = (an_extended_mc_Path(source_dir).resolve(), an_extended_mc_Path(output_dir).resolve())
    config = an_extended_mc_json.loads((source_dir / 'manifest.json').read_text())['configuration']
    config['bkg_dir'] = _an_01_production_path(config['bkg_dir'])
    config['signal_dir'] = config['bkg_dir'].with_name(config['bkg_dir'].name.replace('_bkg_', '_signal_'))
    backgrounds = sorted(config['bkg_dir'].glob('*.coffea'))
    signals = an_extended_mc_common.candidate_signal_paths(config)
    if (len(backgrounds), len(signals)) != (18, 120):
        raise AssertionError('Notebook02 requires the existing 18 backgrounds and 120 hypotheses.')
    jobs = [(p, True) for p in backgrounds] + [(p, False) for p in signals]
    records = [an_extended_mc_common.candidate_input_record(path, 'Background MC' if background else 'Separate signal hypothesis') for path, background in jobs]
    prior_path = an_extended_mc_Path(__file__).parent / '01_2MU2E_AN_outputs' / 'tables' / 'final_mass_input_manifest.csv'
    _an_check_01_inputs(records, prior_path)
    implementations = [an_extended_mc_Path(__file__), an_extended_mc_Path(an_extended_mc_common.__file__), an_extended_mc_Path(an_extended_mc_original_mc.__file__), an_extended_mc_Path(an_extended_mc_original_mass.__file__)]
    provenance = dict(version=an_extended_mc_CACHE_VERSION, spec=an_extended_mc_SPEC, inputs=records, primary_vr_high=an_extended_mc_PRIMARY_VR_HIGH, mc_dd_diagnostic_high=an_extended_mc_MC_DD_DIAGNOSTIC_HIGH, source_manifest_sha256=an_extended_mc_common._comparison_hash(source_dir / 'manifest.json'), implementation_sha256={p.name: an_extended_mc_common._comparison_hash(p) for p in implementations})
    fingerprint = an_extended_mc_hashlib.sha256(an_extended_mc_json.dumps(provenance, sort_keys=True).encode()).hexdigest()
    cache = output_dir / 'cache' / 'full_mc.pkl'
    if cache.is_symlink():
        raise AssertionError('Notebook02 MC cache must be a regular local artifact.')
    if cache.is_file():
        with cache.open('rb') as handle:
            saved = an_extended_mc_pickle.load(handle)
        if saved.get('fingerprint') == fingerprint:
            result = saved['result']
            an_extended_mc__validate_result(result)
            result['metadata']['projected_cache_reused'] = True
            result['metadata']['original_MC_files_opened_this_run'] = 0
            result['native_result']['metadata']['cache_reused'] = True
            print('02 full MC: reusing the validated candidate A projection cache.', flush=True)
            return result
    result = an_extended_mc__load_all(config, jobs)
    after = [an_extended_mc_common.candidate_input_record(path, 'Background MC' if background else 'Separate signal hypothesis') for path, background in jobs]
    if records != after:
        raise AssertionError('Original MC inputs changed during notebook02 projection.')
    metadata = dict(source_files=138, background_samples=18, signal_hypotheses=120, matching_2mu2e_hypotheses=60, candidate='A', working_point=an_extended_mc_SPEC, raw_entries_available=False, raw_entries_reason='Weight storage: sumw/sumw2 only', electron_photon_composition_available=False, composition_reason='No electron/photon multiplicity axes in this 6D production', nominal_data_A_evaluated=False, original_DATA_files_opened=0, original_MC_files_opened_this_run=138, generation_MC_files_opened=138, source_fingerprint=fingerprint, projected_cache_reused=False, input_sha256_unchanged=True, analysis_channel='2mu2e', yields_rescaled=False, isolation_buffer=False, angle_buffer=[2.4, 2.6])
    metadata.update(primary_vr_high=an_extended_mc_PRIMARY_VR_HIGH, primary_vr_windows={state: [150.0, high] for state, high in an_extended_mc_PRIMARY_VR_HIGH.items()}, legacy_intermediate_key_means_extended_primary=True, mc_dd_diagnostic_window=[150.0, an_extended_mc_MC_DD_DIAGNOSTIC_HIGH])
    result.update(metadata=metadata, input_records=records, config=config)
    result['native_result']['metadata'] = dict(metadata, mass_edges=an_extended_mc_MASS_EDGES.tolist(), mass_window_count=78, native_precision_only=True, cache_reused=False, nominal_DD_DATA_evaluated=False, source_fingerprint=fingerprint)
    an_extended_mc__validate_result(result)
    cache.parent.mkdir(parents=True, exist_ok=True)
    with cache.open('wb') as handle:
        an_extended_mc_pickle.dump(dict(fingerprint=fingerprint, result=result), handle, protocol=an_extended_mc_pickle.HIGHEST_PROTOCOL)
    return result

def an_extended_mc__load_all(config, jobs):
    windows = an_extended_mc_original_mc._windows()
    backgrounds = {(state, key): None for state in an_extended_mc_STATES for key in windows}
    signals = {(state, key): {} for state in an_extended_mc_STATES for key in windows}
    keys = [an_extended_mc_original_mass._mass_key(lo, hi) for lo, hi in zip(an_extended_mc_MASS_EDGES[:-1], an_extended_mc_MASS_EDGES[1:])]
    native_backgrounds = {(state, key): None for state in an_extended_mc_STATES for key in keys}
    native_signals = {(state, key): {} for state in an_extended_mc_STATES for key in keys}
    prompt_backgrounds = {(group, key): None for group in ('3', 'ge4') for key in keys}
    prompt_signals = {(group, key): {} for group in ('3', 'ge4') for key in keys}
    losthits = dict(background={}, signals={})
    normalization, partner_rows = ([], [])
    for number, (path, background) in enumerate(jobs, 1):
        loaded, payload = an_extended_mc_common._comparison_payload(path, 'sixd')
        weights, variances, edges = an_extended_mc_common._comparison_current_cube(payload, path, config)
        an_extended_mc_np.testing.assert_allclose(edges['ljlj_mass'], an_extended_mc_MASS_EDGES[:-1], rtol=0, atol=1e-12)
        split = an_extended_mc_common._comparison_split
        iso_start, iso_stop = (split(edges['iso1'], 0.0), split(edges['iso1'], 0.5))
        metadata = payload.get('metadata', {})
        normalization.append(dict(sample=path.stem, source='Background MC' if background else 'Signal MC', scaled_sum_weights=an_extended_mc_original_mass._metadata_number(metadata.get('scaled_sum_weights')), n_evts=an_extended_mc_original_mass._metadata_number(metadata.get('n_evts')), year=str(metadata.get('year', '')), lumi_pb=59830.0, xsec_pb=an_extended_mc_np.nan, production_tag=path.parent.name, xsec_source='Production sidecar; no normalization applied in this module', normalization_applied_in_this_module=False))
        for state in an_extended_mc_STATES:
            four = an_extended_mc_original_mass._reduce_four_axes(weights, variances, edges, state)
            reduced = [a[:, iso_start:iso_stop, :, :].sum(axis=1) for a in four]
            for key, (low, high) in windows.items():
                start = split(edges['ljlj_mass'], low)
                stop = None if high is None else split(edges['ljlj_mass'], high)
                plane = an_extended_mc__plane(reduced, edges, start, stop)
                an_extended_mc__store_plane(backgrounds, signals, (state, key), plane, path, background)
            for key, low, high in zip(keys, an_extended_mc_MASS_EDGES[:-1], an_extended_mc_MASS_EDGES[1:]):
                start = split(edges['ljlj_mass'], low)
                stop = None if an_extended_mc_np.isinf(high) else split(edges['ljlj_mass'], high)
                plane = an_extended_mc__plane(reduced, edges, start, stop)
                an_extended_mc__store_plane(native_backgrounds, native_signals, (state, key), plane, path, background)
            low, high = (150.0, None) if state == 'DD' else (150.0, an_extended_mc_PRIMARY_VR_HIGH[state])
            mass_start = split(edges['ljlj_mass'], low)
            mass_stop = None if high is None else split(edges['ljlj_mass'], high)
            selected_mass = [a[:, :, :, mass_start:mass_stop].sum(axis=3) for a in four]
            for iso in an_extended_mc_PARTNER_ISO_EDGES:
                stop = split(edges['iso1'], iso)
                plane = an_extended_mc_common._comparison_plane(selected_mass[0][:, iso_start:stop, :].sum(axis=1), selected_mass[1][:, iso_start:stop, :].sum(axis=1), edges['iso0'], edges['abs_dphi'])
                for region, item in an_extended_mc_original_mc.buffer_regions(plane, **an_extended_mc_SPEC).items():
                    partner_rows.append(dict(source='Background MC' if background else path.stem, scope='nominal_DD' if state == 'DD' else 'extended_' + state, state=state, mass_low=low, mass_high=high, partner_iso_high=iso, region=region, value=item['value'], variance=item['variance']))
            del four, reduced, selected_mass
        for group in ('3', 'ge4'):
            four = an_extended_mc_original_mass._reduce_four_axes(weights, variances, edges, 'PD', prompt=group)
            reduced = [a[:, iso_start:iso_stop, :, :].sum(axis=1) for a in four]
            for key, low, high in zip(keys, an_extended_mc_MASS_EDGES[:-1], an_extended_mc_MASS_EDGES[1:]):
                start = split(edges['ljlj_mass'], low)
                stop = None if an_extended_mc_np.isinf(high) else split(edges['ljlj_mass'], high)
                plane = an_extended_mc__plane(reduced, edges, start, stop)
                an_extended_mc__store_plane(prompt_backgrounds, prompt_signals, (group, key), plane, path, background)
            del four, reduced
        mu_boundary = split(edges['disp0'], 2.5)
        for mu_state in ('P', 'D'):
            selection = (slice(split(edges['iso0'], 0.0), split(edges['iso0'], an_extended_mc_SPEC['a_iso'])), slice(iso_start, iso_stop), slice(mu_boundary, None) if mu_state == 'P' else slice(None, mu_boundary), slice(None), slice(split(edges['abs_dphi'], an_extended_mc_SPEC['a_phi']), None), slice(split(edges['ljlj_mass'], 150.0), None))
            distribution = dict(values=weights[selection].sum(axis=(0, 1, 2, 4, 5)), variances=variances[selection].sum(axis=(0, 1, 2, 4, 5)), edges=edges['disp1'].copy())
            if background:
                if mu_state not in losthits['background']:
                    losthits['background'][mu_state] = distribution
                else:
                    for field in ('values', 'variances'):
                        losthits['background'][mu_state][field] += distribution[field]
            else:
                losthits['signals'][path.stem, mu_state] = distribution
        del loaded, payload, weights, variances
        an_extended_mc_gc.collect()
        if number % 20 == 0 or number == len(jobs):
            print(f'02 full candidate-A MC: {number}/{len(jobs)}', flush=True)
    grouping = ['source', 'scope', 'state', 'mass_low', 'mass_high', 'partner_iso_high', 'region']
    partner = an_extended_mc_pd.DataFrame(partner_rows).groupby(grouping, dropna=False, sort=False)[['value', 'variance']].sum().reset_index()
    for key, value in an_extended_mc_SPEC.items():
        partner[key] = value
    native_result = dict(native_backgrounds=native_backgrounds, native_signals=native_signals, native_mass_edges=an_extended_mc_MASS_EDGES.copy(), windows={an_extended_mc_original_mass._window_key(low, high): (low, None if an_extended_mc_np.isinf(high) else high) for i, low in enumerate(an_extended_mc_MASS_EDGES[:-1]) for high in an_extended_mc_MASS_EDGES[i + 1:]}, prompt_backgrounds=prompt_backgrounds, prompt_signals=prompt_signals, partner_isolation_moments=partner, input_normalization=an_extended_mc_pd.DataFrame(normalization))
    an_extended_mc__add_prompt_compatibility(native_result, keys)
    native_result['native_mass_moments'] = an_extended_mc__candidate_moments(native_result, keys)
    result = dict(backgrounds=backgrounds, signals=signals, windows=windows, losthits=losthits, native_result=native_result)
    an_extended_mc__set_primary_projections(result)
    return result

def an_extended_mc__plane(reduced, edges, start, stop):
    return an_extended_mc_common._comparison_plane(reduced[0][:, :, start:stop].sum(axis=2), reduced[1][:, :, start:stop].sum(axis=2), edges['iso0'], edges['abs_dphi'])

def an_extended_mc__store_plane(backgrounds, signals, key, plane, path, background):
    if background:
        backgrounds[key] = an_extended_mc_common.add_candidate(backgrounds[key], plane, an_extended_mc_common._comparison_group(path.stem))
    else:
        signals[key][path.stem] = plane

def an_extended_mc__add_prompt_compatibility(result, keys):
    for group in ('3', 'ge4'):
        for name, low, high in [('intermediate', 150.0, an_extended_mc_PRIMARY_VR_HIGH['PD']), ('bin_600_inf', 600.0, an_extended_mc_np.inf)]:
            selected = [key for key, lo, hi in zip(keys, an_extended_mc_MASS_EDGES[:-1], an_extended_mc_MASS_EDGES[1:]) if lo >= low and hi <= high]
            result['prompt_backgrounds'][group, name] = an_extended_mc_original_mass._sum_planes([result['prompt_backgrounds'][group, key] for key in selected])
            models = result['native_signals']['PP', keys[0]]
            result['prompt_signals'][group, name] = {model: an_extended_mc_original_mass._sum_planes([result['prompt_signals'][group, key][model] for key in selected]) for model in models}

def an_extended_mc__candidate_moments(result, keys):
    models = sorted(result['native_signals']['PP', keys[0]])
    bv = an_extended_mc_np.empty((4, 12, 4))
    bvar = an_extended_mc_np.empty_like(bv)
    sv = an_extended_mc_np.empty((120, 4, 12, 4))
    svar = an_extended_mc_np.empty_like(sv)
    for i, state in enumerate(an_extended_mc_STATES):
        for j, key in enumerate(keys):
            br = an_extended_mc_original_mc.buffer_regions(result['native_backgrounds'][state, key], **an_extended_mc_SPEC)
            bv[i, j] = [br[r]['value'] for r in an_extended_mc_REGIONS]
            bvar[i, j] = [br[r]['variance'] for r in an_extended_mc_REGIONS]
            for k, model in enumerate(models):
                sr = an_extended_mc_original_mc.buffer_regions(result['native_signals'][state, key][model], **an_extended_mc_SPEC)
                sv[k, i, j] = [sr[r]['value'] for r in an_extended_mc_REGIONS]
                svar[k, i, j] = [sr[r]['variance'] for r in an_extended_mc_REGIONS]
    return dict(states=an_extended_mc_STATES, mass_edges=an_extended_mc_MASS_EDGES.copy(), signal_models=models, background_values=bv, background_variances=bvar, signal_values=sv, signal_variances=svar)

def an_extended_mc__validate_result(result):
    if any((len(group) != 120 for group in result['signals'].values())):
        raise AssertionError('Every projected state/window needs 120 separate signals.')
    native = result['native_result']
    moment = native['native_mass_moments']
    if moment['background_values'].shape != (4, 12, 4) or moment['signal_values'].shape != (120, 4, 12, 4):
        raise AssertionError('Native moments need twelve mass bins and four states/regions.')
    for i, state in enumerate(an_extended_mc_STATES):
        for tag in ('intermediate', 'nominal', 'all'):
            low, high = result['window_bounds'][state, tag]
            high = an_extended_mc_np.inf if high is None else high
            selected = (an_extended_mc_MASS_EDGES[:-1] >= low) & (an_extended_mc_MASS_EDGES[1:] <= high)
            direct = an_extended_mc_original_mc.buffer_regions(result['backgrounds'][state, tag], **an_extended_mc_SPEC)
            for j, region in enumerate(an_extended_mc_REGIONS):
                an_extended_mc_np.testing.assert_allclose(moment['background_values'][i, selected, j].sum(), direct[region]['value'], rtol=1e-12, atol=1e-09)
                an_extended_mc_np.testing.assert_allclose(moment['background_variances'][i, selected, j].sum(), direct[region]['variance'], rtol=1e-12, atol=1e-09)
    for state in an_extended_mc_STATES:
        frame = native['partner_isolation_moments']
        tag = 'nominal' if state == 'DD' else 'intermediate'
        direct = an_extended_mc_original_mc.buffer_regions(result['backgrounds'][state, tag], **an_extended_mc_SPEC)
        for region in an_extended_mc_REGIONS:
            row = frame.loc[frame.source.eq('Background MC') & frame.state.eq(state) & an_extended_mc_np.isclose(frame.partner_iso_high, 0.5) & frame.region.eq(region)].iloc[0]
            an_extended_mc_np.testing.assert_allclose([row.value, row.variance], [direct[region]['value'], direct[region]['variance']], rtol=1e-12, atol=1e-09)
            for model, plane in result['signals'][state, tag].items():
                signal_row = frame.loc[frame.source.eq(model) & frame.state.eq(state) & an_extended_mc_np.isclose(frame.partner_iso_high, 0.5) & frame.region.eq(region)].iloc[0]
                signal_region = an_extended_mc_original_mc.buffer_regions(plane, **an_extended_mc_SPEC)[region]
                an_extended_mc_np.testing.assert_allclose([signal_row.value, signal_row.variance], [signal_region['value'], signal_region['variance']], rtol=1e-12, atol=1e-09)

def an_extended_mc__set_primary_projections(result):
    """Map the legacy VR slot to exact state-dependent extended mass windows.

    The original mass leaf projections retain the actual 150--300 information;
    consumers must use window_bounds rather than infer a range from a key.
    """
    native = result['native_result']
    bounds = {(state, key): value for state in an_extended_mc_STATES for key, value in result['windows'].items()}
    for state in an_extended_mc_STATES:
        high = an_extended_mc_PRIMARY_VR_HIGH.get(state, an_extended_mc_MC_DD_DIAGNOSTIC_HIGH)
        finite_high = an_extended_mc_np.inf if high is None else high
        keys = [an_extended_mc_original_mass._mass_key(low, upper) for low, upper in zip(an_extended_mc_MASS_EDGES[:-1], an_extended_mc_MASS_EDGES[1:]) if low >= 150.0 and upper <= finite_high]
        result['backgrounds'][state, 'intermediate'] = an_extended_mc__sum_component_planes([native['native_backgrounds'][state, key] for key in keys])
        models = sorted(native['native_signals'][state, keys[0]])
        result['signals'][state, 'intermediate'] = {model: an_extended_mc_original_mass._sum_planes([native['native_signals'][state, key][model] for key in keys]) for model in models}
        bounds[state, 'intermediate'] = (150.0, high)
    result['windows']['intermediate'] = (150.0, 800.0)
    result['window_bounds'] = bounds
    result['state_windows'] = bounds
    result['primary_vr_high'] = dict(an_extended_mc_PRIMARY_VR_HIGH)
    result['primary_vr_windows'] = {state: (150.0, high) for state, high in an_extended_mc_PRIMARY_VR_HIGH.items()}

def an_extended_mc__sum_component_planes(planes):
    """Preserve process decomposition when summing adjacent native mass bins."""
    result = an_extended_mc_original_mass._sum_planes(planes)
    # Follow the published 02 intermediate-window component order in both composition CSVs.
    published_order = {'QCD': 0, 'Diboson': 1, 'DY': 2, 'TTJets': 3}
    components = dict.fromkeys(name for plane in planes for name in plane.get('components', {}))
    result['components'] = {}
    for component in sorted(components, key=lambda name: published_order.get(name, len(published_order))):
        result['components'][component] = {field: sum((plane.get('components', {}).get(component, {}).get(field, an_extended_mc_np.zeros_like(result[field])) for plane in planes), an_extended_mc_np.zeros_like(result[field])) for field in ('values', 'variances')}
    return result
# END AN MODULE: abcd_an_extended_mc

# BEGIN AN MODULE: abcd_an_extended_wp_review
"""Recheck the candidate-A buffer choice in the explicitly extended VR windows.

All 1,170 geometries are integrated anew from the native MC projection cache.
Only all-model-gated VRs and controls outside the protected nominal A unions
are read from Data. The recommendation is an exploratory tradeoff, not an
independent closure validation or a model-independent global optimum.
"""
from pathlib import Path as an_extended_wp_review_Path
import gc as an_extended_wp_review_gc
import hashlib as an_extended_wp_review_hashlib
import itertools as an_extended_wp_review_itertools
import json as an_extended_wp_review_json
import pickle as an_extended_wp_review_pickle
import numpy as an_extended_wp_review_np
import pandas as an_extended_wp_review_pd
an_extended_wp_review_buffer_regions = _an_get('abcd_an_mc', 'buffer_regions')
an_extended_wp_review__data_statistics = _an_get('abcd_an_data', '_data_statistics')
an_extended_wp_review__assert_no_nominal_A_selection = _an_get('abcd_an_mass_data', '_assert_no_nominal_A_selection')
an_extended_wp_review_common = _an_module('abcd_an_common')
an_extended_wp_review_asimov_significance = _an_get('abcd_an_common', 'finalize_review_mc_sr_working_points_asimov_significance')
an_extended_wp_review_SPEC = dict(a_iso=0.3, a_phi=2.6, b_iso=0.3, c_phi=2.4)
an_extended_wp_review_MASS_HIGH = dict(PP=800.0, PD=800.0, DP=400.0)
an_extended_wp_review_GRID = dict(a_iso=(0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5), a_phi=(2.4, 2.6, 2.7, 2.8), b_iso=(0.2, 0.25, 0.3, 0.4, 0.5, 0.75, 1.0), c_phi=(0.5, 1.0, 1.5, 2.0, 2.2, 2.4, 2.6, 2.7, 2.8))
an_extended_wp_review_CACHE_VERSION = 1

def an_extended_wp_review_review_extended_working_point(notebook_dir):
    """Return canonical review tables and metadata for the current extended VR."""
    notebook_dir = an_extended_wp_review_Path(notebook_dir).resolve()
    output = notebook_dir / '02_2MU2E_AN_extended_MJJ_outputs'
    mc_path = output / 'cache/full_mc.pkl'
    with mc_path.open('rb') as handle:
        saved = an_extended_wp_review_pickle.load(handle)
    mc = saved['result']
    native = mc['native_result']
    config = mc['config']
    data_dir = an_extended_wp_review_Path(config['bkg_dir']).with_name(an_extended_wp_review_Path(config['bkg_dir']).name.replace('_bkg_', '_data_'))
    paths = sorted(data_dir.glob('*.coffea'))
    assert len(paths) == 68
    records = [an_extended_wp_review_common.candidate_input_record(path, 'Extended buffer WP rescan: own-MC-gated Data') for path in paths]
    _an_check_01_inputs(records, notebook_dir / '01_2MU2E_AN_outputs/tables/final_mass_input_manifest.csv')
    fingerprint = an_extended_wp_review_hashlib.sha256(an_extended_wp_review_json.dumps(dict(version=an_extended_wp_review_CACHE_VERSION, implementations={p.name: an_extended_wp_review_common._comparison_hash(p) for p in (an_extended_wp_review_Path(__file__), an_extended_wp_review_Path(__file__).with_name('abcd_an_common.py'), an_extended_wp_review_Path(__file__).with_name('abcd_an_common.py'))}, mc_fingerprint=saved['fingerprint'], data=records, grid=an_extended_wp_review_GRID, mass_high=an_extended_wp_review_MASS_HIGH, reference_and_active_protection=an_extended_wp_review_SPEC), sort_keys=True).encode()).hexdigest()
    cache = output / 'cache/extended_wp_review.pkl'
    if cache.is_file():
        with cache.open('rb') as handle:
            cached = an_extended_wp_review_pickle.load(handle)
        if cached['fingerprint'] == fingerprint:
            result = cached['result']
            result['metadata']['cache_reused'] = True
            result['metadata']['original_DATA_files_opened_this_run'] = 0
            return result
    planes = {}
    for state in an_extended_wp_review_MASS_HIGH:
        keys = [key for s, key in native['native_backgrounds'] if s == state]
        selected = []
        for key, low, high in zip(keys, native['native_mass_edges'][:-1], native['native_mass_edges'][1:]):
            if low >= 150.0 and high <= an_extended_wp_review_MASS_HIGH[state]:
                selected.append(key)
        assert selected
        planes[state, 'extended'] = (an_extended_wp_review__sum_planes([native['native_backgrounds'][state, k] for k in selected]), {model: an_extended_wp_review__sum_planes([native['native_signals'][state, k][model] for k in selected]) for model in native['native_signals'][state, selected[0]]})
    planes['DD', 'nominal'] = (mc['backgrounds']['DD', 'nominal'], mc['signals']['DD', 'nominal'])
    models = sorted(planes['DD', 'nominal'][1])
    matching = an_extended_wp_review_np.array([m.startswith('2Mu2E_') for m in models])
    assert len(models) == 120 and matching.sum() == 60
    specifications = []
    for ai, ap, bi, cp in an_extended_wp_review_itertools.product(*(an_extended_wp_review_GRID[k] for k in ('a_iso', 'a_phi', 'b_iso', 'c_phi'))):
        if bi < ai or cp > ap:
            continue
        specifications.append(dict(a_iso=ai, a_phi=ap, b_iso=bi, c_phi=cp))
    queries = sorted({q for spec in specifications for q in an_extended_wp_review__rectangles(spec).values()}, key=str)
    moments = {key: an_extended_wp_review__all_query_moments(bg, sig, models, queries) for key, (bg, sig) in planes.items()}
    rows = []
    signal_A = {}
    for candidate, spec in enumerate(specifications):
        row = dict(candidate=candidate, **spec, buffer_method=bool(spec['b_iso'] > spec['a_iso'] or spec['c_phi'] < spec['a_phi']), both_buffers_positive=bool(spec['b_iso'] > spec['a_iso'] and spec['c_phi'] < spec['a_phi']), nominal_A_information_safe=bool(spec['b_iso'] >= 0.3 and spec['c_phi'] <= 2.6), selected_current=all((an_extended_wp_review_np.isclose(spec[k], an_extended_wp_review_SPEC[k]) for k in an_extended_wp_review_SPEC)))
        rects = an_extended_wp_review__rectangles(spec)
        for (state, tag), own in moments.items():
            prefix = state + '_' + tag + '_'
            ratios = []
            valid = True
            neffs = []
            for region, q in rects.items():
                w, v = own[q]
                good = bool(an_extended_wp_review_np.isfinite(w).all() and an_extended_wp_review_np.isfinite(v).all() and (w[0] > 1e-08) and (w[1:] >= 0).all() and (v >= 0).all())
                ratio = float(an_extended_wp_review_np.max(w[1:]) / w[0]) if good else an_extended_wp_review_np.nan
                row[prefix + 'max_S_B_' + region] = ratio
                row[prefix + 'background_' + region] = w[0]
                row[prefix + 'var_background_' + region] = v[0]
                row[prefix + 'worst_' + region] = models[int(an_extended_wp_review_np.argmax(w[1:]))]
                if state != 'DD' or region != 'A':
                    valid = bool(valid and good and (ratio < 0.1))
                    ratios.append(ratio)
                if region in 'BCD':
                    neffs.append(w[0] ** 2 / v[0] if v[0] > 0 else 0.0)
            row[prefix + 'mc_gate_pass'] = valid
            row[prefix + 'max_S_B'] = max(ratios) if an_extended_wp_review_np.isfinite(ratios).all() else an_extended_wp_review_np.nan
            row[prefix + 'min_sideband_neff'] = min(neffs)
        w, v = moments['DD', 'nominal'][rects['A']]
        signal_A[candidate] = w[1:][matching]
        row['Z_MC_known_median'] = an_extended_wp_review_np.nanmedian(an_extended_wp_review_asimov_significance(w[1:][matching], w[0]))
        row['Z_MC_finite_stat_median'] = an_extended_wp_review_np.nanmedian(an_extended_wp_review_asimov_significance(w[1:][matching], w[0], v[0]))
        row['all_four_scopes_mc_pass'] = bool(row['DD_nominal_mc_gate_pass'] and all((row[f'{s}_extended_mc_gate_pass'] for s in an_extended_wp_review_MASS_HIGH)))
        row['operational_buffer_pass'] = bool(row['all_four_scopes_mc_pass'] and row['buffer_method'] and row['nominal_A_information_safe'])
        rows.append(row)
    scan = an_extended_wp_review_pd.DataFrame(rows).set_index('candidate')
    assert len(scan) == 1170 and scan.selected_current.sum() == 1
    an_extended_wp_review__read_approved_data(config, paths, scan)
    nominal_reference = an_extended_wp_review_pd.read_csv(notebook_dir / '01_2MU2E_AN_outputs/tables/an_nominal_prediction.csv').iloc[0]
    old_spec = dict(a_iso=0.2, a_phi=2.7, b_iso=0.25, c_phi=2.0)
    old_signal = an_extended_wp_review_np.array([an_extended_wp_review_buffer_regions(mc['signals']['DD', 'nominal'][m], **old_spec)['A']['value'] for m in an_extended_wp_review_np.asarray(models)[matching]])
    old_b = float(nominal_reference.raw_BC_over_D)
    old_v = float(nominal_reference.stat_error) ** 2
    old_z = an_extended_wp_review_asimov_significance(old_signal, old_b, old_v)
    old_z_median = float(an_extended_wp_review_np.median(old_z))
    for candidate, row in scan.loc[scan.operational_buffer_pass].iterrows():
        b = row.DD_nominal_data_pred
        v = row.DD_nominal_data_pred_error ** 2
        s = signal_A[candidate]
        z = an_extended_wp_review_asimov_significance(s, b, v)
        scan.loc[candidate, 'Z_data_counting_median'] = an_extended_wp_review_np.median(z)
        scan.loc[candidate, 'Z_data_counting_ratio_of_medians_to_01'] = an_extended_wp_review_np.median(z) / old_z_median
        scan.loc[candidate, 'Z_data_counting_model_ratio_median_to_01'] = an_extended_wp_review_np.median(z / old_z)
        scan.loc[candidate, 'Z_data_fixed_median'] = an_extended_wp_review_np.median(an_extended_wp_review_asimov_significance(s, b))
    scan['max_abs_PP_PD_nonclosure'] = an_extended_wp_review_np.max(an_extended_wp_review_np.abs(scan[['PP_extended_data_kappa', 'PD_extended_data_kappa']].to_numpy() - 1), axis=1)
    scan['max_PP_PD_kappa_error'] = scan[['PP_extended_data_kappa_error', 'PD_extended_data_kappa_error']].max(axis=1)
    scan['similar_sensitivity_diagnostic'] = scan.Z_data_counting_ratio_of_medians_to_01.ge(0.9)
    eligible = scan.loc[scan.operational_buffer_pass & scan.similar_sensitivity_diagnostic].copy()
    eligible = eligible.sort_values(['max_abs_PP_PD_nonclosure', 'DD_nominal_max_S_B', 'Z_data_counting_median'], ascending=[True, True, False])
    eligible['review_rank'] = an_extended_wp_review_np.arange(1, len(eligible) + 1)
    current = scan.loc[scan.selected_current].copy()
    selected_id = int(current.index[0])
    assert selected_id in eligible.index
    expected = dict(PP=[807.0, 1251.0, 225.0, 352.0], PD=[1303.0, 1121.0, 387.0, 389.0], DP=[35.0, 47.0, 16.0, 20.0])
    for state in an_extended_wp_review_MASS_HIGH:
        an_extended_wp_review_np.testing.assert_array_equal(current.iloc[0][[state + '_extended_data_' + r for r in 'ABCD']].to_numpy(float), expected[state])
    an_extended_wp_review_np.testing.assert_array_equal(current.iloc[0][['DD_nominal_data_' + r for r in 'BCD']].to_numpy(float), [66.0, 17.0, 29.0])
    after = [an_extended_wp_review_common.candidate_input_record(path, 'Extended buffer WP rescan: own-MC-gated Data') for path in paths]
    assert records == after
    checks = an_extended_wp_review_pd.DataFrame([dict(check='Exactly1170 native-edge geometries integrated from current native MC', passed=True), dict(check='VR domains explicitly PP/PD150–800 andDP150–400', passed=True), dict(check='Every nominalBCD and VRABCD checks all120 separate hypotheses', passed=True), dict(check='Fully contiguous ABCD excluded from buffer review', passed=True), dict(check='Both original and current nominal DD A protected before each Data query', passed=True), dict(check='Current candidate extended counts reproduce independent mass study', passed=True), dict(check='All68 original Data hashes unchanged before/after fresh review', passed=True)])
    columns = ['a_iso', 'a_phi', 'b_iso', 'c_phi', 'buffer_method', 'both_buffers_positive', 'DD_nominal_max_S_B', 'Z_data_counting_median', 'Z_data_counting_ratio_of_medians_to_01', 'Z_MC_known_median', 'Z_MC_finite_stat_median', 'max_abs_PP_PD_nonclosure', 'max_PP_PD_kappa_error']
    for state in an_extended_wp_review_MASS_HIGH:
        columns += [state + '_extended_data_kappa', state + '_extended_data_kappa_error', state + '_extended_max_S_B']
    shortlist = eligible.head(15)[['review_rank'] + columns].reset_index()
    tables = dict(extended_wp_review_scan=scan.reset_index(), extended_wp_review_shortlist=shortlist, extended_wp_review_selected=current[columns].reset_index(), extended_wp_review_validation=checks, extended_wp_review_input_manifest=an_extended_wp_review_pd.DataFrame(mc.get('input_records', []) + records))
    metadata = dict(mass_windows={s: [150.0, h] for s, h in an_extended_wp_review_MASS_HIGH.items()}, grid=an_extended_wp_review_GRID, geometries=len(scan), common_mc_gate_pass=int(scan.all_four_scopes_mc_pass.sum()), operational_buffer_candidates=int(scan.operational_buffer_pass.sum()), current_candidate_review_rank=int(eligible.loc[selected_id, 'review_rank']), retained_working_point=an_extended_wp_review_SPEC, recommended_working_point={k: float(eligible.iloc[0][k]) for k in an_extended_wp_review_SPEC}, primary_review_domain='Extended VR only; intermediate closure does not enter ranking', recommendation='Retain candidate A as the exploratory buffer tradeoff in the reviewed grid', buffer_definition='Disjoint rectangles with at least one strictly positive excluded strip; angle-only is allowed', review_order='Require established MC gates and protected Data access; retain Data-counting Z>=90% of01 as a similarity diagnostic; compare max central PP/PD nonclosure, then purity margin and Z', similarity_threshold_is_new_physics_acceptance_cut=False, objective_scope='Exploratory documented ranking in the finite reviewed grid, not an independent validation or universal global optimum', MC_significance_used_for_comparison_not_veto=True, nominal_data_A_evaluated=False, original_DATA_files_opened_this_run=68, original_MC_files_opened_this_run=0, data_sha256_unchanged=True, cache_reused=False, fingerprint=fingerprint)
    result = dict(tables=tables, metadata=metadata)
    with cache.open('wb') as handle:
        an_extended_wp_review_pickle.dump(dict(fingerprint=fingerprint, result=result), handle, protocol=an_extended_wp_review_pickle.HIGHEST_PROTOCOL)
    return result

def an_extended_wp_review__sum_planes(planes):
    first = planes[0]
    return an_extended_wp_review_common._comparison_plane(sum((p['values'] for p in planes)), sum((p['variances'] for p in planes)), first['xedges'], first['yedges'])

def an_extended_wp_review__rectangles(spec):
    return dict(A=(0.0, spec['a_iso'], spec['a_phi'], None), B=(spec['b_iso'], None, spec['a_phi'], None), C=(0.0, spec['a_iso'], None, spec['c_phi']), D=(spec['b_iso'], None, None, spec['c_phi']))

def an_extended_wp_review__all_query_moments(background, signals, models, queries):
    w = an_extended_wp_review_np.stack([background['values']] + [signals[m]['values'] for m in models])
    v = an_extended_wp_review_np.stack([background['variances']] + [signals[m]['variances'] for m in models])
    result = {}
    for q in queries:
        xl, xh, yl, yh = q
        x = slice(an_extended_wp_review_common._comparison_split(background['xedges'], xl) if xl is not None else None, an_extended_wp_review_common._comparison_split(background['xedges'], xh) if xh is not None else None)
        y = slice(an_extended_wp_review_common._comparison_split(background['yedges'], yl) if yl is not None else None, an_extended_wp_review_common._comparison_split(background['yedges'], yh) if yh is not None else None)
        result[q] = (w[:, x, y].sum(axis=(1, 2)), v[:, x, y].sum(axis=(1, 2)))
    return result

def an_extended_wp_review__read_approved_data(config, paths, scan):
    requests = {}
    where = {}
    for candidate, row in scan.loc[scan.operational_buffer_pass].iterrows():
        for state in (*an_extended_wp_review_MASS_HIGH, 'DD'):
            high = an_extended_wp_review_np.inf if state == 'DD' else an_extended_wp_review_MASS_HIGH[state]
            for region, q in an_extended_wp_review__rectangles(row).items():
                if state == 'DD' and region == 'A':
                    continue
                key = (state, 150.0, high, q)
                requests[key] = 0.0
                where[candidate, state, region] = key
    for number, path in enumerate(paths, 1):
        loaded, payload = an_extended_wp_review_common._extension_data_payload(path)
        w, v, edges = an_extended_wp_review_common._comparison_current_cube(payload, path, config)
        split = an_extended_wp_review_common._comparison_split
        for key in requests:
            state, low, high, (xl, xh, yl, yh) = key
            selection = (slice(split(edges['iso0'], xl) if xl is not None else None, split(edges['iso0'], xh) if xh is not None else None), slice(split(edges['iso1'], 0.0), split(edges['iso1'], 0.5)), slice(split(edges['disp0'], 2.5), None) if state[0] == 'P' else slice(None, split(edges['disp0'], 2.5)), slice(None, split(edges['disp1'], 0.5)) if state[1] == 'P' else slice(split(edges['disp1'], 0.5), None), slice(split(edges['abs_dphi'], yl) if yl is not None else None, split(edges['abs_dphi'], yh) if yh is not None else None), slice(split(edges['ljlj_mass'], low), split(edges['ljlj_mass'], high) if an_extended_wp_review_np.isfinite(high) else None))
            an_extended_wp_review__assert_no_nominal_A_selection(edges, selection)
            if state == 'DD':
                assert xl is not None and xl >= 0.3 or (yh is not None and yh <= 2.6)
            values, variances = (w[selection], v[selection])
            assert an_extended_wp_review_np.isfinite(values).all() and (values >= 0).all()
            assert an_extended_wp_review_np.array_equal(values, an_extended_wp_review_np.rint(values)) and an_extended_wp_review_np.array_equal(values, variances)
            requests[key] += float(values.sum())
        del loaded, payload, w, v
        an_extended_wp_review_gc.collect()
        if number % 20 == 0 or number == len(paths):
            print(f'Extended buffer rescan Data: {number}/{len(paths)}', flush=True)
    for candidate, row in scan.loc[scan.operational_buffer_pass].iterrows():
        for state in (*an_extended_wp_review_MASS_HIGH, 'DD'):
            regions = 'BCD' if state == 'DD' else 'ABCD'
            counts = {r: requests[where[candidate, state, r]] for r in regions}
            stat = an_extended_wp_review__data_statistics(dict(A=0.0, **counts)) if state == 'DD' else an_extended_wp_review__data_statistics(counts)
            for key, value in stat.items():
                if state == 'DD' and key in ('A', 'kappa', 'kappa_error'):
                    continue
                scan.loc[candidate, state + ('_nominal_' if state == 'DD' else '_extended_') + 'data_' + key] = value
# END AN MODULE: abcd_an_extended_wp_review

# BEGIN AN MODULE: abcd_an_mass_final
'''2μ2e data closure with a direct MC gate in the largest permitted mass windows.

Evaluate only the predefined 1D paths in PP/PD [150,800) and DP [150,400). Original inputs are read-only and nominal DD data A is excluded.
'''
from pathlib import Path as an_mass_final_Path
import gc as an_mass_final_gc
import hashlib as an_mass_final_hashlib
import json as an_mass_final_json
import pickle as an_mass_final_pickle
import sys as an_mass_final_sys
import numpy as an_mass_final_np
import pandas as an_mass_final_pd
an_mass_final_SIDM_DIR = an_mass_final_Path(__file__).resolve().parents[2]
for an_mass_final_folder in (an_mass_final_SIDM_DIR.parent, an_mass_final_Path(__file__).resolve().parent):
    if str(an_mass_final_folder) not in an_mass_final_sys.path:
        an_mass_final_sys.path.insert(0, str(an_mass_final_folder))
an_mass_final_common = _an_module('abcd_an_common')
an_mass_final_buffer_regions, an_mass_final_project_cube = (_an_get('abcd_an_mc', 'buffer_regions'), _an_get('abcd_an_mc', 'project_cube'))
an_mass_final__blank_statistics, an_mass_final__data_statistics = (_an_get('abcd_an_data', '_blank_statistics'), _an_get('abcd_an_data', '_data_statistics'))
an_mass_final__assert_no_nominal_A_selection = _an_get('abcd_an_mass_data', '_assert_no_nominal_A_selection')
an_mass_final_STATES = ('PP', 'PD', 'DP')
an_mass_final_MASS_HIGH = {'PP': 800.0, 'PD': 800.0, 'DP': 400.0}
an_mass_final_BUFFER = dict(a_iso=0.2, a_phi=2.7, b_iso=0.25, c_phi=2.0)
an_mass_final_SCAN_VALUES = dict(b_iso=(0.2, 0.25, 0.3, 0.4, 0.5), c_phi=(0.5, 1.0, 1.5, 2.0, 2.2, 2.4, 2.6, 2.7))
an_mass_final_CACHE_VERSION = 1

def an_mass_final_run_final_mass_study(source_dir, mass_result=None, cache_dir=None, reference_frame=None):
    """Return numerical tables; gate every scan point before reading its Data."""
    source_dir = an_mass_final_Path(source_dir).resolve()
    config = an_mass_final_json.loads((source_dir / 'manifest.json').read_text())['configuration']
    config['bkg_dir'] = _an_01_production_path(config['bkg_dir'])
    config['signal_dir'] = config['bkg_dir'].with_name(config['bkg_dir'].name.replace('_bkg_', '_signal_'))
    bkg_paths = sorted(config['bkg_dir'].glob('*.coffea'))
    sig_paths = an_mass_final_common.candidate_signal_paths(config)
    data_dir = config['bkg_dir'].with_name(config['bkg_dir'].name.replace('_bkg_', '_data_'))
    data_paths = sorted(data_dir.glob('*.coffea'))
    if (len(bkg_paths), len(sig_paths), len(data_paths)) != (18, 120, 68):
        raise AssertionError('The existing 18 background, 120 individual signal and 68 data files are required.')
    jobs = [(path, 'Background MC') for path in bkg_paths]
    jobs += [(path, 'Individual signal hypothesis') for path in sig_paths]
    jobs += [(path, 'Direct-MC-gated PP/PD/DP scan Data') for path in data_paths]
    records = [an_mass_final_common.candidate_input_record(path, role) for path, role in jobs]
    an_mass_final__validate_data_provenance(source_dir, data_paths, records)
    if reference_frame is None:
        reference = an_mass_final_Path(__file__).resolve().parent / '01_2MU2E_AN_outputs' / 'tables' / 'data_native_mass43_closure.csv'
        reference_frame = an_mass_final_pd.read_csv(reference, float_precision='round_trip')
    reference_sha256 = an_mass_final_hashlib.sha256(reference_frame.to_csv(index=False).encode()).hexdigest()
    dependencies = [an_mass_final_Path(__file__), an_mass_final_Path(an_mass_final_common.__file__), an_mass_final_Path(__file__).with_name('abcd_an_common.py'), an_mass_final_Path(__file__).with_name('abcd_an_common.py'), an_mass_final_Path(__file__).with_name('abcd_an_common.py')]
    provenance = dict(version=an_mass_final_CACHE_VERSION, inputs=records, source_manifest_sha256=an_mass_final_common._comparison_hash(source_dir / 'manifest.json'), reference_sha256=reference_sha256, implementations={p.name: an_mass_final_common._comparison_hash(p) for p in dependencies}, mass_high=an_mass_final_MASS_HIGH, buffer=an_mass_final_BUFFER, scan_values=an_mass_final_SCAN_VALUES)
    fingerprint = an_mass_final_hashlib.sha256(an_mass_final_json.dumps(provenance, sort_keys=True).encode()).hexdigest()
    cache_path = None if cache_dir is None else an_mass_final_Path(cache_dir) / 'final_mass_scan.pkl'
    if cache_path is not None and cache_path.is_symlink():
        raise AssertionError('The FINAL numerical cache must be a regular file, not a symlink to a temporary path.')
    if cache_path is not None and cache_path.is_file():
        with cache_path.open('rb') as handle:
            saved = an_mass_final_pickle.load(handle)
        if saved.get('fingerprint') == fingerprint:
            result = saved['result']
            an_mass_final__validate_result(result, reference_frame)
            result['metadata']['cache_reused'] = True
            result['metadata']['numerical_inputs_reused'] = True
            result['metadata']['original_DATA_files_opened'] = 0
            result['metadata']['original_MC_files_opened'] = 0
            print('FINAL mass: reusing the validated numerical cache.', flush=True)
            return result
    if mass_result is not None:
        an_mass_final__validate_native_reuse(mass_result, records[:138])
    backgrounds, signals = an_mass_final__final_mc_planes(config, bkg_paths, sig_paths, mass_result)
    scan, gates = an_mass_final__scan_gates(backgrounds, signals)
    approved = scan.loc[scan.mc_gate_pass].to_dict('records')
    totals, protection = an_mass_final__read_scan_data(config, data_paths, approved)
    for index, row in scan.iterrows():
        if row.mc_gate_pass:
            values = totals[row.plane, row.scan_axis, row.scan_value]
            statistics = an_mass_final__data_statistics(values)
            for field, value in statistics.items():
                scan.loc[index, field] = value
            scan.loc[index, 'display_allowed'] = True
            scan.loc[index, 'status'] = 'DISPLAYED' if an_mass_final_np.isfinite(statistics['kappa']) else 'DATA_CLOSURE_UNDEFINED'
    central = scan.loc[scan.scan_axis.eq('b_iso') & an_mass_final_np.isclose(scan.scan_value, 0.25)].copy()
    central = central.drop(columns=['scan_axis', 'scan_value']).reset_index(drop=True)
    validation = [dict(check='Input campaign: 18 backgrounds, 120 hypotheses, 68 Data files', passed=True), dict(check='Data provenance matches all established 68 source SHA256 and sizes', passed=True), dict(check='All direct Data selections are PP/PD/DP and exclude nominal DD A', passed=True), dict(check='A deliberately overlapping nominal DD A slice is rejected before access', passed=protection['nominal_A_guard_test_passed']), dict(check='Only direct 120-model ABCD gate-passing scan points were queried', passed=True), dict(check='All queried Data cells are nonnegative integers with sumw2=count', passed=True)]
    metadata = dict(source_fingerprint=fingerprint, cache_reused=False, numerical_inputs_reused=False, analysis_channel='2mu2e', signal_hypotheses=120, background_samples=18, original_DATA_files_opened=len(data_paths), original_MC_files_opened=0 if mass_result is not None else 138, generation_DATA_files_opened=len(data_paths), generation_MC_files_opened=0 if mass_result is not None else 138, native_mass_planes_reused=mass_result is not None, nominal_A_evaluated=False, nominal_DD_DATA_evaluated=False, nominal_A_protection_pass=True, disclosure_policy='DIRECT_120_MODEL_GATE_AND_NOMINAL_DD_A_PROTECTION', joint_disclosure_evaluated=False, signal_models_summed=False, selection='PP/PD 150<=M<800; DP 150<=M<400; EGM iso<0.5; A iso<0.20, phi>=2.7', gate='All A/B/C/D: finite background>1e-8, finite variance>=0, max S/B<0.1 over 120 hypotheses', scan_points=len(scan), approved_scan_points=int(scan.mc_gate_pass.sum()), counting_errors_only=True, **protection)
    result = dict(tables=dict(final_mass_summary=central, final_mass_scan=scan, final_mass_region_gate=gates, final_mass_input_manifest=an_mass_final_pd.DataFrame(records), final_mass_validation=an_mass_final_pd.DataFrame(validation)), metadata=metadata)
    an_mass_final__validate_result(result, reference_frame)
    after = [an_mass_final_common.candidate_input_record(path, role) for path, role in jobs]
    if records != after:
        raise AssertionError('The provenance of the original MC/data inputs changed during the FINAL calculation.')
    result['tables']['final_mass_validation'] = an_mass_final_pd.concat([result['tables']['final_mass_validation'], an_mass_final_pd.DataFrame([dict(check='All original MC/Data input hashes unchanged after evaluation', passed=True)])], ignore_index=True)
    if cache_path is not None:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        with cache_path.open('wb') as handle:
            an_mass_final_pickle.dump(dict(fingerprint=fingerprint, result=result), handle, protocol=an_mass_final_pickle.HIGHEST_PROTOCOL)
    print(f'FINAL mass: {len(scan)} scan points, {int(scan.mc_gate_pass.sum())} passed the MC gate.', flush=True)
    return result

def an_mass_final__validate_data_provenance(source_dir, paths, records):
    prior = _an_01_data_manifest(source_dir)
    if len(prior) != 68 or set(map(str, paths)) != set(prior.index):
        raise AssertionError('Only the same 68 original data files as in the previous release may be used.')
    for row in records:
        if row['path'] not in prior.index:
            continue
        previous = prior.loc[row['path']]
        if (row['sha256'], row['size_bytes']) != (previous.sha256, previous.size_bytes):
            raise AssertionError('The original data SHA256 or size differs: ' + row['path'])

def an_mass_final__final_mc_planes(config, bkg_paths, sig_paths, mass_result):
    if mass_result is not None:
        _mass_key, _sum_planes = (_an_get('abcd_an_mass_scan', '_mass_key'), _an_get('abcd_an_mass_scan', '_sum_planes'))
        edges = an_mass_final_np.asarray(mass_result['native_mass_edges'], float)
        backgrounds, signals = ({}, {})
        for state in an_mass_final_STATES:
            keys = [_mass_key(low, high) for low, high in zip(edges[:-1], edges[1:]) if low >= 150.0 and high <= an_mass_final_MASS_HIGH[state]]
            backgrounds[state] = _sum_planes([mass_result['native_backgrounds'][state, key] for key in keys])
            models = sorted(mass_result['native_signals'][state, keys[0]])
            signals[state] = {model: _sum_planes([mass_result['native_signals'][state, key][model] for key in keys]) for model in models}
        return (backgrounds, signals)
    backgrounds = {state: None for state in an_mass_final_STATES}
    signals = {state: {} for state in an_mass_final_STATES}
    jobs = [(path, True) for path in bkg_paths] + [(path, False) for path in sig_paths]
    for index, (path, background) in enumerate(jobs, 1):
        loaded, payload = an_mass_final_common._comparison_payload(path, 'sixd')
        weights, variances, edges = an_mass_final_common._comparison_current_cube(payload, path, config)
        for state in an_mass_final_STATES:
            plane = an_mass_final_project_cube(weights, variances, edges, state, low=150.0, high=an_mass_final_MASS_HIGH[state])
            if background:
                backgrounds[state] = an_mass_final_common.add_candidate(backgrounds[state], plane, an_mass_final_common._comparison_group(path.stem))
            else:
                signals[state][path.stem] = plane
        del loaded, payload, weights, variances
        an_mass_final_gc.collect()
        if index % 20 == 0 or index == len(jobs):
            print(f'FINAL mass MC: {index}/{len(jobs)}', flush=True)
    return (backgrounds, signals)

def an_mass_final__scan_gates(backgrounds, signals):
    rows, gates = ([], [])
    for state in an_mass_final_STATES:
        models = sorted(signals[state])
        if len(models) != 120:
            raise AssertionError('Each FINAL mass window requires 120 separate signal hypotheses.')
        for axis, values in an_mass_final_SCAN_VALUES.items():
            for value in values:
                spec = dict(an_mass_final_BUFFER, **{axis: value})
                identity = dict(plane=state, mass_low=150.0, mass_high=an_mass_final_MASS_HIGH[state], scan_axis=axis, scan_value=value, **spec)
                bg = an_mass_final_buffer_regions(backgrounds[state], **spec)
                sg = {model: an_mass_final_buffer_regions(signals[state][model], **spec) for model in models}
                own = []
                for region in 'ABCD':
                    b, vb = (bg[region]['value'], bg[region]['variance'])
                    s = an_mass_final_np.asarray([sg[model][region]['value'] for model in models])
                    vs = an_mass_final_np.asarray([sg[model][region]['variance'] for model in models])
                    valid = bool(an_mass_final_np.isfinite([b, vb]).all() and b > 1e-08 and (vb >= 0) and an_mass_final_np.isfinite(s).all() and (s >= 0).all() and an_mass_final_np.isfinite(vs).all() and (vs >= 0).all())
                    worst = int(an_mass_final_np.argmax(s))
                    maximum = float(s[worst] / b) if valid else an_mass_final_np.nan
                    row = dict(identity, region=region, background=b, var_background=vb, background_error=an_mass_final_np.sqrt(vb), neff_background=b * b / vb if vb > 0 else 0.0, signal_max=float(s[worst]), var_signal_max=float(vs[worst]), signal_error=float(an_mass_final_np.sqrt(vs[worst])), max_S_B=maximum, worst_sample=models[worst], signal_hypotheses=120, valid_background=valid, purity_pass=bool(valid and maximum < 0.1))
                    own.append(row)
                worst = max(own, key=lambda row: row['max_S_B'] if an_mass_final_np.isfinite(row['max_S_B']) else an_mass_final_np.inf)
                passed = all((row['purity_pass'] for row in own))
                rows.append(dict(identity, mc_gate_pass=passed, display_allowed=False, max_S_B=worst['max_S_B'], worst_region=worst['region'], worst_sample=worst['worst_sample'], min_sideband_neff_MC=min((row['neff_background'] for row in own if row['region'] in 'BCD')), **an_mass_final__blank_statistics(), status='MC_GATE_FAILED' if not passed else 'AWAITING_DATA'))
                gates.extend(own)
    return (an_mass_final_pd.DataFrame(rows), an_mass_final_pd.DataFrame(gates))

def an_mass_final__scan_selection(edges, row, region):
    state = row['plane']
    if state not in an_mass_final_STATES or row['mass_low'] != 150.0 or row['mass_high'] != an_mass_final_MASS_HIGH[state]:
        raise AssertionError('FINAL data queries are restricted to the specified PP/PD/DP mass windows.')
    if not row['mc_gate_pass']:
        raise AssertionError('A data point that fails the MC gate cannot be queried.')
    split = an_mass_final_common._comparison_split
    iso = slice(split(edges['iso0'], 0.0), split(edges['iso0'], row['a_iso'])) if region in 'AC' else slice(split(edges['iso0'], row['b_iso']), None)
    angle = slice(split(edges['abs_dphi'], row['a_phi']), None) if region in 'AB' else slice(None, split(edges['abs_dphi'], row['c_phi']))
    d0 = slice(split(edges['disp0'], 2.5), None) if state[0] == 'P' else slice(None, split(edges['disp0'], 2.5))
    d1 = slice(None, split(edges['disp1'], 0.5)) if state[1] == 'P' else slice(split(edges['disp1'], 0.5), None)
    selection = (iso, slice(split(edges['iso1'], 0.0), split(edges['iso1'], 0.5)), d0, d1, angle, slice(split(edges['ljlj_mass'], 150.0), split(edges['ljlj_mass'], row['mass_high'])))
    an_mass_final__assert_no_nominal_A_selection(edges, selection)
    return selection

def an_mass_final__test_nominal_guard(edges):
    split = an_mass_final_common._comparison_split
    protected = (slice(split(edges['iso0'], 0.0), split(edges['iso0'], 0.2)), slice(split(edges['iso1'], 0.0), split(edges['iso1'], 0.5)), slice(None, split(edges['disp0'], 2.5)), slice(split(edges['disp1'], 0.5), None), slice(split(edges['abs_dphi'], 2.7), None), slice(split(edges['ljlj_mass'], 150.0), None))
    try:
        an_mass_final__assert_no_nominal_A_selection(edges, protected)
    except AssertionError:
        return True
    raise AssertionError('The deliberate test slice overlapping nominal DD A was not blocked.')

def an_mass_final__read_scan_data(config, paths, approved):
    totals = {(row['plane'], row['scan_axis'], row['scan_value']): dict.fromkeys('ABCD', 0.0) for row in approved}
    selections_checked = 0
    guard_test = False
    for index, path in enumerate(paths, 1):
        loaded, payload = an_mass_final_common._extension_data_payload(path)
        weights, variances, edges = an_mass_final_common._comparison_current_cube(payload, path, config)
        if not guard_test:
            guard_test = an_mass_final__test_nominal_guard(edges)
        for row in approved:
            key = (row['plane'], row['scan_axis'], row['scan_value'])
            for region in 'ABCD':
                selection = an_mass_final__scan_selection(edges, row, region)
                selections_checked += 1
                values, var = (weights[selection], variances[selection])
                if not an_mass_final_np.isfinite(values).all() or (values < 0).any() or (not an_mass_final_np.array_equal(values, an_mass_final_np.rint(values))) or (not an_mass_final_np.array_equal(values, var)):
                    raise AssertionError('A directly authorized data slice must have nonnegative integer counts and sumw2=count.')
                totals[key][region] += float(values.sum())
        del loaded, payload, weights, variances
        an_mass_final_gc.collect()
        if index % 20 == 0 or index == len(paths):
            print(f'FINAL mass Data: {index}/{len(paths)}', flush=True)
    return (totals, dict(nominal_A_guard_test_passed=guard_test, nominal_A_guarded_selections=selections_checked))

def an_mass_final__validate_result(result, reference_frame):
    scan = result['tables']['final_mass_scan']
    gates = result['tables']['final_mass_region_gate']
    if len(scan) != 39 or len(gates) != 156 or (not set(scan.plane) == set(an_mass_final_STATES)):
        raise AssertionError('The FINAL scan requires 3 states × (5+8) points and four ABCD regions per point.')
    if scan.duplicated(['plane', 'scan_axis', 'scan_value']).any():
        raise AssertionError('Each state, path and coordinate combination in the FINAL scan must be unique.')
    if gates.duplicated(['plane', 'scan_axis', 'scan_value', 'region']).any():
        raise AssertionError('The FINAL gate must be unique for each scan point and region.')
    if not gates.signal_hypotheses.eq(120).all():
        raise AssertionError('The gate at every scan point must include 120 separate hypotheses.')
    if result['metadata']['nominal_A_evaluated'] or result['metadata']['nominal_DD_DATA_evaluated']:
        raise AssertionError('The FINAL study excludes nominal DD data.')
    for state in an_mass_final_STATES:
        for axis, values in an_mass_final_SCAN_VALUES.items():
            part = scan.loc[scan.plane.eq(state) & scan.scan_axis.eq(axis)]
            an_mass_final_np.testing.assert_array_equal(an_mass_final_np.sort(part.scan_value.to_numpy(float)), an_mass_final_np.sort(values))
    for row in scan.itertuples(index=False):
        spec = dict(an_mass_final_BUFFER, **{row.scan_axis: row.scan_value})
        if row.mass_low != 150.0 or row.mass_high != an_mass_final_MASS_HIGH[row.plane]:
            raise AssertionError('The FINAL scan mass window differs from the predefined range.')
        for field, value in spec.items():
            if not an_mass_final_np.isclose(getattr(row, field), value, rtol=0, atol=1e-12):
                raise AssertionError('The FINAL scan deviates from the predefined boundary path.')
        own = gates.loc[gates.plane.eq(row.plane) & gates.scan_axis.eq(row.scan_axis) & gates.scan_value.eq(row.scan_value)]
        if len(own) != 4 or set(own.region) != set('ABCD'):
            raise AssertionError('Each FINAL scan point requires gates for all four ABCD regions.')
        valid = own.valid_background.to_numpy(bool)
        supported = (an_mass_final_np.isfinite(own.background) & own.background.gt(1e-08) & an_mass_final_np.isfinite(own.var_background) & own.var_background.ge(0) & an_mass_final_np.isfinite(own.signal_max) & own.signal_max.ge(0) & an_mass_final_np.isfinite(own.var_signal_max) & own.var_signal_max.ge(0)).to_numpy(bool)
        if (valid & ~supported).any():
            raise AssertionError('Invalid background/signal numerical evidence for passing the gate.')
        ratios = own.loc[valid, 'signal_max'].to_numpy(float) / own.loc[valid, 'background'].to_numpy(float)
        an_mass_final_np.testing.assert_allclose(ratios, own.loc[valid, 'max_S_B'], rtol=1e-12, atol=1e-12)
        expected_pass = valid & an_mass_final_np.isfinite(own.max_S_B) & own.max_S_B.lt(0.1)
        an_mass_final_np.testing.assert_array_equal(expected_pass, own.purity_pass)
        if row.mc_gate_pass != bool(own.purity_pass.all()) or row.display_allowed != row.mc_gate_pass:
            raise AssertionError('The data release flag for a scan point differs from its own ABCD MC gate.')
    hidden = scan.loc[~scan.mc_gate_pass]
    if hidden.display_allowed.any() or not hidden[list('ABCD') + ['pred', 'pred_error', 'kappa', 'kappa_error']].isna().all().all():
        raise AssertionError('All data results at points that fail the MC gate must be NaN.')
    columns = list('ABCD') + ['pred', 'pred_error', 'kappa', 'kappa_error', 'max_S_B']
    expected = reference_frame
    for state in an_mass_final_STATES:
        b_iso = scan.loc[scan.plane.eq(state) & scan.scan_axis.eq('b_iso') & an_mass_final_np.isclose(scan.scan_value, 0.25)].iloc[0]
        c_phi = scan.loc[scan.plane.eq(state) & scan.scan_axis.eq('c_phi') & an_mass_final_np.isclose(scan.scan_value, 2.0)].iloc[0]
        prior = expected.loc[expected.plane.eq(state) & expected.mass_low.eq(150.0) & expected.mass_high.eq(an_mass_final_MASS_HIGH[state])].iloc[0]
        an_mass_final_np.testing.assert_allclose(b_iso[columns].to_numpy(float), c_phi[columns].to_numpy(float), rtol=1e-12, atol=1e-12)
        an_mass_final_np.testing.assert_array_equal(b_iso[list('ABCD')].to_numpy(float), prior[list('ABCD')].to_numpy(float))
        an_mass_final_np.testing.assert_allclose(b_iso[columns].to_numpy(float), prior[columns].to_numpy(float), rtol=1e-11, atol=1e-11)
    checks = result['tables']['final_mass_validation']
    if not checks.passed.all():
        raise AssertionError('One or more FINAL mass validation checks failed.')
    extra = [dict(check='Both 1D paths reproduce the same fixed-WP central point', passed=True), dict(check='Fixed-WP central Data counts and closure reproduce existing mass43 results', passed=True), dict(check='All gate-failing Data counts and closure values remain NaN', passed=True), dict(check='Every scan geometry, regional ratio and 120-model gate flag is internally consistent', passed=True)]
    existing = set(checks.check)
    extra = [row for row in extra if row['check'] not in existing]
    if extra:
        result['tables']['final_mass_validation'] = an_mass_final_pd.concat([checks, an_mass_final_pd.DataFrame(extra)], ignore_index=True)

def an_mass_final__validate_native_reuse(mass_result, records):
    native_version = _an_get('abcd_an_mass_scan', 'CACHE_VERSION')
    payload = dict(version=native_version, inputs=records, implementation=an_mass_final_common._comparison_hash(an_mass_final_Path(__file__).with_name('abcd_an_common.py')), common_implementation=an_mass_final_common._comparison_hash(an_mass_final_Path(an_mass_final_common.__file__)))
    fingerprint = an_mass_final_hashlib.sha256(an_mass_final_json.dumps(payload, sort_keys=True).encode()).hexdigest()
    if mass_result.get('metadata', {}).get('source_fingerprint') != fingerprint:
        raise AssertionError('The input or implementation provenance of the native MC plane differs from the current source.')
# END AN MODULE: abcd_an_mass_final

# BEGIN AN MODULE: abcd_an_mass_native_data
'''Review Figure 43 using the same native mass windows as the MC.

Preserve the original 36-window data maps and tables. Use only MC and masks of released observations for release decisions. Read data only in approved windows.
'''
from pathlib import Path as an_mass_native_data_Path
import hashlib as an_mass_native_data_hashlib
import json as an_mass_native_data_json
import pickle as an_mass_native_data_pickle
import numpy as an_mass_native_data_np
import pandas as an_mass_native_data_pd
import matplotlib.pyplot as an_mass_native_data_plt
from threadpoolctl import threadpool_limits as an_mass_native_data_threadpool_limits
an_mass_native_data_previous = _an_module('abcd_an_mass_data')
an_mass_native_data_STATES, an_mass_native_data_BUFFER = (_an_get('abcd_an_data', 'STATES'), _an_get('abcd_an_data', 'BUFFER'))
an_mass_native_data_FIGURE_KEY = 'data_detailed_mass_current_comparison'
an_mass_native_data_TABLE_PREFIX = 'data_native_mass43_'
an_mass_native_data_DISCLOSURE_POLICY = 'NOMINAL_DD_A_ONLY'
an_mass_native_data_POLICY_VERSION = 2

def an_mass_native_data_run_native_mass_comparison(source_dir, mc_result, mass_result, cache_dir=None):
    'Return the review of the 78 windows and Figure 43 only.'
    source_dir = an_mass_native_data_Path(source_dir).resolve()
    records, sources = an_mass_native_data_previous._public_records(source_dir, include_prompt=True)
    fingerprint = an_mass_native_data__fingerprint(source_dir, mc_result, mass_result, sources)
    cache_path = None if cache_dir is None else an_mass_native_data_Path(cache_dir) / 'data_native_mass43.pkl'
    reused = False
    if cache_path is not None and cache_path.is_file():
        with cache_path.open('rb') as handle:
            saved = an_mass_native_data_pickle.load(handle)
        if saved.get('fingerprint') == fingerprint:
            result = saved['result']
            reused = True
    if not reused:
        with an_mass_native_data_threadpool_limits(limits=1, user_api='blas'):
            result = an_mass_native_data__calculate(source_dir, mc_result, mass_result, records, sources, None)
        _, updated_sources = an_mass_native_data_previous._public_records(source_dir, include_prompt=True)
        result['tables'][an_mass_native_data_TABLE_PREFIX + 'public_inputs'] = an_mass_native_data_pd.DataFrame(updated_sources)
        fingerprint = an_mass_native_data__fingerprint(source_dir, mc_result, mass_result, updated_sources)
        if cache_path is not None:
            cache_path.parent.mkdir(parents=True, exist_ok=True)
            with cache_path.open('wb') as handle:
                an_mass_native_data_pickle.dump(dict(fingerprint=fingerprint, result=result), handle, protocol=an_mass_native_data_pickle.HIGHEST_PROTOCOL)
    result['metadata']['cache_reused'] = reused
    frame = result['tables'][an_mass_native_data_TABLE_PREFIX + 'closure']
    an_mass_native_data__compare_previous(frame, mass_result)
    result['figures'] = [(an_mass_native_data_FIGURE_KEY, an_mass_native_data__comparison_figure(frame, result['tables'][an_mass_native_data_TABLE_PREFIX + 'mc_gate'], result['tables'][an_mass_native_data_TABLE_PREFIX + 'disclosure'], result['tables'][an_mass_native_data_TABLE_PREFIX + 'dd_closure'], result['tables'][an_mass_native_data_TABLE_PREFIX + 'dd_mc_gate']))]
    result['captions'] = {an_mass_native_data_FIGURE_KEY: 'Figure 43 uses the same 78 native mass windows per VR as the MC maps. Each PP/PD/DP map shows all 78 windows. Blocked windows distinguish insufficient background MC support (B), S/B≥10% (S), an overlap with protected nominal DD A (A:DD), and undefined κ (K). The letters following B or S identify the ABCD regions that failed in that window. Each PP/PD/DP window is released if it passes its own all-120 MC gate and satisfies nominal DD A protection. No joint audit is applied to other unreleased rectangles or mass/prompt intervals identifiable by combining past releases. The top two rows show A, raw BC/D and κ for all released data points with finite κ. The bottom row shows DD data A and BC/D, κ, and the 78-window map. DD release requires a mass upper edge ≤150 GeV and a passing MC gate. Blue A:DD marks windows overlapping nominal DD A even if they pass the MC gate. Other data maps and numerical tables retain the original 36-window configuration. Errors propagate counting statistics. Orange marks the current 150–300 GeV validation region. Overlapping windows are correlated, and κ≈1 is not a window selection criterion.'}
    result['notes'] = {an_mass_native_data_FIGURE_KEY: dict(question='What is the observed closure across the 78 mass windows, and why are some windows withheld?', selection='Use reconstructed 2μ2e PP/PD/DP at the current fixed buffer WP and show DD separately. The 78 windows use the same native edges as the MC map: 0/50/100/150/200/300/400/600/800/1000/1500/2500 GeV and ∞, retaining the native intervals above 600 GeV.', how_to_read='The upper three columns show PP/PD/DP. The first two rows show data A, raw BC/D and κ=A/(BC/D) in released windows with counting errors. The maps below show all 78 windows by upper edge (horizontal) and lower edge (vertical). Green numbers give released κ. B:region denotes background support failure, S:region denotes S/B≥10%, A:DD marks nominal DD A protection, and K denotes undefined κ. The three bottom panels show DD A and BC/D, κ, and the 78-window map. White cells with lower edge ≥ upper edge represent no physical window. Orange marks the current [150,300) GeV range.', interpretation="All ABCD regions require valid background MC and maximum S/B<10% across all 120 individual signal hypotheses. Release is restricted to fixed-buffer PP/PD/DP windows and directly gated DD windows with upper edge ≤150 GeV. Nominal DD A is never read. This policy performs no joint release check for other unreleased rectangles or mass/prompt combinations. Plot every authorized window with data B/C/D>0 and finite κ and give blocking reasons for the others. B/S refers to the window's own MC requirements; the observed proximity of κ to one is not a gate. Exact row-space reuse of released counts and consistency of existing counts and input hashes are retained. data_native_mass43_disclosure/exhaustive records the protected scope and the absence of a joint check.", caution="Preserve the 234 rows for the three original states and the 36-window comparison table. Record DD in a separate table. Apply the window's own MC gate and protect nominal DD A. There is no N_eff cut or κ≈1 selection. The nominal DD mass selection and data A remain unchanged. The nonclosure correction and DD transfer remain open.")}
    return result

def an_mass_native_data_attach_native_mass_comparison(report, incoming):
    'Replace only Figure 43 in the report and add separately named tables.'
    replacement = dict(incoming['figures'])
    if set(replacement) != {an_mass_native_data_FIGURE_KEY}:
        raise AssertionError('The native data study must replace Figure 43 only.')
    count = 0
    figures = []
    for name, figure in report['figures']:
        if name == an_mass_native_data_FIGURE_KEY:
            an_mass_native_data_plt.close(figure)
            figure = replacement[name]
            count += 1
        figures.append((name, figure))
    if count != 1 or set(report['tables']).intersection(incoming['tables']):
        raise AssertionError('Verify that Figure 43 is unique and the existing numerical tables are preserved.')
    report['figures'] = figures
    report['tables'].update(incoming['tables'])
    report['captions'].update(incoming['captions'])
    report.setdefault('plot_notes', {}).update(incoming['notes'])
    report['metadata']['native_mass43'] = incoming['metadata']

def an_mass_native_data__fingerprint(source_dir, mc_result, mass_result, sources):
    modules = ('abcd_an_common.py',)
    folder = an_mass_native_data_Path(__file__).resolve().parent
    payload = dict(source=str(source_dir), public_sources=sources, mc=mc_result['metadata']['source_fingerprint'], mass=mass_result['metadata']['source_fingerprint'], disclosure_policy=an_mass_native_data_DISCLOSURE_POLICY, policy_version=an_mass_native_data_POLICY_VERSION, regional_gate_sha256=an_mass_native_data__native_gate_table_hash(mass_result), edges=an_mass_native_data_np.asarray(mass_result['native_mass_edges']).tolist(), implementations={name: an_mass_native_data_hashlib.sha256((folder / name).read_bytes()).hexdigest() for name in modules})
    return an_mass_native_data_hashlib.sha256(an_mass_native_data_json.dumps(payload, sort_keys=True).encode()).hexdigest()

def an_mass_native_data__calculate(source_dir, mc_result, mass_result, records, sources, guard_class=None):
    """Apply direct-window MC gates and the explicitly scoped DD-A policy.

    ``guard_class`` remains an unused compatibility argument. Joint disclosure
    and subrectangle/subset contamination checks are not part of this policy.
    """
    edges = an_mass_native_data_np.asarray(mass_result['native_mass_edges'], float)
    windows = [(f'm{lo:g}_{hi:g}' if an_mass_native_data_np.isfinite(hi) else f'm{lo:g}_inf', lo, hi) for index, lo in enumerate(edges[:-1]) for hi in edges[index + 1:]]
    if len(windows) != 78:
        raise AssertionError('Use the same 78 native mass windows as the MC.')
    region_gates = an_mass_native_data__validated_native_region_gates(mass_result)
    rows, releases, witnesses, checks, approved = ([], [], [], [], [])
    leaves_per_plane = {}
    for state in an_mass_native_data_STATES:
        protection = an_mass_native_data__nominal_dd_a_policy(state)
        atoms = an_mass_native_data__native_geometry(mc_result, mass_result, state)
        leaves_per_plane[state] = int(atoms.leaf.nunique())
        masks, counts = an_mass_native_data_previous._prior_masks(records, state, atoms)
        basis, responses, rank = an_mass_native_data_previous._public_basis(masks, counts)
        release_basis = basis.copy()
        reused_count = 0
        for key, low, high in windows:
            identity = dict(plane=state, mass_key=key, mass_low=low, mass_high=high)
            proposed = an_mass_native_data_previous._region_masks(atoms, low, high)
            own = region_gates.loc[region_gates.plane.eq(state) & region_gates.mass_key.eq(key)].to_dict('records')
            if len(own) != 4:
                raise AssertionError('Each native window requires MC gates for exactly four regions.')
            pure = all((row['purity_pass'] for row in own))
            values = {}
            if pure:
                for region, mask in proposed.items():
                    coefficients = basis.T @ mask.astype(float)
                    error = an_mass_native_data_np.max(an_mass_native_data_np.abs(mask.astype(float) - basis @ coefficients), initial=0.0)
                    if error < 1e-08:
                        value = float(coefficients @ responses)
                        if value < -1e-06 or not an_mass_native_data_np.isclose(value, round(value), atol=1e-06):
                            raise AssertionError('Reconstructed released observations must be nonnegative integers.')
                        values[region] = float(round(value))
            reused = pure and len(values) == 4
            row = dict(identity, source='DATA', mc_gate_pass=pure, display_allowed=reused, original_data_queried=False, new_public_linear_functionals=0, nominal_A_evaluated=False, **protection, max_S_B=max((r['max_S_B'] for r in own if an_mass_native_data_np.isfinite(r['max_S_B'])), default=an_mass_native_data_np.nan), min_background_neff=min((r['background_neff'] for r in own)), min_sideband_neff_MC=min((r['background_neff'] for r in own if r['region'] in 'BCD')), reason='EXACT_PUBLIC_ROW_SPACE_REUSE' if reused else 'MC_CONTAMINATION_OR_UNSUPPORTED_BACKGROUND' if not pure else 'DIRECT_WINDOW_MC_AND_NOMINAL_DD_A_PROTECTION_PASS')
            row.update(an_mass_native_data_previous._data_statistics(values) if reused else an_mass_native_data_previous._blank_statistics())
            rows.append(row)
            if pure:
                increment, release_basis = an_mass_native_data__native_mask_rank_increment(release_basis, proposed)
                if reused:
                    reused_count += 1
                    if increment:
                        raise AssertionError('Reusing the existing row space must not increase the rank of observations.')
                else:
                    approved.append(dict(identity, mc_gate_pass=True, rank_increment=increment, **protection))
                releases.append(dict(identity, release_order=len(releases) + 1, mc_gate_pass=True, reused_existing_public=reused, original_data_queried=not reused, new_public_linear_functionals=increment, reason=row['reason'], **protection))
        print(f"Figure 43 {state}: native {leaves_per_plane[state]} mass/prompt intervals, windows passing the MC gate: {sum((r['mc_gate_pass'] for r in rows if r['plane'] == state))}, existing counts reused: {reused_count}, new VR queries approved: {sum((r['plane'] == state for r in approved))}; no joint check performed", flush=True)
        witnesses.append(dict(plane=state, audit_kind='NOMINAL_DD_A_PROTECTION', description='Fixed-buffer PP/PD/DP mass windows have disjoint displacement state from protected DD A', approved=True, reason='STATE_DISJOINT_FROM_NOMINAL_DD_A', checked_rectangles=None, newly_identifiable_targets=None, unsafe_count=None, **protection))
        checks.append(dict(plane=state, previous_masks=len(masks), previous_rank=rank, native_mass_leaves=len(edges) - 1, mass_prompt_leaves=leaves_per_plane[state], accepted=sum((r['plane'] == state for r in approved)), reused_existing_public=reused_count, audit_kind='NOMINAL_DD_A_PROTECTION_ONLY', nominal_protection_check_complete=True, joint_audit_complete=False, passed=None, complete=False, public_basis_count_consistency_checked=True, checked_rectangles=None, compatible_unions=None, newly_identifiable_targets=None, unsafe_count=None, rectangle_mass_subsets=None, independent_QR=False, final_rank=int(release_basis.shape[1]), **protection))
    frame = an_mass_native_data_pd.DataFrame(rows)
    an_mass_native_data__compare_previous(frame, mass_result)
    an_mass_native_data__compare_region_gates(region_gates, mass_result)
    data, inputs = an_mass_native_data_previous._read_approved(source_dir, approved, gate_table=mass_result['tables']['mass_window_region_gate']) if approved else ({}, [])
    for release in releases:
        choose = frame.plane.eq(release['plane']) & frame.mass_key.eq(release['mass_key'])
        if not release['reused_existing_public']:
            for field, value in an_mass_native_data_previous._data_statistics(data[release['plane'], release['mass_key']]).items():
                frame.loc[choose, field] = value
            frame.loc[choose, 'display_allowed'] = True
            frame.loc[choose, 'original_data_queried'] = True
            frame.loc[choose, 'new_public_linear_functionals'] = release['new_public_linear_functionals']
        frame.loc[choose, 'reason'] = release['reason']
    frame['closure_computable'] = frame.display_allowed & an_mass_native_data_np.isfinite(frame.kappa)
    frame['status'] = an_mass_native_data_np.select([~frame.mc_gate_pass, ~frame.display_allowed, ~frame.closure_computable], ['MC_GATE_FAILED', 'NOMINAL_A_PROTECTION_BLOCKED', 'KAPPA_UNDEFINED'], default='DISPLAYED')
    if not frame.loc[~frame.display_allowed, list('ABCD') + ['pred', 'kappa']].isna().all().all():
        raise AssertionError('Blocked data values must be NaN.')
    an_mass_native_data_previous._regression(frame, source_dir)
    an_mass_native_data__compare_previous(frame, mass_result)
    release_source = dict(mass_result, metadata=dict(mass_result['metadata'], native_data43_mass_edges=edges.tolist(), native_data43_only=True, disclosure_policy=an_mass_native_data_DISCLOSURE_POLICY, nominal_A_protection_pass=True, joint_disclosure_evaluated=False))
    snapshots = an_mass_native_data_previous._save_releases(source_dir, frame, checks, inputs, release_source, disclosure_policy=an_mass_native_data_DISCLOSURE_POLICY, nominal_A_protection_pass=True, joint_disclosure_evaluated=False) if approved else []
    summary = frame.groupby('plane', sort=False).agg(reviewed=('mass_key', 'size'), mc_gate_pass=('mc_gate_pass', 'sum'), data_allowed=('display_allowed', 'sum'), displayed=('closure_computable', 'sum')).reset_index()
    tables = dict(closure=frame, mc_gate=region_gates, release=an_mass_native_data_pd.DataFrame(releases), disclosure=an_mass_native_data_pd.DataFrame(witnesses), exhaustive=an_mass_native_data_pd.DataFrame(checks), summary=summary, public_inputs=an_mass_native_data_pd.DataFrame(sources), original_inputs=an_mass_native_data_pd.DataFrame(inputs), snapshots=an_mass_native_data_pd.DataFrame(snapshots))
    dd = an_mass_native_data__dd_comparison(source_dir, mass_result, records)
    tables.update(dd['tables'])
    return dict(tables={an_mass_native_data_TABLE_PREFIX + name: table for name, table in tables.items()}, metadata=dict(windows_per_plane=78, mass_edges=edges.tolist(), mass_prompt_leaves=leaves_per_plane, original_data_files_opened=len(inputs) + dd['metadata']['original_data_files_opened'], nominal_A_evaluated=False, data_used_for_window_selection=False, new_neff_cut=False, disclosure_policy=an_mass_native_data_DISCLOSURE_POLICY, policy_version=an_mass_native_data_POLICY_VERSION, nominal_A_protection_pass=True, joint_disclosure_evaluated=False, joint_disclosure_pass=None, new_joint_accepted=None, new_joint_rejected=None, newly_identifiable_unsafe=None, new_vr_accepted=len(approved), regional_gate_source='validated mass_window_region_gate; all 120 hypotheses', regional_gate_sha256=an_mass_native_data__native_gate_table_hash(mass_result), new_public_linear_functionals=sum((row['rank_increment'] for row in approved)), available_closures=int(frame.closure_computable.sum()), dd=dd['metadata'], legacy_36_window_grid_preserved=True, previously_public_counts_unchanged=True, replaces_figure_only=an_mass_native_data_FIGURE_KEY))

def an_mass_native_data__native_atomic(mc_result, mass_result, state):
    edges = an_mass_native_data_np.asarray(mass_result['native_mass_edges'], float)
    reference = mc_result['backgrounds'][state, 'all']
    names = sorted(mc_result['signals'][state, 'all'])
    x, y = (an_mass_native_data_np.r_[reference['xedges'], an_mass_native_data_np.inf], an_mass_native_data_np.r_[-an_mass_native_data_np.inf, reference['yedges'], an_mass_native_data_np.inf])
    geometry = an_mass_native_data_pd.DataFrame([dict(xlow=x[i], xhigh=x[i + 1], ylow=y[j], yhigh=y[j + 1]) for i in range(len(x) - 1) for j in range(len(y) - 1)])
    atoms, values, variances, signals, signal_variances, leaves = ([], [], [], [], [], [])
    for low, high in zip(edges[:-1], edges[1:]):
        key = f'bin_{low:g}_{high:g}' if an_mass_native_data_np.isfinite(high) else f'bin_{low:g}_inf'
        for prompt in ('3', 'ge4') if state == 'PD' and low in (150.0, 200.0) else ('all',):
            if prompt == 'all':
                background = mass_result['native_backgrounds'][state, key]
                models = mass_result['native_signals'][state, key]
            else:
                background = mass_result['prompt_backgrounds'][prompt, key]
                models = mass_result['prompt_signals'][prompt, key]
            if sorted(models) != names or len(names) != 120:
                raise AssertionError('All native intervals require the same 120 models.')
            label = key + '_' + prompt
            leaves.append(label)
            atoms.append(geometry.assign(mass_low=low, mass_high=high, prompt_group=prompt, leaf=label))
            values.append(background['values'][1:, :].ravel())
            variances.append(background['variances'][1:, :].ravel())
            signals.append(an_mass_native_data_np.array([models[n]['values'][1:, :].ravel() for n in names]))
            signal_variances.append(an_mass_native_data_np.array([models[n]['variances'][1:, :].ravel() for n in names]))
    result = dict(atoms=an_mass_native_data_pd.concat(atoms, ignore_index=True), values=an_mass_native_data_np.concatenate(values), variances=an_mass_native_data_np.concatenate(variances), signals=an_mass_native_data_np.concatenate(signals, axis=1), signal_variances=an_mass_native_data_np.concatenate(signal_variances, axis=1), signal_names=names, leaves=leaves)
    for field in ('values', 'variances'):
        an_mass_native_data_np.testing.assert_allclose(result[field].reshape(len(leaves), -1).sum(axis=0), reference[field][1:, :].ravel(), rtol=1e-10, atol=1e-08)
    for index, name in enumerate(names):
        original = mc_result['signals'][state, 'all'][name]
        for field, native in (('signals', 'values'), ('signal_variances', 'variances')):
            an_mass_native_data_np.testing.assert_allclose(result[field][index].reshape(len(leaves), -1).sum(axis=0), original[native][1:, :].ravel(), rtol=1e-10, atol=1e-08)
    if not all((an_mass_native_data_np.isfinite(result[f]).all() and (result[f] >= -1e-08).all() for f in ('values', 'variances', 'signals', 'signal_variances'))):
        raise AssertionError('Native MC atoms must be finite and nonnegative.')
    return result

def an_mass_native_data__compare_previous(frame, mass_result):
    expected = mass_result['tables']['mass_window_candidates']
    expected = expected.loc[expected.plane.isin(an_mass_native_data_STATES)]
    merged = frame.merge(expected[['plane', 'mass_low', 'mass_high', 'data_gate_pass']], on=['plane', 'mass_low', 'mass_high'], validate='one_to_one')
    if len(merged) != 234 or not merged.mc_gate_pass.eq(merged.data_gate_pass).all():
        raise AssertionError('The 78-window MC gate must match the three existing maps exactly.')
    path = _an_01_reference_dir() / 'data_detailed_mass_closure.csv'
    prior = an_mass_native_data_pd.read_csv(path, float_precision='round_trip')
    matched = prior.merge(frame, on=['plane', 'mass_low', 'mass_high'], suffixes=('_old', '_native'), validate='one_to_one')
    if len(matched) != 108 or not matched.mc_gate_pass_old.eq(matched.mc_gate_pass_native).all():
        raise AssertionError('Retain the MC gates for the original 36 windows.')
    shown = matched.loc[matched.display_allowed_old]
    if not shown.display_allowed_native.all():
        raise AssertionError('Previously released validation points must be preserved in the native check.')
    for region in 'ABCD':
        an_mass_native_data_np.testing.assert_array_equal(shown[region + '_old'], shown[region + '_native'])
    for field in ['pred', 'pred_error', 'kappa', 'kappa_error']:
        an_mass_native_data_np.testing.assert_allclose(shown[field + '_old'], shown[field + '_native'], rtol=1e-12, atol=1e-12)

def an_mass_native_data__comparison_figure(frame, region_gate=None, disclosure=None, dd_frame=None, dd_gate=None):
    available = frame.loc[frame.closure_computable].copy()
    if not len(available):
        raise AssertionError('Previously released validation points must be retained.')
    has_dd = dd_frame is not None
    fig, axes = an_mass_native_data_plt.subplots(4 if has_dd else 3, 3, figsize=(17.4, 17.1 if has_dd else 12.4), layout='constrained', gridspec_kw={'height_ratios': [1.0, 1.0, 2.1, 2.1] if has_dd else [1.0, 1.0, 2.1]})
    ymax = float((available.kappa + available.kappa_error).max()) * 1.08
    for column, state in enumerate(an_mass_native_data_STATES):
        part = available.loc[available.plane.eq(state)].sort_values(['mass_low', 'mass_high'])
        x = an_mass_native_data_np.arange(len(part))
        axes[0, column].errorbar(x - 0.06, part.A, yerr=an_mass_native_data_np.sqrt(part.A), fmt='o', color='black', capsize=3, label='Data A')
        axes[0, column].errorbar(x + 0.06, part.pred, yerr=part.pred_error, fmt='s', color='#0072B2', capsize=3, label='$BC/D$ prediction')
        axes[0, column].set(title=f'Data · {state}', ylabel='Events')
        axes[1, column].axhline(1, color='0.5', linestyle='--', linewidth=1)
        axes[1, column].errorbar(x, part.kappa, yerr=part.kappa_error, fmt='o', color='black', capsize=3)
        current = an_mass_native_data_np.flatnonzero(part.mass_key.eq('m150_300'))
        if len(current):
            axes[1, column].plot(current, part.iloc[current].kappa, 'o', color='#D55E00')
        labels = [f'{low:g}–{high:g}' if an_mass_native_data_np.isfinite(high) else f'≥{low:g}' for low, high in zip(part.mass_low, part.mass_high)]
        axes[1, column].set(xticks=x, xticklabels=labels, ylabel='$\\kappa$', xlabel='Mass window [GeV]', ylim=(0, ymax))
        axes[1, column].tick_params(axis='x', labelrotation=90 if len(part) > 18 else 40, labelsize=6.5 if len(part) > 18 else 9)
        axes[0, column].set(xticks=x, xticklabels=[])
        axes[0, column].set_xlim(-0.5, len(part) - 0.5)
        axes[1, column].set_xlim(-0.5, len(part) - 0.5)
        an_mass_native_data__mass_status_map(axes[2, column], frame.loc[frame.plane.eq(state)], state, region_gate, disclosure)
    axes[0, 0].legend(frameon=False, fontsize=10)
    if has_dd:
        an_mass_native_data__dd_comparison_row(axes[3], dd_frame, dd_gate)
    from matplotlib.patches import Patch
    labels = [('Released: number = kappa', '#cfe8cc'), ('B: background support', '#d9d9d9'), ('S: signal / background >=10%', '#f7d39c'), ('B + S: both MC failures', '#e9b8a0'), ('A:DD: nominal DD A protection', '#c9d9ee'), ('K: released, kappa undefined', '#e1c7e8'), ('MC: invalid / unavailable gate detail', '#f0eeee')]
    fig.legend(handles=[Patch(facecolor=color, edgecolor='0.65', label=label) for label, color in labels], loc='outside lower center', ncol=4, frameon=False, fontsize=9)
    return fig

def an_mass_native_data__compare_region_gates(frame, mass_result):
    'Compare the regional MC values in the native reprojection with the original mass scan.'
    expected = mass_result['tables']['mass_window_region_gate']
    expected = expected.loc[expected.plane.isin(an_mass_native_data_STATES)]
    merged = frame.merge(expected, on=['plane', 'mass_low', 'mass_high', 'region'], suffixes=('_native', '_MC'), validate='one_to_one')
    if len(merged) != 936:
        raise AssertionError('Check the MC values for 78 windows × 3 states × 4 regions.')
    for column in ('background', 'background_error', 'signal_max', 'max_S_B'):
        an_mass_native_data_np.testing.assert_allclose(merged[column + '_native'], merged[column + '_MC'], rtol=1e-10, atol=1e-10, equal_nan=True)

def an_mass_native_data__mass_window_status(row, region_gate, disclosure):
    """Describe a stored decision without evaluating or exposing a Data count."""
    if row.closure_computable:
        return (0, f'{row.kappa:.2f}')
    if not row.mc_gate_pass:
        if region_gate is None:
            return (6, 'MC')
        own = region_gate.loc[region_gate.plane.eq(row.plane) & region_gate.mass_key.eq(row.mass_key)]
        unsupported, contaminated, invalid = ([], [], [])
        for gate in own.itertuples(index=False):
            if gate.purity_pass:
                continue
            if not an_mass_native_data_np.isfinite(gate.background) or gate.background <= 1e-08 or (not an_mass_native_data_np.isfinite(gate.background_error)):
                unsupported.append(gate.region)
            elif an_mass_native_data_np.isfinite(gate.max_S_B) and gate.max_S_B >= 0.1:
                contaminated.append(gate.region)
            else:
                invalid.append(gate.region)
        details = []
        if unsupported:
            details.append('B:' + ''.join(sorted(unsupported)))
        if contaminated:
            details.append('S:' + ''.join(sorted(contaminated)))
        if invalid:
            details.append('MC:' + ''.join(sorted(invalid)))
        category = 3 if unsupported and contaminated else 1 if unsupported else 2 if contaminated else 6
        return (category, '\n'.join(details) if details else 'MC')
    if not row.display_allowed:
        return (4, 'A:DD')
    nonpositive = [region for region in 'BCD' if an_mass_native_data_np.isfinite(getattr(row, region)) and getattr(row, region) <= 0]
    return (5, 'K:' + ''.join(nonpositive) if nonpositive else 'K')

def an_mass_native_data__mass_status_map(ax, frame, state, region_gate, disclosure):
    """Show every physical native mass window, including unavailable closures."""
    from matplotlib.colors import ListedColormap
    from matplotlib.patches import Rectangle
    lower_edges = an_mass_native_data_np.sort(frame.mass_low.unique())
    upper_edges = an_mass_native_data_np.sort(frame.mass_high.unique())
    if len(frame) != 78 or len(lower_edges) != 12 or len(upper_edges) != 12:
        raise AssertionError('Each VR status map must retain all 78 native mass windows.')
    if frame.duplicated(['mass_low', 'mass_high']).any():
        raise AssertionError('A status cell must refer to one unique mass window.')
    lower_index = {value: index for index, value in enumerate(lower_edges)}
    upper_index = {value: index for index, value in enumerate(upper_edges)}
    decisions = an_mass_native_data_np.full((len(lower_edges), len(upper_edges)), an_mass_native_data_np.nan)
    for row in frame.itertuples(index=False):
        iy, ix = (lower_index[row.mass_low], upper_index[row.mass_high])
        category, text = an_mass_native_data__mass_window_status(row, region_gate, disclosure)
        decisions[iy, ix] = category
        ax.text(ix, iy, text, ha='center', va='center', fontsize=6.6, color='0.15', linespacing=1.05)
    if not an_mass_native_data_np.array_equal(an_mass_native_data_np.isfinite(decisions), lower_edges[:, None] < upper_edges[None, :]):
        raise AssertionError('The status map must show every physical lower<upper combination.')
    cmap = ListedColormap(['#cfe8cc', '#d9d9d9', '#f7d39c', '#e9b8a0', '#c9d9ee', '#e1c7e8', '#f0eeee'])
    cmap.set_bad('white')
    ax.imshow(an_mass_native_data_np.ma.masked_invalid(decisions), origin='lower', cmap=cmap, vmin=-0.5, vmax=6.5)
    ax.set(xticks=an_mass_native_data_np.arange(len(upper_edges)), xticklabels=[f'{value:g}' if an_mass_native_data_np.isfinite(value) else '∞' for value in upper_edges], yticks=an_mass_native_data_np.arange(len(lower_edges)), xlabel='Upper mass edge [GeV]', ylabel='Lower mass edge [GeV]')
    ax.set_yticklabels([f'{value:g}' for value in lower_edges])
    ax.tick_params(axis='x', labelrotation=50, labelsize=8)
    ax.tick_params(axis='y', labelsize=8)
    ax.set_xticks(an_mass_native_data_np.arange(len(upper_edges) + 1) - 0.5, minor=True)
    ax.set_yticks(an_mass_native_data_np.arange(len(lower_edges) + 1) - 0.5, minor=True)
    ax.grid(which='minor', color='white', linewidth=0.7)
    ax.tick_params(which='minor', bottom=False, left=False)
    ax.add_patch(Rectangle((upper_index[300.0] - 0.5, lower_index[150.0] - 0.5), 1, 1, facecolor='none', edgecolor='#D55E00', linewidth=2.0))
    shown = int(frame.closure_computable.sum())
    failed = int((~frame.mc_gate_pass).sum())
    blocked = int((frame.mc_gate_pass & ~frame.display_allowed).sum())
    ax.set_title(f'{state}: all 78 windows; shown {shown}, MC fail {failed}, DD-A blocked {blocked}', fontsize=9, loc='left')

def an_mass_native_data__numerical_implementation_hash(source=None):
    """Invalidate numerical caches for calculation changes, not plot edits."""
    import ast
    source = ast.unparse(_an_logical_tree('abcd_an_mass_native_data')) if source is None else source
    tree = ast.parse(source)
    display_only = {'run_native_mass_comparison', 'attach_native_mass_comparison', '_fingerprint', '_comparison_figure', '_mass_window_status', '_mass_status_map', '_dd_comparison_row', '_numerical_implementation_hash'}
    nodes = [node for node in tree.body if not (isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) and node.name in display_only) and (not (isinstance(node, ast.Expr) and isinstance(node.value, ast.Constant) and isinstance(node.value.value, str)))]
    payload = ast.dump(ast.Module(body=nodes, type_ignores=[]), include_attributes=False)
    return an_mass_native_data_hashlib.sha256(payload.encode()).hexdigest()

def an_mass_native_data__native_gate_table_hash(mass_result):
    """Fingerprint the actual numerical gate table used to approve windows."""
    frame = mass_result['tables']['mass_window_region_gate']
    frame = frame.loc[frame.plane.isin((*an_mass_native_data_STATES, 'DD'))].sort_values(['plane', 'mass_low', 'mass_high', 'region']).reset_index(drop=True)
    canonical = frame.reindex(sorted(frame.columns), axis=1).to_json(orient='split', double_precision=15)
    return an_mass_native_data_hashlib.sha256(canonical.encode()).hexdigest()

def an_mass_native_data__validated_native_region_gates(mass_result, states=an_mass_native_data_STATES):
    """Reuse the independently computed all-model window gate without relaxing it."""
    frame = mass_result['tables']['mass_window_region_gate']
    if not states or any((state not in (*an_mass_native_data_STATES, 'DD') for state in states)):
        raise AssertionError('The MC gate requires a valid displacement state.')
    frame = frame.loc[frame.plane.isin(states)].copy()
    if len(frame) != 78 * len(states) * 4 or frame.duplicated(['plane', 'mass_low', 'mass_high', 'region']).any():
        raise AssertionError('The MC gate must include each combination of 78 native windows, requested states and four regions exactly once.')
    if not frame.signal_hypotheses.eq(120).all():
        raise AssertionError('Each directly evaluated window and region must check the same 120 signal models.')
    if not an_mass_native_data_np.isfinite(frame[['background', 'var_background', 'signal_max', 'var_signal_max']]).all().all():
        raise AssertionError('Cached MC gate moments must be finite.')
    if (frame[['var_background', 'var_signal_max', 'signal_max']] < 0).any().any():
        raise AssertionError('Cached signal values and variances must be nonnegative.')
    an_mass_native_data_np.testing.assert_allclose(frame.background_error.to_numpy() ** 2, frame.var_background.to_numpy(), rtol=1e-10, atol=1e-10)
    good = frame.background.gt(1e-08) & frame.var_background.ge(0)
    if not frame.valid_background.eq(good).all():
        raise AssertionError('The direct-window background support flag must be consistent with the moments.')
    ratio = an_mass_native_data_np.divide(frame.signal_max.to_numpy(), frame.background.to_numpy(), out=an_mass_native_data_np.full(len(frame), an_mass_native_data_np.nan), where=good.to_numpy())
    an_mass_native_data_np.testing.assert_allclose(frame.max_S_B.to_numpy(), ratio, rtol=1e-10, atol=1e-10, equal_nan=True)
    if not frame.purity_pass.eq(good & an_mass_native_data_np.isfinite(ratio) & (ratio < 0.1)).all():
        raise AssertionError('Retain the strict all-120 S/B<10% gate.')
    frame['background_neff'] = an_mass_native_data_np.divide(frame.background.to_numpy() ** 2, frame.var_background.to_numpy(), out=an_mass_native_data_np.zeros(len(frame)), where=frame.var_background.to_numpy() > 0)
    frame['mass_key'] = [f'm{lo:g}_{hi:g}' if an_mass_native_data_np.isfinite(hi) else f'm{lo:g}_inf' for lo, hi in zip(frame.mass_low, frame.mass_high)]
    return frame

def an_mass_native_data__native_geometry(mc_result, mass_result, state):
    """Build public-observation masks only; no extra contamination targets."""
    an_mass_native_data__nominal_dd_a_policy(state)
    edges = an_mass_native_data_np.asarray(mass_result['native_mass_edges'], float)
    reference = mc_result['backgrounds'][state, 'all']
    x, y = (an_mass_native_data_np.r_[reference['xedges'], an_mass_native_data_np.inf], an_mass_native_data_np.r_[-an_mass_native_data_np.inf, reference['yedges'], an_mass_native_data_np.inf])
    geometry = an_mass_native_data_pd.DataFrame([dict(xlow=x[i], xhigh=x[i + 1], ylow=y[j], yhigh=y[j + 1]) for i in range(len(x) - 1) for j in range(len(y) - 1)])
    leaves = []
    for low, high in zip(edges[:-1], edges[1:]):
        key = f'bin_{low:g}_{high:g}' if an_mass_native_data_np.isfinite(high) else f'bin_{low:g}_inf'
        for prompt in ('3', 'ge4') if state == 'PD' and low in (150.0, 200.0) else ('all',):
            leaves.append(geometry.assign(mass_low=low, mass_high=high, prompt_group=prompt, leaf=key + '_' + prompt, plane=state))
    return an_mass_native_data_pd.concat(leaves, ignore_index=True)

def an_mass_native_data__nominal_dd_a_policy(state):
    """Prove the approved query scope has no nominal-DD-A displacement cells."""
    if tuple(an_mass_native_data_STATES) != ('PP', 'PD', 'DP') or state not in ('PP', 'PD', 'DP'):
        raise AssertionError('Under the nominal DD A protection policy, only PP/PD/DP may be released.')
    if an_mass_native_data_BUFFER != dict(a_iso=0.2, a_phi=2.7, b_iso=0.25, c_phi=2.0):
        raise AssertionError('Retain the fixed-buffer definition used by the release reader.')
    return dict(disclosure_policy=an_mass_native_data_DISCLOSURE_POLICY, nominal_A_protection_pass=True, nominal_A_protection_basis='PP/PD/DP disjoint from DD', joint_disclosure_evaluated=False, joint_disclosure_pass=None)

def an_mass_native_data__native_mask_rank_increment(basis, proposed):
    """Count independent new observations without auditing inferred targets."""
    matrix = an_mass_native_data_np.asarray(list(proposed.values()), float)
    residual = matrix - matrix @ basis @ basis.T
    _, singular, vh = an_mass_native_data_np.linalg.svd(residual, full_matrices=False)
    increment = vh[singular > 1e-08].T
    if increment.shape[1]:
        an_mass_native_data_np.testing.assert_allclose(basis.T @ increment, 0.0, rtol=0.0, atol=1e-07)
        basis = an_mass_native_data_np.column_stack([basis, increment])
    return (int(increment.shape[1]), basis)

def an_mass_native_data__dd_public_observations(source_dir, records):
    """Reuse exact low-mass DD observations and verify the published buffer point."""
    _nominal_A_safe_mass_window = _an_get('abcd_an_data', '_nominal_A_safe_mass_window')
    observations, sources = ({}, [])
    for row in records:
        if row['plane'] != 'DD':
            continue
        low, high = (float(row['mass_low']), float(row['mass_high']))
        if not _nominal_A_safe_mass_window('DD', low, high):
            raise AssertionError('Previously released DD observations must also exclude nominal DD A.')
        values = {region: float(row[region]) for region in 'ABCD'}
        identity = (low, high)
        if identity in observations and observations[identity] != values:
            raise AssertionError('Previously released counts differ for the same DD mass window.')
        observations[identity] = values
    for name in ('if_vr_closure', 'vd_closure1d'):
        path = an_mass_native_data_Path(source_dir) / (name + '.csv')
        frame = an_mass_native_data_pd.read_csv(path, float_precision='round_trip')
        selected = frame.plane.eq('DD') & frame.mass_slice.eq('low') & frame.source.eq('DATA') & frame.display_allowed.eq(True)
        for field, boundary in an_mass_native_data_BUFFER.items():
            selected &= an_mass_native_data_np.isclose(frame[field], boundary, rtol=0, atol=1e-12)
        rows = frame.loc[selected]
        if rows.empty:
            continue
        for row in rows.to_dict('records'):
            values = {region: float(row[region]) for region in 'ABCD'}
            an_mass_native_data_np.testing.assert_array_equal(list(values.values()), [28.0, 20.0, 43.0, 47.0])
            if (0.0, 150.0) in observations and observations[0.0, 150.0] != values:
                raise AssertionError('Previously released DD [0,150) counts cannot be changed.')
            observations[0.0, 150.0] = values
        sources.append(dict(path=str(path), sha256=an_mass_native_data_hashlib.sha256(path.read_bytes()).hexdigest(), reused_rows=len(rows), original_data_file=False))
    if (0.0, 150.0) not in observations:
        raise AssertionError('Previously released fixed-buffer DD [0,150) values are required.')
    return (observations, sources)

def an_mass_native_data__dd_comparison(source_dir, mass_result, records):
    """Add DD separately; only direct-gated windows entirely below 150 can read Data."""
    _nominal_A_safe_mass_window = _an_get('abcd_an_data', '_nominal_A_safe_mass_window')
    gates = an_mass_native_data__validated_native_region_gates(mass_result, states=('DD',))
    observations, public_sources = an_mass_native_data__dd_public_observations(source_dir, records)
    expected = mass_result['tables']['mass_window_candidates']
    expected = expected.loc[expected.plane.eq('DD')]
    if len(expected) != 78 or expected.duplicated(['mass_low', 'mass_high']).any():
        raise AssertionError('The DD MC review also requires 78 native windows.')
    rows, approved = ([], [])
    for candidate in expected.sort_values(['mass_low', 'mass_high']).to_dict('records'):
        low, high = (float(candidate['mass_low']), float(candidate['mass_high']))
        key = f'm{low:g}_{high:g}' if an_mass_native_data_np.isfinite(high) else f'm{low:g}_inf'
        own = gates.loc[gates.mass_low.eq(low) & gates.mass_high.eq(high)]
        if len(own) != 4 or set(own.region) != set('ABCD'):
            raise AssertionError('Each DD mass window requires MC gates for four regions.')
        pure = bool(own.purity_pass.all())
        if pure != bool(candidate['data_gate_pass']):
            raise AssertionError('The direct DD gate must match the original MC mass scan.')
        safe = bool(_nominal_A_safe_mass_window('DD', low, high))
        reused = pure and safe and ((low, high) in observations)
        row = dict(plane='DD', mass_key=key, mass_low=low, mass_high=high, source='DATA', mc_gate_pass=pure, nominal_A_protection_pass=safe, display_allowed=reused, original_data_queried=False, nominal_A_evaluated=False, disclosure_policy=an_mass_native_data_DISCLOSURE_POLICY, joint_disclosure_evaluated=False, max_S_B=candidate['max_S_B_ABCD'], reason='MC_CONTAMINATION_OR_UNSUPPORTED_BACKGROUND' if not pure else 'NOMINAL_DD_A_PROTECTED' if not safe else 'EXACT_PUBLIC_DD_MASS_WINDOW_REUSE' if reused else 'DIRECT_WINDOW_MC_AND_DD_MASS_BELOW_150_PASS')
        row.update(an_mass_native_data_previous._data_statistics(observations[low, high]) if reused else an_mass_native_data_previous._blank_statistics())
        rows.append(row)
        if pure and safe and (not reused):
            approved.append(dict(plane='DD', mass_key=key, mass_low=low, mass_high=high, mc_gate_pass=True, **an_mass_native_data_BUFFER))
    frame = an_mass_native_data_pd.DataFrame(rows)
    an_mass_native_data_previous._preflight_approved(approved, gate_table=mass_result['tables']['mass_window_region_gate'])
    data, inputs = an_mass_native_data_previous._read_approved(source_dir, approved, gate_table=mass_result['tables']['mass_window_region_gate']) if approved else ({}, [])
    for row in approved:
        selected = frame.mass_key.eq(row['mass_key'])
        for field, value in an_mass_native_data_previous._data_statistics(data['DD', row['mass_key']]).items():
            frame.loc[selected, field] = value
        frame.loc[selected, 'display_allowed'] = True
        frame.loc[selected, 'original_data_queried'] = True
    frame['closure_computable'] = frame.display_allowed & an_mass_native_data_np.isfinite(frame.kappa)
    frame['status'] = an_mass_native_data_np.select([~frame.mc_gate_pass, ~frame.nominal_A_protection_pass, ~frame.display_allowed, ~frame.closure_computable], ['MC_GATE_FAILED', 'NOMINAL_A_PROTECTION_BLOCKED', 'NOT_QUERIED', 'KAPPA_UNDEFINED'], default='DISPLAYED')
    if not frame.loc[~frame.display_allowed, list('ABCD') + ['pred', 'kappa']].isna().all().all():
        raise AssertionError('Blocked DD data must not be calculated or exposed in a table.')
    an_mass_native_data__dd_regression(frame)
    snapshots = an_mass_native_data_previous._save_releases(source_dir, frame, [], inputs, mass_result, disclosure_policy=an_mass_native_data_DISCLOSURE_POLICY, nominal_A_protection_pass=True, joint_disclosure_evaluated=False, public_sources=public_sources) if approved else []
    released = frame.loc[frame.display_allowed].copy()
    summary = an_mass_native_data_pd.DataFrame([dict(plane='DD', reviewed=len(frame), mc_gate_pass=int(frame.mc_gate_pass.sum()), nominal_A_blocked=int((frame.mc_gate_pass & ~frame.nominal_A_protection_pass).sum()), data_allowed=len(released), displayed=int(frame.closure_computable.sum()), original_data_queried=len(approved), reused_existing_public=len(released) - len(approved))])
    return dict(tables=dict(dd_closure=frame, dd_mc_gate=gates, dd_summary=summary, dd_release=released, dd_public_inputs=an_mass_native_data_pd.DataFrame(public_sources), dd_original_inputs=an_mass_native_data_pd.DataFrame(inputs), dd_snapshots=an_mass_native_data_pd.DataFrame(snapshots)), metadata=dict(reviewed_windows=len(frame), mc_gate_pass=int(frame.mc_gate_pass.sum()), nominal_A_blocked_windows=int((frame.mc_gate_pass & ~frame.nominal_A_protection_pass).sum()), available_data_windows=len(released), available_closures=int(frame.closure_computable.sum()), new_data_windows=len(approved), reused_existing_public=len(released) - len(approved), original_data_files_opened=len(inputs), nominal_A_evaluated=False, nominal_A_protection_pass=True, allowed_DD_mass_upper_max=150.0, existing_DD_0_150_regression_pass=True, public_source_sha256={row['path']: row['sha256'] for row in public_sources}, data_used_for_window_selection=False, joint_disclosure_evaluated=False))

def an_mass_native_data__dd_regression(frame):
    """Preserve the old DD-low release and check exact mass-window additivity."""
    shown = frame.loc[frame.display_allowed].set_index(['mass_low', 'mass_high'])
    reference = shown.loc[(0.0, 150.0), list('ABCD')].to_numpy(float)
    an_mass_native_data_np.testing.assert_array_equal(reference, [28.0, 20.0, 43.0, 47.0])
    for low, split, high in ((0.0, 100.0, 150.0), (50.0, 100.0, 150.0)):
        if all((key in shown.index for key in ((low, split), (split, high), (low, high)))):
            left = shown.loc[(low, split), list('ABCD')].to_numpy(float)
            right = shown.loc[(split, high), list('ABCD')].to_numpy(float)
            an_mass_native_data_np.testing.assert_array_equal(left + right, shown.loc[(low, high), list('ABCD')].to_numpy(float))
    expected = an_mass_native_data_previous._data_statistics(dict(zip('ABCD', reference)))
    for field in ('pred', 'pred_error', 'kappa', 'kappa_error'):
        an_mass_native_data_np.testing.assert_allclose(shown.loc[(0.0, 150.0), field], expected[field], rtol=1e-12, atol=1e-12)

def an_mass_native_data__dd_comparison_row(axes, frame, region_gate):
    """Append DD yields, closure and the complete status map below the three VRs."""
    shown = frame.loc[frame.display_allowed].sort_values(['mass_low', 'mass_high'])
    x = an_mass_native_data_np.arange(len(shown))
    labels = [f'{low:g}–{high:g}' for low, high in zip(shown.mass_low, shown.mass_high)]
    axes[0].errorbar(x - 0.06, shown.A, yerr=an_mass_native_data_np.sqrt(shown.A), fmt='o', color='black', capsize=3, label='Data A')
    axes[0].errorbar(x + 0.06, shown.pred, yerr=shown.pred_error, fmt='s', color='#0072B2', capsize=3, label='$BC/D$ prediction')
    axes[0].set(title='Data · DD · mass below 150 GeV', ylabel='Events')
    axes[0].legend(frameon=False, fontsize=9)
    finite = shown.closure_computable.to_numpy(bool)
    axes[1].axhline(1.0, color='0.5', linestyle='--', linewidth=1.0)
    axes[1].errorbar(x[finite], shown.loc[finite, 'kappa'], yerr=shown.loc[finite, 'kappa_error'], fmt='o', color='black', capsize=3)
    for location in x[~finite]:
        axes[1].text(location, 0.03, 'K', transform=axes[1].get_xaxis_transform(), ha='center')
    axes[1].set(title=f'Data · DD · {int(finite.sum())} finite closures', ylabel='$\\kappa$', ylim=(0.0, max(2.0, float((shown.loc[finite, 'kappa'] + shown.loc[finite, 'kappa_error']).max()) * 1.08) if finite.any() else 2.0))
    for ax in axes[:2]:
        ax.set(xticks=x, xticklabels=labels, xlabel='Mass window [GeV]', xlim=(-0.5, len(shown) - 0.5))
        ax.tick_params(axis='x', labelrotation=40, labelsize=9)
    an_mass_native_data__mass_status_map(axes[2], frame, 'DD', region_gate, None)
# END AN MODULE: abcd_an_mass_native_data

# BEGIN AN MODULE: abcd_an_mass_native_guard
"""Memory-bounded native rectangle/mass-union disclosure guard.

Only MC moments and Boolean observation masks enter this module. It neither
opens DATA nor accepts observed counts. The legacy squared row-space residual
criterion and strict all-model contamination gate are retained. Exhaustive
unsafe targets are never materialized: identical observation-column profiles
give an exact necessary condition for a target to be identifiable, and only
the compatible leaf unions are tested in bounded chunks.
"""
from collections import OrderedDict as an_mass_native_guard_OrderedDict
import numpy as an_mass_native_guard_np
import pandas as an_mass_native_guard_pd
from threadpoolctl import threadpool_limits as an_mass_native_guard_threadpool_limits
an_mass_native_guard_AUDIT_COLUMNS = ['audit_kind', 'description', 'atomic_cells', 'background', 'var_background', 'max_S_B', 'worst_sample', 'signal_hypotheses', 'approved', 'reason']

class an_mass_native_guard_NativeMassGuard:
    """Protect every native rectangle times every nonempty mass/prompt union.

    ``probe`` returns a dictionary with ``audit``, ``passed`` and ``complete``.
    A successful probe is always exhaustive. Failed probes may stop once a
    witness is found; then ``unsafe_count`` is explicitly a lower bound. Use
    ``commit(probe)`` only after any additional caller-side checks pass.
    ``validate_final(published=None)`` independently rebuilds the row space by
    pivoted QR and repeats the exhaustive check relative to the initial release.
    """

    def __init__(self, atomic, published, x_edges, y_edges, *, chunk_size=256, max_audit_rows=128, signal_cache_mb=256):
        self.tolerance = 1e-07
        self.chunk_size = int(chunk_size)
        self.max_audit_rows = int(max_audit_rows)
        if self.chunk_size < 1 or self.max_audit_rows < 1:
            raise ValueError('Chunk and witness limits must be positive.')
        self.atomic = atomic
        atoms = atomic['atoms']
        self.leaves = atoms.leaf.drop_duplicates().tolist()
        self.nleaf = len(self.leaves)
        if not 1 <= self.nleaf <= 16:
            raise ValueError('This exact uint16 guard supports one through sixteen mass/prompt leaves.')
        self.nbase = int(atoms.leaf.eq(self.leaves[0]).sum())
        self.width = self.nbase * self.nleaf
        if len(atoms) != self.width or not an_mass_native_guard_np.array_equal(atoms.leaf.to_numpy(), an_mass_native_guard_np.repeat(self.leaves, self.nbase)):
            raise ValueError('Atomic cells must be contiguous equal-sized leaf-major blocks.')
        geometry = ['xlow', 'xhigh', 'ylow', 'yhigh']
        base = atoms.iloc[:self.nbase]
        for leaf in range(self.nleaf):
            an_mass_native_guard_np.testing.assert_array_equal(atoms.iloc[leaf * self.nbase:(leaf + 1) * self.nbase][geometry], base[geometry])
        self.values = an_mass_native_guard_np.asarray(atomic['values'], float).reshape(self.nleaf, self.nbase)
        self.variances = an_mass_native_guard_np.asarray(atomic['variances'], float).reshape(self.nleaf, self.nbase)
        self.signals = an_mass_native_guard_np.asarray(atomic['signals'], float).reshape(120, self.nleaf, self.nbase)
        self.signal_names = list(atomic['signal_names'])
        if len(self.signal_names) != 120:
            raise ValueError('Retain all 120 individual signal hypotheses.')
        for moment in (self.values, self.variances, self.signals):
            if not an_mass_native_guard_np.isfinite(moment).all() or (moment < -1e-08).any():
                raise ValueError('Physical atomic MC moments must be finite and nonnegative within 1e-8.')
        self.x_edges = self._edges(x_edges)
        self.y_edges = self._edges(y_edges)
        masks, coordinates = ([], [])
        for lx in range(len(self.x_edges) - 1):
            for hx in range(lx + 1, len(self.x_edges)):
                for ly in range(len(self.y_edges) - 1):
                    for hy in range(ly + 1, len(self.y_edges)):
                        mask = (base.xlow >= self.x_edges[lx]) & (base.xhigh <= self.x_edges[hx]) & (base.ylow >= self.y_edges[ly]) & (base.yhigh <= self.y_edges[hy])
                        masks.append(mask.to_numpy(bool))
                        coordinates.append((self.x_edges[lx], self.x_edges[hx], self.y_edges[ly], self.y_edges[hy]))
        self.rectangles = an_mass_native_guard_np.asarray(masks, bool)
        self.coordinates = coordinates
        self.rectangle_sizes = self.rectangles.sum(axis=1)
        if (self.rectangle_sizes == 0).any() or not self.rectangles.any(axis=0).all():
            raise ValueError('The supplied native edges must cover all cells without empty rectangles.')
        self.nrectangle = len(self.rectangles)
        self.total_rectangles = self.nrectangle * ((1 << self.nleaf) - 1)
        self.published = self._masks(published)
        self.initial_published = dict(self.published)
        self.basis = self._svd_basis(self.published.values())
        with an_mass_native_guard_threadpool_limits(limits=1, user_api='blas'):
            rectangles = self.rectangles.astype(float)
            self.rectangle_background = self.values @ rectangles.T
            self.rectangle_variance = self.variances @ rectangles.T
            signal_bytes = 120 * self.nleaf * self.nrectangle * 8
            self.rectangle_signal = None
            if signal_bytes <= int(signal_cache_mb * 1024 ** 2):
                self.rectangle_signal = (self.signals.reshape(120 * self.nleaf, self.nbase) @ rectangles.T).reshape(120, self.nleaf, self.nrectangle)
        self.residual_gram = self.rectangle_sizes[:, None, None] * an_mass_native_guard_np.eye(self.nleaf) - self._projection_grams(self.basis)
        self.initial_gram = self.residual_gram.copy()
        if an_mass_native_guard_np.min(an_mass_native_guard_np.diagonal(self.residual_gram, axis1=1, axis2=2)) < -self.tolerance:
            raise AssertionError('Invalid initial native-mask projection norm.')
        self._subset_cache = an_mass_native_guard_OrderedDict()
        self._generation = 0
        self._last_probe = None
        self.probes = 0
        self.rejected = 0

    def probe(self, proposed, *, stop_on_failure=True):
        masks = self._masks(proposed)
        for name in masks.keys() & self.published.keys():
            if not an_mass_native_guard_np.array_equal(masks[name], self.published[name]):
                raise ValueError('An existing public mask name cannot be overwritten by a different observation.')
        matrix = an_mass_native_guard_np.asarray(list(masks.values()), float).reshape(-1, self.width)
        with an_mass_native_guard_threadpool_limits(limits=1, user_api='blas'):
            residual = matrix - matrix @ self.basis.T @ self.basis
            _, singular, vh = an_mass_native_guard_np.linalg.svd(residual, full_matrices=False)
        increment = vh[:int(an_mass_native_guard_np.count_nonzero(singular > 1e-09))]
        if len(increment) and len(self.basis):
            an_mass_native_guard_np.testing.assert_allclose(increment @ self.basis.T, 0.0, rtol=0.0, atol=1e-08)
        decrease = self._projection_grams(increment)
        remaining = self.residual_gram - decrease
        if len(increment):
            checked = self._audit(remaining, self.residual_gram, {**self.published, **masks}, stop_on_failure)
        else:
            checked = self._empty_result()
        self.probes += 1
        self.rejected += int(not checked['passed'])
        checked.update(increment=increment, decrease=decrease, proposed=masks, generation=self._generation, rank_increment=len(increment))
        self._last_probe = checked
        return checked

    def commit(self, probe):
        if probe is not self._last_probe or probe['generation'] != self._generation or (not probe['passed']) or (not probe['complete']) or len(probe['audit']):
            raise AssertionError('Only the current exhaustively approved probe may be committed.')
        self.basis = an_mass_native_guard_np.vstack([self.basis, probe['increment']])
        self.residual_gram -= probe['decrease']
        self.published.update(probe['proposed'])
        self._generation += 1
        self._last_probe = None

    def validate_final(self, published=None):
        """Independently check the final QR basis against the initial public basis."""
        from scipy.linalg import qr
        masks = self.published if published is None else self._masks(published)
        matrix = an_mass_native_guard_np.asarray(list(masks.values()), float).reshape(-1, self.width).T
        with an_mass_native_guard_threadpool_limits(limits=1, user_api='blas'):
            if matrix.shape[1]:
                q, r, _ = qr(matrix, mode='economic', pivoting=True)
                rank = int(an_mass_native_guard_np.count_nonzero(an_mass_native_guard_np.abs(an_mass_native_guard_np.diag(r)) > 1e-09))
                basis = q[:, :rank].T
            else:
                basis = an_mass_native_guard_np.empty((0, self.width))
            if len(basis) != len(self.basis):
                raise AssertionError('The independently rebuilt public row space has a different rank.')
            an_mass_native_guard_np.testing.assert_allclose(self.basis - self.basis @ basis.T @ basis, 0.0, rtol=0.0, atol=1e-08)
        gram = self.rectangle_sizes[:, None, None] * an_mass_native_guard_np.eye(self.nleaf) - self._projection_grams(basis)
        error = float(an_mass_native_guard_np.max(an_mass_native_guard_np.abs(gram - self.residual_gram)))
        an_mass_native_guard_np.testing.assert_allclose(gram, self.residual_gram, rtol=0.0, atol=self.tolerance)
        result = self._audit(gram, self.initial_gram, masks, stop_on_failure=False)
        result.update(independent_QR=True, final_rank=len(basis), maximum_gram_difference=error, original_DATA_files_opened=0)
        return result

    def summary(self):
        arrays = [self.rectangles, self.rectangle_sizes, self.rectangle_background, self.rectangle_variance, self.residual_gram, self.initial_gram, self.basis, self.rectangle_signal]
        return dict(nleaf=self.nleaf, nbase=self.nbase, native_rectangles=self.nrectangle, rectangle_mass_subsets=self.total_rectangles, probes=self.probes, rejected=self.rejected, public_rank=len(self.basis), total_unsafe=None, grandfathered=None, retained_array_bytes=sum((array.nbytes for array in arrays if array is not None)), full_unsafe_target_list_materialized=False, signal_rectangle_cache=self.rectangle_signal is not None, original_DATA_files_opened=0)

    def _edges(self, edges):
        edges = an_mass_native_guard_np.asarray(edges, float)
        if edges.ndim != 1 or len(edges) < 2 or an_mass_native_guard_np.isnan(edges).any() or (not (an_mass_native_guard_np.diff(edges) > 0).all()):
            raise ValueError('Native edges must be a strictly increasing one-dimensional sequence.')
        return edges

    def _masks(self, masks):
        result = {}
        for name, mask in masks.items():
            mask = an_mass_native_guard_np.asarray(mask)
            if mask.shape != (self.width,) or not an_mass_native_guard_np.isin(mask, (False, True)).all():
                raise ValueError('Only Boolean atomic observation masks may enter the guard.')
            result[name] = mask.astype(bool, copy=True)
        return result

    def _svd_basis(self, rows):
        matrix = an_mass_native_guard_np.asarray(list(rows), float)
        if matrix.size == 0:
            return an_mass_native_guard_np.empty((0, self.width))
        matrix = an_mass_native_guard_np.unique(matrix.reshape(-1, self.width), axis=0)
        with an_mass_native_guard_threadpool_limits(limits=1, user_api='blas'):
            _, singular, vh = an_mass_native_guard_np.linalg.svd(matrix, full_matrices=False)
        return vh[:int(an_mass_native_guard_np.count_nonzero(singular > 1e-09))]

    def _projection_grams(self, basis):
        output = an_mass_native_guard_np.zeros((self.nrectangle, self.nleaf, self.nleaf))
        if not len(basis):
            return output
        blocks = basis.reshape(len(basis) * self.nleaf, self.nbase)
        with an_mass_native_guard_threadpool_limits(limits=1, user_api='blas'):
            for start in range(0, self.nrectangle, self.chunk_size):
                stop = min(start + self.chunk_size, self.nrectangle)
                coefficients = (blocks @ self.rectangles[start:stop].T).reshape(len(basis), self.nleaf, stop - start).transpose(2, 1, 0)
                output[start:stop] = coefficients @ coefficients.transpose(0, 2, 1)
        return output

    def _membership(self, masks):
        rows = an_mass_native_guard_np.asarray(list(masks.values()), bool).reshape(-1, self.width)
        packed = an_mass_native_guard_np.packbits(rows.T, axis=1)
        if not packed.shape[1]:
            inverse = an_mass_native_guard_np.zeros(self.width, int)
        else:
            _, inverse = an_mass_native_guard_np.unique(packed, axis=0, return_inverse=True)
        count = an_mass_native_guard_np.bincount(inverse)
        group_leaf_bits = an_mass_native_guard_np.zeros(len(count), an_mass_native_guard_np.uint16)
        leaf_bits = an_mass_native_guard_np.repeat((1 << an_mass_native_guard_np.arange(self.nleaf)).astype(an_mass_native_guard_np.uint16), self.nbase)
        an_mass_native_guard_np.bitwise_or.at(group_leaf_bits, inverse, leaf_bits)
        return (inverse.reshape(self.nleaf, self.nbase), count, group_leaf_bits)

    def _components(self, rectangle, membership):
        groups, total, group_bits = membership
        inside = groups[:, rectangle]
        counts = an_mass_native_guard_np.bincount(inside.ravel(), minlength=len(total))
        inside_bits = an_mass_native_guard_np.zeros(len(total), an_mass_native_guard_np.uint16)
        bits = an_mass_native_guard_np.repeat((1 << an_mass_native_guard_np.arange(self.nleaf)).astype(an_mass_native_guard_np.uint16), int(rectangle.sum()))
        an_mass_native_guard_np.bitwise_or.at(inside_bits, inside.ravel(), bits)
        mixed = (counts > 0) & (counts < total)
        forced = int(an_mass_native_guard_np.bitwise_or.reduce(inside_bits[mixed], initial=an_mass_native_guard_np.uint16(0)))
        components = [1 << leaf for leaf in range(self.nleaf)]
        for bitset in group_bits[(counts > 0) & (counts == total)]:
            bitset = int(bitset)
            if bitset & bitset - 1:
                joined = [component for component in components if component & bitset]
                merged = 0
                for component in joined:
                    merged |= component
                components = [component for component in components if not component & bitset] + [merged]
        return tuple(sorted((component for component in components if not component & forced)))

    def _subset_codes(self, components):
        if components in self._subset_cache:
            self._subset_cache.move_to_end(components)
            return self._subset_cache[components]
        codes = an_mass_native_guard_np.zeros(1 << len(components), an_mass_native_guard_np.uint16)
        for index, bitset in enumerate(components):
            step = 1 << index
            codes[step:2 * step] = codes[:step] | bitset
        self._subset_cache[components] = codes[1:]
        if len(self._subset_cache) > 16:
            self._subset_cache.popitem(last=False)
        return codes[1:]

    def _empty_result(self):
        return dict(audit=an_mass_native_guard_pd.DataFrame(columns=an_mass_native_guard_AUDIT_COLUMNS), passed=True, complete=True, unsafe_count=0, unsafe_count_is_lower_bound=False, checked_rectangles=0, compatible_unions=0, newly_identifiable_targets=0, rectangle_mass_subsets=self.total_rectangles, audit_truncated=False)

    def _audit(self, gram, old_gram, masks, stop_on_failure):
        membership = self._membership(masks)
        result = self._empty_result()
        rows = []
        with an_mass_native_guard_threadpool_limits(limits=1, user_api='blas'):
            for index, rectangle in enumerate(self.rectangles):
                components = self._components(rectangle, membership)
                result['checked_rectangles'] += 1
                if not components:
                    continue
                codes = self._subset_codes(components)
                for start in range(0, len(codes), self.chunk_size):
                    current = codes[start:start + self.chunk_size]
                    subsets = (current[:, None] >> an_mass_native_guard_np.arange(self.nleaf) & 1).astype(float)
                    known_norm = an_mass_native_guard_np.einsum('ij,jk,ik->i', subsets, gram[index], subsets, optimize=True)
                    previous_norm = an_mass_native_guard_np.einsum('ij,jk,ik->i', subsets, old_gram[index], subsets, optimize=True)
                    if an_mass_native_guard_np.min(known_norm, initial=0.0) < -self.tolerance:
                        raise AssertionError('Invalid incremental native-mask projection norm.')
                    result['compatible_unions'] += len(subsets)
                    newly_known = (known_norm < self.tolerance) & ~(an_mass_native_guard_np.abs(previous_norm) < self.tolerance)
                    selected = subsets[newly_known]
                    result['newly_identifiable_targets'] += len(selected)
                    if not len(selected):
                        continue
                    background = selected @ self.rectangle_background[:, index]
                    variance = selected @ self.rectangle_variance[:, index]
                    signal = self.rectangle_signal[:, :, index] if self.rectangle_signal is not None else self.signals[:, :, rectangle].sum(axis=2)
                    signal = selected @ signal.T
                    worst = an_mass_native_guard_np.argmax(signal, axis=1)
                    maximum = an_mass_native_guard_np.full(len(selected), an_mass_native_guard_np.nan)
                    positive = background > 1e-08
                    maximum[positive] = signal[an_mass_native_guard_np.arange(len(selected)), worst][positive] / background[positive]
                    bad = ~positive | ~an_mass_native_guard_np.isfinite(maximum) | (maximum >= 0.1)
                    result['unsafe_count'] += int(bad.sum())
                    for item in an_mass_native_guard_np.flatnonzero(bad):
                        if len(rows) >= self.max_audit_rows:
                            break
                        xlo, xhi, ylo, yhi = self.coordinates[index]
                        leaves = [str(leaf) for leaf, keep in zip(self.leaves, selected[item]) if keep]
                        b = float(background[item])
                        rows.append(dict(audit_kind='EXHAUSTIVE_NATIVE_RECTANGLE_MASS_SUBSET', description=f'iso[{xlo:g},{xhi:g}), phi[{ylo:g},{yhi:g}); leaves=' + ','.join(leaves), atomic_cells=int(self.rectangle_sizes[index] * selected[item].sum()), background=b, var_background=float(variance[item]), max_S_B=float(maximum[item]), worst_sample=self.signal_names[int(worst[item])], signal_hypotheses=120, approved=False, reason='NONPOSITIVE_BACKGROUND' if b <= 1e-08 else 'CONTAMINATION_AT_OR_ABOVE_10_PERCENT'))
                    if bad.any() and stop_on_failure:
                        result['complete'] = False
                        break
                if not result['complete']:
                    break
        result['audit'] = an_mass_native_guard_pd.DataFrame(rows, columns=an_mass_native_guard_AUDIT_COLUMNS)
        result['passed'] = result['unsafe_count'] == 0
        result['unsafe_count_is_lower_bound'] = not result['complete']
        result['audit_truncated'] = result['unsafe_count'] > len(rows)
        return result
# END AN MODULE: abcd_an_mass_native_guard

def _an_release_reference():
    """Read the independent review record for the 05 and 06 physical rectangles."""
    import json
    return json.loads((_an_Path(__file__).parent / '05_06_release_reference.json').read_text())


def _an_release_digest(value):
    import hashlib
    import json
    return hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


def _an_release_data(records):
    identities = sorted((_an_Path(r['path']).name, r['size_bytes'], r['sha256']) for r in records)
    if len(identities) != 68 or _an_release_digest(identities) != _an_release_reference()['production_DATA_sha256']:
        raise ValueError('The 68 DATA files must match the released production by name, size, and SHA256.')


def _an_release_verify(channel, queries, counts=None):
    """Check the complete released scope before raw access and each exact observation after it."""
    reference = _an_release_reference()[channel]
    keys = sorted(queries)
    if len(keys) != reference['query_count'] or _an_release_digest(keys) != reference['query_sha256']:
        raise ValueError(f'{channel}: current MC requests differ from the reviewed physical rectangles.')
    if counts is not None:
        pairs = [(key, float(counts[key])) for key in keys]
        if _an_release_digest(pairs) != reference['count_sha256']:
            raise ValueError(f'{channel}: individual counts differ from the prior release.')


# BEGIN AN MODULE: abcd_llp_2mu2e
"""Notebook05 evidence from immutable notebook02 inputs; nominal Data A stays hidden."""
from pathlib import Path as an_llp_2mu2e_Path
import ast as an_llp_2mu2e_ast
import gc as an_llp_2mu2e_gc
import hashlib as an_llp_2mu2e_hashlib
import json as an_llp_2mu2e_json
import pickle as an_llp_2mu2e_pickle
import sys as an_llp_2mu2e_sys
import matplotlib.pyplot as an_llp_2mu2e_plt
import numpy as an_llp_2mu2e_np
import pandas as an_llp_2mu2e_pd
from scipy.linalg import qr as an_llp_2mu2e_qr, solve_triangular as an_llp_2mu2e_solve_triangular
from threadpoolctl import threadpool_limits as an_llp_2mu2e_threadpool_limits
an_llp_2mu2e_MODULE_DIR = an_llp_2mu2e_Path(__file__).resolve().parent
for an_llp_2mu2e_folder in (an_llp_2mu2e_MODULE_DIR, an_llp_2mu2e_MODULE_DIR.parents[2]):
    if str(an_llp_2mu2e_folder) not in an_llp_2mu2e_sys.path:
        an_llp_2mu2e_sys.path.insert(0, str(an_llp_2mu2e_folder))
an_llp_2mu2e_common = _an_module('abcd_an_common')
an_llp_2mu2e_data02 = _an_module('abcd_an_extended_data')
an_llp_2mu2e_mc02 = _an_module('abcd_an_extended_mc')
an_llp_2mu2e_buffer_regions = _an_get('abcd_an_mc', 'buffer_regions')
an_llp_2mu2e_statistics_from_regions = _an_get('abcd_an_common', 'finalize_sideband_tradeoff_statistics_from_regions')
an_llp_2mu2e_asimov_significance = _an_get('abcd_an_common', 'finalize_review_mc_sr_working_points_asimov_significance')
an_llp_2mu2e_CURRENT = dict(a_iso=0.3, a_phi=2.6, b_iso=0.3, c_phi=2.4)
an_llp_2mu2e_CASES = [('fixed_A_no_buffer', dict(an_llp_2mu2e_CURRENT, c_phi=2.6)), ('fixed_A_angle_buffer', dict(an_llp_2mu2e_CURRENT)), ('changed_A_MC_only', dict(an_llp_2mu2e_CURRENT, a_phi=2.4))]
an_llp_2mu2e_VR_HIGH = dict(PP=800.0, PD=800.0, DP=400.0)
an_llp_2mu2e_COLORS = {'B': '#0072B2', 'C': '#D55E00', 'D': '#009E73', 'background': '#0072B2', 'signal': '#D55E00'}
an_llp_2mu2e_ISO_LABEL = '$\\mathrm{LJ}_{\\mu}$ Isolation ($I_{\\mu}$)'

def an_llp_2mu2e_make_two_mu_evidence(notebook_dir, output_dir, *, allow_new_vr_queries=False):
    """Return standalone figures and exact tables without changing notebooks01–04."""
    notebook_dir, output_dir = (an_llp_2mu2e_Path(notebook_dir).resolve(), an_llp_2mu2e_Path(output_dir).resolve())
    source = notebook_dir / '02_2MU2E_AN_extended_MJJ_outputs'
    inputs = [source / 'cache/full_mc.pkl', source / 'cache/full_data.pkl', source / 'tables/extended_wp_review_scan.csv', source / 'tables/extended_wp_review_input_manifest.csv', source / 'tables/signal_normalization.csv', source / 'tables/mc_selected_signal_models.csv', source / 'tables/full_data_input_manifest.csv', source / 'tables/final_mass_summary.csv', source / 'tables/final_mass_scan.csv']
    before = {str(p): an_llp_2mu2e_common._comparison_hash(p) for p in inputs}
    with inputs[0].open('rb') as handle:
        saved = an_llp_2mu2e_pickle.load(handle)
    mc = saved['result']
    if saved['fingerprint'] != mc['metadata']['source_fingerprint']:
        raise AssertionError('Notebook 02 MC fingerprint mismatch.')
    original_records = mc['input_records']
    after_records = [an_llp_2mu2e_common.candidate_input_record(an_llp_2mu2e_Path(r['path']), r['source']) for r in original_records]
    if original_records != after_records:
        raise AssertionError('The original MC provenance has changed.')
    models = sorted(mc['signals']['DD', 'nominal'])
    matching = an_llp_2mu2e_np.array([m.startswith('2Mu2E_') for m in models])
    if len(models) != 120 or matching.sum() != 60:
        raise AssertionError('Expected 120 separate hypotheses including 60 matching 2Mu2E hypotheses.')
    with inputs[1].open('rb') as handle:
        prior_data = an_llp_2mu2e_pickle.load(handle)['result']
    review = an_llp_2mu2e_pd.read_csv(inputs[2], float_precision='round_trip')
    normalization = an_llp_2mu2e_pd.read_csv(inputs[4], float_precision='round_trip')
    selected = an_llp_2mu2e_pd.read_csv(inputs[5])
    benchmark = next((m for m in selected['sample'] if m.startswith('2Mu2E_')))
    known = an_llp_2mu2e__existing_rectangles(mc, prior_data, review)
    regional, individual, summaries, requests = ([], [], [], {})
    cases = {}
    case_gates = {}
    case_policies = {}
    for label, spec in an_llp_2mu2e_CASES:
        rows, signals, summary = an_llp_2mu2e__moments(mc, 'DD', spec, models, matching, case=label)
        regional.extend(rows)
        individual.extend(signals)
        summaries.append(summary)
        cases[label] = summary
        if label == 'changed_A_MC_only':
            continue
        case_policies[label, 'DD'] = an_llp_2mu2e__gate_policy(rows, 'BCD')
        case_gates[label, 'DD'] = case_policies[label, 'DD']['new_OR_pass']
        if case_policies[label, 'DD']['old_strict_pass']:
            an_llp_2mu2e__request_regions(requests, 'DD', spec, regions='BCD', policy=case_policies[label, 'DD'])
        for state in an_llp_2mu2e_VR_HIGH:
            rows, signals, summary = an_llp_2mu2e__moments(mc, state, spec, models, matching, case=label)
            regional.extend(rows)
            individual.extend(signals)
            summaries.append(summary)
            case_policies[label, state] = an_llp_2mu2e__gate_policy(rows)
            case_gates[label, state] = case_policies[label, state]['new_OR_pass']
            if case_gates[label, state]:
                an_llp_2mu2e__request_regions(requests, state, spec, policy=case_policies[label, state])
    fields = ['A', 'var_A', 'Z_known_median', 'Z_finite_MC_median']
    an_llp_2mu2e_np.testing.assert_allclose([cases[an_llp_2mu2e_CASES[0][0]][f] for f in fields], [cases[an_llp_2mu2e_CASES[1][0]][f] for f in fields], rtol=0, atol=1e-12)
    nominal_plane = mc['backgrounds']['DD', 'nominal']
    iso_values = [float(v) for v in nominal_plane['xedges'] if v > 0.0]
    iso_rows, iso_gate, iso_A_summaries, iso_A_signals = ([], {}, [], [])
    iso_policies = {}
    for value in iso_values:
        spec = dict(an_llp_2mu2e_CURRENT, a_iso=value, b_iso=value)
        rows, signals, summary = an_llp_2mu2e__moments(mc, 'DD', spec, models, matching, scan_value=value, scan_axis='common_iso', scan_mode='common_boundary')
        iso_A_summaries.append(summary)
        iso_A_signals.extend((row for row in signals if row['region'] == 'A'))
        iso_rows.extend(rows)
        iso_policies['DD', value] = an_llp_2mu2e__gate_policy(rows, 'BCD')
        iso_gate['DD', value] = iso_policies['DD', value]['new_OR_pass']
        if iso_policies['DD', value]['old_strict_pass'] and value >= an_llp_2mu2e_CURRENT['a_iso']:
            an_llp_2mu2e__request_regions(requests, 'DD', spec, regions='BCD', policy=iso_policies['DD', value])
        for state in an_llp_2mu2e_VR_HIGH:
            rows, _, summary = an_llp_2mu2e__moments(mc, state, spec, models, matching, scan_value=value, scan_axis='common_iso', scan_mode='common_boundary')
            iso_rows.extend(rows)
            iso_policies[state, value] = an_llp_2mu2e__gate_policy(rows)
            iso_gate[state, value] = iso_policies[state, value]['new_OR_pass']
            if iso_gate[state, value] and (value <= 0.75 or iso_policies[state, value]['old_strict_pass']):
                an_llp_2mu2e__request_regions(requests, state, spec, policy=iso_policies[state, value])
    gap_values = [value for value in iso_values if value >= an_llp_2mu2e_CURRENT['a_iso']]
    gap_rows, gap_gates = ([], {})
    gap_policies = {}
    for value in gap_values:
        spec = dict(an_llp_2mu2e_CURRENT, b_iso=value)
        for state in ('DD', *an_llp_2mu2e_VR_HIGH):
            rows, _, _ = an_llp_2mu2e__moments(mc, state, spec, models, matching, scan_value=value, scan_axis='b_iso', scan_mode='fixed_A_control_gap')
            gap_rows.extend(rows)
            policy = an_llp_2mu2e__gate_policy(rows, 'BCD' if state == 'DD' else 'ABCD')
            gap_policies[state, value] = policy
            gap_gates[state, value] = policy['new_OR_pass']
            if policy['old_strict_pass']:
                an_llp_2mu2e__request_regions(requests, state, spec, regions='BCD' if state == 'DD' else 'ABCD', policy=policy)
    published_angular = an_llp_2mu2e_pd.read_csv(inputs[8], float_precision='round_trip')
    an_llp_2mu2e__register_angular_requests(mc, known, published_angular, models, matching, requests)
    two_mu_plane_queries = _an_get('abcd_llp_planes', 'two_mu_plane_queries')
    requests.update(two_mu_plane_queries(mc))
    resolved, query_audit, io_meta = an_llp_2mu2e__resolve_data(mc, requests, known, source, output_dir, allow_new_vr_queries=allow_new_vr_queries)
    nominal_data, vr_data = ([], [])
    for label, spec in an_llp_2mu2e_CASES[:2]:
        nominal_data.append(dict(case=label, **spec, **an_llp_2mu2e__policy_data_row(resolved, 'DD', spec, case_policies[label, 'DD'], case_policies[label, 'DD']['old_strict_pass'])))
        for state in an_llp_2mu2e_VR_HIGH:
            vr_data.append(dict(case=label, plane=state, **spec, **an_llp_2mu2e__policy_data_row(resolved, state, spec, case_policies[label, state])))
    iso_nominal, iso_vr = ([], [])
    for value in iso_values:
        spec = dict(an_llp_2mu2e_CURRENT, a_iso=value, b_iso=value)
        identity = dict(scan_value=value, scan_axis='common_iso', scan_mode='common_boundary', **spec)
        policy = iso_policies['DD', value]
        iso_nominal.append(dict(identity, **an_llp_2mu2e__policy_data_row(resolved, 'DD', spec, policy, value >= an_llp_2mu2e_CURRENT['a_iso'] and policy['old_strict_pass'])))
        for state in an_llp_2mu2e_VR_HIGH:
            iso_vr.append(dict(identity, plane=state, **an_llp_2mu2e__policy_data_row(resolved, state, spec, iso_policies[state, value])))
    gap_nominal, gap_vr = ([], [])
    for value in gap_values:
        spec = dict(an_llp_2mu2e_CURRENT, b_iso=value)
        identity = dict(scan_value=value, scan_axis='b_iso', scan_mode='fixed_A_control_gap', **spec)
        policy = gap_policies['DD', value]
        gap_nominal.append(dict(identity, **an_llp_2mu2e__policy_data_row(resolved, 'DD', spec, policy, policy['old_strict_pass'])))
        for state in an_llp_2mu2e_VR_HIGH:
            gap_vr.append(dict(identity, plane=state, **an_llp_2mu2e__policy_data_row(resolved, state, spec, gap_policies[state, value])))
    phiH, phiL = ([], [])
    for angle in nominal_plane['yedges']:
        if angle < 0.5:
            continue
        rows, signals, summary = an_llp_2mu2e__moments(mc, 'DD', dict(an_llp_2mu2e_CURRENT, a_phi=float(angle), c_phi=min(float(angle), 2.4)), models, matching, scan_value=float(angle))
        summary['benchmark_A'] = next((r['S'] for r in signals if r['sample'] == benchmark and r['region'] == 'A'))
        summary['benchmark_var_A'] = next((r['var_S'] for r in signals if r['sample'] == benchmark and r['region'] == 'A'))
        phiH.append(summary)
        if angle <= 2.6:
            rows, _, _ = an_llp_2mu2e__moments(mc, 'DD', dict(an_llp_2mu2e_CURRENT, c_phi=float(angle)), models, matching, scan_value=float(angle))
            phiL.extend(rows)
    ref = next((row for row in phiH if row['a_phi'] == 2.6))
    for row in phiH:
        overlap = next((item for item in phiH if item['a_phi'] == max(row['a_phi'], 2.6)))
        for prefix, value, variance, covariance in [('background', row['A'], row['var_A'], overlap['var_A']), ('benchmark', row['benchmark_A'], row['benchmark_var_A'], overlap['benchmark_var_A'])]:
            denominator = ref['A'] if prefix == 'background' else ref['benchmark_A']
            reference_variance = ref['var_A'] if prefix == 'background' else ref['benchmark_var_A']
            ratio = value / denominator
            vr = (variance + ratio * ratio * reference_variance - 2 * ratio * covariance) / denominator ** 2
            if vr < -1e-10:
                raise AssertionError('The nested angular retention variance is negative.')
            row[prefix + '_retention'] = ratio
            row[prefix + '_retention_error'] = an_llp_2mu2e_np.sqrt(max(0.0, vr))
    baseline = an_llp_2mu2e__baseline_table(mc, benchmark)
    benchmark_normalization = normalization.loc[normalization['sample'].eq(benchmark)].copy()
    if len(benchmark_normalization) != 1:
        raise AssertionError('The actual benchmark normalization is required.')
    tables = dict(two_mu_cases_mc_regions=an_llp_2mu2e_pd.DataFrame(regional), two_mu_cases_signal_regions=an_llp_2mu2e_pd.DataFrame(individual), two_mu_cases_summary=an_llp_2mu2e_pd.DataFrame(summaries), two_mu_cases_nominal_data=an_llp_2mu2e_pd.DataFrame(nominal_data), two_mu_cases_vr_data=an_llp_2mu2e_pd.DataFrame(vr_data), two_mu_baseline_1d=baseline, two_mu_benchmark_normalization=benchmark_normalization, two_mu_phiH_scan=an_llp_2mu2e_pd.DataFrame(phiH), two_mu_phiL_regions=an_llp_2mu2e_pd.DataFrame(phiL), two_mu_iso_regions=an_llp_2mu2e_pd.DataFrame(iso_rows), two_mu_iso_nominal_data=an_llp_2mu2e_pd.DataFrame(iso_nominal), two_mu_iso_vr_data=an_llp_2mu2e_pd.DataFrame(iso_vr), two_mu_control_gap_iso_regions=an_llp_2mu2e_pd.DataFrame(gap_rows), two_mu_control_gap_iso_nominal_data=an_llp_2mu2e_pd.DataFrame(gap_nominal), two_mu_control_gap_iso_vr_data=an_llp_2mu2e_pd.DataFrame(gap_vr), two_mu_data_query_audit=an_llp_2mu2e_pd.DataFrame(query_audit))
    angular_data, angular_regions = an_llp_2mu2e__public_angular_scan(mc, resolved, published_angular, models, matching)
    tables['two_mu_phiL_vr_data'] = angular_data
    tables['two_mu_phiL_vr_regions'] = angular_regions
    tables['two_mu_iso_vr_data_coarsened'], tables['two_mu_tail_binning_audit'] = an_llp_2mu2e__coarsen_isolation_tail(mc, tables['two_mu_iso_vr_data'], models)
    tables.update(an_llp_2mu2e__isolation_choice_tables(mc, tables, iso_A_summaries, iso_A_signals, benchmark))
    an_llp_2mu2e__validate_common_isolation(tables, requests)
    an_llp_2mu2e__validate_split_uncertainties(tables)
    current = next((r for r in nominal_data if r['case'] == 'fixed_A_angle_buffer'))
    an_llp_2mu2e_np.testing.assert_array_equal([current['data_' + r] for r in 'BCD'], [66.0, 17.0, 29.0])
    reference = source / 'tables/final_mass_summary.csv'
    previous = an_llp_2mu2e_pd.read_csv(reference, float_precision='round_trip')
    for row in vr_data:
        if row['case'] != 'fixed_A_angle_buffer':
            continue
        old = previous.loc[previous.plane.eq(row['plane'])].iloc[0]
        an_llp_2mu2e_np.testing.assert_allclose([row[r] for r in 'ABCD'] + [row['pred'], row['pred_error'], row['kappa'], row['kappa_error']], old[list('ABCD') + ['pred', 'pred_error', 'kappa', 'kappa_error']].to_numpy(float), rtol=1e-12, atol=1e-12)
    if before != {str(p): an_llp_2mu2e_common._comparison_hash(p) for p in inputs}:
        raise AssertionError('Notebook 02 source or cache changed during the evidence calculation.')
    tables['two_mu_input_manifest'] = an_llp_2mu2e_pd.DataFrame([an_llp_2mu2e_common.candidate_input_record(p, 'Immutable notebook02 evidence source') for p in inputs])
    tables['two_mu_validation'] = an_llp_2mu2e_pd.DataFrame([dict(check='Fixed-A buffer/no-buffer A moments and MC Z agree exactly', passed=True), dict(check='Current nominal BCD and extended VR counts reproduce notebook02', passed=True), dict(check='All new Data rectangles pass exact current 120-model gates before guarded access', passed=True), dict(check='Regionwise max signal<1 OR valid max S/B<0.1 is applied to VR; old strict flags remain separate', passed=True), dict(check='Nominal Data requests retain the existing strict scope; no new DD rectangle is queried', passed=True), dict(check='No nominal Data A query or inferred A count is constructed', passed=True), dict(check='Main isolation scan moves a_iso=b_iso together; fixed-A control-gap study is separate backup tables', passed=True), dict(check='Low-edge nominal controls remain withheld wherever they overlap protected A', passed=True), dict(check='Common-boundary Data partitions conserve A+B and C+D; each count has Poisson variance', passed=True), dict(check='Isolation-choice evidence uses existing MC only; A-only Asimov diagnostics stay in backup tables', passed=True), dict(check='Nested isolation retention uses intersection sumw2; component peak moments reproduce A-bin difference', passed=True), dict(check='Angular closure reproduces every old public count; rescued VR points use guarded aggregate observations', passed=True), dict(check='Isolation tail pools native bins at 0.75; all native scan points and current WP are retained', passed=True), dict(check='Split ratio components reproduce full kappa variance; low-count flags do not remove observations', passed=True), dict(check='Immutable notebook02 source hashes and original MC provenance remain unchanged', passed=True), dict(check='All 1D baseline projections preserve full 2D moments and keep numeric flows in separate CSV rows', passed=True)])
    with an_llp_2mu2e_plt.rc_context({'font.size': 11, 'axes.titlesize': 12, 'axes.labelsize': 12, 'legend.fontsize': 9, 'figure.dpi': 110, 'axes.spines.top': True, 'axes.spines.right': True}):
        figures, notes = an_llp_2mu2e__figures(tables, benchmark)
    backup = ['two_mu_changed_A_mc_comparison', 'two_mu_fixed_A_vr_closure']
    return dict(figures=figures, tables=tables, notes=notes, metadata=dict(benchmark=benchmark, benchmark_normalization=benchmark_normalization.to_dict('records')[0], baseline='DD M>=150 GeV, 0<=I_EGM<0.5; before isolation/angle A cuts', nominal_Data_A_evaluated=False, nominal_Data_A_inferred=False, source_files_unchanged=True, gate_policy='Per region: finite all-120 max signal<1 OR valid max S/B<0.1; AND across requested ABCD regions', purity_pass_semantics='Unchanged old valid-background relative S/B<0.1 only', nominal_Data_scope='Existing strict-gated B/C/D requests only; OR does not enlarge DD access', all_signal_lifetimes_included=True, original_MC_files_opened=0, original_MC_files_hashed=len(original_records), source_MC_fingerprint=saved['fingerprint'], iso_scan_edges=iso_values, backup_figures=backup, iso_scan_mode='common_boundary_a_iso_equals_b_iso', closure_tail_coarsening=dict(angular_coarsened=False, angular_definition='Fixed phiH=2.6; vary phiL<=2.6', isolation_last_boundary=0.75, native_isolation_scan_rows=36, display_isolation_scan_rows=27, native_counts_preserved=True, scan_count_sum_or_mean=False, physical_overflow_retained=True, choice_made_after_reviewing_existing_VR_scans=True), isolation_choice_values=[0.15, 0.2, 0.25, 0.3], isolation_reference_boundary=0.3, isolation_choice_Asimov_backup_tables=['two_mu_iso_A_diagnostic', 'two_mu_iso_A_signal_diagnostic'], isolation_choice_interpretation='Reference .3 retained; .25 passes current screening and is on an A-only MC diagnostic plateau, not a unique optimum', closure_error_display='Observed point error sigma_A/P; prediction band 1 +/- sigma_P/P; full kappa error retained in CSV', low_count_treatment='Data variance=N; low_count_flag means min(B,C,D)<10 only, no count cut; symmetric first-order errors are not low-count 68% intervals', control_gap_backup_tables=['two_mu_control_gap_iso_regions', 'two_mu_control_gap_iso_nominal_data', 'two_mu_control_gap_iso_vr_data'], figure_roles={name: 'backup' if name in backup else 'evidence' for name, _ in figures}, changed_A_comparison='MC-only; do not infer changed nominal A from already public controls', asimov_interpretation='Backup per-hypothesis MC diagnostic; not a complete ABCD likelihood', **io_meta))

def an_llp_2mu2e__moments(mc, state, spec, models, matching, **identity):
    key = 'nominal' if state == 'DD' else 'intermediate'
    bg = an_llp_2mu2e_buffer_regions(mc['backgrounds'][state, key], **spec)
    sig = {m: an_llp_2mu2e_buffer_regions(mc['signals'][state, key][m], **spec) for m in models}
    ident = dict(identity, plane=state, mass_low=150.0, mass_high=an_llp_2mu2e_np.inf if state == 'DD' else an_llp_2mu2e_VR_HIGH[state], **spec)
    rows, individual = ([], [])
    for region in 'ABCD':
        b, v = (bg[region]['value'], bg[region]['variance'])
        s = an_llp_2mu2e_np.asarray([sig[m][region]['value'] for m in models])
        sv = an_llp_2mu2e_np.asarray([sig[m][region]['variance'] for m in models])
        valid = bool(an_llp_2mu2e_np.isfinite([b, v]).all() and b > 1e-08 and (v >= 0) and an_llp_2mu2e_np.isfinite(s).all() and an_llp_2mu2e_np.isfinite(sv).all() and (s >= 0).all() and (sv >= 0).all())
        worst = int(an_llp_2mu2e_np.argmax(s))
        ratio = s[worst] / b if valid else an_llp_2mu2e_np.nan
        signal_valid = bool(an_llp_2mu2e_np.isfinite(s).all() and an_llp_2mu2e_np.isfinite(sv).all() and (s >= 0).all() and (sv >= 0).all())
        background_valid = bool(an_llp_2mu2e_np.isfinite([b, v]).all() and v >= 0)
        relative = bool(valid and ratio < 0.1)
        absolute = bool(signal_valid and background_valid and (s[worst] < 1.0))
        rows.append(dict(ident, region=region, background=b, var_background=v, background_error=an_llp_2mu2e_np.sqrt(v), neff_background=b * b / v if v > 0 else an_llp_2mu2e_np.nan, signal_max=s[worst], var_signal_max=sv[worst], signal_error=an_llp_2mu2e_np.sqrt(sv[worst]), max_S_B=ratio, worst_sample=models[worst], signal_hypotheses=120, purity_pass=relative, old_strict_pass=relative, absolute_signal_pass=absolute, new_OR_pass=relative or absolute, rescued_by_signal_lt1=absolute and (not relative), all_signal_models_valid=signal_valid, all120_signal_valid=signal_valid, finite_background_moments=background_valid, mc_gate_pass=relative or absolute))
        for i, model in enumerate(models):
            individual.append(dict(ident, sample=model, matching_decay=bool(matching[i]), region=region, S=s[i], var_S=sv[i], S_error=an_llp_2mu2e_np.sqrt(sv[i])))
    stat = an_llp_2mu2e_statistics_from_regions({r: bg[r]['value'] for r in 'ABCD'}, {r: bg[r]['variance'] for r in 'ABCD'})
    s = an_llp_2mu2e_np.asarray([sig[m]['A']['value'] for m in models])[matching]
    summary = dict(ident, **stat, Z_known_median=float(an_llp_2mu2e_np.median(an_llp_2mu2e_asimov_significance(s, stat['A']))), Z_finite_MC_median=float(an_llp_2mu2e_np.median(an_llp_2mu2e_asimov_significance(s, stat['A'], stat['var_A']))))
    summary.update(an_llp_2mu2e__gate_policy(rows))
    for regions in ('ABCD', 'BCD'):
        summary.update({key + '_' + regions: value for key, value in an_llp_2mu2e__gate_policy(rows, regions).items()})
    return (rows, individual, summary)

def an_llp_2mu2e__rectangles(spec):
    return dict(A=(0.0, spec['a_iso'], spec['a_phi'], an_llp_2mu2e_np.inf), B=(spec['b_iso'], an_llp_2mu2e_np.inf, spec['a_phi'], an_llp_2mu2e_np.inf), C=(0.0, spec['a_iso'], -an_llp_2mu2e_np.inf, spec['c_phi']), D=(spec['b_iso'], an_llp_2mu2e_np.inf, -an_llp_2mu2e_np.inf, spec['c_phi']))

def an_llp_2mu2e__key(state, rectangle, low=150.0, high=None):
    return (state, float(low), an_llp_2mu2e_np.inf if state == 'DD' else float(an_llp_2mu2e_VR_HIGH[state] if high is None else high), *map(float, rectangle))

def an_llp_2mu2e__put(lookup, key, value):
    if not an_llp_2mu2e_np.isfinite(value):
        return
    if value < 0 or value != round(value):
        raise AssertionError('Data counts must be nonnegative integers.')
    if key in lookup:
        an_llp_2mu2e_np.testing.assert_allclose(lookup[key], value, rtol=0, atol=1e-08)
    lookup[key] = float(value)

def an_llp_2mu2e__existing_rectangles(mc, data, review):
    lookup = {}
    for row in review.to_dict('records'):
        rects = an_llp_2mu2e__rectangles(row)
        for state in ('DD', *an_llp_2mu2e_VR_HIGH):
            prefix = state + ('_nominal_data_' if state == 'DD' else '_extended_data_')
            for region in 'BCD' if state == 'DD' else 'ABCD':
                an_llp_2mu2e__put(lookup, an_llp_2mu2e__key(state, rects[region]), row[prefix + region])
    for name in ('published_vr_measurements', 'data_mass_closure'):
        frame = data['tables'][name]
        for row in frame.loc[frame.source.eq('DATA') & frame.display_allowed].to_dict('records'):
            if row['plane'] not in an_llp_2mu2e_VR_HIGH:
                continue
            for region, rect in an_llp_2mu2e__rectangles(row).items():
                an_llp_2mu2e__put(lookup, an_llp_2mu2e__key(row['plane'], rect, row['mass_low'], row['mass_high']), row[region])
    for name in ('vr_plane_coarse_cells', 'published_data_bin_masks'):
        for row in data['tables'][name].loc[lambda f: f.display_allowed].to_dict('records'):
            if row['plane'] not in an_llp_2mu2e_VR_HIGH:
                continue
            rect = tuple((row['physical_' + axis] for axis in ('xlow', 'xhigh', 'ylow', 'yhigh')))
            an_llp_2mu2e__put(lookup, an_llp_2mu2e__key(row['plane'], rect, row['mass_low'], row['mass_high']), row['data'])
    return lookup

def an_llp_2mu2e__request_regions(requests, state, spec, regions='ABCD', policy=None):
    for region in regions:
        if state == 'DD' and region == 'A':
            raise AssertionError('Nominal data A must not be requested.')
        key = an_llp_2mu2e__key(state, an_llp_2mu2e__rectangles(spec)[region])
        requests[key] = dict(region=region, spec=dict(spec), gate_pass=True)
        if policy is not None:
            requests[key].update(policy)

def an_llp_2mu2e__resolve_data(mc, requests, known, source, output_dir, *, allow_new_vr_queries=False):
    prior = an_llp_2mu2e_pd.read_csv(source / 'tables/full_data_input_manifest.csv').sort_values('path')
    records = [dict(source='Notebook05 direct-gated controls/VR', path=row['path'], size_bytes=int(row['size_bytes']), sha256=row['sha256']) for row in prior.to_dict('records')]
    paths = [an_llp_2mu2e_Path(row['path']) for row in records]
    if len(records) != 68:
        raise AssertionError('The 68 original data files are required.')
    _an_release_data(records)
    _an_release_verify('two_mu', requests)
    tree = _an_logical_tree('abcd_llp_2mu2e')
    names = {'_read_new_data', '_rectangles', '_key'}
    code = [an_llp_2mu2e_ast.dump(n, include_attributes=False) for n in tree.body if isinstance(n, an_llp_2mu2e_ast.FunctionDef) and n.name in names]
    fingerprint = an_llp_2mu2e_hashlib.sha256(an_llp_2mu2e_json.dumps(dict(data=records, code=code, common=an_llp_2mu2e_common._comparison_hash(an_llp_2mu2e_Path(an_llp_2mu2e_common.__file__)), guard=an_llp_2mu2e_common._comparison_hash(an_llp_2mu2e_Path(an_llp_2mu2e_data02.__file__))), sort_keys=True).encode()).hexdigest()
    cache = output_dir / 'cache' / 'two_mu_data_rectangles.pkl'
    saved = {}
    if cache.is_file():
        with cache.open('rb') as handle:
            saved = an_llp_2mu2e_pickle.load(handle)
        if saved.get('fingerprint') != fingerprint or saved.get('input_records') != records:
            raise AssertionError('The reader/provenance fingerprint of the existing 05 aggregate data cache does not match.')
        if saved.get('source_MC_fingerprint', mc['metadata']['source_fingerprint']) != mc['metadata']['source_fingerprint']:
            raise AssertionError('The MC fingerprint of the 05 aggregate data cache does not match.')
        if saved.get('count_fingerprint') and saved['count_fingerprint'] != an_llp_2mu2e__count_fingerprint(saved['counts']):
            raise AssertionError('The count fingerprint of the 05 aggregate data cache does not match.')
    cached = saved.get('counts', {}) if saved.get('fingerprint') == fingerprint else {}
    previous_cache_keys = set(cached)
    resolved = dict(known)
    prior_controls = {}
    for row in _an_release_reference()['two_mu']['prior_public_DD_controls']:
        edge, region = row['isolation_boundary'], row['region']
        if edge not in (2., 5.) or region not in ('B', 'C', 'D'):
            raise ValueError('Invalid archived nominal control.')
        spec = dict(an_llp_2mu2e_CURRENT, a_iso=edge, b_iso=edge)
        key = an_llp_2mu2e__key('DD', an_llp_2mu2e__rectangles(spec)[region])
        request = requests[key]
        if request['region'] != region or not request['old_strict_pass'] or not request['all_signal_models_valid']:
            raise ValueError('Current strict MC gate rejected an archived nominal control.')
        if key in resolved and resolved[key] != row['count']:
            raise ValueError('Independent published nominal controls disagree.')
        prior_controls[key] = float(row['count'])
    if len(prior_controls) != 6:
        raise ValueError('Expected six distinct published 2mu2e nominal controls.')
    resolved.update(prior_controls)
    resolved.update(cached)
    with an_llp_2mu2e_threadpool_limits(limits=1, user_api='blas'):
        linear_reuse = an_llp_2mu2e__reuse_linear_queries(mc, requests, resolved)
    pending = {key: row for key, row in requests.items() if key not in resolved}
    generations = list(saved.get('generation_history', []))
    if pending:
        if any((key[0] not in an_llp_2mu2e_VR_HIGH or key[1:3] != (150.0, an_llp_2mu2e_VR_HIGH[key[0]]) for key in pending)):
            raise AssertionError('New data integration is restricted to the authorized PP/PD/DP VR masses. Additional DD queries are forbidden.')
        if not allow_new_vr_queries:
            raise AssertionError('A VR rectangle is missing from the approved cache. Run MC/scope preflight and rebuild the count cache: ' + repr(list(pending)))
        if records != [an_llp_2mu2e_common.candidate_input_record(p, 'Notebook05 direct-gated controls/VR') for p in paths]:
            raise AssertionError('The original data provenance does not match before the new VR count.')
        fresh = an_llp_2mu2e__read_new_data(mc['config'], paths, pending)
        cached.update(fresh)
        resolved.update(fresh)
        if records != [an_llp_2mu2e_common.candidate_input_record(p, 'Notebook05 direct-gated controls/VR') for p in paths]:
            raise AssertionError('The original data changed during execution.')
    _an_release_verify('two_mu', requests, resolved)
    if pending or not cache.is_file():
        cached.update({key: resolved[key] for key in requests})
        generations.append(dict(new_DATA_queries=len(pending), repeated_authorized_VR_queries=len(pending), new_scope_queries=0, raw_files_opened=len(paths) if pending else 0, scope='Previously released PP/PD 150–800 and DP 150–400 GeV VR rectangles; no DD query', source_DATA_sha256_verified=bool(pending), query_keys=sorted(pending)))
        cache.parent.mkdir(parents=True, exist_ok=True)
        with cache.open('wb') as handle:
            an_llp_2mu2e_pickle.dump(dict(fingerprint=fingerprint, counts=cached, input_records=records, count_fingerprint=an_llp_2mu2e__count_fingerprint(cached), source_MC_fingerprint=mc['metadata']['source_fingerprint'], reader_fingerprint=fingerprint, generation_history=generations, query_gate_audit=[dict(key=key, region=row['region'], gate_pass=row['gate_pass'], spec=row.get('spec'), **{field: row.get(field) for field in ('old_strict_pass', 'absolute_signal_pass', 'new_OR_pass', 'rescued_by_signal_lt1', 'all_signal_models_valid')}) for key, row in requests.items()], nominal_DATA_scope_expanded=False), handle, an_llp_2mu2e_pickle.HIGHEST_PROTOCOL)
    audit = [dict(plane=key[0], mass_low=key[1], mass_high=key[2], xlow=key[3], xhigh=key[4], ylow=key[5], yhigh=key[6], count=resolved[key], region=row['region'], mc_gate_pass=True, existing_02_observation=key in known, prior05_public_observation=key in prior_controls, new_query=key in pending, existing_05_cache_observation=key in previous_cache_keys, exact_existing_row_space_reuse=key in linear_reuse, nominal_A_evaluated=False, **{field: row.get(field) for field in ('old_strict_pass', 'absolute_signal_pass', 'new_OR_pass', 'rescued_by_signal_lt1', 'all_signal_models_valid')}) for key, row in requests.items()]
    return (resolved, audit, dict(original_DATA_files_opened=len(paths) if pending else 0, original_DATA_files_hashed=len(paths) if pending else 0, new_Data_rectangles=len(pending), reused_02_rectangles=sum((k in known for k in requests)), exact_existing_row_space_reconstructions=len(linear_reuse), reused_05_cache_rectangles=len(previous_cache_keys.intersection(requests)), cached_05_Data_rectangles=len(cached), data_cache_reused=not pending, data_cache_path=str(cache), data_sha256_unchanged=True, original_DATA_rehashed_this_run=bool(pending), original_DATA_provenance='Verified notebook02/05 generation records; warm runs do not read raw DATA', data_cache_generation_history=generations, new_nominal_DATA_queries=0, nominal_DATA_scope_expanded=False, approved_new_VR_query_scope='Previously released PP/PD 150–800 and DP 150–400 GeV VR rectangles', repeated_authorized_VR_queries=len(pending), repeated_query_counts_by_plane={plane: sum(key[0] == plane for key in pending) for plane in an_llp_2mu2e_VR_HIGH}, new_scope_queries=0))

def an_llp_2mu2e__read_new_data(config, paths, pending):
    totals = dict.fromkeys(pending, 0.0)
    for key, row in pending.items():
        state, low, high, xl, xh, yl, yh = key
        if not row['gate_pass'] or (state == 'DD' and (not (xl >= 0.3 or yh <= 2.6))):
            raise AssertionError('This data request violates the MC gate or nominal A protection.')
        if state not in ('DD', *an_llp_2mu2e_VR_HIGH):
            raise AssertionError('An explicit displacement state is required.')
    for index, path in enumerate(paths, 1):
        loaded, payload = an_llp_2mu2e_common._extension_data_payload(path)
        w, v, edges = an_llp_2mu2e_common._comparison_current_cube(payload, path, config)
        for key in pending:
            selected = an_llp_2mu2e_data02._selection(edges, key)
            an_llp_2mu2e_data02._protect_both_nominal_A(edges, selected)
            a, var = (w[selected], v[selected])
            if not an_llp_2mu2e_np.isfinite(a).all() or (a < 0).any() or (not an_llp_2mu2e_np.array_equal(a, an_llp_2mu2e_np.rint(a))) or (not an_llp_2mu2e_np.array_equal(a, var)):
                raise AssertionError('Authorized data must have integer counts equal to sumw2.')
            totals[key] += float(a.sum())
        del loaded, payload, w, v
        an_llp_2mu2e_gc.collect()
        if index % 20 == 0 or index == len(paths):
            print(f'05 2mu2e gated Data {index}/{len(paths)}', flush=True)
    return totals

def an_llp_2mu2e__data_row(resolved, state, spec, gate_pass=True, data_allowed=True):
    regions = 'BCD' if state == 'DD' else 'ABCD'
    keys = {r: an_llp_2mu2e__key(state, an_llp_2mu2e__rectangles(spec)[r]) for r in regions}
    values = {r: resolved.get(k, an_llp_2mu2e_np.nan) if gate_pass and data_allowed else an_llp_2mu2e_np.nan for r, k in keys.items()}
    available = all(an_llp_2mu2e_np.isfinite(list(values.values())))
    result = dict(mass_low=150.0, mass_high=an_llp_2mu2e_np.inf if state == 'DD' else an_llp_2mu2e_VR_HIGH[state], mc_gate_pass=gate_pass, display_allowed=available, nominal_A_protection_pass=data_allowed, nominal_A_evaluated=False, status='NOMINAL_A_PROTECTED' if not data_allowed else 'MC_GATE_FAILED' if not gate_pass else 'AVAILABLE' if available else 'UNAVAILABLE')
    if state == 'DD':
        result.update({'data_' + r: values[r] for r in regions})
        result.update({'var_' + r: values[r] for r in regions})
    else:
        result.update(values)
        result.update({'var_' + r: values[r] for r in regions})
    b, c, d = (values[r] for r in 'BCD')
    pred = b * c / d if available and d > 0 else an_llp_2mu2e_np.nan
    vp = (c / d) ** 2 * b + (b / d) ** 2 * c + (b * c / d ** 2) ** 2 * d if available and d > 0 else an_llp_2mu2e_np.nan
    result.update(pred=pred, pred_error=an_llp_2mu2e_np.sqrt(vp), pred_relative_error=an_llp_2mu2e_np.sqrt(vp) / pred if pred > 0 else an_llp_2mu2e_np.nan)
    result.update(min_control_count=min(b, c, d) if available else an_llp_2mu2e_np.nan, low_count_flag=bool(min(b, c, d) < 10) if available else an_llp_2mu2e_np.nan, low_count_flag_is_selection=False, counting_uncertainty='Poisson variance N with symmetric first-order propagation; not a low-count 68% CI', ratio_status='DEFINED' if pred > 0 else 'UNDEFINED_D_ZERO_OR_P_NONPOSITIVE' if available else 'WITHHELD')
    if state != 'DD':
        a = values['A']
        result.update(kappa=a / pred if pred > 0 else an_llp_2mu2e_np.nan, kappa_error=an_llp_2mu2e_np.sqrt(a / pred ** 2 + a * a * vp / pred ** 4) if pred > 0 else an_llp_2mu2e_np.nan, ratio_obs_error=an_llp_2mu2e_np.sqrt(a) / pred if pred > 0 else an_llp_2mu2e_np.nan)
    return result

def an_llp_2mu2e__reuse_linear_queries(mc, requests, resolved):
    """Recover only requested gated rectangles from exact existing observations."""
    recovered = set()
    groups = {key[:3] for key in requests if key not in resolved}
    for state, low, high in groups:
        plane = mc['backgrounds'][state, 'nominal' if state == 'DD' else 'intermediate']
        x = an_llp_2mu2e_np.repeat(plane['xedges'], len(plane['yedges']) + 1)
        y = an_llp_2mu2e_np.tile(an_llp_2mu2e_np.r_[-an_llp_2mu2e_np.inf, plane['yedges']], len(plane['xedges']))

        def mask(key):
            return (x >= key[3]) & (x < key[4]) & (y >= key[5]) & (y < key[6])
        available = [(key, value) for key, value in resolved.items() if key[:3] == (state, low, high)]
        if not available:
            continue
        matrix = an_llp_2mu2e_np.asarray([mask(key) for key, _ in available], float)
        counts = an_llp_2mu2e_np.asarray([value for _, value in available], float)
        q, r, pivots = an_llp_2mu2e_qr(matrix.T, mode='economic', pivoting=True)
        rank = int(an_llp_2mu2e_np.count_nonzero(an_llp_2mu2e_np.abs(an_llp_2mu2e_np.diag(r)) > 1e-09))
        basis = q[:, :rank]
        responses = an_llp_2mu2e_solve_triangular(r[:rank, :rank].T, counts[pivots[:rank]], lower=True)
        an_llp_2mu2e_np.testing.assert_allclose(matrix @ basis @ responses, counts, rtol=0, atol=1e-06)
        for key in requests:
            if key in resolved or key[:3] != (state, low, high):
                continue
            if state == 'DD' and (not (key[3] >= an_llp_2mu2e_CURRENT['a_iso'] or key[6] <= an_llp_2mu2e_CURRENT['a_phi'])):
                raise AssertionError('Counts overlapping nominal A cannot be reconstructed.')
            target = mask(key).astype(float)
            coefficient = basis.T @ target
            if an_llp_2mu2e_np.max(an_llp_2mu2e_np.abs(target - basis @ coefficient), initial=0.0) >= 1e-08:
                continue
            value = float(coefficient @ responses)
            if value < -1e-06 or not an_llp_2mu2e_np.isclose(value, round(value), rtol=0, atol=1e-06):
                raise AssertionError('Exact linear reconstruction of existing observations must yield nonnegative integers.')
            resolved[key] = float(round(value))
            recovered.add(key)
    return recovered

def an_llp_2mu2e__baseline_table(mc, benchmark):
    rows = []
    for sample, plane in [('Background MC', mc['backgrounds']['DD', 'nominal']), (benchmark, mc['signals']['DD', 'nominal'][benchmark])]:
        for axis, name in ((0, 'mu_iso'), (1, 'abs_dphi')):
            values = plane['values']
            variances = plane['variances']
            counts = values.sum(axis=1 - axis)
            v = variances.sum(axis=1 - axis)
            edges = plane['xedges'] if axis == 0 else plane['yedges']
            bounds = an_llp_2mu2e_np.r_[-an_llp_2mu2e_np.inf, edges, an_llp_2mu2e_np.inf]
            for lo, hi, value, var in zip(bounds[:-1], bounds[1:], counts, v):
                rows.append(dict(sample=sample, variable=name, low=lo, high=hi, value=value, variance=var, error=an_llp_2mu2e_np.sqrt(var), flow=bool(not an_llp_2mu2e_np.isfinite([lo, hi]).all())))
            an_llp_2mu2e_np.testing.assert_allclose([counts.sum(), v.sum()], [values.sum(), variances.sum()], rtol=1e-12, atol=1e-12)
    return an_llp_2mu2e_pd.DataFrame(rows)

def an_llp_2mu2e__figures(tables, benchmark):
    closure_scan_figure, ISO_LABEL, ANGLE_LABEL, style_axes = (_an_get('abcd_llp_scan_plots', 'closure_scan_figure'), _an_get('abcd_llp_scan_plots', 'ISO_LABEL'), _an_get('abcd_llp_scan_plots', 'ANGLE_LABEL'), _an_get('abcd_llp_scan_plots', 'style_axes'))
    figures, notes = ([], {})

    def add(name, fig, question, selection, reading, caution):
        figures.append((name, fig))
        notes[name] = dict(question=question, selection=selection, how_to_read=reading, caution=caution)
    baseline = tables['two_mu_baseline_1d']
    for variable, name, xlabel in [('mu_iso', 'two_mu_baseline_mu_iso', ISO_LABEL), ('abs_dphi', 'two_mu_baseline_abs_dphi', ANGLE_LABEL)]:
        fig, ax = an_llp_2mu2e_plt.subplots(figsize=(8.2, 4.8), layout='constrained')
        for sample, color, label in [('Background MC', an_llp_2mu2e_COLORS['background'], 'Background MC'), (benchmark, an_llp_2mu2e_COLORS['signal'], benchmark)]:
            part = baseline.loc[baseline.variable.eq(variable) & baseline['sample'].eq(sample) & ~baseline.flow]
            edges = an_llp_2mu2e_np.r_[part.low.to_numpy(), part.high.iloc[-1]]
            ax.stairs(part.value, edges, color=color, label=label, linewidth=1.5)
            centers = (part.low + part.high) / 2
            ax.errorbar(centers, part.value, yerr=part.error, fmt='none', ecolor=color, alpha=0.4)
        for value, color, style in [(0.3, '#B32424', '--')] if variable == 'mu_iso' else [(2.4, '#0072B2', '--'), (2.6, '#B32424', ':')]:
            ax.axvline(value, color=color, ls=style, lw=1.3, label=f'{value:g}')
        ax.set(xlabel=xlabel, ylabel='Expected events / stored bin', yscale='log', title='Nominal baseline MC · DD · M ≥ 150 GeV')
        ax.legend(frameon=False)
        add(name, fig, 'What are the nominal baseline distributions and selection boundaries before the A cut?', 'DD, M≥150 GeV, 0≤I_EGM<0.5, before the isolation/angle cuts on A. Use the stored physical weights.', 'Lines show expected events per bin with errors of sqrt(sumw2). Red marks Iμ=.3 or phiH=2.6 and blue marks phiL=2.4.', 'Values are not normalized to variable bin widths. Flow is retained in separate CSV rows, without folding out-of-range tails into the plot.')
    add('two_mu_isolation_choice_evidence', an_llp_2mu2e__isolation_choice_figure(tables['two_mu_isolation_choice_evidence'], benchmark), 'What supports the current .3 boundary over the .15 boundary below the background peak, and what are the limitations?', 'Nominal DD M≥150 GeV, I_EGM<.5. A uses Iμ<t and phiH=2.6, C uses Iμ<t and phiL=2.4. Compare MC only at t=.15/.2/.25/.3.', 'Left: background A yield ±sqrt(sumw2). Center: A signal retention for the actual benchmark relative to .3. Right: maximum C S/B across 120 separate signal hypotheses and the 10% screen.', 'The .15/.2 points fail the existing nominal C relative S/B screen. The OR decision is kept in a separate column, without extending nominal data access. The A-only MC sensitivity plateaus between .25 and .3, so .3 is a retained reference rather than a unique optimum. The A QCD increment from .2 to .25 has N_eff≈3; MC statistics at the peak are low. The Asimov result is a backup CSV diagnostic; nominal data A is not used.')
    reg = tables['two_mu_cases_mc_regions']
    nom = reg.loc[reg.plane.eq('DD')]
    fig, axes = an_llp_2mu2e_plt.subplots(1, 3, figsize=(13.0, 4.2), layout='constrained')
    for i, (case, label, color) in enumerate([('fixed_A_no_buffer', 'No angle buffer', '#0072B2'), ('fixed_A_angle_buffer', 'Angle buffer', '#D55E00')]):
        part = nom.loc[nom.case.eq(case) & nom.region.isin(list('BCD'))].set_index('region').reindex(list('BCD'))
        x = an_llp_2mu2e_np.arange(3) + (i - 0.5) * 0.12
        axes[0].errorbar(x, part.background, yerr=part.background_error, fmt='o', color=color, capsize=2, label=label)
        axes[1].plot(x, part.max_S_B * 100, 'o', color=color)
        axes[2].plot(x, part.neff_background, 'o', color=color)
    for ax, ylabel in zip(axes, ['Background MC events', 'Maximum S/B over 120 models [%]', '$N_{eff}$']):
        ax.set(xticks=an_llp_2mu2e_np.arange(3), xticklabels=list('BCD'), ylabel=ylabel, yscale='log')
    axes[1].axhline(10, color='.5', ls='--')
    axes[0].legend(frameon=False)
    add('two_mu_fixed_A_control_comparison', fig, 'How does adding only an angular buffer change the controls when A is held fixed?', 'Hold A at Iμ<.3 and |dphi|≥2.6; compare upper phi edges of 2.6 and 2.4 for C/D.', 'Compare B/C/D background yields, central contamination and N_eff on the same basis. A yield and MC Z agree exactly.', 'Contamination is the maximum over separate hypotheses. Different hypotheses are never summed. Each region passes the MC gate for max S<1 or valid max S/B<.1. Nominal data access remains restricted to previously released B/C/D. Rebinning cannot increase a small N_eff.')
    f = tables['two_mu_cases_vr_data'].copy()
    f['scan_value'] = f['case'].map({'fixed_A_no_buffer': 0.0, 'fixed_A_angle_buffer': 1.0})
    fig = closure_scan_figure(f, selected=1.0, xlabel='Control definition', title='Fixed A · public extended VR Data')
    for ax in fig.axes:
        ax.set(xticks=[0, 1], xticklabels=['No buffer', 'Angle buffer'], xlim=(-0.3, 1.3))
    add('two_mu_fixed_A_vr_closure', fig, 'How does extended VR closure compare for the two control definitions with the same A?', 'PP/PD 150–800 and DP 150–400 GeV. Hold the A and B boundaries fixed in both cases.', 'Points show A/P with observed error component σA/P. The red band centered on one gives the relative prediction error σP/P. The CSV gives the full κ uncertainty.', 'Backup comparison using shared events, so the points are not independent closure measurements. Symmetric errors use first-order propagation with data Var=N and are not low-N 68% confidence intervals. There is no N>10 cut; the ratio is undefined for D=0 or P=0.')
    summary = tables['two_mu_cases_summary'].loc[lambda f: f.plane.eq('DD')]
    fig, axes = an_llp_2mu2e_plt.subplots(1, 2, figsize=(10.8, 4.2), layout='constrained')
    labels = ['A2.6 / C2.6', 'A2.6 / C2.4', 'A2.4 / C2.4']
    axes[0].errorbar(an_llp_2mu2e_np.arange(3), summary.A, yerr=summary.A_error, fmt='o', color='#0072B2', capsize=3)
    axes[1].plot(an_llp_2mu2e_np.arange(3), summary.Z_known_median, 'o-', label='Known background')
    axes[1].plot(an_llp_2mu2e_np.arange(3), summary.Z_finite_MC_median, 's-', label='Finite MC')
    for ax in axes:
        ax.set(xticks=an_llp_2mu2e_np.arange(3), xticklabels=labels)
    axes[0].set_ylabel('Background MC A events')
    axes[1].set_ylabel('Median per-model MC Asimov Z')
    axes[1].legend(frameon=False)
    add('two_mu_changed_A_mc_comparison', fig, 'How does changing A itself from 2.6 to 2.4 differ from changing the control buffer?', 'Nominal DD MC for three cases. Evaluate each of the 60 matching 2Mu2E signal hypotheses separately.', 'The first two points have identical A selections and agree exactly. The third uses an expanded A selection.', 'MC-only backup. Nominal data A is neither queried nor reconstructed from existing controls. Z is not the final ABCD likelihood.')
    ph = tables['two_mu_phiH_scan']
    ref = ph.loc[an_llp_2mu2e_np.isclose(ph.a_phi, 2.6)].iloc[0]
    fig, axes = an_llp_2mu2e_plt.subplots(1, 2, figsize=(11.0, 4.2), layout='constrained')
    axes[0].errorbar(ph.a_phi, ph.benchmark_A, yerr=an_llp_2mu2e_np.sqrt(ph.benchmark_var_A), fmt='o-', color='#D55E00', capsize=2)
    axes[1].errorbar(ph.a_phi, ph.background_retention, yerr=ph.background_retention_error, fmt='o-', color='#0072B2', capsize=2)
    for ax in axes:
        ax.axvline(2.4, color='#0072B2', ls='--')
        ax.axvline(2.6, color='#B32424', ls=':')
        ax.set_xlabel('Upper edge ' + ANGLE_LABEL)
    axes[0].set_ylabel('Benchmark signal A expected events')
    axes[1].set_ylabel('Background A / background A at 2.6')
    add('two_mu_phiH_acceptance', fig, 'How much signal and background in A does the upper buffer edge φH retain?', 'Nominal DD M≥150, Iμ<.3 and I_EGM<.5. Vary only phiH.', 'The left panel shows the actual benchmark A yield and MC statistical error. The right shows background retention relative to phiH=2.6.', 'First-order retention errors use the intersection sumw2 as covariance. At the reference point the ratio is one with zero propagated error. This is not a confidence interval.')
    for field, name, question, xlabel in [('two_mu_phiL_regions', 'two_mu_phiL_control_evidence', 'How do leakage and MC support depend on the lower buffer edge φL?', 'Lower edge ' + ANGLE_LABEL), ('two_mu_iso_regions', 'two_mu_iso_control_evidence', 'How do the B/C/D contamination and MC statistics change when the common isolation boundary moves?', ISO_LABEL)]:
        frame = tables[field].loc[lambda f: f.plane.eq('DD') & f.region.isin(list('BCD'))]
        if field == 'two_mu_iso_regions':
            frame = frame.loc[frame.scan_value.le(0.75)]
        fig, axes = an_llp_2mu2e_plt.subplots(2, 2, figsize=(11.7, 7.4), layout='constrained')
        for region in ('C', 'D') if field == 'two_mu_phiL_regions' else ('B', 'C', 'D'):
            part = frame.loc[frame.region.eq(region)].sort_values('scan_value')
            color = an_llp_2mu2e_COLORS[region]
            axes[0, 0].errorbar(part.scan_value, part.background, yerr=part.background_error, fmt='o-', color=color, capsize=2, label=region)
            axes[0, 1].errorbar(part.scan_value, part.signal_max, yerr=part.signal_error, fmt='o-', color=color, capsize=2, label=region)
            axes[1, 0].plot(part.scan_value, part.max_S_B * 100, 'o-', color=color, label=region)
            axes[1, 1].plot(part.scan_value, part.neff_background, 'o-', color=color, label=region)
        for ax, ylabel in zip(axes.flat, ['Background MC events', 'Signal at regional argmax [events]', 'Max. S/B [%]', '$N_{eff}$']):
            ax.set(xlabel=xlabel, ylabel=ylabel, yscale='symlog')
            ax.legend(frameon=False)
            ax.axvline(2.4 if field == 'two_mu_phiL_regions' else 0.3, color='#B32424', ls=':')
            if field == 'two_mu_iso_regions':
                ax.set_xscale('log')
                ax.set_xlim(0.045, 0.8)
        axes[1, 0].axhline(10, color='.5', ls='--')
        selection = 'Hold A fixed at Iμ<.3, buffer upper edge phiH=2.6 and I_EGM<.5, and vary only the lower buffer edge phiL.' if field == 'two_mu_phiL_regions' else 'Move the shared boundary between A/C (Iμ<t) and B/D (Iμ≥t). The fixed phiH=2.6, phiL=2.4 and I_EGM<.5 selections introduce no isolation buffer.'
        add(name, fig, question, selection, 'Each point is integrated again at the stored native edge. The signal hypothesis attaining the maximum may change between points.', 'N_eff is the effective number of entries. ' + ('The plot shows common boundaries t≤.75. At the last point B/D integrates the complete Iμ≥.75 tail. Overlapping scan points are neither summed nor averaged. The CSV retains all stored edges.' if field == 'two_mu_iso_regions' else 'Hold the upper buffer edge phiH fixed and move only the lower edge phiL. A/B remain fixed and only C/D change.'))
    iso = tables['two_mu_iso_vr_data_coarsened']
    fig = closure_scan_figure(tables['two_mu_phiL_vr_data'], selected=2.4, xlabel='Lower edge ' + ANGLE_LABEL, title='2μ2e lower angular-edge scan · upper edge 2.6 rad fixed', caution='Nominal A data remain protected.')
    add('two_mu_vr_angular_closure', fig, 'How does closure change as the lower buffer edge φL moves with the A/B angular boundary fixed?', 'Fix Iμ<.3 and phiH=2.6. Display all phiL values .5/1/1.5/2/2.2/2.4/2.6 without merging endpoints. VR observations require regional max S<1 or valid max S/B<.1 across all 120 individual models.', 'Black points show A/P and the observed component σA/P. The red band centered on one gives σP/P. Diamonds and the gray vertical line mark the current phiL=2.4. The CSV retains the full κ uncertainty.', 'Stars below mark actual VR observations newly authorized by the absolute criterion; triangles mark true zero controls. Errors use symmetric first-order propagation with data Var=N and are not low-N 68% intervals. There is no N>10 cut. The low_count_flag is diagnostic only. D=0 or P=0 is not interpolated, and nominal data A is not used.')
    fig = closure_scan_figure(iso, selected=0.3, xlabel=ISO_LABEL, title='2μ2e common isolation scan · angular edges 2.6 / 2.4 rad', xscale='log', xmax=0.75, xlim=(0.045, 0.8), tail_note='Control-isolation tail: Iμ ≥ 0.75 · native scan values retained in CSV.', caution='Nominal A data remain protected.')
    add('two_mu_iso_data_closure', fig, 'How does extended VR closure change as the common boundary moves without an isolation buffer?', 'Show the common boundary between A/C (Iμ<t) and B/D (Iμ≥t) at stored edges from .05 to .75. B/D at the final point include the entire Iμ≥.75 tail. Hold phiH=2.6, phiL=2.4 and I_EGM<.5 fixed. The CSV retains all 36 original rows.', 'Black points show A/P with observed error component σA/P. The red band centered on one shows σP/P. Diamonds and the gray vertical line mark the current t=.3. The x-axis uses the actual values on a log scale. The CSV retains the full κ uncertainty.', 'The new boundary also changes A/C. The tail sums native physical bins without summing or averaging overlapping scan counts. Each region requires max S<1 or valid max S/B<.1; stars below mark newly authorized points. Errors use a symmetric first-order approximation with data Var=N rather than low-N 68% intervals. There is no N>10 cut; low_count_flag is diagnostic. Gate failures and undefined results from true zero counts are distinguished without interpolation. Nominal data access is unchanged.')
    current = tables['two_mu_cases_nominal_data'].loc[lambda f: f['case'].eq('fixed_A_angle_buffer')].iloc[0]
    values = [current['data_' + r] for r in 'BCD'] + [current.pred]
    errors = [an_llp_2mu2e_np.sqrt(current['data_' + r]) for r in 'BCD'] + [current.pred_error]
    fig, ax = an_llp_2mu2e_plt.subplots(figsize=(8.2, 4.5), layout='constrained')
    ax.errorbar(an_llp_2mu2e_np.arange(4), values, yerr=errors, fmt='o', color='#0072B2', capsize=4)
    for i, (v, e) in enumerate(zip(values, errors)):
        ax.annotate(f'{v:.0f} ± {e:.0f}', (i, v + e), xytext=(0, 8), textcoords='offset points', ha='center')
    ax.set(xticks=an_llp_2mu2e_np.arange(4), xticklabels=['Observed B', 'Observed C', 'Observed D', 'Raw $P_A=BC/D$'], ylabel='Events', title='2μ2e · Nominal DD · controls and raw background prediction')
    ax.set_xlim(-0.5, 3.5)
    ax.set_ylim(0, max((v + e for v, e in zip(values, errors))) * 1.35)
    add('two_mu_nominal_controls_and_prediction', fig, 'What are the nominal B/C/D counts and the raw background prediction for A?', 'Current 02 WP (.3,2.6;.3,2.4), nominal DD M≥150 GeV and I_EGM<.5.', 'B/C/D show observed counts ±sqrt(N). The final point shows the BC/D prediction with counting uncertainty.', 'The last point is not observed A. No nonclosure correction, transfer uncertainty or signal subtraction was applied.')
    for _, fig in figures:
        for ax in fig.axes:
            style_axes(ax)
    return (figures, notes)

def an_llp_2mu2e__validate_common_isolation(tables, requests):
    """Check moving disjoint partitions, safe DD requests and Poisson moments."""
    for name in ('two_mu_iso_regions', 'two_mu_iso_nominal_data', 'two_mu_iso_vr_data'):
        frame = tables[name]
        an_llp_2mu2e_np.testing.assert_array_equal(frame.a_iso, frame.scan_value)
        an_llp_2mu2e_np.testing.assert_array_equal(frame.b_iso, frame.scan_value)
        an_llp_2mu2e_np.testing.assert_allclose(frame.a_phi, 2.6, rtol=0, atol=0)
        an_llp_2mu2e_np.testing.assert_allclose(frame.c_phi, 2.4, rtol=0, atol=0)
    nominal = tables['two_mu_iso_nominal_data']
    hidden = nominal.loc[nominal.scan_value.lt(an_llp_2mu2e_CURRENT['a_iso'])]
    if hidden[['data_B', 'data_C', 'data_D', 'pred']].notna().any().any():
        raise AssertionError('Nominal controls with a lower common boundary overlap protected A and cannot be released.')
    for key, row in requests.items():
        if key[0] == 'DD' and (row['region'] == 'A' or not (key[3] >= an_llp_2mu2e_CURRENT['a_iso'] or key[6] <= an_llp_2mu2e_CURRENT['a_phi'])):
            raise AssertionError('A registered data rectangle overlaps nominal A.')
    vr = tables['two_mu_iso_vr_data']
    for state, part in vr.groupby('plane'):
        visible = part.loc[part.display_allowed]
        if not len(visible):
            continue
        for region in 'ABCD':
            an_llp_2mu2e_np.testing.assert_array_equal(visible[region], visible['var_' + region])
        for first, second in (('A', 'B'), ('C', 'D')):
            total = visible[first] + visible[second]
            an_llp_2mu2e_np.testing.assert_array_equal(total, an_llp_2mu2e_np.full(len(total), total.iloc[0]))
    visible = nominal.loc[nominal.display_allowed]
    for region in 'BCD':
        an_llp_2mu2e_np.testing.assert_array_equal(visible['data_' + region], visible['var_' + region])
    if len(visible):
        total = visible.data_C + visible.data_D
        an_llp_2mu2e_np.testing.assert_array_equal(total, an_llp_2mu2e_np.full(len(total), total.iloc[0]))

def an_llp_2mu2e__isolation_choice_tables(mc, tables, summaries, signals, benchmark):
    """Keep cached A moments and auxiliary sensitivity diagnostics separate."""
    summary = an_llp_2mu2e_pd.DataFrame(summaries).copy()
    individual = an_llp_2mu2e_pd.DataFrame(signals).copy()
    regions = tables['two_mu_iso_regions']
    vr = tables['two_mu_iso_vr_data']
    nominal = regions.loc[regions.plane.eq('DD')]
    for index, row in summary.iterrows():
        point = individual.loc[individual.scan_value.eq(row.scan_value)]
        chosen = point.loc[point['sample'].eq(benchmark)].iloc[0]
        control = nominal.loc[nominal.scan_value.eq(row.scan_value) & nominal.region.isin(list('BCD'))]
        c = control.loc[control.region.eq('C')].iloc[0]
        summary.loc[index, 'benchmark_S_A'] = chosen.S
        summary.loc[index, 'benchmark_var_S_A'] = chosen.var_S
        summary.loc[index, 'benchmark_S_A_error'] = chosen.S_error
        summary.loc[index, 'matching_median_S_A'] = point.loc[point.matching_decay, 'S'].median()
        summary.loc[index, 'neff_background_A'] = row.A ** 2 / row.var_A if row.var_A > 0 else an_llp_2mu2e_np.nan
        summary.loc[index, 'nominal_BCD_gate_pass'] = bool(control.new_OR_pass.all())
        summary.loc[index, 'nominal_C_gate_pass'] = bool(c.new_OR_pass)
        summary.loc[index, 'nominal_BCD_old_strict_pass'] = bool(control.purity_pass.all())
        summary.loc[index, 'nominal_C_old_strict_pass'] = bool(c.purity_pass)
        for field in ('background', 'var_background', 'neff_background', 'signal_max', 'max_S_B', 'worst_sample'):
            summary.loc[index, 'C_' + field] = c[field]
        for state in an_llp_2mu2e_VR_HIGH:
            gate = regions.loc[regions.plane.eq(state) & regions.scan_value.eq(row.scan_value)]
            data = vr.loc[vr.plane.eq(state) & vr.scan_value.eq(row.scan_value)].iloc[0]
            summary.loc[index, state + '_mc_gate_pass'] = bool(gate.new_OR_pass.all())
            summary.loc[index, state + '_old_strict_pass'] = bool(gate.purity_pass.all())
            summary.loc[index, state + '_rescued_by_signal_lt1'] = bool(gate.new_OR_pass.all() and (not gate.purity_pass.all()))
            summary.loc[index, state + '_max_S_B'] = gate.max_S_B.max()
            summary.loc[index, state + '_kappa'] = data.kappa
            summary.loc[index, state + '_kappa_error'] = data.kappa_error
        an_llp_2mu2e_np.testing.assert_allclose(row.Z_known_median, an_llp_2mu2e_np.median(an_llp_2mu2e_asimov_significance(point.loc[point.matching_decay, 'S'], row.A)), rtol=1e-12, atol=1e-12)
    for field in ['nominal_BCD_gate_pass', 'nominal_C_gate_pass', *[s + '_mc_gate_pass' for s in an_llp_2mu2e_VR_HIGH]]:
        summary[field] = summary[field].astype(bool)
    summary['all_extended_VR_gate_pass'] = summary[[s + '_mc_gate_pass' for s in an_llp_2mu2e_VR_HIGH]].all(axis=1)
    reference = summary.loc[summary.scan_value.eq(an_llp_2mu2e_CURRENT['a_iso'])].iloc[0]
    for index, row in summary.iterrows():
        overlap = summary.loc[summary.scan_value.eq(min(row.scan_value, an_llp_2mu2e_CURRENT['a_iso']))].iloc[0]
        for prefix, value, variance, denominator, reference_variance, covariance in (('background', row.A, row.var_A, reference.A, reference.var_A, overlap.var_A), ('benchmark', row.benchmark_S_A, row.benchmark_var_S_A, reference.benchmark_S_A, reference.benchmark_var_S_A, overlap.benchmark_var_S_A)):
            ratio = value / denominator
            variance_ratio = (variance + ratio ** 2 * reference_variance - 2 * ratio * covariance) / denominator ** 2
            if variance_ratio < -1e-10:
                raise AssertionError('The nested isolation retention variance is negative.')
            summary.loc[index, prefix + '_retention'] = ratio
            summary.loc[index, prefix + '_retention_error'] = an_llp_2mu2e_np.sqrt(max(0.0, variance_ratio))
    summary['benchmark'] = benchmark
    summary['nominal_Data_A_evaluated'] = False
    summary['diagnostic_role'] = 'MC-only A diagnostic; Asimov columns are backup, not an ABCD likelihood'
    lookup = summary.set_index('scan_value')
    individual['background_A'] = individual.scan_value.map(lookup.A)
    individual['var_background_A'] = individual.scan_value.map(lookup.var_A)
    individual['Z_known'] = an_llp_2mu2e_asimov_significance(individual.S, individual.background_A)
    individual['Z_finite_MC'] = an_llp_2mu2e_asimov_significance(individual.S, individual.background_A, individual.var_background_A)
    individual['diagnostic_role'] = 'Backup per-hypothesis A-only MC Asimov; stored notebook02 normalization'
    peak = []
    plane = mc['backgrounds']['DD', 'nominal']
    for component, moments in sorted(plane['components'].items()):
        component_plane = dict(plane, values=moments['values'], variances=moments['variances'])
        high = an_llp_2mu2e_buffer_regions(component_plane, **dict(an_llp_2mu2e_CURRENT, a_iso=0.25))['A']
        low = an_llp_2mu2e_buffer_regions(component_plane, **dict(an_llp_2mu2e_CURRENT, a_iso=0.2))['A']
        value, variance = (high['value'] - low['value'], high['variance'] - low['variance'])
        peak.append(dict(component=component, plane='DD', mass_low=150.0, mass_high=an_llp_2mu2e_np.inf, iso_low=0.2, iso_high=0.25, phi_low=2.6, phi_high=an_llp_2mu2e_np.inf, background=value, variance=variance, error=an_llp_2mu2e_np.sqrt(max(0.0, variance)), neff=value ** 2 / variance if variance > 0 else an_llp_2mu2e_np.nan, nominal_Data_A_evaluated=False))
    peak = an_llp_2mu2e_pd.DataFrame(peak)
    an_llp_2mu2e_np.testing.assert_allclose(peak[['background', 'variance']].sum().to_numpy(), (lookup.loc[0.25, ['A', 'var_A']] - lookup.loc[0.2, ['A', 'var_A']]).to_numpy(float), rtol=1e-12, atol=1e-12)
    selected = summary.loc[summary.scan_value.isin([0.15, 0.2, 0.25, 0.3])].copy()
    an_llp_2mu2e_np.testing.assert_array_equal(selected.nominal_C_old_strict_pass, [False, False, True, True])
    return dict(two_mu_iso_A_diagnostic=summary, two_mu_iso_A_signal_diagnostic=individual, two_mu_isolation_choice_evidence=selected, two_mu_iso_background_peak_components=peak)

def an_llp_2mu2e__isolation_choice_figure(frame, benchmark):
    """Show A acceptance and the control gate without an Asimov ranking panel."""
    frame = frame.sort_values('scan_value')
    fig, axes = an_llp_2mu2e_plt.subplots(1, 3, figsize=(12.8, 4.4), layout='constrained')
    axes[0].errorbar(frame.scan_value, frame.A, yerr=an_llp_2mu2e_np.sqrt(frame.var_A), fmt='o-', color=an_llp_2mu2e_COLORS['background'], capsize=3)
    axes[0].set(title='Nominal A background MC', ylabel='Expected events')
    axes[0].set_ylim(0, float((frame.A + an_llp_2mu2e_np.sqrt(frame.var_A)).max()) * 1.3)
    axes[0].text(0.03, 0.97, '.20–.25 QCD step: $N_{\\mathrm{eff}}\\simeq3$', transform=axes[0].transAxes, va='top', fontsize=9)
    axes[1].errorbar(frame.scan_value, 100 * frame.benchmark_retention, yerr=100 * frame.benchmark_retention_error, fmt='o-', color=an_llp_2mu2e_COLORS['signal'], capsize=3)
    axes[1].set(title='Benchmark A signal retention', ylabel='Signal A / signal A at 0.30 [%]')
    axes[1].text(0.03, 0.97, benchmark, transform=axes[1].transAxes, va='top', fontsize=8)
    axes[1].margins(y=0.22)
    axes[2].plot(frame.scan_value, 100 * frame.C_max_S_B, '-', color='.5', linewidth=1)
    for allowed, color, label in [(False, '#B32424', 'Fails relative S/B screen'), (True, '#009E73', 'Passes relative S/B screen')]:
        part = frame.loc[frame.nominal_C_old_strict_pass.eq(allowed)]
        axes[2].plot(part.scan_value, 100 * part.C_max_S_B, 'o', color=color, label=label)
    axes[2].axhline(10, color='.4', ls='--', lw=1, label='10% screening threshold')
    axes[2].set(title='Nominal C · 120 signal hypotheses', ylabel='Max. signal / background [%]', ylim=(0, 45))
    axes[2].legend(frameon=False, fontsize=8, loc='upper right')
    for ax in axes:
        ax.axvline(0.3, color='#B32424', ls=':', lw=1)
        ax.set(xlabel=an_llp_2mu2e_ISO_LABEL, xticks=frame.scan_value, xlim=(0.135, 0.315))
        ax.grid(alpha=0.2)
        ax.set_axisbelow(True)
    fig.suptitle('2μ2e · fixed $\\phi_H=2.6$, $\\phi_L=2.4$ · MC isolation evidence', fontsize=12)
    return fig

def an_llp_2mu2e__public_angular_scan(mc, known, published, models, matching):
    """Rebuild the source02 angular presentation solely from its public counts."""
    source = published.loc[published.scan_axis.eq('c_phi') & published.a_iso.eq(an_llp_2mu2e_CURRENT['a_iso']) & published.a_phi.eq(an_llp_2mu2e_CURRENT['a_phi']) & published.b_iso.eq(an_llp_2mu2e_CURRENT['b_iso']) & published.c_phi.le(an_llp_2mu2e_CURRENT['a_phi'])].sort_values(['plane', 'c_phi'])
    if source.duplicated(['plane', 'c_phi']).any() or not len(source):
        raise AssertionError('The released angular scan must have unique boundary points.')
    public_counts = dict(known)
    for original in source.loc[source.display_allowed].to_dict('records'):
        state = original['plane']
        if state not in an_llp_2mu2e_VR_HIGH or original['mass_low'] != 150.0 or original['mass_high'] != an_llp_2mu2e_VR_HIGH[state]:
            raise AssertionError('The released angular source must lie in an authorized PP/PD/DP mass window.')
        for region, rect in an_llp_2mu2e__rectangles(original).items():
            an_llp_2mu2e__put(public_counts, an_llp_2mu2e__key(state, rect), original[region])
    data_rows, gate_rows = ([], [])
    for original in source.to_dict('records'):
        spec = dict(an_llp_2mu2e_CURRENT, c_phi=float(original['c_phi']))
        state = original['plane']
        rows, _, _ = an_llp_2mu2e__moments(mc, state, spec, models, matching, scan_axis='c_phi', scan_value=spec['c_phi'])
        gate_rows.extend(rows)
        policy = an_llp_2mu2e__gate_policy(rows)
        passed = policy['new_OR_pass']
        if policy['old_strict_pass'] != bool(original['mc_gate_pass']):
            raise AssertionError('The released source from 02 and the current 120-model relative angular gate differ.')
        row = dict(plane=state, scan_axis='c_phi', scan_value=spec['c_phi'], **spec, **an_llp_2mu2e__policy_data_row(public_counts, state, spec, policy))
        row['observation_source'] = 'Public notebook02 and gated notebook05 aggregate cache; per-query generation provenance retained'
        if passed and (not row['display_allowed']):
            raise AssertionError('Angular observations that pass the OR gate must be present in the approved aggregate cache.')
        if policy['old_strict_pass']:
            fields = list('ABCD') + ['pred', 'pred_error', 'kappa', 'kappa_error']
            an_llp_2mu2e_np.testing.assert_allclose([row[field] for field in fields], [original[field] for field in fields], rtol=1e-12, atol=1e-12)
        data_rows.append(row)
    return (an_llp_2mu2e_pd.DataFrame(data_rows), an_llp_2mu2e_pd.DataFrame(gate_rows))

def an_llp_2mu2e__validate_split_uncertainties(tables):
    """Verify display components and count flags without adding a statistics cut."""
    for name in ('two_mu_cases_nominal_data', 'two_mu_cases_vr_data', 'two_mu_iso_nominal_data', 'two_mu_iso_vr_data', 'two_mu_control_gap_iso_nominal_data', 'two_mu_control_gap_iso_vr_data', 'two_mu_phiL_vr_data'):
        frame = tables[name]
        visible = frame.loc[frame.display_allowed]
        nominal = 'data_B' in visible
        counts = visible[['data_' + r if nominal else r for r in 'BCD']].to_numpy(float)
        if len(visible):
            an_llp_2mu2e_np.testing.assert_array_equal(visible.min_control_count, counts.min(axis=1))
            an_llp_2mu2e_np.testing.assert_array_equal(visible.low_count_flag.astype(bool), counts.min(axis=1) < 10)
        if frame.low_count_flag_is_selection.any():
            raise AssertionError('The low-count flag is diagnostic and cannot select data.')
        for region in 'BCD' if nominal else 'ABCD':
            an_llp_2mu2e_np.testing.assert_array_equal(visible['data_' + region if nominal else region], visible['var_' + region])
        if not nominal:
            good = visible.loc[visible.pred.gt(0)]
            an_llp_2mu2e_np.testing.assert_allclose(good.ratio_obs_error, an_llp_2mu2e_np.sqrt(good.var_A) / good.pred, rtol=1e-12, atol=1e-12)
            an_llp_2mu2e_np.testing.assert_allclose(good.kappa_error ** 2, good.ratio_obs_error ** 2 + good.kappa ** 2 * good.pred_relative_error ** 2, rtol=1e-12, atol=1e-12)
            if visible.loc[~visible.pred.gt(0), 'kappa'].notna().any():
                raise AssertionError('The ratio is undefined for D=0 or P≤0.')

def an_llp_2mu2e__coarsen_isolation_tail(mc, frame, models):
    """Retain the physical I_mu>=.75 tail without combining scan observations."""
    cut = 0.75
    shown = frame.loc[frame.scan_value.le(cut)].copy()
    if len(frame) != 36 or len(shown) != 27 or len(models) != 120:
        raise AssertionError('Expected 36 original rows, 27 display rows and 120 individual signal hypotheses.')
    boundaries = [0.75, 1.0, 2.0, 5.0]
    audit = []
    for state in an_llp_2mu2e_VR_HIGH:
        curve = frame.loc[frame.plane.eq(state)].sort_values('scan_value')
        retained = shown.loc[shown.plane.eq(state)]
        if curve.scan_value.duplicated().any() or len(retained) != 9:
            raise AssertionError('Each state requires unique original boundaries and nine display boundaries.')
        anchor = curve.loc[curve.scan_value.eq(an_llp_2mu2e_CURRENT['a_iso'])]
        an_llp_2mu2e_pd.testing.assert_frame_equal(anchor, retained.loc[retained.scan_value.eq(an_llp_2mu2e_CURRENT['a_iso'])], check_exact=True)
        tail = curve.loc[curve.scan_value.isin(boundaries)].copy()
        if len(tail) != 4 or not tail.display_allowed.all() or (not tail.mc_gate_pass.all()):
            raise AssertionError('Tail counts must be actual released observations that pass the current regional 120-model OR gate.')
        last = tail.iloc[0]
        fields = (*'ABCD', *('var_' + r for r in 'ABCD'), 'pred', 'pred_error', 'kappa', 'kappa_error', 'ratio_obs_error', 'pred_relative_error', 'min_control_count', 'low_count_flag', 'mc_gate_pass', 'display_allowed')
        row = dict(scan_family='isolation', plane=state, mass_low=150.0, mass_high=an_llp_2mu2e_VR_HIGH[state], retained_boundary=cut, physical_tail_low=cut, physical_tail_high=an_llp_2mu2e_np.inf, tail_regions='BD', native_cumulative_boundaries=an_llp_2mu2e_json.dumps(boundaries), removed_internal_boundaries=an_llp_2mu2e_json.dumps(boundaries[1:]), native_point_count=len(curve), display_point_count=len(retained), primary_reference_unchanged=True, scan_count_sum_or_mean=False, original_DATA_queries=0, nominal_DATA_evaluated=False, gate_policy='Each ABCD region: all-120 max signal<1 OR valid max S/B<0.10; old strict flags retained', **{field: last[field] for field in fields})
        row['prediction_relative_error'] = last.pred_relative_error
        for region in 'BD':
            counts = tail[region].to_numpy(float)
            variances = tail['var_' + region].to_numpy(float)
            exclusive = an_llp_2mu2e_np.r_[counts[:-1] - counts[1:], counts[-1]]
            exclusive_variance = an_llp_2mu2e_np.r_[variances[:-1] - variances[1:], variances[-1]]
            if (exclusive < 0).any() or (exclusive_variance < 0).any():
                raise AssertionError('Counts and variances for disjoint physical tails must be nonnegative.')
            an_llp_2mu2e_np.testing.assert_array_equal(exclusive, exclusive_variance)
            an_llp_2mu2e_np.testing.assert_array_equal([exclusive.sum(), exclusive_variance.sum()], [last[region], last['var_' + region]])
            row.update({f'exclusive_counts_{region}': an_llp_2mu2e_json.dumps(exclusive.tolist()), f'pooled_{region}': exclusive.sum(), f'pooled_var_{region}': exclusive_variance.sum()})
        row['selected_angular_total_count'] = sum((last[r] for r in 'ABCD'))
        row['selected_angular_total_variance'] = sum((last['var_' + r] for r in 'ABCD'))
        background = mc['backgrounds'][state, 'intermediate']
        planes = [background] + [mc['signals'][state, 'intermediate'][model] for model in models]
        maximum = 0.0
        for plane in planes:
            edge = int(an_llp_2mu2e_np.flatnonzero(an_llp_2mu2e_np.isclose(plane['xedges'], cut, rtol=0, atol=1e-12))[0])
            start = edge + 1
            pooled = dict(plane, xedges=plane['xedges'][:edge + 1], values=an_llp_2mu2e_np.concatenate((plane['values'][:start], plane['values'][start:].sum(axis=0, keepdims=True)), axis=0), variances=an_llp_2mu2e_np.concatenate((plane['variances'][:start], plane['variances'][start:].sum(axis=0, keepdims=True)), axis=0))
            original = an_llp_2mu2e_buffer_regions(plane, **dict(an_llp_2mu2e_CURRENT, a_iso=cut, b_iso=cut))
            combined = an_llp_2mu2e_buffer_regions(pooled, **dict(an_llp_2mu2e_CURRENT, a_iso=cut, b_iso=cut))
            for region in 'ABCD':
                native = [original[region][field] for field in ('value', 'variance')]
                coarse = [combined[region][field] for field in ('value', 'variance')]
                an_llp_2mu2e_np.testing.assert_allclose(coarse, native, rtol=1e-12, atol=1e-12)
                maximum = max(maximum, float(an_llp_2mu2e_np.max(an_llp_2mu2e_np.abs(an_llp_2mu2e_np.subtract(coarse, native)))))
        row.update(all120_MC_tail_moments_verified=True, MC_tail_max_abs_difference=maximum, MC_source_fingerprint=mc['metadata']['source_fingerprint'])
        audit.append(row)
    return (shown, an_llp_2mu2e_pd.DataFrame(audit))

def an_llp_2mu2e__gate_policy(rows, regions='ABCD'):
    """Keep the old relative diagnostic separate from the regionwise OR rule."""
    selected = [row for row in rows if row['region'] in regions]
    if len(selected) != len(regions):
        raise AssertionError('The MC gate requires all requested regional moments.')
    old = all((row['old_strict_pass'] for row in selected))
    absolute = all((row['absolute_signal_pass'] for row in selected))
    current = all((row['new_OR_pass'] for row in selected))
    return dict(old_strict_pass=old, absolute_signal_pass=absolute, new_OR_pass=current, rescued_by_signal_lt1=current and (not old), all_signal_models_valid=all((row['all_signal_models_valid'] for row in selected)))

def an_llp_2mu2e__policy_data_row(resolved, state, spec, policy, data_allowed=True):
    """Apply OR only within approved VR or the unchanged nominal Data scope."""
    row = an_llp_2mu2e__data_row(resolved, state, spec, policy['new_OR_pass'], data_allowed)
    row.update(policy, OR_rule_applied_to_DATA=state != 'DD', nominal_existing_data_scope=bool(data_allowed) if state == 'DD' else False, nominal_DATA_scope_expanded=False)
    if state == 'DD' and (not data_allowed):
        row['status'] = 'OUTSIDE_EXISTING_NOMINAL_SCOPE; NOMINAL_A_PROTECTED'
    return row

def an_llp_2mu2e__register_angular_requests(mc, known, published, models, matching, requests):
    """Register approved VR angular points before the single guarded read pass."""
    for original in published.loc[published.display_allowed & published.plane.isin(an_llp_2mu2e_VR_HIGH)].to_dict('records'):
        state = original['plane']
        if original['mass_low'] != 150.0 or original['mass_high'] != an_llp_2mu2e_VR_HIGH[state]:
            continue
        for region, bounds in an_llp_2mu2e__rectangles(original).items():
            an_llp_2mu2e__put(known, an_llp_2mu2e__key(state, bounds), original[region])
    source = published.loc[published.scan_axis.eq('c_phi') & published.a_iso.eq(an_llp_2mu2e_CURRENT['a_iso']) & published.a_phi.eq(an_llp_2mu2e_CURRENT['a_phi']) & published.b_iso.eq(an_llp_2mu2e_CURRENT['b_iso']) & published.c_phi.le(an_llp_2mu2e_CURRENT['a_phi'])]
    if len(source) != 21 or source.duplicated(['plane', 'c_phi']).any():
        raise AssertionError('Retain all 21 existing angular boundary points.')
    for original in source.to_dict('records'):
        state = original['plane']
        spec = dict(an_llp_2mu2e_CURRENT, c_phi=float(original['c_phi']))
        if state not in an_llp_2mu2e_VR_HIGH or original['mass_low'] != 150.0 or original['mass_high'] != an_llp_2mu2e_VR_HIGH[state]:
            raise AssertionError('Angular queries must lie in an authorized VR mass range.')
        rows, _, _ = an_llp_2mu2e__moments(mc, state, spec, models, matching)
        policy = an_llp_2mu2e__gate_policy(rows)
        if policy['old_strict_pass'] != bool(original['mc_gate_pass']):
            raise AssertionError('The original angular relative gate differs from the current relative MC gate.')
        if policy['new_OR_pass']:
            an_llp_2mu2e__request_regions(requests, state, spec, policy=policy)

def an_llp_2mu2e__count_fingerprint(counts):
    return an_llp_2mu2e_hashlib.sha256(an_llp_2mu2e_json.dumps([(key, counts[key]) for key in sorted(counts)], sort_keys=True).encode()).hexdigest()
# END AN MODULE: abcd_llp_2mu2e

# BEGIN AN MODULE: abcd_llp_4mu
'Notebook 05 4μ MC with I_mu=0.3 and VR validation with a moving common boundary.'
from pathlib import Path as an_llp_4mu_Path
import hashlib as an_llp_4mu_hashlib
import json as an_llp_4mu_json
import pickle as an_llp_4mu_pickle
import matplotlib.pyplot as an_llp_4mu_plt
import numpy as an_llp_4mu_np
import pandas as an_llp_4mu_pd
from threadpoolctl import threadpool_limits as an_llp_4mu_threadpool_limits
an_llp_4mu_base = _an_module('abcd_an_4mu')
an_llp_4mu_mass = _an_module('abcd_an_4mu_mass')
an_llp_4mu_common = _an_module('abcd_an_common')
an_llp_4mu_ISO_LABEL, an_llp_4mu_ANGLE_LABEL, an_llp_4mu_COMMON_ANGLE_LABEL, an_llp_4mu_style_axes = (_an_get('abcd_llp_scan_plots', 'LEADING_ISO_LABEL'), _an_get('abcd_llp_scan_plots', 'ANGLE_LABEL'), _an_get('abcd_llp_scan_plots', 'COMMON_ANGLE_LABEL'), _an_get('abcd_llp_scan_plots', 'style_axes'))
an_llp_4mu_SPEC = dict(a_iso=0.3, a_phi=2.0, b_iso=0.3, c_phi=2.0)
an_llp_4mu_SOURCE_SPEC = dict(a_iso=0.4, a_phi=2.0, b_iso=0.4, c_phi=2.0)
an_llp_4mu_COMMON_ISO_EDGES = (0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.75, 1.0, 2.0, 5.0)
an_llp_4mu_COMMON_ANGLE_EDGES = (0.5, 1.0, 1.5, 2.0, 2.2, 2.4, 2.6, 2.7, 2.8, 2.9, 3.0, 3.05, 3.1, an_llp_4mu_np.pi)
an_llp_4mu_CASES = {'current': an_llp_4mu_SPEC}
an_llp_4mu_STATES = ('PP', 'PD', 'DP')
an_llp_4mu_REGION_COLORS = dict(A='black', B='#0072B2', C='#D55E00', D='#009E73')
an_llp_4mu_BACKGROUND_COLORS = dict(QCD='#832db6', DY='#b9ac70', TTJets='#3f90da', Diboson='#717581')

def an_llp_4mu__record(path, source):
    return an_llp_4mu_common.candidate_input_record(an_llp_4mu_Path(path), source)

def an_llp_4mu__load_sources(notebook_dir):
    native_path = notebook_dir / '03_4MU_AN_outputs/cache/native_4mu.pkl'
    shared_path = notebook_dir / '03_4MU_AN_outputs/cache/vr_data_4mu.pkl'
    source = notebook_dir / '04_4MU_AN_extended_MJJ_outputs'
    paths = [native_path, shared_path, source / 'manifest.json', source / 'tables/data_bins.csv', source / 'tables/vr_data_yields.csv', source / 'tables/iso_comparison_vr_yields.csv', notebook_dir / 'abcd_an_plots.py']
    if any((not path.is_file() or path.is_symlink() for path in paths)):
        raise AssertionError('Validated output from 04 and a shared cache stored as a regular file are required.')
    records = [an_llp_4mu__record(path, 'Read-only 04/shared-cache source') for path in paths]
    with native_path.open('rb') as handle:
        saved = an_llp_4mu_pickle.load(handle)
    inputs = saved['inputs']
    manifest = an_llp_4mu_json.loads((source / 'manifest.json').read_text())
    metadata = manifest['metadata']
    native_fingerprint = inputs['metadata']['source_fingerprint']
    if metadata['source_fingerprint'] != native_fingerprint or saved['fingerprint'] != native_fingerprint:
        raise AssertionError('The provenance of the 04 output differs from that of the native MC cache.')
    if metadata['spec'] != an_llp_4mu_SOURCE_SPEC or any((tuple(v) != (150.0, 400.0) for v in metadata['primary_windows_actual'].values())):
        raise AssertionError('The fixed .4/2.0 and 150–400 GeV input definition from 04 has changed.')
    an_llp_4mu_base._validate_native(inputs)
    bins = an_llp_4mu_pd.read_csv(source / 'tables/data_bins.csv', float_precision='round_trip')
    bins = bins.loc[bins.mass_slice.eq('intermediate') & bins.mass_low.eq(150.0) & bins.mass_high.eq(400.0)].copy()
    if set(bins.plane) != set(an_llp_4mu_STATES) or not bins.signal_hypotheses.eq(120).all():
        raise AssertionError('The actual 120-model-gated primary display bins from 04 are required.')
    hidden = ~bins.display_allowed.astype(bool)
    if not bins.loc[hidden, ['data', 'var_data']].isna().all().all():
        raise AssertionError('Unreleased 2D data bins must be NaN rather than zero.')
    shown = bins.loc[~hidden]
    an_llp_4mu_np.testing.assert_array_equal(shown.data, shown.var_data)
    frozen = an_llp_4mu_pd.read_csv(source / 'tables/vr_data_yields.csv', float_precision='round_trip')
    frozen = frozen.loc[frozen.scope.str.startswith('intermediate_')]
    for field, value in an_llp_4mu_SOURCE_SPEC.items():
        an_llp_4mu_np.testing.assert_array_equal(frozen[field], an_llp_4mu_np.full(len(frozen), value))
    central = an_llp_4mu_pd.read_csv(source / 'tables/iso_comparison_vr_yields.csv', float_precision='round_trip')
    central = central.loc[central.comparison_case.eq('iso03') & central.comparison_iso.eq(an_llp_4mu_SPEC['a_iso']) & central.scope.str.startswith('intermediate_') & central.mass_low.eq(150.0) & central.mass_high.eq(400.0)].copy()
    if set(central.plane) != set(an_llp_4mu_STATES) or central.plane.duplicated().any():
        raise AssertionError('The released iso03 comparison from 04 must include PP/PD/DP reference points.')
    for field, value in an_llp_4mu_SPEC.items():
        an_llp_4mu_np.testing.assert_array_equal(central[field], an_llp_4mu_np.full(len(central), value))
    return (inputs, shared_path, bins, central, records)

def an_llp_4mu__observations(inputs, notebook_dir, output_dir, shared_path, points, queries, source_bins=None, *, allow_new_vr_queries=False, preflight_only=False):
    for key, row in queries.items():
        if row['plane'] not in an_llp_4mu_STATES or (row['mass_low'], row['mass_high']) != (150.0, 400.0) or (not row['mc_gate_pass']) or (key != an_llp_4mu_mass._primary_key(row)):
            raise AssertionError('Data observations in 05 are restricted to approved MC-gated PP/PD/DP rectangles at 150–400 GeV.')
    _an_release_verify('four_mu', queries)
    approved, approved_records = an_llp_4mu__approved_review_cache(inputs, notebook_dir)
    data_records = approved['input_DATA_records']
    paths = [an_llp_4mu_Path(row['path']) for row in data_records]
    reader = dict(version=1, data=data_records, MC=inputs['metadata']['source_fingerprint'], histogram=inputs['config']['current_hist'], common=_an_4mu_calculation_sha256(), reader=an_llp_4mu_mass._primary_reader_signature())
    shared_fingerprint = an_llp_4mu_hashlib.sha256(an_llp_4mu_json.dumps(reader, sort_keys=True).encode()).hexdigest()
    with shared_path.open('rb') as handle:
        shared = an_llp_4mu_pickle.load(handle)
    if shared.get('fingerprint') != shared_fingerprint:
        raise AssertionError('The shared VR rectangle cache does not match the current input/reader hash.')
    counts = dict(shared['counts'])
    if source_bins is not None:
        for row in source_bins.loc[source_bins.display_allowed].to_dict('records'):
            key = an_llp_4mu_mass._primary_key(row)
            if key in counts and counts[key] != row['data']:
                raise AssertionError('Counts in the existing 04 bins differ from the shared rectangle cache.')
            counts[key] = float(row['data'])
    direct = set(queries) & set(counts)
    fingerprint = an_llp_4mu_hashlib.sha256(an_llp_4mu_json.dumps(dict(reader=reader, version=2), sort_keys=True).encode()).hexdigest()
    cache = output_dir / 'cache/fourmu_iso_extension.pkl'
    if cache.is_symlink():
        raise AssertionError('The small query cache for 05 must be a regular file.')
    local = {}
    generation_queries = 0
    if cache.is_file():
        with cache.open('rb') as handle:
            saved = an_llp_4mu_pickle.load(handle)
        current_cache = saved.get('fingerprint') == fingerprint and saved.get('reader_fingerprint') == shared_fingerprint
        if current_cache:
            local = saved['counts']
            for key, value in local.items():
                if key[0] not in an_llp_4mu_STATES or key[1:3] != (150.0, 400.0) or (not an_llp_4mu_np.isfinite(value)) or (value < 0) or (value != round(value)):
                    raise AssertionError('The 05 union cache may contain only authorized integer VR rectangle counts.')
            counts.update(local)
            generation_queries = int(saved.get('generation_new_DATA_queries', 0))
    reused_06 = set(queries) & set(approved['counts'])
    for key, value in approved['counts'].items():
        if key in counts and counts[key] != value:
            raise AssertionError('The approved 06 observation differs from the existing 05/shared count.')
        counts[key] = value
    prior = set(counts)
    with an_llp_4mu_threadpool_limits(limits=1, user_api='blas'):
        public_sources = an_llp_4mu_mass._reuse_primary_counts(inputs, queries, counts)
    reconstructed = (set(queries) & set(counts)) - prior
    pending = {key: query for key, query in queries.items() if key not in counts}
    checked = 0
    if pending and (not preflight_only):
        if not allow_new_vr_queries:
            raise AssertionError('A VR rectangle is missing from the approved cache. Run MC/scope preflight and rebuild the count cache: ' + repr(list(pending)))
        current_paths, current_records = an_llp_4mu_mass._data_inputs(inputs)
        if current_records != data_records:
            raise AssertionError('Verify that the original data match those used to generate 06 before making new VR queries.')
        paths = current_paths
        print(f'05 4μ boundary/plane validation: new gated rectangles: {len(pending)}; integrate only PP/PD/DP at 150–400 GeV.', flush=True)
        raw, checked = an_llp_4mu_mass._read_primary_rectangles(inputs['config'], paths, pending)
        counts.update(raw)
    if pending and (not preflight_only):
        after = [an_llp_4mu__record(path, 'Direct-MC-gated 4mu VR Data input') for path in paths]
        if after != data_records:
            raise AssertionError('The SHA256 or size of an original data file changed during the 05 data query.')
    for row in public_sources:
        current = an_llp_4mu__record(an_llp_4mu_Path(row['path']), row['source'])
        if any((current[field] != row[field] for field in ('source', 'path', 'size_bytes', 'sha256'))):
            raise AssertionError('The hash or size of a previously released VR source changed during the 05 run.')
    if not an_llp_4mu_mass._test_guards(inputs, an_llp_4mu_SPEC):
        raise AssertionError('Nominal DD data protection validation failed.')
    if approved_records != [an_llp_4mu__record(row['path'], row['source']) for row in approved_records]:
        raise AssertionError('The frozen approved 06 cache changed during observation reuse in 05.')
    requested = {key: counts[key] for key in queries if key in counts}
    if not preflight_only:
        _an_release_verify('four_mu', queries, requested)
    inactive_queries = len(set(local) - set(requested))
    if not preflight_only and (pending or not cache.is_file() or local != requested or (saved.get('fingerprint') != fingerprint)):
        cache.parent.mkdir(parents=True, exist_ok=True)
        with cache.open('wb') as handle:
            an_llp_4mu_pickle.dump(dict(fingerprint=fingerprint, reader_fingerprint=shared_fingerprint, cache_version=2, counts=requested, generation_new_DATA_queries=generation_queries + len(pending)), handle, protocol=an_llp_4mu_pickle.HIGHEST_PROTOCOL)
    rows, release = ([], [])
    for original in points:
        row = dict(original)
        keys = row.pop('_query_keys')
        available = row['mc_gate_pass'] and all((key in counts for key in keys.values()))
        row.update(source='DATA', display_allowed=available, reason='MC_OR_GATE_FAILED' if not row['mc_gate_pass'] else 'EXACT_OR_APPROVED_VR_RECTANGLES' if available else 'PENDING_OR_APPROVED_VR_RECTANGLES', original_data_queried=not preflight_only and any((key in pending for key in keys.values())))
        row.update(an_llp_4mu_mass._statistics({region: counts[key] for region, key in keys.items()}) if available else an_llp_4mu_mass._blank_statistics())
        row['closure_computable'] = bool(available and an_llp_4mu_np.isfinite(row['kappa']) and an_llp_4mu_np.isfinite(row['kappa_error']))
        row['var_pred'] = row['pred_error'] ** 2
        row['var_kappa'] = row['kappa_error'] ** 2
        row['min_control_count'] = min((row[region] for region in 'BCD')) if available else an_llp_4mu_np.nan
        row['low_count_flag'] = bool(row['min_control_count'] < 10) if available else an_llp_4mu_np.nan
        row['zero_control_yield'] = bool(any((row[region] == 0 for region in 'BCD'))) if available else False
        for field in ('ratio_obs_error', 'ratio_prediction_error', 'ratio_total_error', 'prediction_relative_error', 'difference_error'):
            row.setdefault(field, an_llp_4mu_np.nan)
        rows.append(row)
    for key, query in queries.items():
        release.append(dict(query, query_key=repr(key), count=counts.get(key, an_llp_4mu_np.nan), variance=counts.get(key, an_llp_4mu_np.nan), reused_shared_rectangle=key in direct, reused_05_cache=key in local, reused_06_review_cache=key in reused_06, reconstructed_exact_public_row_space=key in reconstructed, original_data_queried=not preflight_only and key in pending))
    return (an_llp_4mu_pd.DataFrame(rows), an_llp_4mu_pd.DataFrame(release), approved_records + data_records + public_sources, dict(cache_path=str(cache), cache_reused=not pending, source_fingerprint=fingerprint, original_DATA_files_opened=len(paths) if pending and (not preflight_only) else 0, original_DATA_files_hashed=len(paths) if pending and (not preflight_only) else 0, new_DATA_queries=len(pending) if not preflight_only else 0, original_data_slices_checked=checked, generation_new_DATA_queries=generation_queries + (len(pending) if not preflight_only else 0), original_MC_files_opened=0, removed_inactive_cache_queries=inactive_queries, reused_shared_queries=len(direct), exact_reconstructed_queries=len(reconstructed), reused_06_review_queries=len(reused_06), preflight_only=preflight_only, pending_query_manifest=list(pending.values()), approved_06_generation=dict(approved['generation']), approved_06_cache_verified=True, raw_DATA_hash_verification='06 generation provenance reused; current original hashes rechecked only for new VR IO', registered_queries=len(queries), nominal_DATA_A_evaluated=False, nominal_DATA_BCD_evaluated=False, protected_region='Entire DD MJJ>=150 GeV, all isolation/angle cells'))

def an_llp_4mu__style(ax):
    an_llp_4mu_style_axes(ax)

def an_llp_4mu_make_four_mu_evidence(notebook_dir, output_dir, *, allow_new_vr_queries=False):
    """Return the current 4μ numerical families with common-boundary scans."""
    four_mu_plane_queries = _an_get('abcd_llp_planes', 'four_mu_plane_queries')
    notebook_dir, output_dir = (an_llp_4mu_Path(notebook_dir).resolve(), an_llp_4mu_Path(output_dir).resolve())
    if output_dir in (notebook_dir / '03_4MU_AN_outputs', notebook_dir / '04_4MU_AN_extended_MJJ_outputs'):
        raise ValueError('Specify a separate output directory for 05.')
    inputs, shared, bins, central, source_records = an_llp_4mu__load_sources(notebook_dir)
    prepared = an_llp_4mu__prepare_current_study(inputs)
    plane_queries = four_mu_plane_queries(inputs)
    prepared['queries'].update(plane_queries)
    data, release, data_records, metadata = an_llp_4mu__observations(inputs, notebook_dir, output_dir, shared, prepared.pop('points'), prepared.pop('queries'), source_bins=bins, allow_new_vr_queries=allow_new_vr_queries)
    tables = prepared['tables']
    tables['four_mu_vr_data'] = data
    tables['four_mu_baseline_vr_yields'] = data.loc[data.scan_axis.eq('baseline')].copy()
    tables['four_mu_iso_vr_data'] = data.loc[data.scan_axis.eq('common_iso')].copy()
    tables['four_mu_angular_vr_data'] = data.loc[data.scan_axis.eq('common_phi')].copy()
    _coarsen_review_scan = _an_get('abcd_signal_yield_safety', '_coarsen_review_scan')
    audits = []
    for family, name in (('angular', 'four_mu_angular_vr_data'), ('isolation', 'four_mu_iso_vr_data')):
        frame = tables[name].loc[lambda f: f.scan_value.le(2.0)] if family == 'isolation' else tables[name]
        tables[name + '_coarsened'], audit = _coarsen_review_scan(frame, family, inputs=inputs)
        audits.append(audit)
    tables['four_mu_tail_binning_audit'] = an_llp_4mu_pd.concat(audits, ignore_index=True)
    tables['four_mu_data_query_audit'] = release
    tables['fourmu_evidence_input_manifest'] = an_llp_4mu_pd.DataFrame(source_records + data_records)
    an_llp_4mu__validate_current_tables(tables, central)
    if [an_llp_4mu__record(an_llp_4mu_Path(row['path']), row['source']) for row in source_records] != source_records:
        raise AssertionError('An existing 03/04 source or shared cache changed during the 05 run.')
    with an_llp_4mu_plt.rc_context({'font.size': 11, 'axes.titlesize': 12, 'axes.labelsize': 12, 'legend.fontsize': 9, 'figure.dpi': 110, 'savefig.dpi': 160, 'figure.max_open_warning': 0}):
        figures, notes = an_llp_4mu__current_figures(tables, prepared['benchmarks'])
    expected = set(an_llp_4mu__NUMERICAL_SUFFIXES)
    for case in an_llp_4mu_CASES:
        prefix = 'four_mu_'
        actual = {name[len(prefix):] for name, _ in figures if name.startswith(prefix)}
        if actual != expected:
            raise AssertionError('The current 4μ numerical figure family has missing or duplicate entries.')
    metadata.update(cases={case: dict(spec) for case, spec in an_llp_4mu_CASES.items()}, iso_scan_edges=an_llp_4mu_COMMON_ISO_EDGES, iso_scan_mode='common_boundary; a_iso=b_iso=t; a_phi=c_phi=2', displayed_isolation_scan_max=0.75, angular_scan_mode='common_boundary; a_phi=c_phi=t; a_iso=b_iso=0.3', angular_scan_edges=an_llp_4mu_COMMON_ANGLE_EDGES, primary_windows={s: (150.0, 400.0) for s in an_llp_4mu_STATES}, benchmarks=prepared['benchmarks'], shared_sources_unchanged=True, original_data_hashes_unchanged=True, native_MC_cache_reused=True, new_native_MC_cache_created=False, signal_models_summed=False, contamination_signal_hypotheses=120, source_04_fingerprint=inputs['metadata']['source_fingerprint'], source_04_primary_spec=dict(an_llp_4mu_SOURCE_SPEC), current_primary_spec=dict(an_llp_4mu_SPEC), baseline_04_regression_passed=True, baseline_04_regression_case='iso03', baseline_reference_source='04 tables/iso_comparison_vr_yields.csv: comparison_case=iso03', data_release_policy='VR only: each ABCD region max_120 S<1 OR valid relative max_120 S/B<0.10; AND all four regions', nominal_OR_diagnostic_only=True, nominal_DATA_release_applied=False, numerical_suffixes=list(an_llp_4mu__NUMERICAL_SUFFIXES), plane_queries_batched=len(plane_queries), background_process_colors=an_llp_4mu_BACKGROUND_COLORS, isolation_axis_label=an_llp_4mu_ISO_LABEL, output_image_format='PNG', closure_source='unweighted Data; variance equals count', uncertainty_display='observation-only sigma_A/P points and prediction band 1 +/- sigma_P/P', total_kappa_error_preserved_in_tables=True, uncertainty_model='first-order delta propagation', control_count_cut_applied=False, low_count_flag_definition='min(B,C,D)<10; diagnostic only', poisson_inference_or_prior_introduced=False)
    metadata.update(regionwise_OR_rule=True, absolute_signal_threshold=1.0, relative_threshold=0.1, purity_pass_columns_keep_old_relative_meaning=True, approved_06_count_source='06_4MU_signal_yield_safety_outputs/cache/iso03_review_VR_counts.pkl', closure_renderer='Read-only frozen06 pure renderer; actual new-OR VR observations and separate status strip', original_DATA_rehashed_this_run=metadata['original_DATA_files_hashed'] > 0, original_DATA_provenance='Frozen06 generation records; original DATA hashes are not rechecked during cache-only consumption', frozen_03_04_06_source_hashes_verified_this_run=True)
    metadata['closure_tail_coarsening'] = dict(angular_last_boundary=3.0, isolation_last_boundary=0.75, native_scan_rows=75, display_scan_rows=60, angular_display_rows=33, isolation_display_rows=27, native_counts_preserved=True, scan_count_sum_or_mean=False, physical_overflow_retained=True, choice_made_after_reviewing_existing_VR_scans=True)
    metadata['figure_roles'] = {name: 'evidence' for name, _ in figures}
    tables['fourmu_evidence_validation'] = an_llp_4mu_pd.DataFrame([dict(check='Current 0.3 baseline reproduces existing 04 iso03 comparison counts and propagated errors', passed=True), dict(check='Frozen 04 primary remains 0.4 and is a read-only source distinct from the current reference', passed=True), dict(check='Both angular and isolation scans move their two boundaries together on exact stored edges', passed=True), dict(check='Common scans preserve the corresponding complementary-region total counts', passed=True), dict(check='Only the current 0.3 reference case is produced', passed=True), dict(check='Every Data query passes the regionwise all-120-model OR gate; nominal DD remains forbidden', passed=True), dict(check='Old relative pass, absolute signal pass and new OR pass are separate in every MC region and summary', passed=True), dict(check='Actual06 OR-approved scan counts and generation provenance are reused without changing frozen06', passed=True), dict(check='Closure tails pool native physical bins at phi3.0 and isolation0.75; 75 original points and primary WP retained', passed=True), dict(check='Low-control-count flags are diagnostic; stored yields and variances are unchanged', passed=True), dict(check='Nominal DD Data ABCD protected and original/shared source hashes unchanged', passed=True), dict(check='Baseline projections preserve flows and nested angular retention uses covariance', passed=True)])
    return dict(figures=figures, notes=notes, tables=tables, metadata=metadata)
an_llp_4mu__NUMERICAL_SUFFIXES = ('baseline_mu_iso', 'baseline_abs_dphi', 'angular_acceptance', 'nominal_control_contamination', 'vr_composition', 'vr_prediction_ratio', 'angular_common_support', 'vr_angular_closure', 'iso_common_support', 'iso_common_closure', 'vr_mass_upper_contamination')

def an_llp_4mu__register_point(points, queries, state, spec, identity, statistics):
    if state not in an_llp_4mu_STATES:
        raise AssertionError('Nominal DD must not register any data points.')
    keys = {}
    passed = bool(statistics['new_OR_pass_ABCD'])
    for region in 'ABCD':
        xl, xh, yl, yh = an_llp_4mu_mass.public_data._bounds(spec, region)
        query = dict(plane=state, mass_low=150.0, mass_high=400.0, physical_xlow=xl, physical_xhigh=xh, physical_ylow=yl, physical_yhigh=yh, mc_gate_pass=True, query_kind=identity['scan_axis'], region=region)
        key = an_llp_4mu_mass._primary_key(query)
        keys[region] = key
        if passed:
            queries[key] = query
    points.append(dict(identity, plane=state, mass_low=150.0, mass_high=400.0, **spec, mc_gate_pass=passed, max_S_B=statistics['max_S_B_ABCD'], old_strict_pass=bool(statistics['old_strict_pass_ABCD']), new_OR_pass=passed, absolute_signal_pass=bool(statistics['absolute_signal_pass_ABCD']), rescued_by_signal_lt1=bool(statistics['rescued_by_signal_lt1_ABCD']), min_sideband_neff_MC=statistics['min_sideband_neff'], signal_hypotheses=120, _query_keys=keys))

def an_llp_4mu__projection_rows(plane, sample, case):
    rows = []
    for axis, variable in ((0, 'mu_iso'), (1, 'abs_dphi')):
        values = plane['values'].sum(axis=1 - axis)
        variances = plane['variances'].sum(axis=1 - axis)
        edges = plane['xedges'] if axis == 0 else plane['yedges']
        bounds = an_llp_4mu_np.r_[-an_llp_4mu_np.inf, edges, an_llp_4mu_np.inf]
        an_llp_4mu_np.testing.assert_allclose([values.sum(), variances.sum()], [plane['values'].sum(), plane['variances'].sum()], rtol=1e-12)
        for low, high, value, variance in zip(bounds[:-1], bounds[1:], values, variances):
            rows.append(dict(case=case, sample=sample, variable=variable, low=low, high=high, value=value, variance=variance, error=an_llp_4mu_np.sqrt(variance), flow=not an_llp_4mu_np.isfinite([low, high]).all()))
    return rows

def an_llp_4mu__prepare_current_study(inputs):
    points, queries, regions, signals, summaries, scan_regions = ([], {}, [], [], [], [])
    projections, acceptance, compositions, upper, upper_regions, benchmarks = ([], [], [], [], [], {})
    planes = {state: an_llp_4mu_base._window_planes(inputs, state, 150.0, an_llp_4mu_np.inf if state == 'DD' else 400.0) for state in (*an_llp_4mu_STATES, 'DD')}
    for case, spec in an_llp_4mu_CASES.items():
        bg, sg = planes['DD']
        _, models, _ = an_llp_4mu__moments(bg, sg, spec, {}, keep_models=True)
        matching_a = [row for row in models if row['matching_decay'] and row['region'] == 'A']
        benchmark = max(matching_a, key=lambda row: row['S'])['sample']
        benchmarks[case] = benchmark
        projections.extend(an_llp_4mu__projection_rows(bg, 'Background MC', case))
        projections.extend(an_llp_4mu__projection_rows(sg[benchmark], benchmark, case))
        for state, (bg, sg) in planes.items():
            identity = dict(case=case, scope='nominal_DD' if state == 'DD' else 'intermediate_' + state, plane=state, mass_low=150.0, mass_high=an_llp_4mu_np.inf if state == 'DD' else 400.0, **spec)
            rows, individual, statistics = an_llp_4mu__moments(bg, sg, spec, identity, keep_models=True)
            regions.extend(rows)
            signals.extend(individual)
            summaries.append(statistics)
            if state in an_llp_4mu_STATES:
                an_llp_4mu__register_point(points, queries, state, spec, dict(case=case, scan_mode='baseline', scan_axis='baseline', scan_value=spec['a_iso']), statistics)
                for component, plane in bg.get('components', {}).items():
                    moments = an_llp_4mu_base.legacy_mc.candidate_regions(plane, spec)
                    for region in 'ABCD':
                        item = moments[region]
                        compositions.append(dict(case=case, plane=state, region=region, component=component, value=item['value'], variance=item['variance']))
            for axis, values in (('common_iso', an_llp_4mu_COMMON_ISO_EDGES), ('common_phi', an_llp_4mu_COMMON_ANGLE_EDGES)):
                for value in values:
                    choice = dict(spec, a_iso=value, b_iso=value) if axis == 'common_iso' else dict(spec, a_phi=value, c_phi=value)
                    identity_scan = dict(identity, **choice, scan_axis=axis, scan_value=value, scan_mode='common_boundary')
                    scanned, _, statistics = an_llp_4mu__moments(bg, sg, choice, identity_scan)
                    scan_regions.extend(scanned)
                    if state in an_llp_4mu_STATES and (axis != 'common_iso' or value <= 2.0):
                        an_llp_4mu__register_point(points, queries, state, choice, dict(case=case, scan_mode=identity_scan['scan_mode'], scan_axis=axis, scan_value=value), statistics)
        bg, sg = planes['DD']
        for angle in bg['yedges']:
            if angle < 0.5:
                continue
            choice = dict(spec, a_phi=float(angle), c_phi=float(angle))
            rows, individual, statistics = an_llp_4mu__moments(bg, sg, choice, {})
            benchmark_region = an_llp_4mu_base.legacy_mc.candidate_regions(sg[benchmark], choice)['A']
            acceptance.append(dict(case=case, scan_value=float(angle), **choice, background=statistics['A'], var_background=statistics['var_A'], benchmark=benchmark, signal=benchmark_region['value'], var_signal=benchmark_region['variance']))
        for state in an_llp_4mu_STATES:
            for high in an_llp_4mu_base.MASS_EDGES[an_llp_4mu_base.MASS_EDGES > 150.0]:
                bg, sg = an_llp_4mu_base._window_planes(inputs, state, 150.0, high)
                identity = dict(case=case, plane=state, mass_low=150.0, mass_high=high, **spec)
                rows, _, statistics = an_llp_4mu__moments(bg, sg, spec, identity)
                upper_regions.extend(rows)
                upper.append(statistics)
    ph = an_llp_4mu_pd.DataFrame(acceptance)
    for case, group in ph.groupby('case'):
        reference = group.loc[an_llp_4mu_np.isclose(group.scan_value, 2.0)].iloc[0]
        for index, row in group.iterrows():
            overlap = group.loc[an_llp_4mu_np.isclose(group.scan_value, max(row.scan_value, 2.0))].iloc[0]
            for field in ('background', 'signal'):
                denominator, ref_var = (reference[field], reference['var_' + field])
                ratio = row[field] / denominator
                variance = (row['var_' + field] + ratio ** 2 * ref_var - 2 * ratio * overlap['var_' + field]) / denominator ** 2
                if variance < -1e-10:
                    raise AssertionError('The nested angular retention variance is negative.')
                ph.loc[index, field + '_retention'] = ratio
                ph.loc[index, field + '_retention_error'] = an_llp_4mu_np.sqrt(max(0.0, variance))
    composition = an_llp_4mu_pd.DataFrame(compositions)
    totals = composition.groupby(['case', 'plane', 'region'])[['value', 'variance']].sum().rename(columns=dict(value='total_background', variance='var_total_background')).reset_index()
    composition = composition.merge(totals, on=['case', 'plane', 'region'], validate='many_to_one')
    composition['fraction'] = composition.value / composition.total_background.where(composition.total_background.ne(0))
    return dict(points=points, queries=queries, benchmarks=benchmarks, tables=dict(four_mu_cases_mc_regions=an_llp_4mu_pd.DataFrame(regions), four_mu_cases_signal_regions=an_llp_4mu_pd.DataFrame(signals), four_mu_cases_summary=an_llp_4mu_pd.DataFrame(summaries), four_mu_baseline_1d=an_llp_4mu_pd.DataFrame(projections), four_mu_scan_mc_regions=an_llp_4mu_pd.DataFrame(scan_regions), four_mu_angular_acceptance=ph, four_mu_vr_composition=composition, four_mu_mass_upper_scan=an_llp_4mu_pd.DataFrame(upper), four_mu_mass_upper_region_gate=an_llp_4mu_pd.DataFrame(upper_regions)))

def an_llp_4mu__validate_current_tables(tables, central):
    fields = list('ABCD') + ['var_' + region for region in 'ABCD'] + ['pred', 'pred_error', 'kappa', 'kappa_error']
    actual = tables['four_mu_baseline_vr_yields'].set_index('plane').loc[list(an_llp_4mu_STATES)]
    expected = central.set_index('plane').loc[list(an_llp_4mu_STATES)]
    an_llp_4mu_np.testing.assert_allclose(actual[fields], expected[fields], rtol=2e-10, atol=1e-12)
    data = tables['four_mu_vr_data']
    if data.plane.eq('DD').any() or not data.loc[~data.display_allowed, list('ABCD')].isna().all().all():
        raise AssertionError('Retain the prohibition on nominal data and the NaN policy for failed gates.')
    if set(data.case) != {'current'}:
        raise AssertionError('Only the current I_mu=0.3 reference is generated for 4μ.')
    an_llp_4mu_np.testing.assert_array_equal(data.mc_gate_pass, data.new_OR_pass)
    for key in ('four_mu_cases_mc_regions', 'four_mu_scan_mc_regions', 'four_mu_mass_upper_region_gate'):
        region = tables[key]
        an_llp_4mu_np.testing.assert_array_equal(region.old_strict_pass, region.purity_pass)
        an_llp_4mu_np.testing.assert_array_equal(region.new_OR_pass, region.old_strict_pass | region.absolute_signal_pass)
        an_llp_4mu_np.testing.assert_array_equal(region.rescued_by_signal_lt1, region.absolute_signal_pass & ~region.old_strict_pass)
    visible = data.loc[data.scan_axis.isin(['common_phi', 'common_iso'])]
    if len(visible) != 75 or not visible.display_allowed.all() or (not visible.new_OR_pass.all()):
        raise AssertionError('The new OR criterion requires 75 actual VR scan observations.')
    if visible.rescued_by_signal_lt1.sum() != 17 or visible.zero_control_yield.sum() != 9:
        raise AssertionError('Retain the 17 additional points authorized in 06 and the nine true zero controls.')
    baseline = tables['four_mu_baseline_vr_yields']
    for field, value in an_llp_4mu_SPEC.items():
        an_llp_4mu_np.testing.assert_array_equal(baseline[field], an_llp_4mu_np.full(len(baseline), value))
    shown = data.loc[data.display_allowed]
    an_llp_4mu_np.testing.assert_array_equal(shown.min_control_count, shown[list('BCD')].min(axis=1))
    an_llp_4mu_np.testing.assert_array_equal(shown.low_count_flag.astype(bool), shown.min_control_count.lt(10))
    common = tables['four_mu_iso_vr_data']
    an_llp_4mu_np.testing.assert_array_equal(common.a_iso, common.b_iso)
    an_llp_4mu_np.testing.assert_array_equal(common.a_phi, an_llp_4mu_np.full(len(common), 2.0))
    an_llp_4mu_np.testing.assert_array_equal(common.c_phi, an_llp_4mu_np.full(len(common), 2.0))
    for state in an_llp_4mu_STATES:
        left = common.loc[common.plane.eq(state)].sort_values('scan_value')
        released = left.loc[left.display_allowed]
        for first, second in (('A', 'B'), ('C', 'D')):
            total = released[first] + released[second]
            an_llp_4mu_np.testing.assert_array_equal(total, an_llp_4mu_np.full(len(total), total.iloc[0]))
    angular = tables['four_mu_angular_vr_data']
    an_llp_4mu_np.testing.assert_array_equal(angular.a_phi, angular.c_phi)
    an_llp_4mu_np.testing.assert_array_equal(angular.a_iso, an_llp_4mu_np.full(len(angular), an_llp_4mu_SPEC['a_iso']))
    an_llp_4mu_np.testing.assert_array_equal(angular.b_iso, an_llp_4mu_np.full(len(angular), an_llp_4mu_SPEC['b_iso']))
    for _, group in angular.loc[angular.display_allowed].groupby('plane'):
        for first, second in (('A', 'C'), ('B', 'D')):
            total = group[first] + group[second]
            an_llp_4mu_np.testing.assert_array_equal(total, an_llp_4mu_np.full(len(total), total.iloc[0]))

def an_llp_4mu__baseline_figure(frame, benchmark, spec, variable):
    fig, ax = an_llp_4mu_plt.subplots(figsize=(8.2, 4.8), layout='constrained')
    for sample, color in (('Background MC', '#0072B2'), (benchmark, '#D55E00')):
        rows = frame.loc[frame.variable.eq(variable) & frame['sample'].eq(sample) & ~frame.flow]
        edges = an_llp_4mu_np.r_[rows.low.to_numpy(), rows.high.iloc[-1]]
        ax.stairs(rows.value, edges, color=color, lw=1.5, label=sample)
        ax.errorbar((rows.low + rows.high) / 2, rows.value, yerr=rows.error, fmt='none', ecolor=color, alpha=0.4)
    edge = spec['a_iso'] if variable == 'mu_iso' else spec['a_phi']
    ax.axvline(edge, color='#B32424', ls=':', lw=1.3, label=f'Boundary {edge:g}')
    ax.set(xlabel=an_llp_4mu_ISO_LABEL if variable == 'mu_iso' else an_llp_4mu_ANGLE_LABEL, ylabel='Expected events / stored bin', yscale='log', title='4μ nominal baseline MC · DD · MJJ ≥ 150 GeV')
    ax.legend(frameon=False, fontsize=9)
    an_llp_4mu__style(ax)
    return fig

def an_llp_4mu__contamination_figure(regions):
    fig, axes = an_llp_4mu_plt.subplots(1, 4, figsize=(15.0, 4.5), layout='constrained')
    rows = regions.loc[regions.plane.eq('DD') & regions.region.isin(list('BCD'))].set_index('region').loc[list('BCD')]
    for ax, value, error, label in ((axes[0], rows.background, rows.background_error, 'Background MC events'), (axes[1], rows.signal_max, rows.signal_error, 'Max. signal over 120 models [events]'), (axes[2], rows.max_S_B * 100, rows.max_S_B_error * 100, 'Max. S/B over 120 models [%]'), (axes[3], rows.neff_background, None, 'Background $N_{\\rm eff}$')):
        ax.errorbar(range(3), value, yerr=error, fmt='o', color='#0072B2', capsize=3)
        ax.set(xticks=range(3), xticklabels=list('BCD'), ylabel=label, yscale='log')
        an_llp_4mu__style(ax)
    axes[1].axhline(1.0, color='#16804A', ls='--', lw=1.0, label='Signal <1 criterion')
    rescued = rows.rescued_by_signal_lt1.to_numpy(bool)
    axes[1].plot(an_llp_4mu_np.arange(3)[rescued], rows.signal_max.to_numpy()[rescued], '*', color='#16804A', ms=8, label='Absolute criterion rescues relative failure')
    axes[1].legend(frameon=False, fontsize=8)
    axes[2].axhline(10.0, color='0.45', ls='--', lw=1.0)
    fig.suptitle('4μ nominal DD MC controls · nominal Data ABCD unevaluated', fontsize=12)
    return fig

def an_llp_4mu__composition_figure(frame):
    colors = an_llp_4mu_BACKGROUND_COLORS
    fig, axes = an_llp_4mu_plt.subplots(1, 3, figsize=(12.8, 4.4), layout='constrained', sharey=True)
    for ax, state in zip(axes, an_llp_4mu_STATES):
        rows = frame.loc[frame.plane.eq(state)]
        total = rows.groupby('region').value.sum().reindex(list('ABCD')).to_numpy(float)
        bottom = an_llp_4mu_np.zeros(4)
        for component in colors:
            values = rows.loc[rows.component.eq(component)].set_index('region').value.reindex(list('ABCD'), fill_value=0).to_numpy(float)
            fractions = an_llp_4mu_np.divide(values, total, out=an_llp_4mu_np.full(4, an_llp_4mu_np.nan), where=total != 0)
            ax.bar(range(4), fractions, bottom=bottom, color=colors[component], label=component, width=0.64, edgecolor='white', linewidth=0.5)
            bottom += an_llp_4mu_np.nan_to_num(fractions)
        ax.set(title=f'{state}: 150 ≤ MJJ < 400 GeV', xticks=range(4), xticklabels=list('ABCD'), ylabel='Background MC fraction', ylim=(0, 1.05))
        an_llp_4mu__style(ax)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='outside upper center', ncol=4, frameon=False, fontsize=9)
    return fig

def an_llp_4mu__prediction_ratio_figure(frame):
    prediction_ratio_figure = _an_get('abcd_llp_scan_plots', 'prediction_ratio_figure')
    ordered = frame.set_index('plane').loc[list(an_llp_4mu_STATES)].reset_index()
    return prediction_ratio_figure(ordered, {state: state + '\n150–400 GeV' for state in an_llp_4mu_STATES}, '4μ · extended VR')

def an_llp_4mu__angular_acceptance_figure(frame):
    fig, axes = an_llp_4mu_plt.subplots(1, 2, figsize=(11.0, 4.3), layout='constrained')
    axes[0].errorbar(frame.scan_value, frame.signal, yerr=an_llp_4mu_np.sqrt(frame.var_signal), fmt='o-', color='#D55E00', capsize=2)
    axes[1].errorbar(frame.scan_value, frame.background_retention, yerr=frame.background_retention_error, fmt='o-', color='#0072B2', capsize=2)
    axes[0].set_ylabel('Benchmark signal A events')
    axes[1].set_ylabel('Background A / background A at 2.0')
    for ax in axes:
        ax.set_xlabel(an_llp_4mu_COMMON_ANGLE_LABEL)
        ax.axvline(2.0, color='#B32424', ls=':', lw=1.2)
        an_llp_4mu__style(ax)
    return fig

def an_llp_4mu__support_figure(frame, axis, selected):
    if axis == 'common_iso':
        frame = frame.loc[frame.scan_value.le(0.75)]
    fig, axes = an_llp_4mu_plt.subplots(2, 2, figsize=(11.8, 7.4), layout='constrained')
    for region in 'ABCD':
        rows = frame.loc[frame.plane.eq('DD') & frame.region.eq(region)].sort_values('scan_value')
        color = an_llp_4mu_REGION_COLORS[region]
        for ax, value, error in ((axes[0, 0], rows.background, rows.background_error), (axes[0, 1], rows.signal_max, rows.signal_error), (axes[1, 0], rows.max_S_B * 100, None), (axes[1, 1], rows.neff_background, None)):
            ax.errorbar(rows.scan_value, value, yerr=error, fmt='o-', color=color, capsize=2, ms=4, label=region)
        rescue = rows.rescued_by_signal_lt1.to_numpy(bool)
        axes[0, 1].plot(rows.scan_value.to_numpy()[rescue], rows.signal_max.to_numpy()[rescue], '*', color='#16804A', ms=7)
        failed = ~rows.new_OR_pass.to_numpy(bool)
        axes[0, 1].plot(rows.scan_value.to_numpy()[failed], rows.signal_max.to_numpy()[failed], 'x', color='#D55E00', ms=5)
    labels = ('Background MC events', 'Signal at regional argmax [events]', 'Max. S/B [%]', 'Background $N_{\\rm eff}$')
    xlabel = an_llp_4mu_ISO_LABEL if axis == 'common_iso' else an_llp_4mu_COMMON_ANGLE_LABEL
    for ax, label in zip(axes.flat, labels):
        ax.set(xlabel=xlabel, ylabel=label, yscale='symlog')
        if axis == 'common_iso':
            ax.set_xscale('log')
            ax.set_xlim(right=0.75)
        ax.axvline(selected, color='#B32424', ls=':', lw=1.2)
        ax.legend(frameon=False, fontsize=9)
        an_llp_4mu__style(ax)
    axes[1, 0].axhline(10.0, color='0.45', ls='--', lw=1.0)
    axes[0, 1].axhline(1.0, color='#16804A', ls='--', lw=1.0, label='Absolute signal <1')
    from matplotlib.lines import Line2D
    handles, legend = axes[0, 1].get_legend_handles_labels()
    handles += [Line2D([], [], color='#16804A', marker='*', ls='', label='Absolute rescue'), Line2D([], [], color='#D55E00', marker='x', ls='', label='New OR fails')]
    axes[0, 1].legend(handles=handles, frameon=False, fontsize=8)
    return fig

def an_llp_4mu__mass_upper_figure(frame):
    fig, axes = an_llp_4mu_plt.subplots(1, 3, figsize=(13.0, 4.5), layout='constrained', sharey=True)
    for ax, state in zip(axes, an_llp_4mu_STATES):
        rows = frame.loc[frame.plane.eq(state)].sort_values('mass_high')
        x = an_llp_4mu_np.arange(len(rows))
        strict = rows.old_strict_pass_ABCD.to_numpy(bool)
        passed = rows.new_OR_pass_ABCD.to_numpy(bool)
        rescued = passed & ~strict
        values = rows.max_S_B_ABCD.to_numpy(float) * 100
        ax.plot(x[strict], values[strict], 'o', color='#0072B2', label='Old relative pass')
        ax.plot(x[rescued], values[rescued], '*', color='#16804A', ms=8, label='Allowed by signal <1')
        ax.plot(x[~passed], values[~passed], 'x', color='#D55E00', label='New OR fails')
        undefined = ~an_llp_4mu_np.isfinite(values)
        if undefined.any():
            ax.plot(x[undefined & passed], an_llp_4mu_np.full((undefined & passed).sum(), 0.035), '*', color='#16804A', ms=7, transform=ax.get_xaxis_transform(), label='OR pass; relative undefined')
        selected = an_llp_4mu_np.isclose(rows.mass_high, 400.0)
        ax.plot(x[selected], values[selected], 's', mfc='none', mec='#B32424', ms=11, mew=1.5)
        ax.axhline(10.0, color='0.45', ls='--', lw=1.0)
        ax.set(title=state, xticks=x, xticklabels=[f'{v:g}' if an_llp_4mu_np.isfinite(v) else '∞' for v in rows.mass_high], xlabel='Upper mass edge [GeV]', ylabel='Max. A/B/C/D S/B [%]', yscale='log')
        ax.tick_params(axis='x', rotation=45)
        an_llp_4mu__style(ax)
    axes[0].legend(frameon=False, fontsize=9)
    return fig

def an_llp_4mu__current_figures(tables, benchmarks):
    _review_scan_figure = _an_get('abcd_signal_yield_safety', '_review_scan_figure')
    figures, notes = ([], {})
    for case, spec in an_llp_4mu_CASES.items():
        prefix = 'four_mu_'
        selection = f"Reconstructed 4μ. I_mu is the leading μ-LJ isolation. Subleading μ-LJ isolation is below 0.5. Both displacement boundaries are 2.5. Reference I_mu={spec['a_iso']:g}, common angular boundary 2.0. Nominal MC uses DD MJJ≥150 GeV. The PP/PD/DP VRs require 150≤MJJ<400 GeV. Nominal data A/B/C/D were not queried."
        data_caution = 'Closure uses unweighted data with a counting error of √N_R in each region. MC errors use √sumw2. There is no N>10 selection; min_control_count and the min(B,C,D)<10 low_count_flag are diagnostic. Symmetric errors at small control counts are first-order approximations rather than low-N 68% intervals. No new Poisson model or prior is introduced. In the VR only, all ABCD regions must pass either max_120 S<1 or a valid relative S/B<10%. This central-expectation screen does not bound bias or set a confidence limit. Nominal DD data are not opened.'

        def add(suffix, fig, question, reading, caution):
            name = prefix + suffix
            figures.append((name, fig))
            notes[name] = dict(question=question, selection=selection, how_to_read=reading, caution=caution)
        base1d = tables['four_mu_baseline_1d'].loc[lambda f: f.case.eq(case)]
        reg = tables['four_mu_cases_mc_regions'].loc[lambda f: f.case.eq(case)]
        data = tables['four_mu_baseline_vr_yields'].loc[lambda f: f.case.eq(case)]
        scans = tables['four_mu_scan_mc_regions'].loc[lambda f: f.case.eq(case)]
        add('baseline_mu_iso', an_llp_4mu__baseline_figure(base1d, benchmarks[case], spec, 'mu_iso'), 'What is the nominal MC isolation distribution before the A cut, and where is the current boundary?', 'Each line gives stored-bin yields with their actual weights and sqrt(sumw2) errors. The red line marks the reference isolation boundary.', 'These are yields rather than densities, with flows retained separately in the CSV. Distinct signal hypotheses are not summed.')
        add('baseline_abs_dphi', an_llp_4mu__baseline_figure(base1d, benchmarks[case], spec, 'abs_dphi'), 'What is the distribution of the angle between the two LJs in nominal MC before the A cut?', 'Distributions before the A cut for the background and the matching 4Mu benchmark with the largest nominal A yield. The reference angle is 2.0.', 'The 1D baseline uses MC before the reference A cut, retaining the original weights and flows.')
        add('angular_acceptance', an_llp_4mu__angular_acceptance_figure(tables['four_mu_angular_acceptance'].loc[lambda f: f.case.eq(case)]), 'How much signal and background in A are retained as the common angular boundary moves?', 'Move the common angular boundary in all four regions together. The left panel shows the benchmark A yield and the right shows background retention relative to 2.0, including nested-subset covariance.', 'This MC-only acceptance diagnostic keeps the two boundaries equal at every angle.')
        add('nominal_control_contamination', an_llp_4mu__contamination_figure(reg), 'What background support and maximum signal contamination do nominal B/C/D have?', 'The four panels give background yield ±sqrt(sumw2), maximum S over 120 individual models with its MC error, maximum S/B with propagated error, and N_eff. Separate lines mark S=1 and 10%. Stars mark regions that fail the relative condition and pass the absolute condition.', 'The MC table distinguishes old_strict_pass, absolute_signal_pass and new_OR_pass. Nominal data release requires separate approval. Different models can attain the maxima in different regions.')
        add('vr_composition', an_llp_4mu__composition_figure(tables['four_mu_vr_composition'].loc[lambda f: f.case.eq(case)]), 'What is the PP/PD/DP ABCD background composition at the current boundaries?', 'Compare QCD/DY/TTJets/Diboson fractions with the same MC weights in each region. Colors follow the 2μ2e AN palette. The table records the actual yields and variances.', 'The MC composition alone does not determine data normalization or the nominal transfer correction.')
        add('vr_prediction_ratio', an_llp_4mu__prediction_ratio_figure(data), 'What are observed A and raw BC/D at the reference WP, and what are their separate uncertainties?', 'Top: observed A±σA in black and predicted P±σP in red. Below, black error bars show σA/P only, and the red band shows 1±σP/P.', 'The full κ uncertainty is retained separately in the CSV. ' + data_caution)
        add('angular_common_support', an_llp_4mu__support_figure(scans.loc[scans.scan_axis.eq('common_phi')], 'common_phi', 2.0), 'How does MC support across ABCD change as the common angular boundary moves?', f"Move a_phi=c_phi=t together and hold I_mu={spec['a_iso']:g} fixed. Compare nominal MC ABCD yields, the maximizing signal hypothesis, maximum S/B and N_eff.", 'In the S panel the line at one, green stars and orange crosses mark the absolute threshold, points admitted after failing the relative gate and failures of the new OR gate. This MC diagnostic excludes nominal data. There is no excluded buffer.')
        angular = tables['four_mu_angular_vr_data'].loc[lambda f: f.case.eq(case)]
        add('vr_angular_closure', _review_scan_figure(angular, 'angular'), 'How does VR closure change as the common angular boundary moves?', 'Group the final angular tail as φ≥3.0, retaining the actual cumulative ABCD counts at 3.0 and removing the internal edges 3.05/3.1/π. Points show observation errors and the red band prediction errors. The lower stars and inverted triangles for zeros are retained.', 'The CSV preserves all 42 original points and the plot shows 33. Overlapping scan counts or closure values are neither summed nor averaged. The .3/2.0 reference is retained. ' + data_caution)
        add('iso_common_support', an_llp_4mu__support_figure(scans.loc[scans.scan_axis.eq('common_iso')], 'common_iso', spec['a_iso']), 'How does MC support change when the shared LJ_mu isolation boundary moves to lower or higher stored edges?', 'Move a_iso=b_iso=t together with the common angular boundary fixed at 2.0. The plot shows t≤.75; the final point includes the full I_mu≥.75 control tail. The CSV retains the full native scan.', 'In the S panel the line at one, green stars and orange crosses mark the absolute threshold, points admitted after failing the relative gate and failures of the new OR gate. Only the common isolation boundary moves across the four regions. There is no excluded buffer.')
        iso = tables['four_mu_iso_vr_data'].loc[lambda f: f.case.eq(case)]
        add('iso_common_closure', _review_scan_figure(iso.loc[iso.scan_value.le(2.0)], 'isolation'), 'How does VR closure change when the shared LJ_mu isolation boundary moves in either direction?', f"At a_iso=b_iso=t retain 0.75 as the final boundary and include the full I_mu≥0.75 tail in B/D. Remove the internal boundaries 1 and 2, retaining reference I_mu={spec['a_iso']:g}.", 'Keep the original 33 points and display 27. Neither the cumulative yields nor κ at 0.75/1/2 are summed or averaged. No new data are queried. Retain lower stars, inverted triangles for zeros and separate observation/prediction errors. ' + data_caution)
        add('vr_mass_upper_contamination', an_llp_4mu__mass_upper_figure(tables['four_mu_mass_upper_scan'].loc[lambda f: f.case.eq(case)]), 'How does VR contamination at the current boundaries change as the upper mass bound increases?', 'For each MC-only window show relative S/B and old strict/new OR decisions separately. Circles pass the old relative gate, stars are newly admitted by the absolute gate, and crosses fail the new OR gate. Passing the OR gate with undefined relative S/B is marked below rather than plotted at 0%. The reference upper edge is 400.', 'No new data above 400 are queried. Data closure is not used to select a mass window.')
    return (figures, notes)

def an_llp_4mu__approved_review_cache(inputs, notebook_dir):
    """Use the frozen actual OR-approved VR counts without rehashing raw DATA."""
    path = notebook_dir / '06_4MU_signal_yield_safety_outputs/cache/iso03_review_VR_counts.pkl'
    if not path.is_file() or path.is_symlink():
        raise AssertionError('The approved cache of actual VR counts from 06 is required.')
    record = an_llp_4mu__record(path, 'Frozen06 actual VR-only regionwise-OR-approved count cache')
    with path.open('rb') as handle:
        review = an_llp_4mu_pickle.load(handle)
    if review['MC_fingerprint'] != inputs['metadata']['source_fingerprint'] or review['source_MC_fingerprint'] != review['MC_fingerprint'] or review['spec'] != an_llp_4mu_SPEC:
        raise AssertionError('The approved 06 cache uses a different MC or primary WP definition.')
    if review['reader_fingerprint'] != an_llp_4mu_mass._primary_reader_signature():
        raise AssertionError('The guarded reader implementation for the approved 06 observations differs.')
    body = dict(cache_version=review['cache_version'], policy=review['policy'], MC_fingerprint=review['MC_fingerprint'], reader_fingerprint=review['reader_fingerprint'], input_DATA_records=review['input_DATA_records'], source_records=review['source_records'], query_keys=sorted(review['counts']))
    if an_llp_4mu_hashlib.sha256(an_llp_4mu_json.dumps(body, sort_keys=True).encode()).hexdigest() != review['fingerprint']:
        raise AssertionError('Recorded generation provenance in the approved 06 cache does not match.')
    digest = an_llp_4mu_hashlib.sha256(an_llp_4mu_json.dumps([(key, review['counts'][key]) for key in sorted(review['counts'])], sort_keys=True).encode()).hexdigest()
    if digest != review['count_fingerprint']:
        raise AssertionError('The checksum of actual approved 06 counts does not match.')
    for flag in ('no_DD_queries', 'all120_hypotheses_retained', 'all_lifetimes_retained', 'all_query_guards_passed'):
        if review['metadata'].get(flag) is not True:
            raise AssertionError('A protection requirement is missing from the approved 06 cache: ' + flag)
    if not review['generation']['original_DATA_hashes_unchanged'] or not review['generation']['source_01_05_unchanged']:
        raise AssertionError('Records from 06 generation must verify the original data and protected source hashes.')
    original = review['input_DATA_records']
    _an_release_data(original)
    _an_release_verify('review', review['counts'], review['counts'])
    if len(original) != 68 or len({r['path'] for r in original}) != 68:
        raise AssertionError('Records for the 68 original data files used during 06 generation are required.')
    for row in original:
        if an_llp_4mu_Path(row['path']).parent != an_llp_4mu_Path(inputs['config']['data_dir']) or int(row['size_bytes']) <= 0 or len(row['sha256']) != 64:
            raise AssertionError('Invalid data provenance structure for 06 generation.')
    for key, value in review['counts'].items():
        if key[0] not in an_llp_4mu_STATES or key[1:3] != (150.0, 400.0) or (not an_llp_4mu_np.isfinite(value)) or (value < 0) or (value != round(value)):
            raise AssertionError('Counts from 06 must be integer observations in PP/PD/DP VR rectangles at 150–400.')
    return (review, [record])

def an_llp_4mu__moments(bg, sg, spec, identity, keep_models=False):
    """Keep old relative diagnostics and add an independent regionwise OR decision."""
    rows, individual, statistics = an_llp_4mu_base._evaluate(bg, sg, spec, identity, keep_models=keep_models)
    models = sorted(sg)
    if len(models) != 120:
        raise AssertionError('The OR decision also requires all 120 signal models.')
    masks = an_llp_4mu_np.asarray([an_llp_4mu_base.legacy_mc.candidate_masks(bg, spec)[region] for region in 'ABCD'], float)
    signal = an_llp_4mu_np.einsum('rxy,mxy->mr', masks, an_llp_4mu_np.asarray([sg[name]['values'] for name in models]))
    variance = an_llp_4mu_np.einsum('rxy,mxy->mr', masks, an_llp_4mu_np.asarray([sg[name]['variances'] for name in models]))
    for index, row in enumerate(rows):
        valid = bool(an_llp_4mu_np.isfinite(signal[:, index]).all() and an_llp_4mu_np.isfinite(variance[:, index]).all() and (signal[:, index] >= 0).all() and (variance[:, index] >= 0).all())
        absolute = bool(valid and row['signal_max'] < 1.0)
        strict = bool(row['purity_pass'])
        row.update(old_strict_pass=strict, absolute_signal_pass=absolute, new_OR_pass=strict or absolute, rescued_by_signal_lt1=absolute and (not strict), all_signal_models_valid=valid)
    for label, selected in (('ABCD', rows), ('BCD', rows[1:])):
        old = all((r['old_strict_pass'] for r in selected))
        absolute = all((r['absolute_signal_pass'] for r in selected))
        new = all((r['new_OR_pass'] for r in selected))
        statistics.update({f'old_strict_pass_{label}': old, f'absolute_signal_pass_{label}': absolute, f'new_OR_pass_{label}': new, f'rescued_by_signal_lt1_{label}': new and (not old), f'max_signal_{label}': max((r['signal_max'] for r in selected))})
    statistics.update(old_strict_pass=statistics['old_strict_pass_ABCD'], absolute_signal_pass=statistics['absolute_signal_pass_ABCD'], new_OR_pass=statistics['new_OR_pass_ABCD'], rescued_by_signal_lt1=statistics['rescued_by_signal_lt1_ABCD'])
    for row in individual:
        decision = next((r for r in rows if r['region'] == row['region']))
        row.update(regional_all120_absolute_pass=decision['absolute_signal_pass'], regional_all120_old_strict_pass=decision['old_strict_pass'], regional_all120_new_OR_pass=decision['new_OR_pass'])
    return (rows, individual, statistics)
# END AN MODULE: abcd_llp_4mu

# BEGIN AN MODULE: abcd_llp_nominal_4mu
'''Approved nominal 4μ B/C/D counting for notebook 05. Exclude nominal A.

Integrate only the three fixed DD controls and three previously released PP controls directly with scalar hist.sum. Do not construct arrays of values or variances for the full data cube.
'''
from pathlib import Path as an_llp_nominal_4mu_Path
import ast as an_llp_nominal_4mu_ast
import gc as an_llp_nominal_4mu_gc
import hashlib as an_llp_nominal_4mu_hashlib
import json as an_llp_nominal_4mu_json
import pickle as an_llp_nominal_4mu_pickle
import sys as an_llp_nominal_4mu_sys
import hist as an_llp_nominal_4mu_hist
import numpy as an_llp_nominal_4mu_np
import pandas as an_llp_nominal_4mu_pd
an_llp_nominal_4mu_SIDM_DIR = an_llp_nominal_4mu_Path(__file__).resolve().parents[2]
an_llp_nominal_4mu_FINALIZE_DIR = _an_4mu_reference_dir()
for an_llp_nominal_4mu_folder in (an_llp_nominal_4mu_SIDM_DIR.parent, an_llp_nominal_4mu_Path(__file__).resolve().parent):
    if str(an_llp_nominal_4mu_folder) not in an_llp_nominal_4mu_sys.path:
        an_llp_nominal_4mu_sys.path.insert(0, str(an_llp_nominal_4mu_folder))
an_llp_nominal_4mu_common = _an_module('abcd_an_common')
an_llp_nominal_4mu_SPEC = dict(a_iso=0.3, a_phi=2.0, b_iso=0.3, c_phi=2.0)
an_llp_nominal_4mu_AXES = ('iso0', 'iso1', 'disp0', 'disp1', 'abs_dphi', 'ljlj_mass')
an_llp_nominal_4mu_AUTHORIZATION = 'User 2026-11-05: current 05 nominal 4mu B/C/D yields and background estimate; A remains protected'
an_llp_nominal_4mu_CACHE_NAME = 'four_mu_nominal_controls.pkl'

def an_llp_nominal_4mu_make_nominal_four_mu_evidence(notebook_dir, output_dir, *, four_mu_evidence=None, allow_new_queries=False):
    """Return current-WP controls, prediction and auditable scalar-reader evidence."""
    notebook_dir, output_dir = (an_llp_nominal_4mu_Path(notebook_dir).resolve(), an_llp_nominal_4mu_Path(output_dir).resolve())
    if four_mu_evidence is None:
        four_mu_evidence = _an_nominal_four_mu_evidence(notebook_dir)
    config, data_records, source_records, mc_fingerprint = an_llp_nominal_4mu__scope_configuration(notebook_dir, four_mu_evidence)
    gate, hypotheses, gate_fingerprints = an_llp_nominal_4mu__gate_evidence(notebook_dir, mc_fingerprint, four_mu_evidence)
    hypotheses['BCD_signal_sum'] = hypotheses[['S_B', 'S_C', 'S_D']].sum(axis=1)
    hypotheses['BCD_signal_variance'] = hypotheses[['var_S_B', 'var_S_C', 'var_S_D']].sum(axis=1)
    if not hypotheses.BCD_signal_sum.lt(1.0).all():
        raise AssertionError('The central expected signal in the union of newly approved nominal B/C/D regions must also be below one.')
    queries = an_llp_nominal_4mu__query_records()
    guard_checks = an_llp_nominal_4mu__synthetic_guard_checks(config)
    reader = an_llp_nominal_4mu__reader_fingerprint()
    fingerprint = an_llp_nominal_4mu__digest_object(dict(version=1, spec=an_llp_nominal_4mu_SPEC, authorization=an_llp_nominal_4mu_AUTHORIZATION, config={key: config[key] for key in ('topology', 'current_hist', 'expected_current_channel', 'partner_iso_low', 'partner_iso_high')}, input_DATA_records=data_records, MC_fingerprint=mc_fingerprint, gate_fingerprints=gate_fingerprints, reader_fingerprint=reader, queries=queries))
    cache = output_dir / 'cache' / an_llp_nominal_4mu_CACHE_NAME
    if cache.is_symlink():
        raise AssertionError('The nominal control cache must be a regular file.')
    generation = None
    fresh = False
    if cache.is_file():
        with cache.open('rb') as handle:
            saved = an_llp_nominal_4mu_pickle.load(handle)
        if saved.get('fingerprint') != fingerprint or saved.get('reader_fingerprint') != reader or saved.get('input_DATA_records') != data_records or (saved.get('MC_fingerprint') != mc_fingerprint):
            raise AssertionError('Input/MC/reader provenance in the nominal control cache does not match.')
        counts, generation = (saved['counts'], saved['generation'])
        if saved.get('count_fingerprint') != an_llp_nominal_4mu__digest_object(counts):
            raise AssertionError('The count checksum in the nominal control cache does not match.')
        an_llp_nominal_4mu__validate_counts(counts)
        if an_llp_nominal_4mu__digest_object(counts) != _an_release_reference()['nominal']['count_sha256']:
            raise ValueError('Cached nominal or public PP counts differ from the reviewed counts.')
    else:
        if not allow_new_queries:
            raise AssertionError('The approved nominal B/C/D aggregate cache is missing. Run explicit cache generation first.')
        paths = [an_llp_nominal_4mu_Path(row['path']) for row in data_records]
        current = [an_llp_nominal_4mu_common.candidate_input_record(path, row['source']) for path, row in zip(paths, data_records)]
        if current != data_records:
            raise AssertionError('The existing provenance of the 68 data files does not match before nominal B/C/D generation.')
        counts, selected_scalars = an_llp_nominal_4mu__read_controls(config, paths, queries)
        an_llp_nominal_4mu__validate_counts(counts)
        if an_llp_nominal_4mu__digest_object(counts) != _an_release_reference()['nominal']['count_sha256']:
            raise ValueError('Nominal B/C/D or the public PP controls differ from the reviewed counts.')
        after = [an_llp_nominal_4mu_common.candidate_input_record(path, row['source']) for path, row in zip(paths, data_records)]
        if after != data_records:
            raise AssertionError('A data file changed during nominal B/C/D generation.')
        generation = dict(authorization=an_llp_nominal_4mu_AUTHORIZATION, original_DATA_files_opened=len(paths), new_nominal_DATA_queries=0, repeated_authorized_nominal_DATA_queries=3, new_scope_queries=0, public_PP_validation_queries=3, selected_scalar_sums=selected_scalars, original_DATA_hashes_unchanged=True, nominal_A_evaluated=False, nominal_A_inferred=False, full_DATA_cube_values_accessed=False, no_extra_DD_windows=True, queries=queries, MC_fingerprint=mc_fingerprint, all120_signal_hypotheses_valid=True, reader_fingerprint=reader)
        cache.parent.mkdir(parents=True, exist_ok=True)
        with cache.open('wb') as handle:
            an_llp_nominal_4mu_pickle.dump(dict(fingerprint=fingerprint, reader_fingerprint=reader, MC_fingerprint=mc_fingerprint, count_fingerprint=an_llp_nominal_4mu__digest_object(counts), input_DATA_records=data_records, counts=counts, generation=generation), handle, protocol=an_llp_nominal_4mu_pickle.HIGHEST_PROTOCOL)
        fresh = True
    controls, audit = ([], [])
    for query in queries:
        item = counts[query['id']]
        row = dict(query, source='DATA', data=item['value'], variance=item['variance'], error=an_llp_nominal_4mu_np.sqrt(item['variance']), observed=True, zero_is_mask_placeholder=False, observation_status='MEASURED_ZERO' if item['value'] == 0 else 'MEASURED_NONZERO', nominal_A_evaluated=False, scalar_hist_sum_before_value_access=True, original_data_queried=fresh, generation_files=len(data_records))
        audit.append(row)
        if query['plane'] == 'DD':
            evidence = gate.loc[gate.region.eq(query['region'])].iloc[0]
            row.update(signal_max=evidence.signal_max, signal_error=evidence.signal_error, background_MC=evidence.background, max_S_B=evidence.max_S_B, old_strict_pass=bool(evidence.old_strict_pass), absolute_signal_pass=bool(evidence.absolute_signal_pass), new_OR_pass=bool(evidence.new_OR_pass), signal_hypotheses=120, a_iso=0.3, a_phi=2.0, b_iso=0.3, c_phi=2.0, partner_iso_low=0.0, partner_iso_high=0.5)
            controls.append(row)
    controls = an_llp_nominal_4mu_pd.DataFrame(controls)
    prediction = an_llp_nominal_4mu_pd.DataFrame([an_llp_nominal_4mu__prediction_row(controls)])
    checks = guard_checks + [dict(check='All 120 hypotheses pass nominal B/C/D absolute central-yield gates', passed=True), dict(check='Exactly three current-WP nominal controls and three public PP regression controls are measured', passed=True), dict(check='All counts are nonnegative integer Data with variance equal to yield', passed=True), dict(check='Public PP B/C/D reproduce 346/31/33 exactly with the same scalar reader', passed=True), dict(check='Zero controls are measured values, never placeholders for blinded or unqueried bins', passed=True), dict(check='Nominal A never selected, projected, read as a value, or reconstructed', passed=True), dict(check='The scalar cache retains input, MC, gate, count and guarded-reader provenance', passed=True)]
    checks.append(dict(check='The disjoint new nominal B/C/D union is below one central signal event for every tested hypothesis', passed=True))
    worst = hypotheses.loc[hypotheses.BCD_signal_sum.idxmax()]
    return dict(figures=[], tables=dict(four_mu_nominal_data_controls=controls, four_mu_nominal_background_prediction=prediction, four_mu_nominal_data_query_audit=an_llp_nominal_4mu_pd.DataFrame(audit), four_mu_nominal_data_inputs=an_llp_nominal_4mu_pd.DataFrame(data_records), four_mu_nominal_data_MC_gate=gate, four_mu_nominal_control_signal_union=hypotheses, four_mu_nominal_data_validation=an_llp_nominal_4mu_pd.DataFrame(checks)), metadata=dict(authorization=an_llp_nominal_4mu_AUTHORIZATION, spec=an_llp_nominal_4mu_SPEC, nominal_mass_window=[150.0, 'infinity'], partner_isolation=[0.0, 0.5], nominal_DATA_BCD_evaluated=True, nominal_DATA_A_evaluated=False, nominal_DATA_A_inferred=False, nominal_DATA_scope='DD B/C/D only, current WP; no mass or boundary scan', raw_reader='Fixed exact 6D histogram slices reduced to WeightedSum before scalar value access', full_DATA_cube_values_accessed=False, original_MC_files_opened=0, original_DATA_files_opened=len(data_records) if fresh else 0, original_DATA_files_hashed=2 * len(data_records) if fresh else 0, new_nominal_DATA_queries=0, repeated_authorized_nominal_DATA_queries=3 if fresh else 0, new_scope_queries=0, public_PP_validation_queries=3 if fresh else 0, cache_path=str(cache), cache_reused=not fresh, fingerprint=fingerprint, MC_fingerprint=mc_fingerprint, reader_fingerprint=reader, source_records=source_records, generation=generation, signal_hypotheses=120, all_lifetimes_retained=True, nominal_BCD_signal_union_max=float(worst.BCD_signal_sum), nominal_BCD_signal_union_error=float(an_llp_nominal_4mu_np.sqrt(worst.BCD_signal_variance)), nominal_BCD_signal_union_worst_sample=worst['sample'], nominal_BCD_union_is_not_cumulative_with_previous_VR_exposure=True, Data_uncertainty='Variance=N, symmetric sqrt(N) counting diagnostic; not a Poisson confidence interval', prediction_method='Raw B*C/D with first-order independent counting variance; no correction, fit or limit'))

def an_llp_nominal_4mu__digest_object(value):
    return an_llp_nominal_4mu_hashlib.sha256(an_llp_nominal_4mu_json.dumps(value, sort_keys=True, default=str).encode()).hexdigest()

def _an_nominal_four_mu_evidence(notebook_dir):
    inputs, *_ = an_llp_4mu__load_sources(notebook_dir)
    tables = an_llp_4mu__prepare_current_study(inputs)['tables']
    return dict(tables=tables, metadata=dict(source_04_fingerprint=inputs['metadata']['source_fingerprint']))


def an_llp_nominal_4mu__scope_configuration(notebook_dir, four_mu_evidence=None):
    final = an_llp_nominal_4mu_FINALIZE_DIR / '04_4mu_VR2_summary_outputs'
    config = _an_4mu_settings()
    expected = ('4mu', 'abcd6d_4mu', 'abcd6d_inclusive_4mu_dxySpread_cosAlpha_mu_veto_eHEM', 0.0, 0.5)
    if tuple((config[key] for key in ('topology', 'current_hist', 'expected_current_channel', 'partner_iso_low', 'partner_iso_high'))) != expected:
        raise AssertionError('The existing 4μ topology, channel or partner isolation configuration differs.')
    prior = an_llp_nominal_4mu_pd.read_csv(final / 'input_manifest.csv').loc[lambda f: f.source.eq('DATA selected VR candidates')]
    prior = prior.copy()
    prior['path'] = prior.path.map(lambda value: str(_an_01_production_path(value)))
    records = prior[['source', 'path', 'size_bytes', 'sha256']].sort_values('path').to_dict('records')
    _an_release_data(records)
    paths = sorted(an_llp_nominal_4mu_Path(config['data_dir']).glob('*.coffea'))
    if len(records) != 68 or [str(p) for p in paths] != [r['path'] for r in records]:
        raise AssertionError('Only the same 68 files as in the existing data campaign are permitted.')
    if any((p.is_symlink() for p in paths)):
        raise AssertionError('Data inputs must be regular files.')
    source = notebook_dir / '04_4MU_AN_extended_MJJ_outputs' / 'manifest.json'
    fingerprint = an_llp_nominal_4mu_json.loads(source.read_text())['metadata']['source_fingerprint']
    if four_mu_evidence is None:
        four_mu_evidence = _an_nominal_four_mu_evidence(notebook_dir)
    if four_mu_evidence['metadata']['source_04_fingerprint'] != fingerprint:
        raise AssertionError('The current 05 MC evidence does not match the frozen 04 MC fingerprint.')
    return (config, records, [dict(path=str(p), sha256=an_llp_nominal_4mu_common._comparison_hash(p)) for p in (final / 'manifest.json', final / 'input_manifest.csv', source)], fingerprint)

def an_llp_nominal_4mu__gate_evidence(notebook_dir, mc_fingerprint, four_mu_evidence=None):
    if four_mu_evidence is None:
        four_mu_evidence = _an_nominal_four_mu_evidence(notebook_dir)
    names = ('four_mu_cases_mc_regions', 'four_mu_cases_signal_regions')
    regions, signals = (four_mu_evidence['tables'][name] for name in names)
    gate_fingerprints = {
        name + '.csv': an_llp_nominal_4mu_hashlib.sha256(
            frame.to_csv(index=False, float_format='%.17g').encode()).hexdigest()
        for name, frame in zip(names, (regions, signals))
    }
    regions = regions.loc[regions.case.eq('current') & regions.plane.eq('DD') & regions.region.isin(list('BCD'))].copy()
    signals = signals.loc[signals.case.eq('current') & signals.plane.eq('DD') & signals.region.isin(list('BCD'))].copy()
    if len(regions) != 3 or len(signals) != 360 or (not regions.signal_hypotheses.eq(120).all()):
        raise AssertionError('Each nominal control requires a validated MC gate for the current 120 hypotheses.')
    for frame in (regions, signals):
        for key, value in an_llp_nominal_4mu_SPEC.items():
            an_llp_nominal_4mu_np.testing.assert_array_equal(frame[key], an_llp_nominal_4mu_np.full(len(frame), value))
        an_llp_nominal_4mu_np.testing.assert_array_equal(frame.mass_low, an_llp_nominal_4mu_np.full(len(frame), 150.0))
        if not an_llp_nominal_4mu_np.isposinf(frame.mass_high).all():
            raise AssertionError('The current nominal mass range is M>=150 with no upper bound.')
    samples = None
    for region in 'BCD':
        own = signals.loc[signals.region.eq(region)]
        if len(own) != 120 or not own['sample'].is_unique:
            raise AssertionError('Each control requires 120 separate signal hypotheses.')
        names = set(own['sample'])
        if samples is not None and samples != names:
            raise AssertionError('Nominal B/C/D must use the same set of signal hypotheses.')
        samples = names
        moments = own[['S', 'var_S']].to_numpy(float)
        if not an_llp_nominal_4mu_np.isfinite(moments).all() or (moments < 0).any() or (not own.S.lt(1.0).all()):
            raise AssertionError('All signal hypotheses must have valid nominal control central expectations below one.')
        selected = regions.loc[regions.region.eq(region)].iloc[0]
        worst = own.loc[own.S.idxmax()]
        an_llp_nominal_4mu_np.testing.assert_allclose([selected.signal_max, selected.var_signal_max], [worst.S, worst.var_S], rtol=1e-12)
        if not (selected.absolute_signal_pass and selected.new_OR_pass and selected.all_signal_models_valid):
            raise AssertionError('The current absolute signal release criterion for nominal controls is invalid.')
    wide = signals.pivot(index='sample', columns='region', values=['S', 'var_S'])
    wide.columns = [a + '_' + b for a, b in wide.columns]
    wide = wide.reset_index()
    gate_fingerprints['MC_fingerprint'] = mc_fingerprint
    return (regions, wide, gate_fingerprints)

def an_llp_nominal_4mu__query_records():
    queries = []
    for state, high, role in [('DD', an_llp_nominal_4mu_np.inf, 'USER_APPROVED_NOMINAL_CONTROL'), ('PP', 400.0, 'ALREADY_PUBLIC_READER_REGRESSION')]:
        for region in 'BCD':
            iso = (0.3, an_llp_nominal_4mu_np.inf) if region in 'BD' else (0.0, 0.3)
            phi = (2.0, an_llp_nominal_4mu_np.inf) if region == 'B' else (-an_llp_nominal_4mu_np.inf, 2.0)
            queries.append(dict(id=state + '_' + region, plane=state, region=region, mass_low=150.0, mass_high=high, role=role, bounds=dict(iso0=iso, iso1=(0.0, 0.5), disp0=(-an_llp_nominal_4mu_np.inf, 2.5) if state == 'DD' else (2.5, an_llp_nominal_4mu_np.inf), disp1=(-an_llp_nominal_4mu_np.inf, 2.5) if state == 'DD' else (2.5, an_llp_nominal_4mu_np.inf), abs_dphi=phi, ljlj_mass=(150.0, high))))
    return queries

def an_llp_nominal_4mu__assert_query(query):
    canonical = {q['id']: q for q in an_llp_nominal_4mu__query_records()}
    if query.get('id') not in canonical or query != canonical[query['id']]:
        raise AssertionError('Only six fixed queries are permitted: nominal B/C/D and previously released PP B/C/D.')
    if query['region'] not in 'BCD':
        raise AssertionError('Nominal A queries are forbidden.')

def an_llp_nominal_4mu__assert_no_nominal_A_overlap(edges, query):
    an_llp_nominal_4mu__assert_query(query)
    protected = dict(iso0=(0.0, 0.3), iso1=(0.0, 0.5), disp0=(-an_llp_nominal_4mu_np.inf, 2.5), disp1=(-an_llp_nominal_4mu_np.inf, 2.5), abs_dphi=(2.0, an_llp_nominal_4mu_np.inf), ljlj_mass=(150.0, an_llp_nominal_4mu_np.inf))
    overlap = []
    for axis in an_llp_nominal_4mu_AXES:
        length = len(edges[axis]) + 1

        def indices(bounds):
            low, high = bounds
            start = None if an_llp_nominal_4mu_np.isneginf(low) else an_llp_nominal_4mu_common._comparison_split(edges[axis], low)
            stop = None if an_llp_nominal_4mu_np.isposinf(high) else an_llp_nominal_4mu_common._comparison_split(edges[axis], high)
            return an_llp_nominal_4mu_np.arange(length)[slice(start, stop)]
        overlap.append(bool(an_llp_nominal_4mu_np.intersect1d(indices(query['bounds'][axis]), indices(protected[axis])).size))
    if all(overlap):
        raise AssertionError('An approved control query overlaps protected nominal A.')

def an_llp_nominal_4mu__axis_edges(payload, path, config):
    expected_hists = {f'abcd6d_{t}' for t in ('2mu2e', '4mu')} | {f'abcd6d_ref_{t}_{pair}' for t in ('2mu2e', '4mu') for pair in ('iso0_vs_iso1', 'iso0_vs_abs_dphi', 'disp0_vs_disp1')}
    if set(payload['hists']) != expected_hists:
        raise AssertionError('The existing 6D data histogram schema differs: ' + str(path))
    histogram = payload['hists'][config['current_hist']]
    an_llp_nominal_4mu_common._comparison_validate_hist(histogram, path)
    if tuple((a.name for a in histogram.axes)) != ('channel',) + an_llp_nominal_4mu_AXES:
        raise AssertionError('The 4μ data histogram axis order differs.')
    channel = histogram.axes['channel']
    if list(channel) != [config['expected_current_channel']] or not channel.traits.discrete or channel.traits.underflow or channel.traits.overflow:
        raise AssertionError('The 4μ data channel identity or flow settings differ.')
    expected = dict(iso0=[0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.75, 1, 2, 5], iso1=[0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.75, 1, 2, 5], disp0=an_llp_nominal_4mu_np.arange(-0.5, 12, 1), disp1=an_llp_nominal_4mu_np.arange(-0.5, 12, 1), abs_dphi=[0, 0.5, 1, 1.5, 2, 2.2, 2.4, 2.6, 2.7, 2.8, 2.9, 3, 3.05, 3.1, an_llp_nominal_4mu_np.pi], ljlj_mass=[0, 50, 100, 150, 200, 300, 400, 600, 800, 1000, 1500, 2500])
    edges = {axis: an_llp_nominal_4mu_np.asarray(histogram.axes[axis].edges, dtype=float) for axis in an_llp_nominal_4mu_AXES}
    for axis in an_llp_nominal_4mu_AXES:
        an_llp_nominal_4mu_np.testing.assert_allclose(edges[axis], an_llp_nominal_4mu_np.asarray(expected[axis], float), rtol=0, atol=1e-12)
    return (histogram, edges)

def an_llp_nominal_4mu__scalar_sum(histogram, edges, query, config):
    an_llp_nominal_4mu__assert_query(query)
    an_llp_nominal_4mu__assert_no_nominal_A_overlap(edges, query)
    selection = {'channel': an_llp_nominal_4mu_hist.loc(config['expected_current_channel'])}
    for axis in an_llp_nominal_4mu_AXES:
        low, high = query['bounds'][axis]
        start = an_llp_nominal_4mu_hist.underflow if an_llp_nominal_4mu_np.isneginf(low) else an_llp_nominal_4mu_hist.loc(low)
        stop = an_llp_nominal_4mu_hist.overflow + 1 if an_llp_nominal_4mu_np.isposinf(high) else an_llp_nominal_4mu_hist.loc(high)
        selection[axis] = slice(start, stop, an_llp_nominal_4mu_hist.sum)
    scalar = histogram[selection]
    value, variance = (float(scalar.value), float(scalar.variance))
    if not an_llp_nominal_4mu_np.isfinite([value, variance]).all() or value < 0 or value != round(value) or (variance != value):
        raise AssertionError('An approved data scalar must be a nonnegative integer with variance equal to the count.')
    return dict(value=value, variance=variance)

def an_llp_nominal_4mu__read_controls(config, paths, queries):
    for query in queries:
        an_llp_nominal_4mu__assert_query(query)
    if len(queries) != 6 or {q['id'] for q in queries} != {q['id'] for q in an_llp_nominal_4mu__query_records()}:
        raise AssertionError('Each generation run must include all six approved fixed queries.')
    totals = {q['id']: dict(value=0.0, variance=0.0) for q in queries}
    checked = 0
    for index, path in enumerate(paths, 1):
        loaded, payload = an_llp_nominal_4mu_common._extension_data_payload(path)
        histogram, edges = an_llp_nominal_4mu__axis_edges(payload, path, config)
        for query in queries:
            scalar = an_llp_nominal_4mu__scalar_sum(histogram, edges, query, config)
            for field in ('value', 'variance'):
                totals[query['id']][field] += scalar[field]
            checked += 1
        del loaded, payload, histogram, edges
        an_llp_nominal_4mu_gc.collect()
        if index % 20 == 0 or index == len(paths):
            print(f'05 4μ nominal B/C/D + public PP scalar validation {index}/{len(paths)}', flush=True)
    return (totals, checked)

def an_llp_nominal_4mu__validate_counts(counts):
    if set(counts) != {q['id'] for q in an_llp_nominal_4mu__query_records()}:
        raise AssertionError('The count cache must contain only the six approved scalars.')
    for item in counts.values():
        value, variance = (item['value'], item['variance'])
        if not an_llp_nominal_4mu_np.isfinite([value, variance]).all() or value < 0 or value != round(value) or (variance != value):
            raise AssertionError('Invalid data yield or variance in the count cache.')
    an_llp_nominal_4mu_np.testing.assert_array_equal([counts['PP_' + r]['value'] for r in 'BCD'], [346.0, 31.0, 33.0])

def an_llp_nominal_4mu__prediction_row(controls):
    rows = controls.set_index('region').loc[list('BCD')]
    b, c, d = rows.data.to_numpy(float)
    vb, vc, vd = rows.variance.to_numpy(float)
    row = dict(case='current', plane='DD', mass_low=150.0, mass_high=an_llp_nominal_4mu_np.inf, **an_llp_nominal_4mu_SPEC, partner_iso_low=0.0, partner_iso_high=0.5, source='DATA', B=b, C=c, D=d, var_B=vb, var_C=vc, var_D=vd, B_error=an_llp_nominal_4mu_np.sqrt(vb), C_error=an_llp_nominal_4mu_np.sqrt(vc), D_error=an_llp_nominal_4mu_np.sqrt(vd), A=an_llp_nominal_4mu_np.nan, var_A=an_llp_nominal_4mu_np.nan, A_error=an_llp_nominal_4mu_np.nan, nominal_DATA_A_evaluated=False, nominal_DATA_BCD_evaluated=True, A_blinded=True, nominal_A_inferred=False, zero_control_regions=','.join((r for r in 'BCD' if rows.loc[r, 'data'] == 0)), data_zero_is_observed=True, zero_is_mask_placeholder=False, pred=an_llp_nominal_4mu_np.nan, var_pred=an_llp_nominal_4mu_np.nan, pred_error=an_llp_nominal_4mu_np.nan, prediction_computable=False, prediction_status='UNDEFINED_D_ZERO' if d == 0 else 'UNCOMPUTED', uncertainty_method='Independent Data variance=N; first-order derivative propagation', symmetric_error_is_Poisson_confidence_interval=False, low_count_flag=bool(min(b, c, d) < 10), any_zero_control=bool(min(b, c, d) == 0))
    if d > 0:
        row['pred'] = b * c / d
        row['var_pred'] = (c / d) ** 2 * vb + (b / d) ** 2 * vc + (b * c / d ** 2) ** 2 * vd
        row['pred_error'] = an_llp_nominal_4mu_np.sqrt(row['var_pred'])
        row['prediction_computable'] = True
        row['prediction_status'] = 'RAW_PREDICTION_AVAILABLE' if b > 0 and c > 0 else 'ZERO_NUMERATOR_FIRST_ORDER_ERROR_NOT_A_CONFIDENCE_BOUND'
    return row

def an_llp_nominal_4mu__synthetic_guard_checks(config):
    edges = dict(iso0=an_llp_nominal_4mu_np.array([0.0, 0.3, 1.0]), iso1=an_llp_nominal_4mu_np.array([0.0, 0.5, 1.0]), disp0=an_llp_nominal_4mu_np.array([-0.5, 2.5, 5.0]), disp1=an_llp_nominal_4mu_np.array([-0.5, 2.5, 5.0]), abs_dphi=an_llp_nominal_4mu_np.array([0.0, 2.0, an_llp_nominal_4mu_np.pi]), ljlj_mass=an_llp_nominal_4mu_np.array([0.0, 150.0, 400.0]))
    h = an_llp_nominal_4mu_hist.Hist(an_llp_nominal_4mu_hist.axis.StrCategory([config['expected_current_channel']], name='channel'), *[an_llp_nominal_4mu_hist.axis.Variable(edges[name], name=name) for name in an_llp_nominal_4mu_AXES], storage=an_llp_nominal_4mu_hist.storage.Weight())
    points = [(0.4, 0.1, 0.0, 0.0, 2.2, 200.0, 2), (0.1, 0.1, 0.0, 0.0, 1.0, 200.0, 3), (0.4, 0.1, 0.0, 0.0, 1.0, 200.0, 4), (5.0, 0.1, 0.0, 0.0, 4.0, 1000.0, 1), (0.4, 0.1, 3.0, 3.0, 2.2, 200.0, 2), (0.1, 0.1, 3.0, 3.0, 1.0, 200.0, 3), (0.4, 0.1, 3.0, 3.0, 1.0, 200.0, 4)]
    for *coordinates, count in points:
        h.fill(channel=[config['expected_current_channel']] * count, **{axis: [value] * count for axis, value in zip(an_llp_nominal_4mu_AXES, coordinates)})
    h.fill(channel=config['expected_current_channel'], iso0=0.1, iso1=0.1, disp0=0.0, disp1=0.0, abs_dphi=2.2, ljlj_mass=200.0, weight=an_llp_nominal_4mu_np.nan)
    result = {q['id']: an_llp_nominal_4mu__scalar_sum(h, edges, q, config)['value'] for q in an_llp_nominal_4mu__query_records()}
    if result != dict(DD_B=3.0, DD_C=3.0, DD_D=4.0, PP_B=2.0, PP_C=3.0, PP_D=4.0):
        raise AssertionError('The synthetic scalar hist.sum flow/A-poison validation failed.')
    for bad in [dict(an_llp_nominal_4mu__query_records()[0], id='DD_A', region='A'), dict(an_llp_nominal_4mu__query_records()[0], mass_high=400.0)]:
        try:
            an_llp_nominal_4mu__assert_query(bad)
        except AssertionError:
            pass
        else:
            raise AssertionError('Queries for nominal A or additional DD mass windows must be rejected.')
    return [dict(check='Synthetic B/C/D flow sums exclude poisoned protected A exactly', passed=True), dict(check='Synthetic nominal A and alternative DD mass-window queries rejected before value access', passed=True)]

def an_llp_nominal_4mu__reader_fingerprint():
    names = {'_query_records', '_assert_query', '_assert_no_nominal_A_overlap', '_axis_edges', '_scalar_sum', '_read_controls', '_validate_counts', '_scope_configuration'}
    tree = _an_logical_tree('abcd_llp_nominal_4mu')
    code = [an_llp_nominal_4mu_ast.dump(node, include_attributes=False) for node in tree.body if isinstance(node, an_llp_nominal_4mu_ast.FunctionDef) and node.name in names]
    return an_llp_nominal_4mu__digest_object(dict(code=code, common=an_llp_nominal_4mu_common._comparison_hash(an_llp_nominal_4mu_Path(an_llp_nominal_4mu_common.__file__))))
# END AN MODULE: abcd_llp_nominal_4mu

# BEGIN AN MODULE: abcd_llp_planes
'''Common 16-bin MC/data planes and exact reconstruction of released observations for 05.

Do not use the original data reader or cache writer. Display only observations identifiable in the row space of released rectangles or the combined 05 gated-query cache after the new rectangle passes the 120-model MC gate.
'''
from pathlib import Path as an_llp_planes_Path
import hashlib as an_llp_planes_hashlib
import json as an_llp_planes_json
import pickle as an_llp_planes_pickle
import matplotlib.pyplot as an_llp_planes_plt
from matplotlib.colors import LogNorm as an_llp_planes_LogNorm, Normalize as an_llp_planes_Normalize
from matplotlib.patches import Rectangle as an_llp_planes_Rectangle, Patch as an_llp_planes_Patch
import numpy as an_llp_planes_np
import pandas as an_llp_planes_pd
from threadpoolctl import threadpool_limits as an_llp_planes_threadpool_limits
an_llp_planes_ISO_LABEL, an_llp_planes_LEADING_ISO_LABEL, an_llp_planes_ANGLE_LABEL = (_an_get('abcd_llp_scan_plots', 'ISO_LABEL'), _an_get('abcd_llp_scan_plots', 'LEADING_ISO_LABEL'), _an_get('abcd_llp_scan_plots', 'ANGLE_LABEL'))
an_llp_planes_X_EDGES = an_llp_planes_np.array([0.0, 0.3, 0.4, 1.0, 2.0])
an_llp_planes_Y_EDGES = an_llp_planes_np.array([0.0, 2.0, 2.4, 2.6, an_llp_planes_np.pi])
an_llp_planes_STATES = ('PP', 'PD', 'DP')
an_llp_planes_CASES = (('two_mu', 'two_mu', dict(a_iso=0.3, a_phi=2.6, b_iso=0.3, c_phi=2.4)), ('four_mu_current', 'four_mu', dict(a_iso=0.3, a_phi=2.0, b_iso=0.3, c_phi=2.0)))
an_llp_planes_FOUR_MU_BENCHMARK = '4Mu_800GeV_5p0GeV_5p0mm'

def an_llp_planes__digest(path):
    path = an_llp_planes_Path(path)
    if not path.is_file() or path.is_symlink():
        raise AssertionError('A common 16-bin input must be a regular file: ' + str(path))
    return an_llp_planes_hashlib.sha256(path.read_bytes()).hexdigest()

def an_llp_planes__load(path):
    with an_llp_planes_Path(path).open('rb') as handle:
        return an_llp_planes_pickle.load(handle)

def an_llp_planes__bounds(row):
    return tuple((float(row['physical_' + axis]) for axis in ('xlow', 'xhigh', 'ylow', 'yhigh')))

def an_llp_planes__key(state, low, high, bounds):
    return (str(state), float(low), float(high), *map(float, bounds))

def an_llp_planes__put(counts, provenance, key, value, source):
    if key[0] not in an_llp_planes_STATES or not an_llp_planes_np.isfinite(value):
        return
    if value < 0 or not an_llp_planes_np.isclose(value, round(value), atol=1e-08, rtol=0):
        raise AssertionError('Released data rectangles must have nonnegative integer counts.')
    value = float(round(value))
    if key in counts and (not an_llp_planes_np.isclose(counts[key], value, atol=1e-08, rtol=0)):
        raise AssertionError('Previously released counts differ for the same physical rectangle.')
    counts[key] = value
    provenance.setdefault(key, set()).add(source)

def an_llp_planes__region_bounds(spec):
    return dict(A=(0.0, spec['a_iso'], spec['a_phi'], an_llp_planes_np.inf), B=(spec['b_iso'], an_llp_planes_np.inf, spec['a_phi'], an_llp_planes_np.inf), C=(0.0, spec['a_iso'], -an_llp_planes_np.inf, spec['c_phi']), D=(spec['b_iso'], an_llp_planes_np.inf, -an_llp_planes_np.inf, spec['c_phi']))

def an_llp_planes__load_public_counts(folder, two_data, four_bins, shared, review):
    counts = {'two_mu': {}, 'four_mu': {}}
    sources = {'two_mu': {}, 'four_mu': {}}
    for channel, frames in (('two_mu', [(name, two_data['tables'][name]) for name in ('published_data_bin_masks', 'vr_plane_coarse_cells')]), ('four_mu', [('04_data_bins', four_bins)])):
        for name, frame in frames:
            for row in frame.loc[frame.display_allowed].to_dict('records'):
                an_llp_planes__put(counts[channel], sources[channel], an_llp_planes__key(row['plane'], row['mass_low'], row['mass_high'], an_llp_planes__bounds(row)), row['data'], name)
    for name in ('published_vr_measurements', 'data_mass_closure'):
        frame = two_data['tables'][name]
        for row in frame.loc[frame.source.eq('DATA') & frame.display_allowed].to_dict('records'):
            for region, bounds in an_llp_planes__region_bounds(row).items():
                an_llp_planes__put(counts['two_mu'], sources['two_mu'], an_llp_planes__key(row['plane'], row['mass_low'], row['mass_high'], bounds), row[region], name)
    for row in review.to_dict('records'):
        for state in an_llp_planes_STATES:
            high = 400.0 if state == 'DP' else 800.0
            for region, bounds in an_llp_planes__region_bounds(row).items():
                an_llp_planes__put(counts['two_mu'], sources['two_mu'], an_llp_planes__key(state, 150.0, high, bounds), row[state + '_extended_data_' + region], '02_extended_wp_review_scan')
    for key, value in shared['counts'].items():
        an_llp_planes__put(counts['four_mu'], sources['four_mu'], key, value, '03_shared_public_VR_rectangles')
    return (counts, sources)

def an_llp_planes__mask(plane, bounds):
    xl, xh, yl, yh = bounds
    x = an_llp_planes_np.r_[-an_llp_planes_np.inf, plane['xedges']][:, None]
    y = an_llp_planes_np.r_[-an_llp_planes_np.inf, plane['yedges']][None, :]
    return (x >= xl) & (x < xh) & (y >= yl) & (y < yh)

def an_llp_planes__geometry(plane):
    for actual, requested in ((plane['xedges'], an_llp_planes_X_EDGES), (plane['yedges'], an_llp_planes_Y_EDGES)):
        for edge in requested:
            if an_llp_planes_np.count_nonzero(an_llp_planes_np.isclose(actual, edge, atol=1e-12, rtol=0)) != 1:
                raise AssertionError('The common 16-bin boundaries must coincide exactly with stored native edges.')
    rows, masks = ([], [])
    for ix, (xl, xh) in enumerate(zip(an_llp_planes_X_EDGES[:-1], an_llp_planes_X_EDGES[1:])):
        for iy, (yl, yh) in enumerate(zip(an_llp_planes_Y_EDGES[:-1], an_llp_planes_Y_EDGES[1:])):
            bounds = (xl, an_llp_planes_np.inf if ix == 3 else xh, -an_llp_planes_np.inf if iy == 0 else yl, an_llp_planes_np.inf if iy == 3 else yh)
            rows.append(dict(ix=ix, iy=iy, xlow=xl, xhigh=xh, ylow=yl, yhigh=yh, isolation_overflow_folded=bool(ix == 3), isolation_overflow_low=2.0, **dict(zip(('physical_xlow', 'physical_xhigh', 'physical_ylow', 'physical_yhigh'), bounds))))
            masks.append(an_llp_planes__mask(plane, bounds))
    matrix = an_llp_planes_np.asarray(masks)
    visible = an_llp_planes__mask(plane, (0.0, an_llp_planes_np.inf, -an_llp_planes_np.inf, an_llp_planes_np.inf))
    an_llp_planes_np.testing.assert_array_equal(matrix.sum(axis=0), visible)
    return (rows, matrix)

def an_llp_planes__region(row, spec):
    left, right = (row['xhigh'] <= spec['a_iso'], row['xlow'] >= spec['b_iso'])
    upper, lower = (row['ylow'] >= spec['a_phi'], row['yhigh'] <= spec['c_phi'])
    if upper and left:
        return 'A'
    if upper and right:
        return 'B'
    if lower and left:
        return 'C'
    if lower and right:
        return 'D'
    return 'buffer'

def an_llp_planes__gate_cells(background, signals, geometry, masks, identity):
    models = sorted(signals)
    if len(models) != 120:
        raise AssertionError('New display bins must also check 120 separate signal hypotheses.')
    matrix = masks.astype(float)
    b = an_llp_planes_np.einsum('rxy,xy->r', matrix, background['values'])
    vb = an_llp_planes_np.einsum('rxy,xy->r', matrix, background['variances'])
    s = an_llp_planes_np.einsum('rxy,mxy->mr', matrix, an_llp_planes_np.asarray([signals[m]['values'] for m in models]))
    vs = an_llp_planes_np.einsum('rxy,mxy->mr', matrix, an_llp_planes_np.asarray([signals[m]['variances'] for m in models]))
    rows = []
    for index, cell in enumerate(geometry):
        valid = bool(an_llp_planes_np.isfinite([b[index], vb[index]]).all() and b[index] > 1e-08 and (vb[index] >= 0) and an_llp_planes_np.isfinite(s[:, index]).all() and (s[:, index] >= 0).all() and an_llp_planes_np.isfinite(vs[:, index]).all() and (vs[:, index] >= 0).all())
        worst = int(an_llp_planes_np.argmax(s[:, index]))
        maximum = s[worst, index] / b[index] if valid else an_llp_planes_np.nan
        error = an_llp_planes_np.sqrt(vs[worst, index] / b[index] ** 2 + s[worst, index] ** 2 * vb[index] / b[index] ** 4) if valid else an_llp_planes_np.nan
        row = dict(identity, **cell, background=b[index], var_background=vb[index], background_error=an_llp_planes_np.sqrt(vb[index]), neff_background=b[index] ** 2 / vb[index] if vb[index] > 0 else an_llp_planes_np.nan, signal_max=s[worst, index], var_signal_max=vs[worst, index], max_S_B=maximum, max_S_B_error=error, worst_sample=models[worst], signal_hypotheses=120, valid_background=valid, mc_gate_pass=bool(valid and maximum < 0.1))
        if identity.get('channel') in ('two_mu', 'four_mu'):
            finite_signal = bool(an_llp_planes_np.isfinite(s[:, index]).all() and (s[:, index] >= 0).all() and an_llp_planes_np.isfinite(vs[:, index]).all() and (vs[:, index] >= 0).all())
            finite_background = bool(an_llp_planes_np.isfinite([b[index], vb[index]]).all() and vb[index] >= 0)
            relative = row['mc_gate_pass']
            absolute = bool(finite_signal and finite_background and (s[worst, index] < 1.0))
            row.update(old_strict_pass=relative, absolute_signal_pass=absolute, new_OR_pass=relative or absolute, rescued_by_signal_lt1=absolute and (not relative), all120_signal_valid=finite_signal, all_signal_models_valid=finite_signal, purity_pass=relative, finite_background_moments=finite_background, gate_policy='4mu: valid max S/B<0.1 OR finite all-120 max S<1' if identity['channel'] == 'four_mu' else '2mu: valid max S/B<0.1 OR finite all-120 max S<1', mc_gate_pass=relative or absolute)
        rows.append(row)
    return rows

def an_llp_planes__reconstruct(plane, identity, requested, counts, provenance):
    local = {key: value for key, value in counts.items() if key[:3] == (identity['plane'], identity['mass_low'], identity['mass_high'])}
    keys = sorted(local)
    if not keys:
        raise AssertionError('Exact reconstruction of released rectangles requires existing observations.')
    matrix = an_llp_planes_np.asarray([an_llp_planes__mask(plane, key[3:]).ravel() for key in keys], float)
    observations = an_llp_planes_np.asarray([local[key] for key in keys])
    u, singular, vt = an_llp_planes_np.linalg.svd(matrix, full_matrices=False)
    rank = int(an_llp_planes_np.count_nonzero(singular > 1e-10))
    basis = vt[:rank].T
    response = u[:, :rank].T @ observations / singular[:rank]
    consistency = float(an_llp_planes_np.max(an_llp_planes_np.abs(matrix @ basis @ response - observations), initial=0.0))
    if consistency > 1e-06:
        raise AssertionError('Previously released rectangles must be consistent with the same atomic data observations.')
    audit, result, inputs = ([], {}, [])
    for key in keys:
        inputs.append(dict(identity, physical_xlow=key[3], physical_xhigh=key[4], physical_ylow=key[5], physical_yhigh=key[6], data=local[key], source=';'.join(sorted(provenance[key]))))
    for row in requested:
        if not row['mc_gate_pass'] or row['is_buffer']:
            continue
        key = an_llp_planes__key(identity['plane'], identity['mass_low'], identity['mass_high'], an_llp_planes__bounds(row))
        target = an_llp_planes__mask(plane, key[3:]).ravel().astype(float)
        coefficient = basis.T @ target
        residual = float(an_llp_planes_np.max(an_llp_planes_np.abs(target - basis @ coefficient), initial=0.0))
        if residual > 1e-08:
            raise AssertionError('Cannot reconstruct the common 16 bins without a new raw data query: ' + repr(key))
        reconstructed = float(coefficient @ response)
        if reconstructed < -1e-06 or not an_llp_planes_np.isclose(reconstructed, round(reconstructed), atol=1e-06, rtol=0):
            raise AssertionError('Reconstructed data counts must be nonnegative integers.')
        value = float(round(reconstructed))
        exact = key in local
        if exact and value != local[key]:
            raise AssertionError('The directly released count differs from its row-space reconstruction.')
        result[row['ix'], row['iy']] = value
        audit.append(dict(identity, ix=row['ix'], iy=row['iy'], physical_xlow=key[3], physical_xhigh=key[4], physical_ylow=key[5], physical_yhigh=key[6], mc_gate_pass=True, data=value, var_data=value, exact_existing_rectangle=exact, reconstructed_exact_public_row_space=not exact, row_space_residual=residual, source_05_gated_union_cache=exact and '05_gated_union_cache' in provenance.get(key, set()), public_input_count=len(keys), public_row_space_rank=rank, public_count_consistency_residual=consistency, original_data_queried=False))
        if identity['channel'] == 'four_mu':
            audit[-1]['source_06_OR_review_cache'] = '06_review_OR_actual_VR_counts' in provenance.get(key, set())
    return (result, audit, inputs)

def an_llp_planes__conservation(planes, geometry, masks, identity):
    rows = []
    spec = next((spec for _, channel, spec in an_llp_planes_CASES if channel == identity['channel']))
    region_masks = {}
    for region, bounds in an_llp_planes__region_bounds(spec).items():
        combined = an_llp_planes_np.logical_or.reduce([mask for cell, mask in zip(geometry, masks) if an_llp_planes__region(cell, spec) == region])
        native = an_llp_planes__mask(next(iter(planes.values())), bounds)
        an_llp_planes_np.testing.assert_array_equal(combined, native)
        region_masks[region] = (combined, native)
    for sample, plane in planes.items():
        visible = an_llp_planes_np.logical_or.reduce(masks)
        in_range = an_llp_planes__mask(plane, (0.0, 2.0, -an_llp_planes_np.inf, an_llp_planes_np.inf))
        overflow = an_llp_planes__mask(plane, (2.0, an_llp_planes_np.inf, -an_llp_planes_np.inf, an_llp_planes_np.inf))
        physical = an_llp_planes__mask(plane, (0.0, an_llp_planes_np.inf, -an_llp_planes_np.inf, an_llp_planes_np.inf))
        underflow = ~physical
        an_llp_planes_np.testing.assert_array_equal(visible, physical)
        an_llp_planes_np.testing.assert_array_equal(in_range.astype(int) + overflow.astype(int), visible.astype(int))
        record = dict(identity, sample=sample, folded_overflow_already_in_visible=True)
        for field, suffix in (('values', 'sumw'), ('variances', 'sumw2')):
            array = plane[field]
            parts = {label: float(array[mask].sum()) for label, mask in [('visible', visible), ('in_range_before_fold', in_range), ('folded_overflow', overflow), ('physical', physical), ('iso_underflow', underflow)]}
            an_llp_planes_np.testing.assert_allclose(parts['visible'], parts['physical'], rtol=1e-12, atol=1e-10)
            an_llp_planes_np.testing.assert_allclose(parts['in_range_before_fold'] + parts['folded_overflow'], parts['visible'], rtol=1e-12, atol=1e-10)
            an_llp_planes_np.testing.assert_allclose(parts['physical'] + parts['iso_underflow'], array.sum(), rtol=1e-12, atol=1e-10)
            differences = [abs(float(array[combined].sum()) - float(array[native].sum())) for combined, native in region_masks.values()]
            an_llp_planes_np.testing.assert_allclose(differences, 0.0, rtol=0, atol=1e-10)
            record['max_ABCD_' + suffix + '_difference'] = max(differences)
            record.update({label + '_' + suffix: value for label, value in parts.items()})
        rows.append(record)
    return rows

def an_llp_planes__region_moments(plane, geometry, masks, spec, identity):
    rows = []
    for region, bounds in an_llp_planes__region_bounds(spec).items():
        native = an_llp_planes__mask(plane, bounds)
        shown = an_llp_planes_np.logical_or.reduce([mask for cell, mask in zip(geometry, masks) if an_llp_planes__region(cell, spec) == region])
        tail = native & ~shown
        if an_llp_planes_np.any(shown & ~native):
            raise AssertionError('A display bin cannot cross the ABCD boundaries of the current WP.')
        an_llp_planes_np.testing.assert_array_equal(shown, native)
        row = dict(identity, region=region)
        for field, suffix in (('values', 'sumw'), ('variances', 'sumw2')):
            native_value = float(plane[field][native].sum())
            visible_value = float(plane[field][shown].sum())
            tail_value = float(plane[field][tail].sum())
            an_llp_planes_np.testing.assert_allclose(visible_value + tail_value, native_value, rtol=1e-12, atol=1e-10)
            row.update({'native_' + suffix: native_value, 'visible_' + suffix: visible_value, 'outside_view_' + suffix: tail_value})
        rows.append(row)
    return rows

def an_llp_planes__overlay(ax, spec, channel):
    if spec['c_phi'] < spec['a_phi']:
        ax.add_patch(an_llp_planes_Rectangle((0.0, spec['c_phi']), 2.0, spec['a_phi'] - spec['c_phi'], facecolor='#FFE6A7', edgecolor='#B38B35', alpha=0.4, hatch='////', lw=0.5, zorder=4))
    ax.axvline(spec['a_iso'], color='#B32424', lw=1.3, zorder=5)
    if spec['b_iso'] != spec['a_iso']:
        ax.axvline(spec['b_iso'], color='#B32424', lw=1.3, ls='--', zorder=5)
    ax.axhline(spec['a_phi'], color='#B32424', lw=1.3, zorder=5)
    if spec['c_phi'] != spec['a_phi']:
        ax.axhline(spec['c_phi'], color='#B32424', lw=1.3, ls='--', zorder=5)
    for region, x, y in [('A', spec['a_iso'] / 2, (spec['a_phi'] + an_llp_planes_np.pi) / 2), ('B', (spec['b_iso'] + 2) / 2, (spec['a_phi'] + an_llp_planes_np.pi) / 2), ('C', spec['a_iso'] / 2, spec['c_phi'] / 2), ('D', (spec['b_iso'] + 2) / 2, spec['c_phi'] / 2)]:
        ax.text(x, y, region, ha='center', va='center', fontsize=11, fontweight='bold', zorder=7, bbox=dict(facecolor='white', edgecolor='none', alpha=0.72, pad=1.0))
    ax.set(xlim=(0.0, 2.0), ylim=(0.0, an_llp_planes_np.pi), xlabel=an_llp_planes_LEADING_ISO_LABEL if channel == 'four_mu' else an_llp_planes_ISO_LABEL, ylabel=an_llp_planes_ANGLE_LABEL)
    ax.set_xticks([0.0, 0.3, 1.0, 2.0])
    ax.set_yticks(an_llp_planes_Y_EDGES, ['0', '2', '2.4', '2.6', '$\\pi$'])
    ax.tick_params(direction='out')
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color('0.25')
    ax.grid(False)

def an_llp_planes__draw_plane(ax, frame, spec, channel, *, data=False, norm=None):
    values = an_llp_planes_np.full((4, 4), an_llp_planes_np.nan)
    for row in frame.to_dict('records'):
        values[int(row['iy']), int(row['ix'])] = row['data'] if data else row['value']
    if norm is None:
        positive = values[an_llp_planes_np.isfinite(values) & (values > 0)]
        norm = an_llp_planes_LogNorm(vmin=max(float(positive.min()), 1e-06), vmax=max(float(positive.max()), float(positive.min()) * 10)) if len(positive) else an_llp_planes_Normalize(0.0, 1.0)
    cmap = an_llp_planes_plt.get_cmap('viridis').copy()
    cmap.set_bad('white')
    colors = an_llp_planes_np.ma.masked_invalid(values)
    if not data:
        colors = an_llp_planes_np.ma.masked_less_equal(colors, 0.0)
    mesh = ax.pcolormesh(an_llp_planes_X_EDGES, an_llp_planes_Y_EDGES, colors, cmap=cmap, norm=norm, edgecolors='white', linewidth=0.6, shading='flat', rasterized=True)
    if data:
        for row in frame.to_dict('records'):
            if not row['display_allowed'] and (not row['is_buffer']):
                ax.add_patch(an_llp_planes_Rectangle((row['xlow'], row['ylow']), row['xhigh'] - row['xlow'], row['yhigh'] - row['ylow'], facecolor='#E2E2E2', edgecolor='#777777', hatch='xx', lw=0.45, zorder=3))
            elif row.get('rescued_by_signal_lt1', False) and row['display_allowed']:
                ax.add_patch(an_llp_planes_Rectangle((row['xlow'], row['ylow']), row['xhigh'] - row['xlow'], row['yhigh'] - row['ylow'], fill=False, edgecolor='#B38B35', ls='--', lw=1.0, zorder=4))
    an_llp_planes__overlay(ax, spec, channel)
    return mesh

def an_llp_planes__mc_figure(frame, spec, channel, title):
    figure, ax = an_llp_planes_plt.subplots(figsize=(5.8, 4.8), layout='constrained')
    mesh = an_llp_planes__draw_plane(ax, frame, spec, channel)
    ax.set_title(title + '\nIsolation ≥ 2 included in last bin', fontsize=11)
    figure.colorbar(mesh, ax=ax, label='Expected events / displayed bin')
    return figure

def an_llp_planes__data_figure(frame, spec, channel, case_label):
    figure, axes = an_llp_planes_plt.subplots(1, 3, figsize=(13.2, 4.6), layout='constrained')
    shown = frame.loc[frame.display_allowed, 'data']
    norm = an_llp_planes_Normalize(0.0, max(1.0, float(shown.max())))
    for ax, state in zip(axes, an_llp_planes_STATES):
        selected = frame.loc[frame.plane.eq(state)]
        mesh = an_llp_planes__draw_plane(ax, selected, spec, channel, data=True, norm=norm)
        high = float(selected.mass_high.iloc[0])
        ax.set_title(f'{state}: 150 ≤ M ≤ {high:g} GeV'.replace('M ≤', 'M <'), fontsize=11)
    figure.colorbar(mesh, ax=axes, label='Data events / displayed bin', shrink=0.95)
    handles = [an_llp_planes_Patch(facecolor='#E2E2E2', edgecolor='#777777', hatch='xx', label='Data withheld: MC gate')]
    if channel in ('two_mu', 'four_mu'):
        handles = []
        if (~frame.display_allowed).any():
            handles.append(an_llp_planes_Patch(facecolor='#E2E2E2', edgecolor='#777777', hatch='xx', label='Data withheld: MC gate'))
        if frame.rescued_by_signal_lt1.any():
            handles.append(an_llp_planes_Patch(facecolor='none', edgecolor='#B38B35', ls='--', label='Released by max signal < 1'))
    if spec['c_phi'] < spec['a_phi']:
        handles.append(an_llp_planes_Patch(facecolor='#FFE6A7', edgecolor='#B38B35', hatch='////', label='Excluded angular buffer'))
    figure.legend(handles=handles, loc='outside lower center', frameon=False, ncol=len(handles), fontsize=9)
    figure.suptitle(case_label + ' · 16-bin view (0–2; isolation ≥ 2 folded into last bin)', fontsize=12)
    return figure

def an_llp_planes_make_shared_plane_figures(notebook_dir, output_dir):
    'Return six common 16-bin plots for the two channels and their numerical tables.'
    fourmu_base = _an_module('abcd_an_4mu')
    two_mu_reader = _an_module('abcd_llp_2mu2e')
    folder, output_dir = (an_llp_planes_Path(notebook_dir).resolve(), an_llp_planes_Path(output_dir).resolve())
    two_folder = folder / '02_2MU2E_AN_extended_MJJ_outputs'
    four_folder = folder / '04_4MU_AN_extended_MJJ_outputs'
    paths = dict(two_mc=two_folder / 'cache/full_mc.pkl', two_data=two_folder / 'cache/full_data.pkl', two_review=two_folder / 'tables/extended_wp_review_scan.csv', two_scan=two_folder / 'tables/final_mass_scan.csv', two_data_manifest=two_folder / 'tables/full_data_input_manifest.csv', two_union=output_dir / 'cache/two_mu_data_rectangles.pkl', two_reader=an_llp_planes_Path(two_mu_reader.__file__), two_common=an_llp_planes_Path(two_mu_reader.common.__file__), two_guard=an_llp_planes_Path(two_mu_reader.data02.__file__), two_models=two_folder / 'tables/mc_selected_signal_models.csv', four_mc=folder / '03_4MU_AN_outputs/cache/native_4mu.pkl', four_data=four_folder / 'tables/data_bins.csv', four_reference=four_folder / 'tables/iso_comparison_regions.csv', four_public=folder / '03_4MU_AN_outputs/cache/vr_data_4mu.pkl', four_union=output_dir / 'cache/fourmu_iso_extension.pkl', four_review=folder / '06_4MU_signal_yield_safety_outputs/cache/iso03_review_VR_counts.pkl')
    before = {name: an_llp_planes__digest(path) for name, path in paths.items()}
    saved_two, saved_four = (an_llp_planes__load(paths['two_mc']), an_llp_planes__load(paths['four_mc']))
    two, four = (saved_two['result'], saved_four['inputs'])
    for saved, native in ((saved_two, two), (saved_four, four)):
        if saved['fingerprint'] != native['metadata']['source_fingerprint']:
            raise AssertionError('The read-only native MC fingerprint does not match.')
    two_data = an_llp_planes__load(paths['two_data'])['result']
    four_bins = an_llp_planes_pd.read_csv(paths['four_data'], float_precision='round_trip')
    review = an_llp_planes_pd.read_csv(paths['two_review'], float_precision='round_trip')
    shared = an_llp_planes__load(paths['four_public'])
    counts, count_sources = an_llp_planes__load_public_counts(folder, two_data, four_bins, shared, review)
    additional_two = an_llp_planes__two_mu_additional_public_counts(paths)
    for key, value, source in additional_two:
        an_llp_planes__put(counts['two_mu'], count_sources['two_mu'], key, value, source)
    union = an_llp_planes__load(paths['four_union'])
    if union.get('cache_version') != 2 or union.get('reader_fingerprint') != shared['fingerprint']:
        raise AssertionError('The original data/MC/reader fingerprint in the 05 combined rectangle cache does not match.')
    for key, value in union['counts'].items():
        if key[0] not in an_llp_planes_STATES or key[1:3] != (150.0, 400.0):
            raise AssertionError('The 05 combined cache may contain only authorized primary 4μ VRs.')
        an_llp_planes__put(counts['four_mu'], count_sources['four_mu'], key, value, '05_gated_union_cache')
    review_cache = an_llp_planes__four_mu_review_counts(paths['four_review'], saved_four['fingerprint'])
    for key, value in review_cache['counts'].items():
        an_llp_planes__put(counts['four_mu'], count_sources['four_mu'], key, value, '06_review_OR_actual_VR_counts')
    selected = an_llp_planes_pd.read_csv(paths['two_models'])
    benchmark_two = next((model for model in selected['sample'] if model.startswith('2Mu2E_')))
    benchmarks = dict(two_mu=benchmark_two, four_mu=an_llp_planes_FOUR_MU_BENCHMARK)
    contexts, gates, geometry_rows, conservation, audits, public_inputs = ({}, [], [], [], [], [])
    nominal_gate_rows, two_nominal_gate_rows = ([], [])
    for channel in ('two_mu', 'four_mu'):
        contexts[channel] = {}
        for state in ('DD', *an_llp_planes_STATES):
            high = an_llp_planes_np.inf if state == 'DD' else 400.0 if channel == 'four_mu' or state == 'DP' else 800.0
            if channel == 'two_mu':
                mass = 'nominal' if state == 'DD' else 'intermediate'
                background, signals = (two['backgrounds'][state, mass], two['signals'][state, mass])
            else:
                background, signals = fourmu_base._window_planes(four, state, 150.0, high)
            if benchmarks[channel] not in signals:
                raise AssertionError('The specified physical signal benchmark is required.')
            geometry, masks = an_llp_planes__geometry(background)
            identity = dict(channel=channel, plane=state, mass_low=150.0, mass_high=high)
            contexts[channel][state] = dict(background=background, signals=signals, geometry=geometry, masks=masks, identity=identity)
            geometry_rows.extend((dict(identity, **row) for row in geometry))
            conservation.extend(an_llp_planes__conservation({'Background MC': background, **signals}, geometry, masks, identity))
            if state == 'DD':
                target = nominal_gate_rows if channel == 'four_mu' else two_nominal_gate_rows
                target.extend((dict(row, source='MC', data_access_eligible=False, nominal_DATA_evaluated=False) for row in an_llp_planes__gate_cells(background, signals, geometry, masks, identity)))
            if state != 'DD':
                regional = an_llp_planes__gate_cells(background, signals, geometry, masks, identity)
                spec = an_llp_planes_CASES[0][2] if channel == 'two_mu' else an_llp_planes_CASES[1][2]
                for row in regional:
                    row['is_buffer'] = an_llp_planes__region(row, spec) == 'buffer'
                with an_llp_planes_threadpool_limits(limits=1, user_api='blas'):
                    values, audit, source_rows = an_llp_planes__reconstruct(background, identity, regional, counts[channel], count_sources[channel])
                contexts[channel][state].update(gate=regional, data=values)
                gates.extend(regional)
                audits.extend(audit)
                public_inputs.extend(source_rows)
    reference_checks = an_llp_planes__four_mu_reference_checks(contexts['four_mu'], an_llp_planes_CASES[1][2], an_llp_planes_pd.read_csv(paths['four_reference'], float_precision='round_trip'))
    union_audit = an_llp_planes__four_mu_absolute_union_audit(contexts['four_mu'], review_cache)
    two_union_audit, two_scan_gates = an_llp_planes__two_mu_absolute_union_audit(contexts['two_mu'])
    figures, notes, mc_cells, data_cells, moments = ([], {}, [], [], [])
    for prefix, channel, spec in an_llp_planes_CASES:
        figure_prefix = 'four_mu' if channel == 'four_mu' else prefix
        label = '2μ2e' if channel == 'two_mu' else f"4μ · isolation {spec['a_iso']:g}"
        context = contexts[channel]['DD']
        benchmark = benchmarks[channel]
        selection = f"{label}: nominal DD M≥150 GeV; partner isolation [0,.5); LJ_mu isolation boundary {spec['a_iso']:g}; " + ('A/B angle≥2.6, C/D angle<2.4. ' if channel == 'two_mu' else 'Common angular boundary 2.0. ') + 'All panels use the same 16 display bins. The isolation display range is 0–2. The last displayed bin [1,2] contains the physical range [1,∞), folding isolation≥2 exactly once.'
        for role, sample in [('signal', benchmark), ('background', 'Background MC')]:
            plane = context['background'] if role == 'background' else context['signals'][sample]
            rows = []
            for cell, mask in zip(context['geometry'], context['masks']):
                regular = an_llp_planes__mask(plane, (cell['xlow'], cell['xhigh'], cell['physical_ylow'], cell['physical_yhigh']))
                overflow = mask & ~regular
                value = float(plane['values'][mask].sum())
                variance = float(plane['variances'][mask].sum())
                regular_value = float(plane['values'][regular].sum())
                regular_variance = float(plane['variances'][regular].sum())
                overflow_value = float(plane['values'][overflow].sum())
                overflow_variance = float(plane['variances'][overflow].sum())
                an_llp_planes_np.testing.assert_allclose([value, variance], [regular_value + overflow_value, regular_variance + overflow_variance], rtol=1e-12, atol=1e-10)
                rows.append(dict(case=prefix, **context['identity'], **cell, sample=sample, source='MC', value=value, variance=variance, in_range_before_fold_value=regular_value, in_range_before_fold_variance=regular_variance, folded_overflow_value=overflow_value, folded_overflow_variance=overflow_variance, region=an_llp_planes__region(cell, spec), is_buffer=an_llp_planes__region(cell, spec) == 'buffer'))
            frame = an_llp_planes_pd.DataFrame(rows)
            mc_cells.extend(rows)
            name = figure_prefix + '_nominal_' + role + '_2d'
            title = label + ' · nominal DD · M ≥ 150 GeV\n' + (benchmark if role == 'signal' else 'Background MC')
            figures.append((name, an_llp_planes__mc_figure(frame, spec, channel, title)))
            notes[name] = dict(question=label + ' nominal ' + role + ' MC: what is the distribution in the common 16 bins?', selection=selection, how_to_read='The same stored 4×4 boundaries are used throughout. Color gives expected events per bin rather than density. The first and last angular bins include physical flow. The final displayed [1,2] bin covers physical [1,∞), folding isolation≥2 sumw and sumw2 exactly once.', caution='Folded MC sums by ABCD region equal the original physical ABCD yields and sumw2. The overflow audit is already included and must not be added again. Values are expected events per variable-width bin rather than density per unit isolation.')
        case_data = []
        for state in an_llp_planes_STATES:
            context = contexts[channel][state]
            for row in context['gate']:
                value = context['data'].get((row['ix'], row['iy']), an_llp_planes_np.nan)
                allowed = bool(row['mc_gate_pass'] and (not row['is_buffer']))
                if allowed != an_llp_planes_np.isfinite(value):
                    raise AssertionError('The MC gate and release decision are inconsistent with the finiteness of the actual data observation.')
                case_data.append(dict(row, case=prefix, region=an_llp_planes__region(row, spec), data=value, var_data=value, display_allowed=allowed, reason='EXCLUDED_ANGLE_BUFFER' if row['is_buffer'] else 'MC_GATED_UNION_OR_PUBLIC_ROW_SPACE' if allowed else 'MC_GATE_FAILED', original_data_queried=False))
            for sample, plane in [('Background MC', context['background']), (benchmark, context['signals'][benchmark])]:
                moments.extend(an_llp_planes__region_moments(plane, context['geometry'], context['masks'], spec, dict(context['identity'], case=prefix, sample=sample, **spec)))
        context = contexts[channel]['DD']
        for sample, plane in [('Background MC', context['background']), (benchmark, context['signals'][benchmark])]:
            moments.extend(an_llp_planes__region_moments(plane, context['geometry'], context['masks'], spec, dict(context['identity'], case=prefix, sample=sample, **spec)))
        frame = an_llp_planes_pd.DataFrame(case_data)
        data_cells.extend(case_data)
        name = figure_prefix + '_vr_data_2d'
        figures.append((name, an_llp_planes__data_figure(frame, spec, channel, label)))
        notes[name] = dict(question=label + ' VR data: what is the distribution in the same 16 bins?', selection=selection.replace('nominal DD M≥150 GeV;', 'Displacement-inverted VR;') + (' PP/PD150–800, DP150–400 GeV.' if channel == 'two_mu' else ' PP/PD/DP150–400 GeV.'), how_to_read='In the last displayed bin [1,2] the data and MC gate cover the full physical [1,∞) range. Gray crosshatching marks observations withheld because the full folded bin failed its 120-model MC gate. ' + ('Yellow diagonal stripes mark the angular buffer excluded by the analysis definition.' if channel == 'two_mu' else 'The common isolation boundary 0.3 and angular boundary 2.0 define the ABCD regions.'), caution='Unreleased bins are NaN. After the MC gate for each displayed rectangle, observations are recovered exactly from the row space of released observations or the combined 05 gated-query cache. ' + ('4μ observations are traceable in the combined query audit. Nominal data are neither read nor displayed. ' if channel == 'four_mu' else '2μ2e observations are reconstructed exactly from previously released values. ') + 'This renderer does not call the raw reader. Partial data releases are not summed to replace the complete ABCD observation.')
        if channel == 'four_mu':
            notes[name]['how_to_read'] = 'Check 120 hypotheses for each folded physical rectangle. Release requires valid max S/B<.1 or finite max S<1. A dotted outline denotes a bin admitted only by the latter. The last [1,2] bin covers physical [1,∞).'
            notes[name]['caution'] = 'The union of the nine additional bins and the 06 ABS-only scan passed an overlap-corrected MC check for each of the 120 hypotheses. Actual zero counts are released with data Var=N. Nominal DD data are neither read nor displayed. This renderer reads only the released, 05 and 06 caches. Overlapping scan yields are not simply added.'
        else:
            notes[name]['how_to_read'] = 'Check 120 hypotheses for each folded physical rectangle. Release requires valid max S/B<.1 or finite max S<1. A dotted outline marks bins admitted only by the latter. The yellow angular buffer remains excluded. The final [1,2] bin includes physical [1,∞).'
            notes[name]['caution'] = 'The physical union of the additional DP display bin and the 2μ ABS-only scan was checked once per hypothesis across all 120 hypotheses after removing overlap. Observations are reconstructed exactly from the existing release and 05 cache, including actual zeros. This renderer calls neither the raw reader nor the cache writer. Nominal data A and the nominal release scope are unchanged.'
    if before != {name: an_llp_planes__digest(path) for name, path in paths.items()}:
        raise AssertionError('An existing source or cache changed while displaying the common 16 bins.')
    actual = an_llp_planes_pd.DataFrame(data_cells)
    an_llp_planes__four_mu_complete_data_check(actual.loc[actual.channel.eq('four_mu')], review_cache)
    an_llp_planes__two_mu_complete_data_check(actual.loc[actual.channel.eq('two_mu')], an_llp_planes_pd.read_csv(paths['two_scan'], float_precision='round_trip'))
    tables = dict(shared_plane_geometry=an_llp_planes_pd.DataFrame(geometry_rows), shared_plane_mc_cells=an_llp_planes_pd.DataFrame(mc_cells), shared_plane_data_cells=actual, shared_plane_bin_gate=an_llp_planes_pd.DataFrame(gates), shared_plane_region_moments=an_llp_planes_pd.DataFrame(moments), shared_plane_flow_conservation=an_llp_planes_pd.DataFrame(conservation), shared_plane_query_audit=an_llp_planes_pd.DataFrame(audits), shared_plane_public_count_inputs=an_llp_planes_pd.DataFrame(public_inputs), shared_plane_reference_validation=an_llp_planes_pd.DataFrame(reference_checks), shared_plane_four_mu_nominal_bin_gate=an_llp_planes_pd.DataFrame(nominal_gate_rows), shared_plane_two_mu_nominal_bin_gate=an_llp_planes_pd.DataFrame(two_nominal_gate_rows), shared_plane_four_mu_absolute_union_audit=union_audit, shared_plane_two_mu_absolute_union_audit=two_union_audit, shared_plane_two_mu_scan_region_gate=two_scan_gates, shared_plane_input_manifest=an_llp_planes_pd.DataFrame([dict(name=name, path=str(path), sha256=before[name], size_bytes=path.stat().st_size, read_only=True) for name, path in paths.items()]), shared_plane_validation=an_llp_planes_pd.DataFrame([dict(check='All channels and WPs use the same 16 exact native-edge display bins', passed=True), dict(check='All native MC models preserve physical sumw/sumw2 with isolation>=2 folded exactly once', passed=True), dict(check='Every ABCD region mask and MC moment is preserved for background and all 120 hypotheses', passed=True), dict(check='Each displayed Data rectangle passes the direct 120-model gate after overflow folding', passed=True), dict(check='Both channels use regionwise all-120-model relative-or-absolute gates; 2mu angular buffer stays excluded', passed=True), dict(check='4mu 48 folded bins reproduce complete public ABCD Data and count variances', passed=True), dict(check='2mu 36 non-buffer folded bins reproduce complete public ABCD Data and count variances', passed=True), dict(check='New 4mu plane bins plus frozen06 ABS-only scan have max union signal below one over all120 hypotheses', passed=True), dict(check='New 2mu plane bins plus 2mu ABS-only scans have max physical-union signal below one over all120 hypotheses', passed=True), dict(check='2mu nominal OR bin gates are MC-only and do not change nominal DATA disclosure', passed=True), dict(check='Released counts reconstruct exactly from gated public/05 union rectangles', passed=True), dict(check='Only the selected 4mu isolation0.3 working point is generated', passed=True), dict(check='4mu complete ABCD moments match the frozen notebook04 iso03 reference', passed=True), dict(check='No raw Data/MC reader or cache writer is called and all source hashes are unchanged', passed=True)]))
    return dict(figures=figures, tables=tables, notes=notes, metadata=dict(xedges=an_llp_planes_X_EDGES.tolist(), yedges=an_llp_planes_Y_EDGES.tolist(), visible_bins=16, viewport=dict(isolation=[0.0, 2.0], angle=[0.0, float(an_llp_planes_np.pi)]), angular_flow='underflow folded into first and overflow into last displayed angle bin', isolation_tail='I>=2 is already included once in the last displayed [1,2] bin, whose physical range is [1,infinity)', isolation_overflow_folded=True, isolation_overflow_start=2.0, last_displayed_isolation_bin=[1.0, 2.0], last_physical_isolation_bin='[1,infinity)', overflow_audit_is_subset_of_displayed=True, direct_bin_gate_after_folding=True, cases=[dict(name=name, channel=channel, **spec) for name, channel, spec in an_llp_planes_CASES], benchmarks=benchmarks, original_DATA_files_opened=0, original_MC_files_opened=0, new_raw_DATA_queries=0, cache_files_written=0, source_files_unchanged=True, nominal_two_mu_DATA_A_evaluated=False, nominal_four_mu_DATA_ABCD_evaluated=False, nominal_two_mu_DATA_scope_unchanged=True, four_mu_primary_iso=0.3, four_mu_reference='frozen notebook04 comparison_iso=0.3', four_mu_nominal_data_status='PROTECTED; postdoc review pending; no nominal DATA opened', released_distinct_rectangles=len(audits), source_05_gated_union_cache=True, output_dir=str(output_dir), source_06_OR_review_cache=True, four_mu_bin_gate='valid max S/B<0.1 OR finite all-120 max S<1; no lifetime exclusions', four_mu_new_OR_bins=int(actual.loc[actual.channel.eq('four_mu'), 'rescued_by_signal_lt1'].sum()), four_mu_combined_absolute_union_max=float(union_audit.combined_union_sumw.max()), four_mu_combined_absolute_union_worst=union_audit.loc[union_audit.combined_union_sumw.idxmax(), 'sample'], two_mu_bin_gate='valid max S/B<0.1 OR finite all-120 max S<1; no lifetime exclusions', two_mu_new_OR_gate_bins=int(actual.loc[actual.channel.eq('two_mu'), 'rescued_by_signal_lt1'].sum()), two_mu_new_OR_bins=int(actual.loc[actual.channel.eq('two_mu') & actual.display_allowed, 'rescued_by_signal_lt1'].sum()), two_mu_new_OR_released_bins=int(actual.loc[actual.channel.eq('two_mu') & actual.display_allowed, 'rescued_by_signal_lt1'].sum()), two_mu_combined_absolute_union_max=float(two_union_audit.combined_union_sumw.max()), two_mu_combined_absolute_union_worst=two_union_audit.loc[two_union_audit.combined_union_sumw.idxmax(), 'sample'], source_fingerprints=dict(two_mu=saved_two['fingerprint'], four_mu=saved_four['fingerprint'])))

def an_llp_planes_four_mu_plane_queries(inputs):
    'Return folded MC-gated queries using the 0–2 display range and physical [1,∞) final bin.'
    fourmu_base = _an_module('abcd_an_4mu')
    queries = {}
    for state in an_llp_planes_STATES:
        background, signals = fourmu_base._window_planes(inputs, state, 150.0, 400.0)
        geometry, masks = an_llp_planes__geometry(background)
        identity = dict(channel='four_mu', plane=state, mass_low=150.0, mass_high=400.0)
        rows = an_llp_planes__gate_cells(background, signals, geometry, masks, identity)
        for row in rows:
            if not row['mc_gate_pass']:
                continue
            query = dict(identity, **dict(zip(('physical_xlow', 'physical_xhigh', 'physical_ylow', 'physical_yhigh'), an_llp_planes__bounds(row))), mc_gate_pass=True, query_kind='05 common16bin 4mu OR Data', region='bin', **{name: row[name] for name in ('old_strict_pass', 'absolute_signal_pass', 'new_OR_pass', 'rescued_by_signal_lt1', 'all120_signal_valid', 'all_signal_models_valid', 'purity_pass', 'background', 'var_background', 'signal_max', 'var_signal_max', 'max_S_B', 'worst_sample')})
            queries[an_llp_planes__key(state, 150.0, 400.0, an_llp_planes__bounds(row))] = query
    return queries

def an_llp_planes__four_mu_reference_checks(contexts, spec, reference):
    'Use the .3 comparison table from 04 as a read-only regression reference.'
    selected = reference.loc[an_llp_planes_np.isclose(reference.comparison_iso, 0.3)].copy()
    if len(selected) != 16:
        raise AssertionError('The fixed 04 iso03 comparison requires 16 rows for DD/PP/PD/DP × ABCD.')
    for field, value in spec.items():
        an_llp_planes_np.testing.assert_allclose(selected[field], value, rtol=0, atol=1e-12)
    checks = []
    for state, context in contexts.items():
        models = sorted(context['signals'])
        for region, bounds in an_llp_planes__region_bounds(spec).items():
            rows = selected.loc[selected.plane.eq(state) & selected.region.eq(region) & selected.mass_low.eq(context['identity']['mass_low']) & selected.mass_high.eq(context['identity']['mass_high'])]
            if len(rows) != 1:
                raise AssertionError('The physical selection is not unique in the 04 iso03 reference.')
            old = rows.iloc[0]
            mask = an_llp_planes__mask(context['background'], bounds)
            background = float(context['background']['values'][mask].sum())
            variance = float(context['background']['variances'][mask].sum())
            signal = an_llp_planes_np.asarray([context['signals'][name]['values'][mask].sum() for name in models])
            signal_variance = an_llp_planes_np.asarray([context['signals'][name]['variances'][mask].sum() for name in models])
            worst = int(an_llp_planes_np.argmax(signal))
            an_llp_planes_np.testing.assert_allclose([background, variance, signal[worst], signal_variance[worst]], [old.background, old.var_background, old.signal_max, old.var_signal_max], rtol=1e-12, atol=1e-10)
            if models[worst] != old.worst_sample:
                raise AssertionError('The same maximizing signal hypothesis as in 04 iso03 is required.')
            valid_signal = bool(an_llp_planes_np.isfinite(signal).all() and (signal >= 0).all() and an_llp_planes_np.isfinite(signal_variance).all() and (signal_variance >= 0).all())
            valid_background = bool(an_llp_planes_np.isfinite([background, variance]).all() and variance >= 0)
            relative = bool(valid_signal and valid_background and (background > 1e-08) and (signal[worst] / background < 0.1))
            absolute = bool(valid_signal and valid_background and (signal[worst] < 1.0))
            checks.append(dict(context['identity'], region=region, background=background, var_background=variance, signal_max=float(signal[worst]), var_signal_max=float(signal_variance[worst]), worst_sample=models[worst], reference_comparison_iso=0.3, old_strict_pass=relative, purity_pass=relative, absolute_signal_pass=absolute, new_OR_pass=relative or absolute, rescued_by_signal_lt1=absolute and (not relative), all_signal_models_valid=valid_signal, nominal_DATA_evaluated=False, reference_kind='Frozen notebook04 iso03 MC; no source selection changed', passed=True))
    return checks

def an_llp_planes__four_mu_review_counts(path, MC_fingerprint):
    """Validate the frozen06 actual-VR cache without reopening its generation inputs."""
    mass = _an_module('abcd_an_4mu_mass')
    cache = an_llp_planes__load(path)
    if cache['MC_fingerprint'] != MC_fingerprint or cache['reader_fingerprint'] != mass._primary_reader_signature():
        raise AssertionError('The MC/VR-reader fingerprint of the 06 OR cache differs from the current inputs.')
    body = dict(cache_version=cache['cache_version'], policy=cache['policy'], MC_fingerprint=cache['MC_fingerprint'], reader_fingerprint=cache['reader_fingerprint'], input_DATA_records=cache['input_DATA_records'], source_records=cache['source_records'], query_keys=sorted(cache['counts']))
    fingerprint = an_llp_planes_hashlib.sha256(an_llp_planes_json.dumps(body, sort_keys=True).encode()).hexdigest()
    count_fingerprint = an_llp_planes_hashlib.sha256(an_llp_planes_json.dumps([(key, cache['counts'][key]) for key in sorted(cache['counts'])], sort_keys=True).encode()).hexdigest()
    if fingerprint != cache['fingerprint'] or count_fingerprint != cache['count_fingerprint']:
        raise AssertionError('The stored provenance or count checksum of the 06 OR cache does not match.')
    for key, value in cache['counts'].items():
        if key[0] not in an_llp_planes_STATES or key[1:3] != (150.0, 400.0) or (not an_llp_planes_np.isfinite(value)) or (value < 0) or (value != round(value)):
            raise AssertionError('The 06 OR cache may contain only authorized integer VR observations at 150–400.')
    return cache

def an_llp_planes__four_mu_complete_data_check(frame, review):
    """The complete folded16 view must reproduce the independent public ABCD yields."""
    if len(frame) != 48 or not frame.display_allowed.all():
        raise AssertionError('The current 4μ OR display requires all 48 actual observations.')
    points = [point for point in review['points'] if point['scan_family'] == 'isolation' and point['scan_value'] == 0.3]
    if len(points) != 3:
        raise AssertionError('The released .3 baseline in the 06 cache is required in all three VRs.')
    for point in points:
        selected = frame.loc[frame.plane.eq(point['plane'])]
        for region in 'ABCD':
            part = selected.loc[selected.region.eq(region)]
            expected = review['counts'][point['_query_keys'][region]]
            an_llp_planes_np.testing.assert_array_equal(part.data, part.var_data)
            an_llp_planes_np.testing.assert_allclose([part.data.sum(), part.var_data.sum()], [expected, expected], rtol=0, atol=0)

def an_llp_planes__four_mu_absolute_union_audit(contexts, review):
    """Sum each hypothesis once over new display cells plus frozen06 ABS-only scans."""
    models = sorted(contexts['PP']['signals'])
    if len(models) != 120:
        raise AssertionError('The union check also requires 120 hypotheses with no lifetime exclusions.')
    records = an_llp_planes_pd.DataFrame(review['region_gates'])
    records = records.loc[records.absolute_pass & ~records.relative_pass]
    totals = {name: an_llp_planes_np.zeros(120) for name in ('scan_union_sumw', 'scan_union_sumw2', 'new_plane_union_sumw', 'new_plane_union_sumw2', 'overlap_sumw', 'overlap_sumw2', 'combined_union_sumw', 'combined_union_sumw2', 'additional_plane_outside_scan_sumw', 'additional_plane_outside_scan_sumw2')}
    state_values, background_union, new_bins = ({}, 0.0, 0)
    for state in an_llp_planes_STATES:
        context = contexts[state]
        background = context['background']
        signals = context['signals']
        if sorted(signals) != models:
            raise AssertionError('Each state union must sum over the same 120 hypotheses.')
        scan_mask = an_llp_planes_np.zeros_like(background['values'], bool)
        for row in records.loc[records.plane.eq(state)].to_dict('records'):
            scan_mask |= an_llp_planes__mask(background, an_llp_planes__region_bounds(row)[row['region']])
        plane_mask = an_llp_planes_np.zeros_like(scan_mask)
        for row, mask in zip(context['gate'], context['masks']):
            if row['rescued_by_signal_lt1']:
                plane_mask |= mask
                new_bins += 1
        masks = dict(scan_union=scan_mask, new_plane_union=plane_mask, overlap=scan_mask & plane_mask, combined_union=scan_mask | plane_mask, additional_plane_outside_scan=plane_mask & ~scan_mask)
        values = an_llp_planes_np.asarray([signals[name]['values'] for name in models])
        variances = an_llp_planes_np.asarray([signals[name]['variances'] for name in models])
        for label, mask in masks.items():
            totals[label + '_sumw'] += an_llp_planes_np.einsum('xy,mxy->m', mask, values)
            totals[label + '_sumw2'] += an_llp_planes_np.einsum('xy,mxy->m', mask, variances)
        state_values[state + '_combined_sumw'] = an_llp_planes_np.einsum('xy,mxy->m', masks['combined_union'], values)
        state_values[state + '_combined_sumw2'] = an_llp_planes_np.einsum('xy,mxy->m', masks['combined_union'], variances)
        background_union += float(background['values'][masks['combined_union']].sum())
    for suffix in ('sumw', 'sumw2'):
        an_llp_planes_np.testing.assert_allclose(totals['combined_union_' + suffix], totals['scan_union_' + suffix] + totals['new_plane_union_' + suffix] - totals['overlap_' + suffix], rtol=1e-12, atol=1e-12)
    if not an_llp_planes_np.isfinite(totals['combined_union_sumw']).all() or an_llp_planes_np.any(totals['combined_union_sumw'] >= 1.0):
        raise AssertionError('The physical union of the extra 2D bins and the 06 ABS-only scan must contain less than one expected event for every hypothesis.')
    return an_llp_planes_pd.DataFrame(dict(sample=models, matching_4Mu=[name.startswith('4Mu_') for name in models], **totals, **state_values, background_combined_union=background_union, scan_ABS_only_region_definitions=len(records), new_OR_only_display_bins=new_bins, physical_overlap_removed=True, states_disjoint=True, nominal_DATA_evaluated=False, combined_union_less_than_one=True))

def an_llp_planes_two_mu_plane_queries(inputs):
    """Return only OR-approved, non-buffer 2mu VR cells; never nominal DATA."""
    queries = {}
    spec = an_llp_planes_CASES[0][2]
    for state in an_llp_planes_STATES:
        high = 400.0 if state == 'DP' else 800.0
        background = inputs['backgrounds'][state, 'intermediate']
        signals = inputs['signals'][state, 'intermediate']
        geometry, masks = an_llp_planes__geometry(background)
        identity = dict(channel='two_mu', plane=state, mass_low=150.0, mass_high=high)
        for row in an_llp_planes__gate_cells(background, signals, geometry, masks, identity):
            if not row['mc_gate_pass'] or an_llp_planes__region(row, spec) == 'buffer':
                continue
            query = dict(identity, **dict(zip(('physical_xlow', 'physical_xhigh', 'physical_ylow', 'physical_yhigh'), an_llp_planes__bounds(row))), mc_gate_pass=True, gate_pass=True, query_kind='05 common16bin 2mu OR Data', region='bin', **{name: row[name] for name in ('old_strict_pass', 'absolute_signal_pass', 'new_OR_pass', 'rescued_by_signal_lt1', 'all120_signal_valid', 'all_signal_models_valid', 'purity_pass', 'background', 'var_background', 'signal_max', 'var_signal_max', 'max_S_B', 'worst_sample', 'gate_policy')})
            queries[an_llp_planes__key(state, 150.0, high, an_llp_planes__bounds(row))] = query
    return queries

def an_llp_planes__two_mu_additional_public_counts(paths):
    """Validate stored provenance, then reuse only already counted 2mu VR rows."""
    import ast
    cache = an_llp_planes__load(paths['two_union'])
    records = cache.get('input_records', [])
    reference = an_llp_planes_pd.read_csv(paths['two_data_manifest']).set_index('path')
    if len(records) != 68:
        raise AssertionError('The 2μ 05 cache requires stored provenance for the 68 original data files.')
    for record in records:
        old = reference.loc[record['path']]
        if (record['sha256'], record['size_bytes']) != (old.sha256, old.size_bytes):
            raise AssertionError('Stored hashes or sizes in the 2μ 05 cache differ from the original 02 data.')
    names = {'_read_new_data', '_rectangles', '_key'}
    tree = _an_logical_tree('abcd_llp_2mu2e')
    code = [ast.dump(node, include_attributes=False) for node in tree.body if isinstance(node, ast.FunctionDef) and node.name in names]
    fingerprint = an_llp_planes_hashlib.sha256(an_llp_planes_json.dumps(dict(data=records, code=code, common=an_llp_planes__digest(paths['two_common']), guard=an_llp_planes__digest(paths['two_guard'])), sort_keys=True).encode()).hexdigest()
    if cache.get('fingerprint') != fingerprint:
        raise AssertionError('The stored data/reader fingerprint in the 2μ 05 cache differs.')
    result = []
    for key, value in cache['counts'].items():
        if key[0] not in an_llp_planes_STATES:
            continue
        high = 400.0 if key[0] == 'DP' else 800.0
        if key[1:3] != (150.0, high):
            raise AssertionError('The input to the 2μ 05 plane cache must be an authorized VR mass window.')
        result.append((key, value, '05_gated_union_cache'))
    public = an_llp_planes_pd.read_csv(paths['two_scan'], float_precision='round_trip')
    public = public.loc[public.display_allowed & public.plane.isin(an_llp_planes_STATES)]
    for row in public.to_dict('records'):
        high = 400.0 if row['plane'] == 'DP' else 800.0
        if row['mass_low'] != 150.0 or row['mass_high'] != high:
            continue
        for region, bounds in an_llp_planes__region_bounds(row).items():
            result.append((an_llp_planes__key(row['plane'], 150.0, high, bounds), row[region], '02_public_final_mass_scan'))
    return result

def an_llp_planes__two_mu_absolute_union_audit(contexts):
    """Audit each 2mu hypothesis once over OR-only scans and released display bins."""
    models = sorted(contexts['PP']['signals'])
    if len(models) != 120:
        raise AssertionError('The 2μ union also requires 120 hypotheses with no lifetime exclusions.')
    spec = an_llp_planes_CASES[0][2]
    totals = {name: an_llp_planes_np.zeros(120) for name in ('scan_union_sumw', 'scan_union_sumw2', 'new_plane_union_sumw', 'new_plane_union_sumw2', 'overlap_sumw', 'overlap_sumw2', 'combined_union_sumw', 'combined_union_sumw2', 'additional_plane_outside_scan_sumw', 'additional_plane_outside_scan_sumw2')}
    state_values, backgrounds, background_variances = ({}, {}, {})
    all_regions, region_definitions, rescued_points, new_bins = ([], 0, 0, 0)
    for state in an_llp_planes_STATES:
        context = contexts[state]
        background, signals = (context['background'], context['signals'])
        if sorted(signals) != models:
            raise AssertionError('Each 2μ state union must sum over the same 120 hypotheses.')
        scan_mask = an_llp_planes_np.zeros_like(background['values'], bool)
        candidates = [('isolation', float(value), dict(spec, a_iso=float(value), b_iso=float(value))) for value in background['xedges'] if value > 0]
        candidates += [('angular', float(value), dict(spec, c_phi=float(value))) for value in background['yedges'] if 0.5 <= value <= spec['a_phi']]
        for family, value, candidate in candidates:
            bounds = an_llp_planes__region_bounds(candidate)
            geometry = [dict(region=region, **dict(zip(('physical_xlow', 'physical_xhigh', 'physical_ylow', 'physical_yhigh'), bounds[region]))) for region in 'ABCD']
            masks = an_llp_planes_np.asarray([an_llp_planes__mask(background, bounds[region]) for region in 'ABCD'])
            identity = dict(context['identity'], scan_family=family, scan_value=value, **candidate)
            regions = an_llp_planes__gate_cells(background, signals, geometry, masks, identity)
            old = all((row['old_strict_pass'] for row in regions))
            released = all((row['new_OR_pass'] for row in regions))
            rescued_points += int(released and (not old))
            for row, mask in zip(regions, masks):
                row.update(point_old_strict_pass=old, point_new_OR_pass=released, point_rescued_by_signal_lt1=released and (not old), source='MC', nominal_DATA_evaluated=False)
                all_regions.append(row)
                if released and row['rescued_by_signal_lt1']:
                    scan_mask |= mask
                    region_definitions += 1
        plane_mask = an_llp_planes_np.zeros_like(scan_mask)
        for row, mask in zip(context['gate'], context['masks']):
            if row['rescued_by_signal_lt1'] and (not row['is_buffer']):
                plane_mask |= mask
                new_bins += 1
        masks = dict(scan_union=scan_mask, new_plane_union=plane_mask, overlap=scan_mask & plane_mask, combined_union=scan_mask | plane_mask, additional_plane_outside_scan=plane_mask & ~scan_mask)
        values = an_llp_planes_np.asarray([signals[name]['values'] for name in models])
        variances = an_llp_planes_np.asarray([signals[name]['variances'] for name in models])
        for label, mask in masks.items():
            totals[label + '_sumw'] += an_llp_planes_np.einsum('xy,mxy->m', mask, values)
            totals[label + '_sumw2'] += an_llp_planes_np.einsum('xy,mxy->m', mask, variances)
            backgrounds[label] = backgrounds.get(label, 0.0) + float(background['values'][mask].sum())
            background_variances[label] = background_variances.get(label, 0.0) + float(background['variances'][mask].sum())
        state_values[state + '_combined_sumw'] = an_llp_planes_np.einsum('xy,mxy->m', masks['combined_union'], values)
        state_values[state + '_combined_sumw2'] = an_llp_planes_np.einsum('xy,mxy->m', masks['combined_union'], variances)
    for suffix in ('sumw', 'sumw2'):
        an_llp_planes_np.testing.assert_allclose(totals['combined_union_' + suffix], totals['scan_union_' + suffix] + totals['new_plane_union_' + suffix] - totals['overlap_' + suffix], rtol=1e-12, atol=1e-12)
    if not an_llp_planes_np.isfinite(totals['combined_union_sumw']).all() or not an_llp_planes_np.isfinite(totals['combined_union_sumw2']).all() or an_llp_planes_np.any(totals['combined_union_sumw'] < 0.0) or an_llp_planes_np.any(totals['combined_union_sumw2'] < 0.0) or an_llp_planes_np.any(totals['combined_union_sumw'] >= 1.0):
        raise AssertionError('The physical union of the additional 2μ 2D bins and ABS-only scan must contain less than one expected event for every hypothesis.')
    audit = an_llp_planes_pd.DataFrame(dict(sample=models, matching_2Mu2E=[name.startswith('2Mu2E_') for name in models], **totals, **state_values, background_combined_union=backgrounds['combined_union'], background_combined_union_variance=background_variances['combined_union'], background_combined_union_error=an_llp_planes_np.sqrt(background_variances['combined_union']), background_combined_union_neff=backgrounds['combined_union'] ** 2 / background_variances['combined_union'] if background_variances['combined_union'] > 0 else an_llp_planes_np.nan, scan_ABS_only_region_definitions=region_definitions, rescued_scan_points=rescued_points, new_OR_only_display_bins=new_bins, physical_overlap_removed=True, states_disjoint=True, signal_hypotheses=120, all_signal_models_valid=True, nominal_DATA_evaluated=False, combined_union_less_than_one=True))
    return (audit, an_llp_planes_pd.DataFrame(all_regions))

def an_llp_planes__two_mu_complete_data_check(frame, reference):
    """Complete non-buffer folded cells must preserve the already public 2mu ABCD."""
    if len(frame) != 48 or int(frame.display_allowed.sum()) != 36:
        raise AssertionError('The 2μ OR display must retain 36 observations and 12 excluded buffer bins.')
    an_llp_planes_np.testing.assert_array_equal(frame.display_allowed, ~frame.is_buffer)
    selected = reference.loc[reference.scan_axis.eq('c_phi') & reference.display_allowed]
    for field, value in an_llp_planes_CASES[0][2].items():
        selected = selected.loc[an_llp_planes_np.isclose(selected[field], value, rtol=0, atol=1e-12)]
    for state in an_llp_planes_STATES:
        old = selected.loc[selected.plane.eq(state)]
        if len(old) != 1:
            raise AssertionError('The independent released ABCD reference for the current 2μ WP must be unique in each state.')
        current = frame.loc[frame.plane.eq(state) & frame.display_allowed]
        for region in 'ABCD':
            part = current.loc[current.region.eq(region)]
            expected = float(old.iloc[0][region])
            an_llp_planes_np.testing.assert_array_equal(part.data, part.var_data)
            an_llp_planes_np.testing.assert_allclose([part.data.sum(), part.var_data.sum()], [expected, expected], rtol=0, atol=0)
# END AN MODULE: abcd_llp_planes
