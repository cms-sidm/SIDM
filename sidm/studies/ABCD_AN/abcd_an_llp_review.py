"""Render the LLP figures and their validation tables for notebook 05.

The November review and the CMS-labelled slides share the underlying 05 tables.
The loose-displacement closure plot also uses the released 07 control regions.
"""

import hashlib
import json
import pickle
from io import BytesIO
from math import erf, sqrt
from pathlib import Path

import matplotlib as mpl
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, Normalize
from matplotlib.legend_handler import HandlerTuple
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.ticker import FixedLocator, FuncFormatter, LogFormatterMathtext
from matplotlib.transforms import Bbox, ScaledTranslation
import mplhep as hep
import numpy as np
import pandas as pd
from PIL import Image
from scipy.stats import chi2
import yaml

from abcd_an_common import (
    an_llp_planes_CASES as CASES,
    an_llp_planes_X_EDGES as X_EDGES,
    an_llp_planes_Y_EDGES as Y_EDGES,
    an_llp_planes__data_figure,
    an_llp_planes__draw_plane as _draw_plane,
    an_mc_buffer_regions,
)
from abcd_an_plots import (
    an_llp_report__symbolic_axes as _symbolic_axes,
    an_llp_scan_plots_ANGLE_LABEL as ANGLE_LABEL,
    an_llp_scan_plots_ISO_LABEL as ISO_LABEL,
    an_llp_scan_plots_LEADING_ISO_LABEL as LEADING_ISO_LABEL,
    an_llp_scan_plots_PREDICTION_COLOR as SCAN_PREDICTION_COLOR,
    an_llp_scan_plots_PREDICTION_ALPHA as SCAN_PREDICTION_ALPHA,
    an_llp_scan_plots__ratio_moments as _ratio_moments,
    an_llp_scan_plots_closure_scan_figure,
    an_llp_scan_plots_style_axes as style_scan_axes,
    an_signal_yield_safety__review_scan_figure,
)


# Review style and released-table reader

COLORS = {
    'QCD': '#8B2BB8', 'DY': '#B5AB70',
    'TTJets': '#3D91D4', 'Diboson': '#777B87',
    'background': '#2878AE', 'signal': '#B32424',
    'prediction': '#B32424', 'observed': '#222222',
}
STYLE = {
    'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans'],
    'font.size': 11, 'axes.titlesize': 12, 'axes.labelsize': 12,
    'xtick.labelsize': 10, 'ytick.labelsize': 10, 'legend.fontsize': 9,
    'axes.linewidth': .8, 'figure.dpi': 110, 'savefig.dpi': 150,
    'savefig.facecolor': 'white', 'figure.facecolor': 'white',
    'mathtext.fontset': 'dejavusans',
}


def load_table(root, name):
    """Read one frozen report table without invoking its report builder."""
    return pd.read_csv(Path(root) / '05_LLP_update_outputs' / 'tables' /
                       (name.removesuffix('.csv') + '.csv'),
                       float_precision='round_trip')


def cms_label(ax, data=False):
    """Use the CMS label at each quantitative panel, at a modest font size."""
    return hep.cms.text('Work in progress' if data else 'Simulation',
                        ax=ax, loc=0, fontsize=10)


def style_axis(ax):
    """Keep common axes typography without imposing a numerical range."""
    ax.set_axisbelow(True)
    ax.grid(axis='y', color='0.9', linewidth=.6)
    ax.tick_params(direction='in', top=True, right=True)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color('0.3')
        spine.set_linewidth(.8)


def bool_column(frame, name, default=True):
    """Read explicit CSV booleans; a missing status is never inferred from NaN."""
    if name not in frame:
        return pd.Series(default, index=frame.index)
    return frame[name].astype(str).str.lower().isin(('true', '1'))


# Nominal baseline projections

BASELINE_STACK_ORDER = ('Diboson', 'TTJets', 'DY', 'QCD')
BACKGROUND_COLORS = {
    'Diboson': '#717581', 'TTJets': '#3f90da',
    'DY': '#b9ac70', 'QCD': '#832db6',
}
BACKGROUND_LABELS = {'Diboson': 'Diboson', 'TTJets': 'TT', 'DY': 'DY', 'QCD': 'QCD'}
BASELINE_BENCHMARKS = {
    'two_mu': '2Mu2E_800GeV_1p2GeV_1p2mm',
    'four_mu': '4Mu_800GeV_5p0GeV_5p0mm',
}


def _split(edges, threshold):
    matches = np.flatnonzero(np.isclose(edges, threshold, rtol=0, atol=1e-12))
    if len(matches) != 1:
        raise AssertionError('Requested boundary is not a unique native bin edge.')
    return int(matches[0]) + 1


def _sum_planes(planes, components=False):
    planes = list(planes)
    reference = planes[0]
    for plane in planes:
        for name in ('xedges', 'yedges'):
            np.testing.assert_array_equal(plane[name], reference[name])
    result = dict(values=sum(p['values'] for p in planes),
                  variances=sum(p['variances'] for p in planes),
                  xedges=reference['xedges'], yedges=reference['yedges'])
    if components:
        result['components'] = {}
        for component in BASELINE_STACK_ORDER:
            entries = [p['components'][component] for p in planes
                       if component in p.get('components', {})]
            result['components'][component] = {
                field: sum((entry[field] for entry in entries),
                           np.zeros_like(result[field]))
                for field in ('values', 'variances')}
    return result


def _load_planes(root):
    with (root/'02_2MU2E_AN_extended_MJJ_outputs/cache/full_mc.pkl').open('rb') as handle:
        result = pickle.load(handle)['result']
    planes = {'two_mu': {
        'Background MC': result['backgrounds'][('DD', 'nominal')],
        'Signal': result['signals'][('DD', 'nominal')][BASELINE_BENCHMARKS['two_mu']]}}
    del result
    with (root/'03_4MU_AN_outputs/cache/native_4mu.pkl').open('rb') as handle:
        inputs = pickle.load(handle)['inputs']
    keys = [key for key in inputs['native_backgrounds']
            if key[0] == 'DD' and key[1] >= 150.]
    if not any(np.isinf(key[2]) for key in keys):
        raise AssertionError('Nominal DD must include the unbounded high-mass tail.')
    planes['four_mu'] = {
        'Background MC': _sum_planes((inputs['native_backgrounds'][key] for key in keys),
                                     components=True),
        'Signal': _sum_planes(inputs['native_signals'][key][BASELINE_BENCHMARKS['four_mu']]
                              for key in keys)}
    return planes


def _projection(plane, variable, angle):
    if variable == 'mu_iso':
        selection = (slice(None), slice(_split(plane['yedges'], angle), None))
        axis, edges = 1, plane['xedges']
    else:
        selection = (slice(_split(plane['xedges'], 0.),
                           _split(plane['xedges'], .3)), slice(None))
        axis, edges = 0, plane['yedges']
    return (plane['values'][selection].sum(axis=axis),
            plane['variances'][selection].sum(axis=axis), np.asarray(edges))


def _projection_table(channel, sample, component, variable, projection, angle):
    values, variances, edges = projection
    rows = []
    last_visible = _split(edges, 2.) if variable == 'mu_iso' else len(values)-1
    for index in range(1, last_visible):
        low, high = edges[index-1:index+1]
        width = high-low
        rows.append(dict(low=low, high=high, kind='visible', displayed=True,
                         native_bins=1, sumw=values[index], sumw2=variances[index],
                         density=values[index]/width,
                         density_variance=variances[index]/width**2))
    for low, high, indices, kind in (
            (-np.inf, edges[0], slice(0, 1), 'underflow'),
            (edges[last_visible-1], np.inf, slice(last_visible, None), 'overflow')):
        rows.append(dict(low=low, high=high, kind=kind, displayed=False,
                         native_bins=len(values[indices]),
                         sumw=values[indices].sum(), sumw2=variances[indices].sum(),
                         density=np.nan, density_variance=np.nan))
    frame = pd.DataFrame(rows)
    frame['error'] = np.sqrt(frame.sumw2)
    frame['density_error'] = np.sqrt(frame.density_variance)
    frame['channel'] = channel
    frame['sample'] = sample
    frame['component'] = component
    frame['variable'] = variable
    frame['mass_low'] = 150.
    frame['mass_high'] = np.inf
    frame['partner_iso_low'], frame['partner_iso_high'] = 0., .5
    frame['companion_cut'] = (f'abs_dphi >= {angle:g}' if variable == 'mu_iso'
                              else '0 <= leading isolation < 0.3' if channel == 'four_mu'
                              else '0 <= muon isolation < 0.3')
    frame['signal_normalization'] = 'Stored model cross section; no additional scaling'
    np.testing.assert_allclose([frame.sumw.sum(), frame.sumw2.sum()],
                               [values.sum(), variances.sum()], rtol=1e-12, atol=1e-12)
    shown = frame.loc[frame.displayed]
    widths = shown.high-shown.low
    np.testing.assert_allclose([np.sum(shown.density*widths),
                                np.sum(shown.density_variance*widths**2)],
                               [shown.sumw.sum(), shown.sumw2.sum()],
                               rtol=1e-12, atol=1e-12)
    return frame


def _validate_sources(root, channel, planes, projections, angle):
    baseline = load_table(root, channel+'_baseline_1d')
    if 'case' in baseline:
        baseline = baseline.loc[baseline['case'].eq('current')]
    case = 'fixed_A_angle_buffer' if channel == 'two_mu' else 'current'
    for name, plane in planes.items():
        sample = 'Background MC' if name == 'Background MC' else BASELINE_BENCHMARKS[channel]
        for axis, variable in ((0, 'mu_iso'), (1, 'abs_dphi')):
            part = baseline.loc[baseline['sample'].eq(sample) & baseline.variable.eq(variable)]
            np.testing.assert_allclose(part.value, plane['values'].sum(axis=1-axis),
                                       rtol=1e-12, atol=1e-12)
            np.testing.assert_allclose(part.variance, plane['variances'].sum(axis=1-axis),
                                       rtol=1e-12, atol=1e-12)
        iso, iso_var, _ = projections[name]['mu_iso']
        phi, phi_var, _ = projections[name]['abs_dphi']
        lo, hi = _split(plane['xedges'], 0.), _split(plane['xedges'], .3)
        start = _split(plane['yedges'], angle)
        moment = [iso[lo:hi].sum(), iso_var[lo:hi].sum()]
        np.testing.assert_allclose(moment, [phi[start:].sum(), phi_var[start:].sum()],
                                   rtol=1e-12, atol=1e-12)
        table = load_table(root, channel+('_cases_mc_regions' if name == 'Background MC'
                                          else '_cases_signal_regions'))
        selected = table.loc[table['case'].eq(case) & table.plane.eq('DD') & table.region.eq('A')]
        if name == 'Background MC':
            expected = selected[['background', 'var_background']].iloc[0]
        else:
            expected = selected.loc[selected['sample'].eq(sample), ['S', 'var_S']].iloc[0]
        np.testing.assert_allclose(moment, expected.to_numpy(float), rtol=1e-12, atol=1e-12)


def make_baseline(root):
    """Return native-bin event yields, the unchanged flow table and MC checks."""
    root = Path(root).resolve()
    planes = _load_planes(root)
    rows = []
    with plt.rc_context({**hep.style.CMS,
                         'font.size':11, 'axes.titlesize':12, 'axes.labelsize':13,
                         'xtick.labelsize':10, 'ytick.labelsize':10}):
        fig = plt.figure(figsize=(14., 8.3))
        positions = ((.550, .850), (.120, .420))
        for row, (channel, angle) in enumerate((('two_mu', 2.6), ('four_mu', 2.))):
            source = planes[channel]
            background = source['Background MC']
            components = background.get('components', {})
            if set(components)-set(BASELINE_STACK_ORDER):
                raise AssertionError('Unexpected process category in the background plane.')
            for field in ('values', 'variances'):
                np.testing.assert_allclose(sum((components.get(name, {}).get(field,
                    np.zeros_like(background[field])) for name in BASELINE_STACK_ORDER)),
                    background[field], rtol=1e-12, atol=1e-12)
            projected = {name: {variable: _projection(plane, variable, angle)
                                for variable in ('mu_iso', 'abs_dphi')}
                         for name, plane in source.items()}
            _validate_sources(root, channel, source, projected, angle)
            for col, variable in enumerate(('mu_iso', 'abs_dphi')):
                bottom, top = positions[row]
                ax = fig.add_axes([.080+col*.480, bottom, .415, top-bottom])
                tables = {}
                for name, plane in source.items():
                    tables[name] = _projection_table(channel,
                        'Background MC' if name == 'Background MC' else BASELINE_BENCHMARKS[channel],
                        name, variable, projected[name][variable], angle)
                for component in BASELINE_STACK_ORDER:
                    item = components.get(component, {})
                    plane = dict(values=item.get('values', np.zeros_like(background['values'])),
                                 variances=item.get('variances', np.zeros_like(background['variances'])),
                                 xedges=background['xedges'], yedges=background['yedges'])
                    tables[component] = _projection_table(channel, component, component,
                        variable, _projection(plane, variable, angle), angle)
                # Keep the historical CSV process order, independent of the plot stack.
                rows.extend(tables[key] for key in ('Background MC', 'Signal', 'QCD', 'DY', 'TTJets', 'Diboson'))
                bg = tables['Background MC'].loc[lambda frame: frame.displayed]
                signal = tables['Signal'].loc[lambda frame: frame.displayed]
                edges = np.r_[bg.low.to_numpy(), bg.high.iloc[-1]]
                centers = (bg.high.to_numpy()+bg.low.to_numpy())/2
                total = np.zeros(len(bg))
                for component in BASELINE_STACK_ORDER:
                    yields = tables[component].loc[lambda frame: frame.displayed, 'sumw'].to_numpy(float)
                    if np.any(yields < 0):
                        raise AssertionError('A logarithmic positive stack cannot hide negative MC bins.')
                    ax.stairs(total+yields, edges, baseline=total, fill=True,
                              color=BACKGROUND_COLORS[component], alpha=.6,
                              linewidth=1., zorder=1)
                    total += yields
                np.testing.assert_allclose(total, bg.sumw, rtol=1e-12, atol=1e-12)
                error = bg.error.to_numpy(float)
                valid = (total>0) | (error>0)
                lower = np.where(valid, np.maximum(total-error, 0.), np.nan)
                upper = np.where(valid, total+error, np.nan)
                ax.errorbar(centers[valid], total[valid], yerr=error[valid], fmt='none',
                            ecolor='black', elinewidth=1., capsize=0, zorder=3)
                ax.stairs(signal.sumw.to_numpy(float), edges,
                          color='red', lw=2.5, linestyle='-', zorder=4)
                signal_values = signal.sumw.to_numpy(float)
                signal_valid = signal_values > 0
                ax.errorbar(centers[signal_valid], signal_values[signal_valid],
                            yerr=signal.error.to_numpy(float)[signal_valid],
                            fmt='none', ecolor='red', elinewidth=1., capsize=0, zorder=4)
                positive = np.r_[total[total>0], signal_values[signal_values>0]]
                low_candidates = lower[lower>1e-12*max(float(upper[valid].max()), 1.)]
                ymin = min(positive.min(), low_candidates.min() if len(low_candidates) else positive.min())/3
                ymax = max(float(np.nanmax(upper)), float(signal.sumw.max()))*2
                ax.set_yscale('log')
                ax.set_ylim(ymin, ymax)
                if variable == 'mu_iso':
                    ax.axvline(.3, color='0.25', ls='--', lw=1.)
                    ax.set(xlim=(0., 2.), xlabel=ISO_LABEL if channel == 'two_mu' else LEADING_ISO_LABEL,
                           ylabel='Events')
                    ax.set_xticks([0., .3, .5, 1., 1.5, 2.])
                    ax.set_title(rf'$|\Delta\phi_{{\mathrm{{LJ,LJ}}}}|\geq{angle:g}$ rad', loc='right', fontsize=11)
                else:
                    for boundary in ((2.4, 2.6) if channel == 'two_mu' else (2.,)):
                        ax.axvline(boundary, color='0.25', ls=':' if boundary == 2.4 else '--', lw=1.)
                    ax.set(xlim=(0., np.pi), xlabel=ANGLE_LABEL,
                           ylabel='Events')
                    ticks = [0., 1., 2., 2.4, 2.6, np.pi] if channel == 'two_mu' else [0., 1., 2., np.pi]
                    ax.set_xticks(ticks, [r'$\pi$' if value == np.pi else f'{value:g}' for value in ticks])
                    cut = r'$0\leq I_\mu<0.3$' if channel == 'two_mu' else r'$0\leq\mathrm{Leading}\ I_\mu<0.3$'
                    ax.set_title(cut, loc='right', fontsize=11)
                style_axis(ax)
                ax.grid(False)
                cms_label(ax, data=False)
            model = (r'$2\mu2e$: $m_{\mathcal{B}}=800$ GeV, $m_{Z_d}=1.2$ GeV, $c\tau=1.2$ mm'
                     if channel == 'two_mu' else
                     r'$4\mu$: $m_{\mathcal{B}}=800$ GeV, $m_{Z_d}=5$ GeV, $c\tau=5$ mm')
            fig.text(.080, positions[row][1]+.052, model, fontsize=11, ha='left', va='center')
        handles = [Patch(facecolor=BACKGROUND_COLORS[name], alpha=.6,
                         label=BACKGROUND_LABELS[name]) for name in BASELINE_STACK_ORDER]
        handles += [Line2D([], [], color='black', marker='|', ls='', label='MC stat.'),
                    Line2D([], [], color='red', lw=2.5, label='Signal benchmark')]
        fig.legend(handles=handles, loc='upper center', bbox_to_anchor=(.54, .956),
                   frameon=False, ncol=6, fontsize=10, columnspacing=1.5)
        fig.suptitle(r'Nominal DD MC, $M_{\mathrm{LJ,LJ}}\geq150$ GeV', fontsize=15, y=.993)
        fig.text(.985, .976, r'$59.83\ \mathrm{fb}^{-1}$ (13 TeV)',
                 ha='right', fontsize=9, color='.3')
    transformed = pd.concat(rows, ignore_index=True)
    checks = dict(MC_only_cached_inputs=True, stored_model_cross_sections_reused=True,
                  background_components_sum_to_total=True,
                  original_baseline_projection_moments_reproduced=True,
                  companion_selection_A_moments_reproduced=True,
                  density_integrals_preserve_sumw_and_sumw2=True,
                  isolation_visible_underflow_and_overflow_partition_preserved=True,
                  native_boundaries_preserved_no_interpolation=True,
                  nominal_mass_has_no_upper_bound=True, no_DATA_queries=True,
                  no_source_or_cache_files_written=True,
                  one_reference_signal_per_channel=True,
                  plotting_style_reference='studies/1LJ_CR/06_MuLJ==1_CV_CR_MC_Distribution.ipynb',
                  background_alpha=.6, signal_linewidth=2.5,
                  MC_stat_display='Total background and signal sqrt(sumw2) error bars; unchanged moments',
                  displayed_quantity='Expected events per native bin (sumw); no bin-width division',
                  overflow_and_underflow_preserved_in_table_only=True,
                  both_signal_curves_solid=True,
                  stack_order=list(BASELINE_STACK_ORDER))
    return fig, transformed, checks


# Background composition and weighted-MC support

COMPOSITION_PROCESSES = ('QCD', 'DY', 'TTJets', 'Diboson')
COMPOSITION_STATES = ('DD', 'PP', 'PD', 'DP')
REGIONS = tuple('ABCD')
LOW_STAT_NEFF = 5.0


def make_composition(root):
    """Return two figures, all 32 support cells, and numerical/provenance checks.

    No figure, table, cache, notebook, or event file is written by this helper.
    Reintegrate the current four-muon components from the notebook 03 MC cache.
    """
    root = Path(root)
    paths = {
        'two_mu_components': root / '02_2MU2E_AN_extended_MJJ_outputs' /
            'tables/an_background_composition_table.csv',
        'two_mu_support': root / '05_LLP_update_outputs/tables/two_mu_composition_support.csv',
        'four_mu_components': root / '03_4MU_AN_outputs/cache/native_4mu.pkl',
        'four_mu_vr_components': root / '05_LLP_update_outputs/tables/four_mu_vr_composition.csv',
        'four_mu_support': root / '05_LLP_update_outputs/tables/four_mu_mc_support.csv',
    }
    for path in paths.values():
        if not path.is_file() or path.is_symlink():
            raise AssertionError(f'A frozen regular CSV input is required: {path}')
    two = pd.read_csv(paths['two_mu_components'], float_precision='round_trip')
    four = _four_mu_components(paths['four_mu_components'])
    two_support = load_table(root, 'two_mu_composition_support')
    four_support = load_table(root, 'four_mu_mc_support')
    four_vr = load_table(root, 'four_mu_vr_composition')
    for field, expected in (('a_iso', .3), ('b_iso', .3), ('a_phi', 2.), ('c_phi', 2.)):
        np.testing.assert_allclose(four_support[field], expected, rtol=0, atol=1e-12)
    if set(four_vr['case']) != {'current'}:
        raise AssertionError('Only the current four-muon reference is supported.')

    two_components, two_totals = _validate_components(two, has_total=True)
    four_components, four_totals = _validate_components(four, has_total=False)
    _check_support(two_totals, two_support, 'state', 'sumw', 'sumw2', 'neff')
    _check_support(four_totals, four_support, 'plane', 'background',
                   'var_background', 'neff_background')
    keys = ['state', 'region', 'component']
    expected_vr = four_vr.rename(columns={'plane': 'state', 'value': 'sumw',
                                          'variance': 'sumw2'})
    actual = four_components.loc[four_components.state.ne('DD')].set_index(keys)
    expected_vr = expected_vr.set_index(keys)
    pd.testing.assert_index_equal(actual.sort_index().index, expected_vr.sort_index().index)
    np.testing.assert_allclose(actual.sort_index()[['sumw', 'sumw2']],
                               expected_vr.sort_index()[['sumw', 'sumw2']],
                               rtol=1e-11, atol=1e-10)

    rows = []
    for channel, components, totals in (
            ('2mu2e', two_components, two_totals),
            ('4mu', four_components, four_totals)):
        for state in COMPOSITION_STATES:
            mass_high = np.inf if state == 'DD' else (800. if channel == '2mu2e'
                                                       and state in ('PP', 'PD') else 400.)
            for region in REGIONS:
                total = totals.loc[(state, region)]
                part = components.loc[components.state.eq(state) &
                                      components.region.eq(region)].set_index('component')
                np.testing.assert_allclose(part.mass_low, 150., rtol=0, atol=1e-12)
                np.testing.assert_allclose(part.mass_high.fillna(np.inf), mass_high,
                                           rtol=0, atol=1e-12)
                neff = float(total['sumw'] ** 2 / total['sumw2'])
                row = dict(channel=channel, state=state, region=region,
                           mass_low=150., mass_high=mass_high,
                           sumw=float(total['sumw']), sumw2=float(total['sumw2']),
                           stat_error=float(np.sqrt(total['sumw2'])), neff=neff,
                           low_mc_statistics_display_only=bool(neff < LOW_STAT_NEFF),
                           display_neff_threshold=LOW_STAT_NEFF,
                           neff_is_raw_count=False,
                           selection_changed=False)
                for process in COMPOSITION_PROCESSES:
                    value, variance = part.loc[process, ['sumw', 'sumw2']]
                    row[process + '_sumw'] = float(value)
                    row[process + '_sumw2'] = float(variance)
                    row[process + '_fraction'] = float(value / total['sumw'])
                rows.append(row)
    support = pd.DataFrame(rows)
    low = support.loc[support.low_mc_statistics_display_only]
    checks = dict(
        frozen_report_tables_and_native_mc_only=True, original_DATA_files_opened=0,
        original_MC_files_opened=0, cache_created=False,
        region_cells=len(support), component_cells=len(two_components) + len(four_components),
        two_mu_source_Total_rows_excluded_from_sum=int(two.component.eq('Total').sum()),
        each_process_counted_once=True, process_sum_matches_source_totals=True,
        process_sum_matches_all_32_support_cells=True,
        four_mu_current_VR_components_match=True,
        all_ABCD_cells_examined=True, uncertainty='sqrt(sumw2)',
        neff_definition='sumw**2 / sumw2; effective entries, not raw event counts',
        low_statistics_threshold_display_only=LOW_STAT_NEFF,
        selections_or_masks_changed=False, negative_process_yields_clipped=False,
        low_statistics_cell_count=len(low),
        low_statistics_cells=low[['channel', 'state', 'region', 'neff']].to_dict('records'),
        inputs={name: dict(path=str(path), sha256=_file_sha256(path))
                for name, path in paths.items()})
    with plt.rc_context(STYLE):
        main = _composition_figure(support)
        backup = _support_figure(support)
    return main, backup, support, checks


def _four_mu_components(cache):
    """Integrate each process over the report's fixed four-muon WP and mass windows."""

    with cache.open('rb') as handle:
        backgrounds = pickle.load(handle)['inputs']['native_backgrounds']
    spec = dict(a_iso=.3, a_phi=2., b_iso=.3, c_phi=2.)
    rows = []
    for state in COMPOSITION_STATES:
        high = np.inf if state == 'DD' else 400.
        planes = [plane for (channel, low, upper), plane in backgrounds.items()
                  if channel == state and low >= 150. and upper <= high]
        total = _sum_planes(planes, components=True)
        totals = an_mc_buffer_regions(total, **spec)
        # The original composition tables sum process contributions in alphabetical order.
        for process, payload in sorted(total['components'].items()):
            component = dict(payload, xedges=total['xedges'], yedges=total['yedges'])
            for region, part in an_mc_buffer_regions(component, **spec).items():
                combined = totals[region]
                rows.append(dict(state=state, mass_low=150., mass_high=high, region=region,
                                 component=process, sumw=part['value'], sumw2=part['variance'],
                                 total=combined['value'], total_error=np.sqrt(combined['variance']),
                                 fraction=part['value'] / combined['value']))
    return pd.DataFrame(rows)


def _validate_components(frame, has_total):
    """Require four exclusive components and preserve both weighted moments."""
    keys = ['state', 'region']
    expected_components = set(COMPOSITION_PROCESSES) | ({'Total'} if has_total else set())
    if set(frame.component) != expected_components:
        raise AssertionError('Unexpected process category in frozen composition.')
    if set(frame.state) != set(COMPOSITION_STATES) or set(frame.region) != set(REGIONS):
        raise AssertionError('All four states and all ABCD regions are required.')
    components = frame.loc[frame.component.isin(COMPOSITION_PROCESSES)].copy()
    if (components.duplicated(keys + ['component']).any() or
            len(components) != 64 or
            not components.groupby(keys).size().eq(4).all()):
        raise AssertionError('Every ABCD cell must contain each process exactly once.')
    if (not np.isfinite(components[['sumw', 'sumw2']]).all().all() or
            components[['sumw', 'sumw2']].lt(0).any().any()):
        raise AssertionError('Fraction bars require finite nonnegative stored moments; no clipping is applied.')
    mass = components.groupby(keys)[['mass_low', 'mass_high']].first()
    for state in COMPOSITION_STATES:
        selected = components.loc[components.state.eq(state)]
        np.testing.assert_allclose(selected.mass_low, 150., rtol=0, atol=1e-12)
        expected_high = np.inf if state == 'DD' else float(mass.loc[(state, 'A'), 'mass_high'])
        actual_high = selected.mass_high.fillna(np.inf)
        np.testing.assert_allclose(actual_high, expected_high, rtol=0, atol=1e-12)
    totals = components.groupby(keys)[['sumw', 'sumw2']].sum().sort_index()
    if totals.le(0).any().any():
        raise AssertionError('A nonpositive total weighted moment requires explicit handling.')
    if has_total:
        reference = frame.loc[frame.component.eq('Total')].set_index(keys).sort_index()
        if len(reference) != 16 or not reference.index.is_unique:
            raise AssertionError('Exactly one separate validation Total per cell is required.')
        np.testing.assert_allclose(totals, reference[['sumw', 'sumw2']], rtol=1e-11, atol=1e-10)
    else:
        for _, row in components.iterrows():
            total = totals.loc[(row.state, row.region)]
            np.testing.assert_allclose([row.total, row.total_error ** 2],
                                       total[['sumw', 'sumw2']], rtol=1e-11, atol=1e-10)
    for _, row in components.iterrows():
        np.testing.assert_allclose(row.fraction,
                                  row.sumw / totals.loc[(row.state, row.region), 'sumw'],
                                  rtol=1e-11, atol=1e-12)
    return components, totals


def _check_support(totals, frame, state_field, value_field, variance_field, neff_field):
    reference = frame.rename(columns={state_field: 'state'}).set_index(['state', 'region']).sort_index()
    if not reference.index.is_unique or len(reference) != 16:
        raise AssertionError('The support reference must contain 16 distinct ABCD cells.')
    pd.testing.assert_index_equal(totals.index, reference.index)
    np.testing.assert_allclose(totals, reference[[value_field, variance_field]],
                               rtol=1e-11, atol=1e-10)
    np.testing.assert_allclose(totals.sumw ** 2 / totals.sumw2,
                               reference[neff_field], rtol=1e-11, atol=1e-10)


def _panel_title(channel, state):
    upper = np.inf if state == 'DD' else (800. if channel == '2mu2e' and state in ('PP', 'PD') else 400.)
    mass = (r'$M_{\mathrm{LJ,LJ}}\geq150$ GeV' if np.isinf(upper) else
            rf'$150\leq M_{{\mathrm{{LJ,LJ}}}}<{upper:g}$ GeV')
    return ('Nominal DD' if state == 'DD' else state) + '\n' + mass


def _figure_grid(title):
    fig, axes = plt.subplots(2, 4, figsize=(18., 8.3), squeeze=False)
    fig.subplots_adjust(left=.075, right=.995, bottom=.13, top=.82,
                        wspace=.17, hspace=.72)
    fig.suptitle(title, fontsize=18, y=.985)
    for row, channel in enumerate(('2mu2e', '4mu')):
        for col, state in enumerate(COMPOSITION_STATES):
            ax = axes[row, col]
            style_axis(ax)
            cms_label(ax, data=False)
            ax.set_title(_panel_title(channel, state), pad=29,
                         color='#B32424' if state == 'DD' else 'black')
        pos = axes[row, 0].get_position()
        fig.text(.025, (pos.y0 + pos.y1) / 2,
                 r'$2\mu2e$' if row == 0 else r'$4\mu$',
                 rotation=90, ha='center', va='center', fontsize=17)
    return fig, axes


def _composition_figure(frame):
    fig, axes = _figure_grid('Simulated Background Composition')
    for row, channel in enumerate(('2mu2e', '4mu')):
        for col, state in enumerate(COMPOSITION_STATES):
            ax = axes[row, col]
            part = frame.loc[frame.channel.eq(channel) & frame.state.eq(state)].set_index('region').loc[list(REGIONS)]
            bottom = np.zeros(4)
            for process in COMPOSITION_PROCESSES:
                height = part[process + '_fraction'].to_numpy(float)
                ax.bar(np.arange(4), height, bottom=bottom, color=COLORS[process],
                       edgecolor='white', linewidth=.45, width=.67)
                bottom += height
            np.testing.assert_allclose(bottom, 1., rtol=1e-12, atol=1e-12)
            low = part.low_mc_statistics_display_only.to_numpy(bool)
            ax.bar(np.arange(4)[low], np.ones(low.sum()), width=.67,
                   facecolor='none', edgecolor='0.15', hatch='///', linewidth=.55)
            labels = [rf'{region}' + '\n' + rf'$N_{{\mathrm{{eff}}}}={part.loc[region, "neff"]:.1f}$'
                      for region in REGIONS]
            ax.set(xticks=np.arange(4), xticklabels=labels, ylim=(0., 1.16),
                   yticks=[0., .25, .5, .75, 1.], xlim=(-.6, 3.6))
            ax.tick_params(axis='x', labelsize=10)
            if col == 0:
                ax.set_ylabel('Background MC fraction')
            else:
                ax.tick_params(labelleft=False)
            if low.any():
                ax.text(.5, .975, 'Low MC statistics: ' + ', '.join(np.array(REGIONS)[low]),
                        transform=ax.transAxes, ha='center', va='top', color='0.2', fontsize=10)
    handles = [Patch(facecolor=COLORS[p], label=p) for p in COMPOSITION_PROCESSES]
    handles += [Patch(facecolor='white', edgecolor='0.15', hatch='///',
                      label=r'Low MC statistics: $N_{\mathrm{eff}}<5$')]
    fig.legend(handles=handles, ncol=5, loc='upper center', bbox_to_anchor=(.535, .955),
               frameon=False, fontsize=10)
    fig.text(.535, .035,
             r'$N_{\mathrm{eff}}=(\sum w)^2/\sum w^2$ (effective entries, not raw counts). '
             r'Hatching at $N_{\mathrm{eff}}<5$ is a display warning; no selection or mask changes.',
             ha='center', va='center', fontsize=10)
    return fig


def _yield_label(value, error):
    return f'{value:.3g} ± {error:.3g}'


def _support_figure(frame):
    fig, axes = _figure_grid('Weighted MC Statistical Support')
    for row, channel in enumerate(('2mu2e', '4mu')):
        for col, state in enumerate(COMPOSITION_STATES):
            ax = axes[row, col]
            part = frame.loc[frame.channel.eq(channel) & frame.state.eq(state)].set_index('region').loc[list(REGIONS)]
            ax.grid(False)
            ax.set(xticks=[], yticks=[], xlim=(0, 1), ylim=(0, 1))
            for spine in ax.spines.values():
                spine.set_visible(False)
            cells = [[r, _yield_label(part.loc[r, 'sumw'], part.loc[r, 'stat_error']),
                      f'{part.loc[r, "neff"]:.1f}'] for r in REGIONS]
            table = ax.table(cellText=cells,
                             colLabels=['Region', 'MC yield ± stat.', r'$N_{\mathrm{eff}}$'],
                             cellLoc='center', colWidths=[.16, .60, .24],
                             bbox=(0., .035, 1., .91))
            table.auto_set_font_size(False)
            table.set_fontsize(11)
            for (ir, ic), cell in table.get_celld().items():
                cell.set_edgecolor('0.78')
                cell.set_linewidth(.5)
                if ir == 0:
                    cell.set_facecolor('0.93')
                    cell.set_text_props(weight='bold', fontsize=10)
                elif part.iloc[ir - 1].low_mc_statistics_display_only:
                    cell.set_facecolor('#FFF0D5')
                    if ic == 2:
                        cell.set_text_props(weight='bold')
    fig.text(.535, .91,
             r'$\sigma_{\mathrm{stat}}=\sqrt{\sum w^2}$; '
             r'$N_{\mathrm{eff}}=(\sum w)^2/\sum w^2$',
             ha='center', fontsize=12)
    fig.text(.535, .035,
             r'Shaded rows: $N_{\mathrm{eff}}<5$, for statistical context only. '
             r'Weighted expected yields and effective entries are not raw event counts.',
             ha='center', va='center', fontsize=10)
    return fig


# Released validation regions and working-point scans

VR_STATES = ('PP', 'PD', 'DP')
SCAN_YLIM = (-.6, 3.3)
GOLD = '#A97B20'


def make_vr_data(root):
    """Keep the original combined-plane style; change only its color scale."""
    root = Path(root).resolve()

    frame = load_table(root, 'shared_plane_data_cells')
    assert set(frame.channel) == {'two_mu', 'four_mu'}
    assert len(frame) == 96
    fig = plt.figure(figsize=(16., 9.), dpi=200, facecolor='white')
    fig.text(.5, .969, 'Validation Region Data', fontsize=22, fontweight='bold',
             ha='center', va='center')
    fig.text(.5, .915,
             r'Common $4\times4$ grid; isolation $\geq2$ included in the last displayed bin',
             ha='center', va='center', fontsize=12, color='.25')
    grid = fig.add_gridspec(2, 4, width_ratios=[1, 1, 1, .045],
                           left=.125, right=.91, bottom=.16,
                           top=.78, hspace=.5, wspace=.17)
    checks = {'input_cells': len(frame), 'no_new_data_queries': True,
              'zero_count_is_not_log_pseudocount': True,
              'separate_channel_color_scales': True,
              'new_nominal_data_A_evaluated': False,
              'style_reference': '05_LLP_update_outputs/figures/CMS_LABEL/both_channels_vr_data_2d.png',
              'original_layout_labels_and_boundaries_restored': True,
              'cell_yield_annotations': False}
    audit = []
    cms_texts = []
    for row_index, channel in enumerate(('two_mu', 'four_mu')):
        subset = frame.loc[frame.channel.eq(channel)]
        allowed = bool_column(subset, 'display_allowed')
        values = subset.loc[allowed, 'data'].to_numpy(float)
        assert np.isfinite(values).all() and (values >= 0).all()
        np.testing.assert_allclose(values, np.round(values), atol=1e-8, rtol=0)
        maximum = max(float(values.max()), 2.)
        norm = LogNorm(1., maximum)
        spec = dict(a_iso=.3, b_iso=.3,
                    a_phi=2.6 if channel == 'two_mu' else 2.,
                    c_phi=2.4 if channel == 'two_mu' else 2.)
        row_axes = []
        for column, state in enumerate(VR_STATES):
            ax = fig.add_subplot(grid[row_index, column])
            row_axes.append(ax)
            part = subset.loc[subset.plane.eq(state)]
            assert len(part) == 16
            mesh = _draw_plane(ax, part, spec, channel, data=True, norm=norm)
            expected = part.pivot(index='iy', columns='ix', values='data').to_numpy()
            np.testing.assert_allclose(np.ma.getdata(mesh.get_array()).reshape(4, 4),
                                       expected, rtol=0, atol=0, equal_nan=True)
            np.testing.assert_array_equal(np.ma.getmaskarray(mesh.get_array()).reshape(4, 4),
                                          ~np.isfinite(expected))
            assert bool(norm(np.array([0.])).mask[0])
            for text in ax.texts:
                assert text.get_text() in 'ABCD' and len(text.get_text()) == 1
                text.set_fontsize(13)
            for patch in ax.patches:
                if not patch.get_fill() and patch.get_linestyle() == '--':
                    patch.set_linewidth(1.45)
                    patch.set_zorder(6)
            high_mass = float(part.mass_high.iloc[0])
            ax.set_title(rf'$150\leq M_{{\mathrm{{LJ,LJ}}}}<{high_mass:g}$ GeV',
                         fontsize=12.5, pad=8)
            if row_index == 0:
                fig.text(ax.get_position().x0 + ax.get_position().width / 2, .852,
                         state, ha='center', va='center', fontsize=18, fontweight='bold')
            ax.set(xlabel='', ylabel='')
            ax.tick_params(axis='both', labelsize=12)
            if column:
                ax.tick_params(labelleft=False)
            cms_texts.append((row_index, cms_label(ax, data=True)))
            canonical = load_table(root, 'two_mu_vr_abcd_uncertainties' if channel == 'two_mu'
                                   else 'four_mu_vr_abcd_uncertainties')
            reference = canonical.loc[canonical.plane.eq(state)].iloc[0]
            for region in 'ABCD':
                cells = part.loc[part.region.eq(region)]
                full = bool_column(cells, 'display_allowed').all()
                observed = float(cells.loc[bool_column(cells, 'display_allowed'), 'data'].sum())
                if full:
                    np.testing.assert_allclose(observed, float(reference[region]), rtol=0, atol=1e-8)
                audit.append(dict(channel=channel, plane=state, region=region,
                                  all_cells_public=bool(full), displayed_count=observed,
                                  canonical_public_count=float(reference[region])))
        position = row_axes[0].get_position()
        fig.text(.038, (position.y0 + position.y1) / 2,
                 r'$2\mu2e$' if row_index == 0 else r'$4\mu$',
                 fontsize=21, fontweight='bold', ha='center', va='center')
        fig.text(.507, position.y0-.038,
                 ISO_LABEL if row_index == 0 else LEADING_ISO_LABEL,
                 fontsize=14, ha='center', va='center')
        bar_ax = fig.add_subplot(grid[row_index, 3])
        bar = fig.colorbar(mesh, cax=bar_ax)
        ticks = [10.**power for power in range(int(np.floor(np.log10(maximum))) + 1)]
        bar.set_ticks(ticks)
        bar.ax.yaxis.set_major_formatter(LogFormatterMathtext(base=10))
        bar.ax.minorticks_off()
        bar.set_label('Data events / displayed bin', fontsize=12, labelpad=8)
        bar.ax.tick_params(labelsize=11, pad=3)
        checks[channel + '_positive_log_max'] = maximum
        checks[channel + '_public_zero_bins'] = int((values == 0).sum())
    fig.text(.091, .47, ANGLE_LABEL, fontsize=15, rotation=90,
             ha='center', va='center')
    handles = [Patch(facecolor='#FFE6A7', edgecolor='#B38B35', hatch='////',
                     label=r'Excluded angular buffer ($2\mu2e$)'),
               Patch(facecolor='none', edgecolor='#B38B35', ls='--', linewidth=1.45,
                     label=r'Additional bins released by $S_{\max}<1$')]
    if ((~bool_column(frame, 'display_allowed')) & (~bool_column(frame, 'is_buffer'))).any():
        handles.append(Patch(facecolor='#CCCCCC', edgecolor='.4', hatch='xx', label='Data not displayed'))
    fig.legend(handles=handles, loc='center', bbox_to_anchor=(.515, .074),
               ncol=len(handles), frameon=False, fontsize=12.5,
               handlelength=2.4, columnspacing=2.7)
    fig.text(.5, .025,
             'Color scales differ by channel; compare yields using the respective colorbars. White bins: 0 events.',
             fontsize=11.5, ha='center', va='center', color='.35')
    # Match the existing CMS_LABEL glyph positions without altering the data axes.
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for row_index, texts in cms_texts:
        target_top = fig.bbox.height - (295 if row_index == 0 else 968)
        current_top = max(text.get_window_extent(renderer).y1 for text in texts[:2])
        offset = ScaledTranslation(0., (target_top-current_top)/fig.dpi, fig.dpi_scale_trans)
        for text in texts[:2]:
            text.set_transform(text.get_transform() + offset)
    checks['public_region_sums_unchanged'] = True
    return fig, pd.DataFrame(audit), checks


def _scan_inputs(root, family):
    if family == 'angular':
        names = ('two_mu_phiL_vr_data', 'four_mu_angular_vr_data_coarsened')
    else:
        names = ('two_mu_iso_vr_data_coarsened', 'four_mu_iso_vr_data_coarsened')
    frames = [load_table(root, name) for name in names]
    for frame in frames:
        if 'case' in frame:
            assert set(frame['case']) == {'current'}
        assert not frame.duplicated(['plane', 'scan_value']).any()
        if 'nominal_A_evaluated' in frame:
            assert not bool_column(frame, 'nominal_A_evaluated', False).any()
    return names, frames


def _ratio_values(frame):
    pred = frame.pred.to_numpy(float)
    ratio = frame.kappa.to_numpy(float)
    observation = frame.ratio_obs_error.to_numpy(float)
    relative = frame['prediction_relative_error' if 'prediction_relative_error' in frame
                     else 'pred_relative_error'].to_numpy(float)
    allowed = (bool_column(frame, 'mc_gate_pass') & bool_column(frame, 'display_allowed')).to_numpy()
    valid = allowed & np.isfinite(ratio) & np.isfinite(observation) & np.isfinite(relative) & (pred > 0)
    controls = frame[list('BCD')].to_numpy(float)
    zero = allowed & np.isfinite(controls).all(axis=1) & (controls == 0).any(axis=1)
    valid &= ~zero
    if valid.any():
        np.testing.assert_allclose(ratio[valid], frame.A.to_numpy(float)[valid] / pred[valid],
                                   rtol=1e-11, atol=1e-12)
        np.testing.assert_allclose(observation[valid], np.sqrt(frame.var_A.to_numpy(float)[valid]) / pred[valid],
                                   rtol=1e-11, atol=1e-12)
        np.testing.assert_allclose(frame.kappa_error.to_numpy(float)[valid] ** 2,
                                   observation[valid] ** 2 + ratio[valid] ** 2 * relative[valid] ** 2,
                                   rtol=1e-10, atol=1e-12)
    return ratio, observation, relative, allowed, valid, zero


def _draw_cartoon(ax, channel):
    """Show a fixed upper edge and a moving lower edge, or one common boundary."""
    left, right = .04, .96
    cut = .37
    if channel == 'two_mu':
        high, low, ref = .72, .42, .55
        ax.add_patch(Rectangle((left, low), right-left, high-low, facecolor='#FFF0C5',
                               edgecolor=GOLD, hatch='////', lw=.7))
        ax.axhline(high, color='#277DB5', ls='--', lw=1.2)
        ax.axhline(low, color='#277DB5', ls='--', lw=1.2)
        ax.axhline(ref, color='.45', ls=':', lw=.8)
        ax.annotate('', xy=(.87, low), xytext=(.87, ref),
                    arrowprops={'arrowstyle': '->', 'color': COLORS['signal'], 'lw': 1.8})
        ax.text(.98, high+.03, r'$\phi_H=2.6$ fixed', ha='right', fontsize=9)
        ax.text(.98, low-.07, r'Only $\phi_L$ moves', ha='right', fontsize=9)
        ax.text(.56, .615, 'Excluded', fontsize=8, ha='center', color='#785916')
        ax.text(.56, .565, 'angular interval', fontsize=8, ha='center', color='#785916')
    else:
        high = low = .55
        ax.axhline(high, color='#277DB5', ls='--', lw=1.2)
        ax.annotate('', xy=(.87, .73), xytext=(.87, .37),
                    arrowprops={'arrowstyle': '<->', 'color': COLORS['signal'], 'lw': 1.8})
        ax.text(.50, .085, 'No angular buffer', ha='center', fontsize=9)
    ax.axvline(cut, color='#277DB5', ls='--', lw=1.2)
    ax.add_patch(Rectangle((left, high), cut-left, .97-high, facecolor='#FBEFF0', edgecolor='none', zorder=-1))
    for letter, x, y in [('A', .2, (high+.97)/2), ('B', .65, (high+.97)/2),
                          ('C', .2, (low+.03)/2), ('D', .65, (low+.03)/2)]:
        ax.text(x, y, letter, fontsize=22, ha='center', va='center', fontweight='bold',
                color=COLORS['signal'] if letter == 'A' else '.1')
    ax.set(xlim=(left, right), ylim=(.03, .97), xticks=[cut], xticklabels=[r'$I_\mu=0.30$'],
           yticks=[], xlabel=ISO_LABEL if channel == 'two_mu' else LEADING_ISO_LABEL,
           ylabel=ANGLE_LABEL)
    ax.tick_params(direction='in')
    ax.text(.5, -.27, 'Schematic; not to scale', transform=ax.transAxes,
            ha='center', fontsize=8, color='.4')
    cms_label(ax, data=True)


def make_scan_summary(root, family):
    """Use a shared y range for both scan families and retain exact published points."""
    names, frames = _scan_inputs(root, family)
    angular = family == 'angular'
    fig = plt.figure(figsize=(16., 9.3 if angular else 8.8))
    fig.suptitle('Angular Boundary Scans' if angular else 'Isolation Boundary Scans',
                 fontsize=17, y=.985)
    handles = [Line2D([], [], color=COLORS['observed'], marker='o', ls='',
                      label='Observed / predicted (observation-only stat.)'),
               Patch(facecolor=COLORS['prediction'], alpha=.18,
                     label='B/C/D prediction statistical uncertainty'),
               Line2D([], [], color='.45', ls=':', marker='D', mfc=COLORS['observed'],
                      mec=COLORS['observed'], label='Reference boundary'),
               Line2D([], [], color='#16804A', marker='*', ms=8, ls='',
                      label=r'Additional VR points: $S_{\max}<1$'),
               Line2D([], [], color='.45', marker='v', mfc='none', ls='',
                      label='Zero control yield: ratio undefined'),
               Line2D([], [], color='.5', marker='x', ls='', label='MC screening not passed')]
    fig.legend(handles=handles, loc='upper center', bbox_to_anchor=(.5, .947),
               ncol=3, frameon=False, fontsize=9)
    if not angular:
        fig.text(.5, .845,
                 r'$A,C:\ I_{\rm scan}<t\qquad B,D:\ I_{\rm scan}\geq t'
                 r'\qquad 0\leq I_{\rm partner}<0.5$ (fixed)',
                 ha='center', fontsize=11)
    audit = []
    checks = {'family': family, 'inputs': names, 'common_y_range': list(SCAN_YLIM),
              'statistical_error_definition_unchanged': True,
              'new_data_queries': 0, 'nominal_data_A_evaluated': False}
    overall_min, overall_max = np.inf, -np.inf
    for row_index, (channel, frame) in enumerate(zip(('two_mu', 'four_mu'), frames)):
        ypos = (.55 if angular else .515) if row_index == 0 else .145
        height = .235
        desc_y = .825 if row_index == 0 else .425
        if not angular and row_index == 0:
            desc_y = .802
        reference = (2.4 if channel == 'two_mu' else 2.) if angular else .3
        channel_label = r'$2\mu2e$' if row_index == 0 else r'$4\mu$'
        fig.text(.038, desc_y, channel_label, fontsize=18, va='center')
        if angular:
            desc = (r'Fix $\phi_H=2.6$ rad and scan only the buffer lower edge $\phi_L$.'
                    r'  Adopted value: $2.4$ rad.' if row_index == 0 else
                    r'Scan the common angular boundary without a buffer. Current reference: $2.0$ rad.')
            fig.text(.18, desc_y, desc, fontsize=10, va='center')
            cartoon = fig.add_axes([.055, ypos, .177, height])
            _draw_cartoon(cartoon, channel)
            lefts, width = (.29, .522, .754), .213
        else:
            desc = (r'Scan the $\mu$-LJ isolation threshold; fix $\phi_H=2.6$, $\phi_L=2.4$ rad.'
                    if row_index == 0 else
                    r'Scan the leading $\mu$-LJ isolation threshold; fix the angular boundary at $2.0$ rad.')
            fig.text(.18, desc_y, desc, fontsize=10, va='center')
            lefts, width = (.075, .385, .695), .28
        for column, (left, state) in enumerate(zip(lefts, VR_STATES)):
            ax = fig.add_axes([left, ypos, width, height])
            part = frame.loc[frame.plane.eq(state)].sort_values('scan_value').copy()
            grid = part.scan_value.to_numpy(float)
            ratio, obs, pred, allowed, good, zero = _ratio_values(part)
            ax.plot(grid, np.where(good, ratio, np.nan), color=COLORS['observed'], lw=1.1)
            ax.errorbar(grid[good], ratio[good], yerr=obs[good], fmt='o',
                        color=COLORS['observed'], capsize=2, ms=3.6, lw=1., zorder=4)
            band = ax.fill_between(grid, np.where(good, 1-pred, np.nan),
                                   np.where(good, 1+pred, np.nan),
                                   color=COLORS['prediction'], alpha=.18, lw=0)
            # A single valid point still has a visible prediction band.
            isolated = good & ~np.r_[False, good[:-1]] & ~np.r_[good[1:], False]
            for idx in np.flatnonzero(isolated):
                coords = grid if angular else np.log(grid)
                distances = np.abs(coords-coords[idx]); distances = distances[distances > 0]
                half = .08 * distances.min() if len(distances) else .01
                edges = coords[idx] + np.array([-half, half])
                if not angular:
                    edges = np.exp(edges)
                ax.fill_between(edges, 1-pred[idx], 1+pred[idx],
                                color=COLORS['prediction'], alpha=.18, lw=0)
            for path in band.get_paths():
                if len(path.vertices):
                    xmin, xmax = path.vertices[:, 0].min(), path.vertices[:, 0].max()
                    assert not np.any((grid[~good] > xmin) & (grid[~good] < xmax))
            chosen = good & np.isclose(grid, reference, rtol=0, atol=1e-12)
            ax.plot(grid[chosen], ratio[chosen], 'D', color=COLORS['observed'], ms=5, zorder=5)
            ax.axhline(1., color=COLORS['prediction'], lw=1.)
            ax.axvline(reference, color='.45', ls=':', lw=1.)
            if angular:
                lo, hi = (.45, 2.65) if row_index == 0 else (.45, 3.05)
                xlabel = r'Buffer lower edge $\phi_L$ [rad]' if row_index == 0 else 'Common angular threshold [rad]'
                ax.set_xticks([.5, 1., 1.5, 2., 2.4, 2.6] if row_index == 0 else [.5, 1., 1.5, 2., 2.5, 3.])
            else:
                lo, hi = .045, .81
                xlabel = ISO_LABEL if row_index == 0 else LEADING_ISO_LABEL
                ax.set_xscale('log')
                ax.xaxis.set_major_locator(FixedLocator([.05, .1, .2, .3, .4, .5, .75]))
                ax.xaxis.set_major_formatter(FuncFormatter(lambda value, pos: f'{value:g}'))
                ax.minorticks_off()
            mass_high = float(part.mass_high.iloc[0])
            ax.set(xlim=(lo, hi), ylim=SCAN_YLIM, xlabel=xlabel,
                   yticks=[0, 1, 2, 3])
            if column == 0:
                ax.set_ylabel('Obs. / Pred.')
            else:
                ax.tick_params(labelleft=False)
            ax.set_title(rf'{state} · $150\leq M_{{\mathrm{{LJ,LJ}}}}<{mass_high:g}$ GeV',
                         loc='right', fontsize=9, pad=7)
            style_axis(ax)
            ax.grid(axis='x', color='0.92', linewidth=.5)
            cms_label(ax, data=True)
            status = fig.add_axes([left, ypos-.080, width, .025], sharex=ax)
            status.set(ylim=(0., 1.), yticks=[])
            status.set_facecolor('#F6F6F6')
            status.tick_params(axis='x', which='both', bottom=False, top=False, labelbottom=False)
            status.spines[:].set_visible(False)
            status.axhline(.5, color='.88', lw=.5)
            rescued = allowed & bool_column(part, 'rescued_by_signal_lt1', False).to_numpy()
            blocked = ~bool_column(part, 'mc_gate_pass').to_numpy()
            if rescued.any():
                status.plot(grid[rescued], np.full(rescued.sum(), .25), '*', color='#16804A', ms=7)
            if zero.any():
                status.plot(grid[zero], np.full(zero.sum(), .78), 'v', mfc='none', color='.4', ms=5)
            if blocked.any():
                status.plot(grid[blocked], np.full(blocked.sum(), .5), 'x', color='.5', ms=5)
            for index, row in part.iterrows():
                position = part.index.get_loc(index)
                audit.append(dict(family=family, channel=channel, plane=state,
                                  scan_value=float(row.scan_value), display_allowed=bool(allowed[position]),
                                  ratio_plotted=bool(good[position]), zero_control=bool(zero[position]),
                                  rescued_by_signal_lt1=bool(rescued[position]),
                                  reference_boundary=bool(chosen[position]),
                                  pred=float(row.pred), kappa=float(row.kappa),
                                  observation_ratio_error=float(obs[position]), prediction_relative_error=float(pred[position])))
            if good.any():
                lower = np.minimum(ratio[good]-obs[good], 1-pred[good]).min()
                upper = np.maximum(ratio[good]+obs[good], 1+pred[good]).max()
                overall_min, overall_max = min(overall_min, lower), max(overall_max, upper)
    assert SCAN_YLIM[0] < overall_min and overall_max < SCAN_YLIM[1]
    checks.update(minimum_uncertainty_extent=float(overall_min),
                  maximum_uncertainty_extent=float(overall_max),
                  no_points_or_uncertainties_clipped=True,
                  undefined_or_withheld_ratios_not_interpolated=True,
                  displayed_scan_points=sum(len(f) for f in frames))
    return fig, pd.DataFrame(audit), checks


# Nominal observed counts and signal yields

NOMINAL_PREDICTION_COLOR = '#7A4C9F'
NOMINAL_BENCHMARKS = {
    '2mu2e': ('2Mu2E_800GeV_1p2GeV_1p2mm', 800., 1.2, 1.2),
    '4mu': ('4Mu_800GeV_5p0GeV_5p0mm', 800., 5., 5.),
}
NOMINAL_SPECS = {
    '2mu2e': dict(a_iso=.3, b_iso=.3, a_phi=2.6, c_phi=2.4),
    '4mu': dict(a_iso=.3, b_iso=.3, a_phi=2., c_phi=2.),
}


def make_nominal(root):
    """Return the figure, numerical rows and boolean consistency checks."""
    rows, records = _nominal_inputs(root)
    checks = {
        'released_controls_reproduce_66_17_29_and_3_0_0': True,
        'nominal_A_data_never_used_or_inferred': True,
        'nominal_mass_is_150_to_infinity_for_both_channels': True,
        'current_WPs_and_partner_isolation_preserved': True,
        'single_explicit_benchmarks_used_without_signal_envelope': True,
        'unweighted_control_Garwood_intervals_match_05': True,
        'background_and_signal_MC_errors_are_sqrt_sumw2': True,
        'four_mu_data_prediction_is_undefined_for_D_zero': True,
        'two_mu_raw_prediction_and_first_order_error_match_05': True,
    }
    with plt.rc_context({'font.size': 11, 'axes.titlesize': 12,
                         'axes.labelsize': 12, 'xtick.labelsize': 10,
                         'ytick.labelsize': 10}):
        figure, axes = plt.subplots(2, 2, figsize=(14., 8.8))
        figure.subplots_adjust(left=.078, right=.982, bottom=.12, top=.805,
                               hspace=.48, wspace=.24)
        for index, channel in enumerate(('2mu2e', '4mu')):
            control_ax, expectation_ax = axes[index]
            own = rows[channel]
            _draw_controls(control_ax, own)
            _draw_expectation(expectation_ax, own, channel)
            for ax in (control_ax, expectation_ax):
                style_axis(ax)
                ax.tick_params(axis='both', labelsize=10)
                ax.set_ylabel('Events', fontsize=12)
                cms_label(ax, data=True)
            top = control_ax.get_position().y1
            label = r'$2\mu2e$' if channel == '2mu2e' else r'$4\mu$'
            condition = (r'$I_\mu=0.3$, $\phi_H=2.6$, $\phi_L=2.4$ rad'
                         if channel == '2mu2e' else
                         r'Leading $I_\mu=0.3$, angular threshold $2.0$ rad')
            figure.text(.078, top+.051, label, fontsize=15, weight='bold',
                        ha='left', va='center')
            figure.text(.19, top+.051, condition, fontsize=11,
                        ha='left', va='center')
        for ax, text in zip(axes[0], ('B/C/D controls', 'A-region expectations')):
            position = ax.get_position()
            figure.text((position.x0+position.x1)/2, .902, text,
                        fontsize=12, weight='bold', ha='center', va='center')
        figure.text(.5, .976, 'Nominal ABCD yields', fontsize=16,
                    weight='bold', ha='center', va='center')
        figure.text(.5, .942,
                    r'DD, $M_{\mathrm{LJ,LJ}}\geq150$ GeV; '
                    r'$0\leq I_{\mathrm{partner}}<0.5$; nominal Data A blinded',
                    fontsize=11, ha='center', va='center')
        handles = [
            Line2D([], [], color=COLORS['observed'], marker='o', ls='',
                   label='Data controls (68% Poisson)'),
            Line2D([], [], color=COLORS['background'], marker='s', ls='',
                   label='Background MC (stat.)'),
            Line2D([], [], color=NOMINAL_PREDICTION_COLOR, marker='D', ls='',
                   label='Data B/C/D prediction (stat.)'),
            Line2D([], [], color=COLORS['signal'], marker='^', ls='',
                   label='Signal benchmark (stat.)'),
        ]
        figure.legend(handles=handles, loc='center', bbox_to_anchor=(.53, .046),
                      ncol=4, frameon=False, fontsize=10, handlelength=1.3,
                      columnspacing=1.6)
    return figure, pd.DataFrame(records), checks


def _nominal_inputs(root):
    result, records = {}, []
    two_data = load_table(root, 'two_mu_cases_nominal_data')
    two_data = two_data.loc[two_data['case'].eq('fixed_A_angle_buffer')]
    if len(two_data) != 1:
        raise AssertionError('The fixed two-muon nominal B/C/D row is required.')
    two = two_data.iloc[0]
    if two.nominal_A_evaluated or not two.display_allowed:
        raise AssertionError('Two-muon controls must be public with A protected.')
    four_data = load_table(root, 'four_mu_nominal_data_controls')
    four_data = four_data.set_index('region').loc[list('BCD')]
    if (four_data.nominal_A_evaluated.any() or not four_data.observed.all() or
            four_data.zero_is_mask_placeholder.any()):
        raise AssertionError('Four-muon controls must be measured without A.')
    for channel, observed in (('2mu2e', two_data), ('4mu', four_data)):
        for field, value in NOMINAL_SPECS[channel].items():
            np.testing.assert_allclose(observed[field], value, rtol=0, atol=0)
        np.testing.assert_allclose(observed.mass_low, 150., rtol=0, atol=0)
        if not np.isposinf(observed.mass_high).all():
            raise AssertionError('Released nominal controls must use M >= 150 without an upper bound.')
    np.testing.assert_allclose(four_data.partner_iso_low, 0., rtol=0, atol=0)
    np.testing.assert_allclose(four_data.partner_iso_high, .5, rtol=0, atol=0)
    four_prediction = load_table(root, 'four_mu_nominal_background_prediction')
    if len(four_prediction) != 1:
        raise AssertionError('One fixed-WP nominal four-muon prediction row is required.')
    four_prediction = four_prediction.iloc[0]
    np.testing.assert_array_equal(four_prediction[list('BCD')].to_numpy(float),
                                  four_data['data'].to_numpy(float))
    if (four_prediction.nominal_DATA_A_evaluated or
            np.isfinite(four_prediction.A) or
            np.isfinite(four_prediction.pred) or
            four_prediction.prediction_status != 'UNDEFINED_D_ZERO'):
        raise AssertionError('Four-muon A and zero-denominator prediction must remain unassigned.')
    two_prediction = load_table(root, 'two_mu_nominal_prediction').iloc[0]
    for channel, prefix, case in (
            ('2mu2e', 'two_mu', 'fixed_A_angle_buffer'),
            ('4mu', 'four_mu', 'current')):
        background = load_table(root, prefix+'_cases_mc_regions')
        background = background.loc[background['case'].eq(case) &
                                    background.plane.eq('DD')].copy()
        signals = load_table(root, prefix+'_cases_signal_regions')
        sample, parent_mass, dark_mass, lifetime = NOMINAL_BENCHMARKS[channel]
        signal = signals.loc[signals['case'].eq(case) & signals.plane.eq('DD') &
                             signals['sample'].eq(sample)].copy()
        if len(background) != 4 or len(signal) != 4:
            raise AssertionError('Four current nominal regions per named benchmark are required.')
        for frame in (background, signal):
            for field, value in NOMINAL_SPECS[channel].items():
                np.testing.assert_allclose(frame[field], value, rtol=0, atol=0)
            np.testing.assert_allclose(frame.mass_low, 150., rtol=0, atol=0)
            if not np.isposinf(frame.mass_high).all():
                raise AssertionError('Nominal expectations have no upper mass bound.')
        background = background.set_index('region').loc[list('ABCD')]
        signal = signal.set_index('region').loc[list('ABCD')]
        np.testing.assert_allclose(background.background_error**2,
                                   background.var_background, rtol=1e-11)
        np.testing.assert_allclose(signal.S_error**2, signal.var_S, rtol=1e-11)
        counts = (np.array([two['data_'+r] for r in 'BCD'], float)
                  if channel == '2mu2e' else four_data['data'].to_numpy(float))
        np.testing.assert_array_equal(counts, [66.,17.,29.] if channel == '2mu2e'
                                      else [3.,0.,0.])
        variance = (np.array([two['var_'+r] for r in 'BCD'], float)
                    if channel == '2mu2e' else four_data.variance.to_numpy(float))
        np.testing.assert_array_equal(variance, counts)
        low, high = _poisson_intervals(counts)
        if channel == '4mu':
            np.testing.assert_allclose(low, four_data.poisson_68_low, rtol=1e-11,
                                       atol=1e-12)
            np.testing.assert_allclose(high, four_data.poisson_68_high, rtol=1e-11,
                                       atol=1e-12)
        b, c, d = counts
        prediction = b*c/d if d>0 else np.nan
        prediction_variance = ((c/d)**2*b+(b/d)**2*c+(b*c/d**2)**2*d
                               if d>0 else np.nan)
        prediction_error = np.sqrt(prediction_variance)
        if channel == '2mu2e':
            np.testing.assert_allclose([prediction,prediction_error],
                [two_prediction.raw_BC_over_D,two_prediction.stat_error], rtol=1e-11)
        result[channel] = dict(counts=counts, low=low, high=high,
            background=background, signal=signal, prediction=prediction,
            prediction_error=prediction_error,
            benchmark=(sample,parent_mass,dark_mass,lifetime))
        identity = dict(channel=channel, mass_low=150., mass_high=np.inf,
                        partner_iso_low=0., partner_iso_high=.5,
                        nominal_A_data_evaluated=False, **NOMINAL_SPECS[channel])
        for index, region in enumerate('BCD'):
            records.append(dict(identity, panel='controls', region=region,
                source='Observed Data', sample='', value=counts[index],
                variance=counts[index], stat_error=np.sqrt(counts[index]),
                interval_low=low[index], interval_high=high[index],
                interval_method='Central 68.268949% Garwood',
                status='MEASURED_ZERO' if counts[index]==0 else 'MEASURED_NONZERO'))
        for region in 'ABCD':
            bg = background.loc[region]
            sg = signal.loc[region]
            records.append(dict(identity, panel='A expectations' if region=='A' else 'controls',
                region=region, source='Background MC', sample='Total background',
                value=bg.background, variance=bg.var_background,
                stat_error=bg.background_error, neff=bg.neff_background,
                status='STORED_WEIGHTED_EXPECTATION'))
            records.append(dict(identity, panel='A expectations' if region=='A' else 'reference signal controls, not plotted',
                region=region, source='Signal MC', sample=sample,
                value=sg.S, variance=sg.var_S, stat_error=sg.S_error,
                status='SINGLE_NAMED_BENCHMARK'))
        records.append(dict(identity, panel='A expectations', region='A',
            source='Prediction from Data B/C/D', sample='', value=prediction,
            variance=prediction_variance, stat_error=prediction_error,
            status='RAW_BC_OVER_D' if d>0 else 'UNDEFINED_D_ZERO'))
    return result, records


def _poisson_intervals(counts):
    counts = np.asarray(counts, float)
    if (counts<0).any() or not np.array_equal(counts,np.rint(counts)):
        raise AssertionError('Poisson intervals require nonnegative integer counts.')
    alpha = 1.-erf(1./sqrt(2.))
    low = np.zeros(len(counts))
    positive = counts>0
    low[positive] = .5*chi2.ppf(alpha/2.,2.*counts[positive])
    high = .5*chi2.ppf(1.-alpha/2.,2.*(counts+1.))
    np.testing.assert_allclose(high[counts==0],1.8410216450092634,rtol=1e-11)
    return low, high


def _draw_controls(ax, own):
    x = np.arange(3)
    counts, low, high = own['counts'], own['low'], own['high']
    ax.errorbar(x-.12, counts, yerr=[counts-low,high-counts], fmt='o',
                color=COLORS['observed'], capsize=4, ms=5.5, lw=1.2,
                clip_on=False, zorder=4)
    bg = own['background'].loc[list('BCD')]
    ax.errorbar(x+.12, bg.background, yerr=bg.background_error, fmt='s',
                color=COLORS['background'], capsize=4, ms=5, lw=1.2,
                clip_on=False, zorder=3)
    upper = max(float(high.max()),float((bg.background+bg.background_error).max()))
    for index, value in enumerate(counts):
        ax.annotate(f'{value:g}', (index-.12,high[index]), xytext=(0,5),
                    textcoords='offset points', ha='center', va='bottom',
                    fontsize=10, color=COLORS['observed'])
    ax.set(xlim=(-.5,2.5), ylim=(0.,1.18*upper),
           xticks=x, xticklabels=list('BCD'))


def _draw_expectation(ax, own, channel):
    bg = own['background'].loc['A']
    sg = own['signal'].loc['A']
    prediction = own['prediction']
    error = own['prediction_error']
    maxima = [bg.background+bg.background_error,sg.S+sg.S_error]
    if np.isfinite(prediction):
        ax.errorbar([0],[prediction],yerr=[error],fmt='D',
                    color=NOMINAL_PREDICTION_COLOR,capsize=4,ms=6,lw=1.2,zorder=4)
        maxima.append(prediction+error)
        ax.annotate(f'{prediction:.2f} ± {error:.2f}', (0,prediction+error),
                    xytext=(0,5),textcoords='offset points',ha='center',
                    va='bottom',fontsize=10,color=NOMINAL_PREDICTION_COLOR)
    else:
        ax.axvspan(-.34,.34,color='.96',zorder=0)
        ax.text(0,.32,'Undefined\n(D = 0)',transform=ax.get_xaxis_transform(),
                ha='center',va='center',fontsize=11,color='.35')
    for x,value,sigma,color,marker in (
            (1,bg.background,bg.background_error,COLORS['background'],'s'),
            (2,sg.S,sg.S_error,COLORS['signal'],'^')):
        ax.errorbar([x],[value],yerr=[sigma],fmt=marker,color=color,
                    capsize=4,ms=6,lw=1.2,zorder=4)
        ax.annotate(f'{value:.2f} ± {sigma:.2f}',(x,value+sigma),
                    xytext=(0,5),textcoords='offset points',ha='center',
                    va='bottom',fontsize=10,color=color)
    sample,parent_mass,dark_mass,lifetime = own['benchmark']
    ax.text(.025,.96,
            rf'Signal: $m_{{\mathcal{{B}}}}={parent_mass:g}$ GeV, '
            rf'$m_{{Z_d}}={dark_mass:g}$ GeV'+'\n'+
            rf'$c\tau={lifetime:g}$ mm; model cross section',
            transform=ax.transAxes,ha='left',va='top',fontsize=9.7)
    ax.set(xlim=(-.5,2.5),ylim=(0.,1.27*max(maxima)),xticks=[0,1,2],
           xticklabels=['Data B/C/D\nprediction',
                        f'Background MC\n'+rf'$N_{{\mathrm{{eff}}}}={bg.neff_background:.2f}$',
                        'Signal\nbenchmark'])


# Benchmarks at fixed parent masses

BENCHMARK_MASSES = (200, 500, 800, 1000)
BENCHMARK_CHOICES = {
    'two_mu': dict(decay='2Mu2E', case='fixed_A_angle_buffer', m_ZD=1.2,
                   ctau=(4.8, 1.9, 1.2, .96), a_phi=2.6, c_phi=2.4),
    'four_mu': dict(decay='4Mu', case='current', m_ZD=5.,
                    ctau=(20., 8., 5., 4.), a_phi=2., c_phi=2.),
}


def _decode_signal_sample(sample):
    decay, mass, dark, ctau = sample.split('_')
    number = lambda value, suffix: float(value.removesuffix(suffix).replace('p', '.'))
    return decay, number(mass, 'GeV'), number(dark, 'GeV'), number(ctau, 'mm')


def make_signal_benchmark_table(root, input_root):
    """Return the backup figure, eight precise numerical rows and checks."""
    root = Path(root).resolve()
    normalization_path = root / '06_4MU_signal_yield_safety_outputs/tables/normalization.csv'
    grid_path = root / '06_4MU_signal_yield_safety_outputs/tables/signal_yields.csv'
    inputs = {str(path): _file_sha256(path)
              for path in (normalization_path, grid_path)}
    normalization = pd.read_csv(normalization_path, float_precision='round_trip').set_index('sample')
    grid = pd.read_csv(grid_path, float_precision='round_trip')
    grid = grid.loc[grid.scope.eq('nominal_DD') & grid.region.eq('A')].set_index('sample')
    assert normalization.index.is_unique and grid.index.is_unique
    sidecars = Path(input_root) / 'ABCD_plane_summary/ABCD_6D_inclusive_eHEM_skimv1_v1_signal_merged_samples_v1'
    rows = []
    for channel, spec in BENCHMARK_CHOICES.items():
        source_path = root / '05_LLP_update_outputs/tables' / (channel + '_cases_signal_regions.csv')
        inputs[str(source_path)] = _file_sha256(source_path)
        source = load_table(root, channel + '_cases_signal_regions')
        source = source.loc[source['case'].eq(spec['case']) & source.plane.eq('DD') &
                            source.region.eq('A') & source['sample'].str.startswith(spec['decay'] + '_')].copy()
        for mass, lifetime in zip(BENCHMARK_MASSES, spec['ctau']):
            matches = []
            for index, sample in source['sample'].items():
                decay, m_B, m_ZD, ctau = _decode_signal_sample(sample)
                if m_B == mass and m_ZD == spec['m_ZD'] and ctau == lifetime:
                    matches.append(index)
            assert len(matches) == 1
            row = source.loc[matches[0]]
            assert bool(row.matching_decay)
            for field, value in dict(a_iso=.3, b_iso=.3, a_phi=spec['a_phi'],
                                     c_phi=spec['c_phi'], mass_low=150.).items():
                np.testing.assert_allclose(row[field], value, rtol=0, atol=1e-12)
            assert np.isposinf(row.mass_high)
            np.testing.assert_allclose(row.S_error ** 2, row.var_S, rtol=1e-12, atol=1e-14)
            assert np.isfinite([row.S, row.var_S]).all() and row.S >= 0 and row.var_S >= 0
            norm = normalization.loc[row['sample']]
            assert bool(norm.production_normalization_reused)
            assert not bool(norm.additional_xsec_or_lumi_applied)
            np.testing.assert_allclose(norm.lumi_pb, 59830., rtol=0, atol=0)
            grid_row = grid.loc[row['sample']]
            np.testing.assert_allclose(grid_row.lab_Lxy_cm, 30., rtol=0, atol=0)
            if channel == 'four_mu':
                np.testing.assert_allclose([grid_row.S, grid_row.var_S], [row.S, row.var_S], rtol=1e-12)
            sidecar = sidecars / (row['sample'] + '.meta.yaml')
            content = sidecar.read_bytes()
            inputs[str(sidecar)] = hashlib.sha256(content).hexdigest()
            metadata = yaml.safe_load(content)
            assert not metadata['unweighted_hist']
            entries = metadata['samples']
            assert len(entries) == 1 and entries[0]['name'] == row['sample']
            cross_section = float(entries[0]['xsec_pb'])
            np.testing.assert_allclose(cross_section, norm.configured_xsec_pb_if_present, rtol=1e-12)
            rows.append(dict(channel=channel, sample=row['sample'], m_B_GeV=mass,
                m_ZD_GeV=spec['m_ZD'], ctau_mm=lifetime, stored_lab_Lxy_grid_cm=30.,
                case=spec['case'], plane='DD', region='A', mass_low=150., mass_high=np.inf,
                a_iso=.3, b_iso=.3, a_phi=spec['a_phi'], c_phi=spec['c_phi'],
                partner_iso_low=0., partner_iso_high=.5,
                expected_signal_yield=float(row.S), variance=float(row.var_S),
                MC_stat_error=float(row.S_error), model_cross_section_fb=1000.*cross_section,
                luminosity_fb=float(norm.lumi_pb)/1000., production_normalization_reused=True,
                additional_cross_section_or_luminosity_applied=False,
                nominal_data_A_evaluated=False, selection_changed=False,
                source_table=str(root / '05_LLP_update_outputs/tables' / (channel + '_cases_signal_regions.csv')),
                normalization_source=str(normalization_path), grid_source=str(grid_path),
                production_sidecar=str(sidecar)))
    table = pd.DataFrame(rows)
    for mass in BENCHMARK_MASSES:
        selected = table.loc[table.m_B_GeV.eq(mass)]
        assert len(selected) == 2
        np.testing.assert_allclose(selected.model_cross_section_fb, selected.model_cross_section_fb.iloc[0])
    assert inputs == {name: _file_sha256(Path(name)) for name in inputs}
    checks = dict(benchmark_rows=len(table), one_hypothesis_per_mass_per_channel=True,
        parents_GeV=list(BENCHMARK_MASSES), original_MC_moments_reused=True,
        MC_stat_error_is_sqrt_sumw2=True, nominal_DD_mass_150_to_infinity=True,
        current_WPs_and_partner_isolation_preserved=True,
        matching_generated_decay_only=True, stored_model_normalization_reused=True,
        no_additional_xsec_or_luminosity=True, luminosity_fb=59.83,
        same_stored_lifetime_grid_column_cm=30.,
        proper_ctau_values_are_not_identical=True,
        no_nominal_data_A_evaluated=True, no_event_files_opened=True,
        input_sha256=inputs, input_files_unchanged=True,
        selection='Fixed mass and dark-photon mass; same stored lifetime-grid column as the existing 800 GeV references',
        uncertainty='sqrt(sumw2); MC statistics only')
    with plt.rc_context(STYLE):
        figure = _signal_benchmark_figure(table)
    return figure, table, checks


def _signal_benchmark_figure(table):
    """Put both explicitly named benchmark series into one compact backup table."""
    figure = plt.figure(figsize=(16., 6.7), dpi=180, facecolor='white')
    figure.text(.5, .957, 'Representative Signal Yields in Nominal Region A',
                fontsize=20, ha='center', va='center', fontweight='bold')
    label_ax = figure.add_axes([.04, .838, .92, .02])
    label_ax.set_axis_off()
    cms_label(label_ax, data=False)
    figure.text(.5, .862, r'Nominal DD, $M_{\mathrm{LJ,LJ}}\geq150$ GeV',
                fontsize=13, ha='center', va='center')
    figure.text(.96, .862, r'$59.83\ \mathrm{fb}^{-1}$ (13 TeV)',
                fontsize=11, ha='right', va='center')
    widths = [.13, .13, .13, .24, .13, .24]
    figure.text(.04 + .92 * (.26 + .37/2), .763,
                r'$2\mu2e$, $m_{Z_d}=1.2$ GeV', fontsize=16, ha='center', va='center')
    figure.text(.04 + .92 * (.63 + .37/2), .763,
                r'$4\mu$, $m_{Z_d}=5$ GeV', fontsize=16, ha='center', va='center')
    ax = figure.add_axes([.04, .345, .92, .36])
    ax.set_axis_off()
    records = []
    for mass in BENCHMARK_MASSES:
        two = table.loc[table.channel.eq('two_mu') & table.m_B_GeV.eq(mass)].iloc[0]
        four = table.loc[table.channel.eq('four_mu') & table.m_B_GeV.eq(mass)].iloc[0]
        records.append([str(mass), f'{two.model_cross_section_fb:g}',
                        f'{two.ctau_mm:g}', _yield_text(two),
                        f'{four.ctau_mm:g}', _yield_text(four)])
    labels = [r'$m_{\mathcal{B}}$ [GeV]', r'$\sigma_{\rm model}$ [fb]',
              r'$c\tau$ [mm]', r'$S_A$ [events]', r'$c\tau$ [mm]', r'$S_A$ [events]']
    tab = ax.table(cellText=records, colLabels=labels, colWidths=widths,
                   cellLoc='center', colLoc='center', bbox=[0., 0., 1., 1.])
    tab.auto_set_font_size(False)
    tab.set_fontsize(15)
    for (row, col), cell in tab.get_celld().items():
        cell.set_edgecolor('#C9CFD5')
        cell.set_linewidth(.7)
        if row == 0:
            cell.set_facecolor('#E8EDF1')
            cell.set_text_props(fontweight='bold')
        elif BENCHMARK_MASSES[row-1] == 800:
            cell.set_facecolor('#EDF4FA')
        else:
            cell.set_facecolor('white' if row % 2 else '#F8F9FA')
    figure.text(.5, .257,
                r'A: $I_\mu<0.30$; $|\Delta\phi_{\mathrm{LJ,LJ}}|\geq2.6$ ($2\mu2e$) '
                r'or $2.0$ ($4\mu$) rad; $0\leq I_{\rm partner}<0.5$.',
                fontsize=12, ha='center', va='center')
    figure.text(.5, .198,
                r'$4\mu$ uses the leading $\mu$-LJ isolation. '
                r'Stored model normalization; uncertainties are MC statistics only ($\sqrt{\sum w^2}$).',
                fontsize=11.5, ha='center', va='center')
    figure.text(.5, .122,
                'Benchmarks follow the same stored lifetime-grid column as the main-plot 800 GeV references; '
                r'proper $c\tau$ values are listed explicitly.',
                fontsize=10.5, ha='center', va='center', color='.35')
    return figure


def _yield_text(row):
    """Keep sub-event expectations legible while preserving full precision in CSV."""
    digits = 3 if row.expected_signal_yield < 5. else 2
    return rf'${row.expected_signal_yield:.{digits}f}\ \pm\ {row.MC_stat_error:.{digits}f}$'


# November review figures and slide tables

def _file_sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _json_value(value):
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, Path):
        return str(value)
    raise TypeError(type(value).__name__)


def render_november_review(root, destination, input_root):
    root, destination = Path(root).resolve(), Path(destination).resolve()
    figures, tables = destination / 'figures', destination / 'tables'
    figures.mkdir(parents=True, exist_ok=True)
    tables.mkdir(parents=True, exist_ok=True)
    protected = list((root / '05_LLP_update_outputs/tables').glob('*.csv'))
    protected.extend([
        root / '02_2MU2E_AN_extended_MJJ_outputs/tables/an_background_composition_table.csv',
        root / '02_2MU2E_AN_extended_MJJ_outputs/cache/full_mc.pkl',
        root / '03_4MU_AN_outputs/cache/native_4mu.pkl',
        root / '05_LLP_update.ipynb',
    ])
    presentation = root / 'LLP_EXO_DongyubLee_SIDM_update_Nov_06_2026.pdf'
    if presentation.is_file():
        protected.append(presentation)
    before = {str(path): _file_sha256(path) for path in protected}
    checks, guide = {}, []

    def save(fig, name, slide, placement, purpose, caption, caution, source_tables):
        path = figures / (name + '.png')
        fig.canvas.draw()
        fig.savefig(path, dpi={'both_channels_vr_data_2d_log': 200, 'both_channels_nominal_signal_A_benchmarks': 180}.get(name, 150),
                    facecolor='white',
                    pil_kwargs={'compress_level': 8})
        plt.close(fig)
        guide.append(dict(slide=slide, placement=placement, output=path.name,
                          purpose=purpose, slide_text_en=caption, caution=caution,
                          source_tables=';'.join(source_tables), sha256=_file_sha256(path)))
        print(f'SAVED {path.name}', flush=True)

    with plt.rc_context():
        plt.rcdefaults()
        plt.rcParams.update(STYLE)
        fig, baseline, checks['baseline'] = make_baseline(root)
        baseline.to_csv(tables / 'baseline_density_and_flows.csv', index=False)
        save(fig, 'both_channels_baseline_with_companion_cuts_AN', '6', 'main',
             'Show the stacked components and one reference signal per native bin.',
             'Nominal DD simulation with the companion selection applied. '
             'Background components are stacked; error bars show weighted-MC statistical uncertainty. '
             'Each channel has one solid red signal benchmark. The vertical axis shows expected events per native bin.',
             'Yields use variable-width native bins. The CSV retains the flows outside the displayed range.',
             ['two_mu_baseline_1d', 'four_mu_baseline_1d', 'baseline_density_and_flows.csv'])
        fig, support_fig, support, checks['composition'] = make_composition(root)
        support.to_csv(tables / 'composition_support.csv', index=False)
        save(fig, 'both_channels_vr_composition_with_mc_support', '11', 'main',
             'Show composition fractions with the effective MC statistics in each region.',
             'Several regions have very limited weighted-MC statistics. '
             'Composition fractions in hatched regions should be interpreted with caution.',
             'The display warning at N_eff<5 has no effect on event selection or disclosure.',
             ['two_mu_composition_support', 'four_mu_mc_support', 'four_mu_vr_composition'])
        save(support_fig, 'both_channels_composition_mc_support', '11', 'backup',
             'Compare total weighted yields, MC statistical uncertainties and N_eff in the same two-by-four layout.',
             'Weighted MC yield and statistical support in each ABCD region.',
             'N_eff is the effective number of weighted events. The statistical uncertainty is sqrt(sumw2).',
             ['composition_support.csv'])
        fig, audit, checks['vr_data'] = make_vr_data(root)
        audit.to_csv(tables / 'vr_data_public_region_validation.csv', index=False)
        save(fig, 'both_channels_vr_data_2d_log', '12', 'main',
             'Use a logarithmic color scale to distinguish zero observations from small positive counts.',
             'The original plot layout is retained. Positive counts use a logarithmic color scale; white bins have zero observed events. '
             'The angular buffer and additional released bins use distinct markings.',
             'Colors show events per bin and use channel-specific ranges. The release masks and yields are unchanged.',
             ['shared_plane_data_cells'])
        for family, slide, name in [
                ('angular', '14', 'both_channels_angular_scan_summary_common_y'),
                ('isolation', '15', 'both_channels_isolation_scan_summary_common_y')]:
            fig, audit, checks[family] = make_scan_summary(root, family)
            audit.to_csv(tables / (family + '_scan_display_audit.csv'), index=False)
            save(fig, name, slide, 'main',
                 'Compare closure near the reference boundaries on a common vertical axis from -0.6 to 3.3.',
                 'Compare the degree of closure near the reference boundaries using the same vertical scale. '
                 'Points show observation-only statistical errors; bands show prediction statistical uncertainty.',
                 'The scan does not establish closure everywhere. Four-muon DP has limited statistical precision. '
                 'Undefined or unreleased ratios are omitted. The original tail merging is retained.',
                 checks[family]['inputs'])
        fig, nominal, checks['nominal'] = make_nominal(root)
        nominal.to_csv(tables / 'nominal_controls_and_benchmark_expectation.csv', index=False)
        save(fig, 'both_channels_nominal_controls_and_signal_yields', '16', 'main',
             'Compare the nominal B/C/D observations with the representative signal expectation in A.',
             'Nominal A observations remain blinded. The four-muon raw ABCD prediction is undefined '
             'because D=0; the MC expectation is a few events with very limited statistical support. '
             'Signal yields correspond to the explicitly named benchmarks. '
             'Control errors are central Poisson intervals; the raw ABCD prediction retains its first-order statistical error.',
             'Nominal DD covers M>=150 GeV with no upper bound. The 150–400 GeV interval applies to the VR. '
             'The small MC expectation is distinct from the data-driven prediction.',
             ['two_mu_nominal_prediction', 'four_mu_nominal_background_prediction',
              'two_mu_cases_signal_regions', 'four_mu_cases_signal_regions'])
        fig, benchmarks, checks['signal_benchmarks'] = make_signal_benchmark_table(root, input_root)
        benchmarks.to_csv(tables / 'nominal_signal_A_benchmarks.csv', index=False)
        save(fig, 'both_channels_nominal_signal_A_benchmarks', '16', 'backup',
             'Compare simulated A yields and MC statistical errors for the four parent masses in each channel.',
             'Representative nominal A signal yields at the stored model cross sections. '
             'Each mass uses one explicitly listed dark-photon mass and proper lifetime per channel. '
             'The same lifetime-grid column is used as for the existing 800 GeV references.',
             'Nominal DD covers M>=150 GeV with no upper bound. The proper lifetime varies across masses. '
             'The different dark-photon masses also affect the predicted yields.',
             ['two_mu_cases_signal_regions', 'four_mu_cases_signal_regions',
              '06_4MU_signal_yield_safety_outputs/tables/normalization.csv'])
    after = {str(path): _file_sha256(path) for path in protected}
    assert before == after, 'A frozen input changed during rendering.'
    assert len(guide) == 8
    before.update(checks['signal_benchmarks']['input_sha256'])
    checks['source_preservation'] = dict(all_frozen_input_hashes_unchanged=True,
                                        input_files=len(before),
                                        original_event_data_opened=False,
                                        nominal_data_A_opened=False,
                                        notebook_modified=False,
                                        limit_and_shape_fit_modified=False)
    (destination / 'validation.json').write_text(
        json.dumps(checks, ensure_ascii=False, indent=2, default=_json_value), encoding='utf-8')
    pd.DataFrame(guide).to_csv(destination / 'plot_slide_guide.csv', index=False)
    manifest = dict(root=str(root), destination=str(destination),
                    figures=guide, protected_inputs=before,
                    entry_point='05_LLP_update.ipynb',
                    formats=['PNG', 'CSV', 'JSON', 'Python'],
                    analysis_selections_changed=False)
    (destination / 'manifest.json').write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2), encoding='utf-8')
    print('PASS: eight PNGs; frozen inputs unchanged; nominal A remains blinded.', flush=True)


# Channel-specific figure exports

def _padded_bounds(figure):
    figure.set_dpi(160)
    figure.canvas.draw()
    return figure.get_tightbbox(figure.canvas.get_renderer()).padded(.1)


def _save_channel_figure(figure, path, pixels, anchor):
    width, height = ((length + 1.e-5) / 160 for length in pixels)
    bounds = Bbox.from_bounds(anchor.x0 - (width - anchor.width) / 2,
                              anchor.y0 - (height - anchor.height) / 2,
                              width, height)
    figure.savefig(path, dpi=160, bbox_inches=bounds, pad_inches=0, facecolor='white',
                   pil_kwargs={'compress_level': 8})
    plt.close(figure)
    with Image.open(path) as image:
        assert image.size == pixels


def _log_plane(root, output, channel):
    cells = load_table(root, 'shared_plane_data_cells')
    part = cells.loc[cells.channel.eq(channel)]
    high, low, label = (2.6, 2.4, '2μ2e') if channel == 'two_mu' else (2., 2., '4μ · isolation 0.3')
    figure = an_llp_planes__data_figure(part, dict(a_iso=.3, b_iso=.3, a_phi=high, c_phi=low),
                                        channel, label)
    anchor = _padded_bounds(figure)
    axes = figure.axes[:3]
    positions = [axis.get_position().bounds for axis in axes]
    displayed = [axis.collections[0].get_array().copy() for axis in axes]
    figure.set_layout_engine(None)
    maximum = float(part.loc[part.display_allowed, 'data'].max())
    norm = LogNorm(vmin=1., vmax=maximum)
    for axis in axes:
        axis.collections[0].set_norm(norm)
        assert {text.get_text() for text in axis.texts} == set('ABCD')
    colorbar = figure.axes[-1]._colorbar
    colorbar.set_ticks([10. ** i for i in range(int(np.floor(np.log10(maximum))) + 1)])
    colorbar.ax.yaxis.set_major_formatter(LogFormatterMathtext(base=10))
    colorbar.ax.minorticks_off()
    for axis, position, before in zip(axes, positions, displayed):
        after = axis.collections[0].get_array()
        np.testing.assert_allclose(axis.get_position().bounds, position, rtol=0, atol=1e-12)
        np.testing.assert_array_equal(np.ma.getdata(after), np.ma.getdata(before))
        np.testing.assert_array_equal(np.ma.getmaskarray(after), np.ma.getmaskarray(before))
    _save_channel_figure(figure, output / f'{channel}_vr_data_2d_log.png', (2126, 751), anchor)


def _scan(root, output, channel, family):
    if channel == 'four_mu':
        name = 'four_mu_angular_vr_data' if family == 'angular' else 'four_mu_iso_vr_data'
        frame = load_table(root, name)
        figure = an_signal_yield_safety__review_scan_figure(frame.loc[frame['case'].eq('current')], family)
    elif family == 'angular':
        figure = an_llp_scan_plots_closure_scan_figure(
            load_table(root, 'two_mu_phiL_vr_data'), selected=2.4,
            xlabel='Lower edge ' + ANGLE_LABEL,
            title='2μ2e lower angular-edge scan · upper edge 2.6 rad fixed', caution='Nominal A data remain protected.')
    else:
        figure = an_llp_scan_plots_closure_scan_figure(
            load_table(root, 'two_mu_iso_vr_data_coarsened'), selected=.3, xlabel=ISO_LABEL,
            title='2μ2e common isolation scan · angular edges 2.6 / 2.4 rad',
            xscale='log', xmax=.75, xlim=(.045, .80),
            tail_note='Control-isolation tail: Iμ ≥ 0.75 · native scan values retained in CSV.',
            caution='Nominal A data remain protected.')
    for text in list(figure.texts):
        if text is not figure._suptitle and text.get_position()[1] < .1:
            text.remove()
    anchor = _padded_bounds(figure)
    axes = [axis for axis in figure.axes if not getattr(axis, '_abcd_status_strip', False)]
    assert len(axes) == 3
    for axis in axes:
        values = [(line.get_xdata().copy(), line.get_ydata().copy()) for line in axis.lines]
        axis.set_ylim(-.6, 3.3)
        for line, (x, y) in zip(axis.lines, values):
            np.testing.assert_array_equal(line.get_xdata(), x)
            np.testing.assert_array_equal(line.get_ydata(), y)
    if family == 'angular':
        name = channel + '_vr_angular_closure_common_y.png'
    else:
        assert all(axis.get_xscale() == 'log' for axis in axes)
        figure.canvas.draw()
        anchor = figure.get_tightbbox(figure.canvas.get_renderer())
        name = ('two_mu_iso_data_closure_common_y.png' if channel == 'two_mu'
                else 'four_mu_iso_common_closure_common_y.png')
    _save_channel_figure(figure, output / name, (2001, 809), anchor)


def render_channel_exports(root, destination):
    output = Path(destination) / 'figures/channel_exports'
    output.mkdir(parents=True, exist_ok=True)
    with plt.rc_context():
        plt.rcdefaults()
        plt.rcParams.update({'font.size': 11, 'axes.titlesize': 12, 'axes.labelsize': 12,
                             'legend.fontsize': 9, 'font.family': 'sans-serif',
                             'font.sans-serif': ['DejaVu Sans'], 'figure.dpi': 160,
                             'savefig.facecolor': 'white', 'savefig.bbox': None})
        for channel in ('two_mu', 'four_mu'):
            _log_plane(root, output, channel)
            for family in ('angular', 'isolation'):
                _scan(root, output, channel, family)


# Closure with the loose-displacement four-muon controls

def render_loose_vr_closure(study):
    study = Path(study)
    output = study / '05_LLP_update_outputs'
    two_path = output / 'tables/two_mu_vr_abcd_uncertainties.csv'
    four_path = study / '07_4mu_loose_displacement_outputs/tables/selected_data_closure.csv'
    manifest_path = four_path.parent.parent / 'manifest.json'
    metadata = json.loads(manifest_path.read_text())['metadata']
    assert metadata['spec'] == dict(a_iso=0.3, a_phi=2.0, b_iso=0.3, c_phi=2.0)
    assert metadata['pixel_max'] == 3
    assert metadata['partner_isolation'] == [0.0, 0.5]

    sources = (two_path, four_path, manifest_path)
    hashes = {str(p.relative_to(study)): _file_sha256(p)
              for p in sources}
    planes = ['PP', 'PD', 'DP']
    two = pd.read_csv(two_path, float_precision='round_trip').set_index('plane').loc[planes]
    four = pd.read_csv(four_path, float_precision='round_trip').set_index('plane').loc[planes]
    assert len(two) == len(four) == 3
    for name in ('mc_gate_pass', 'data_gate_pass', 'nominal_A_protection_pass',
                 'display_allowed', 'closure_computable', 'all_regions_pass'):
        assert four[name].eq(True).all(), name
    np.testing.assert_array_equal(four.pixel_max, [3, 3, 3])
    np.testing.assert_array_equal(four.signal_hypotheses, [120, 120, 120])
    np.testing.assert_array_equal(four[['a_iso', 'a_phi', 'b_iso', 'c_phi']],
                                  np.tile([0.3, 2.0, 0.3, 2.0], (3, 1)))
    np.testing.assert_array_equal(two[['mass_low', 'mass_high']],
                                  [[150, 800], [150, 800], [150, 400]])
    np.testing.assert_array_equal(four[['mass_low', 'mass_high']],
                                  [metadata['primary_windows'][p] for p in planes])
    fields = (list('ABCD') + ['var_A', 'var_B', 'var_C', 'var_D', 'pred',
              'pred_error', 'kappa', 'kappa_error', 'ratio_obs_error',
              'prediction_relative_error', 'mass_low', 'mass_high'])
    rows = []
    for channel, frame, path in [('2mu2e', two, two_path), ('4mu', four, four_path)]:
        # Recompute all displayed uncertainties from the four independent counts.
        pred = frame.B * frame.C / frame.D
        pred_var = pred**2 * (frame.var_B / frame.B**2 + frame.var_C / frame.C**2
                              + frame.var_D / frame.D**2)
        obs_error = np.sqrt(frame.var_A) / pred
        relative = np.sqrt(pred_var) / pred
        for actual, expected in [(frame.pred, pred), (frame.pred_error, np.sqrt(pred_var)),
                                 (frame.kappa, frame.A / pred),
                                 (frame.ratio_obs_error, obs_error),
                                 (frame.prediction_relative_error, relative),
                                 (frame.kappa_error**2,
                                  obs_error**2 + (frame.A / pred * relative)**2)]:
            np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-14)
        part = frame[fields].reset_index()
        part.insert(0, 'channel', channel)
        part['source_csv'] = str(path.relative_to(study))
        rows.append(part)

    with plt.rc_context():
        plt.rcdefaults()
        plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 14,
                         'axes.labelsize': 16, 'axes.titlesize': 22,
                         'xtick.labelsize': 15, 'ytick.labelsize': 14,
                         'axes.edgecolor': '0.35', 'axes.linewidth': 0.8})
        fig, axes = plt.subplots(1, 2, figsize=(16, 9), sharey=True)
        fig.subplots_adjust(left=0.086, right=0.976, bottom=0.21, top=0.79, wspace=0.13)
        fig.suptitle('Validation Region Closure', fontsize=24, weight='bold', y=0.975)
        fig.legend(handles=[
            Line2D([], [], color='#222222', marker='o', ls='',
                   label='Observed / predicted (observation-only stat.)'),
            Patch(facecolor='#B32424', alpha=0.18,
                  label='B/C/D prediction uncertainty (stat.)')],
            loc='upper center', bbox_to_anchor=(0.53, 0.912),
            ncol=2, frameon=False, fontsize=14)
        for ax, frame, title in zip(axes, (two, four), (r'$2\mu2e$', r'$4\mu$')):
            for x, row in enumerate(frame.itertuples()):
                ax.fill_between([x - 0.34, x + 0.34],
                                1 - row.prediction_relative_error,
                                1 + row.prediction_relative_error,
                                color='#B32424', alpha=0.18, linewidth=0)
            ax.axhline(1, color='#B32424', linewidth=1.2)
            ax.errorbar(range(3), frame.kappa, yerr=frame.ratio_obs_error,
                        fmt='o', color='#222222', capsize=4, ms=7, lw=1.3)
            labels = [f'{p}\n{row.mass_low:g}–{row.mass_high:g}'
                      for p, row in zip(planes, frame.itertuples())]
            ax.set(xticks=range(3), xticklabels=labels, xlim=(-0.55, 2.55),
                   ylim=(-0.25, 2.25), title=title)
            ax.title.set_position((0.5, 1.05))
            ax.set_axisbelow(True)
            ax.grid(color='0.88', linewidth=0.7)
            ax.tick_params(axis='x', pad=10)
        axes[0].set_ylabel('Observed / predicted', labelpad=12)
        fig.text(0.53, 0.075, r'$M_{\mathrm{LJ,LJ}}$ range [GeV]', ha='center', fontsize=15)
        png = output / 'figures/both_channels_vr_closure_ratio.png'
        png.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(png, dpi=200, facecolor='white')
        plt.close(fig)

    supplement = output / 'tables' / 'loose_4mu'
    supplement.mkdir(parents=True, exist_ok=True)
    csv = supplement / 'both_channels_vr_closure_ratio.csv'
    pd.concat(rows, ignore_index=True).to_csv(csv, index=False)
    assert hashes == {str(p.relative_to(study)): _file_sha256(p)
                      for p in sources}
    validation = dict(
        source_sha256=hashes, two_mu_values_unchanged=True,
        four_mu_selection={key: metadata[key] for key in
                           ('spec', 'pixel_max', 'partner_isolation', 'primary_windows')},
        public_VR_gates_pass=True, independent_uncertainty_check_pass=True,
        observation_error='sqrt(var_A) / (B*C/D)',
        prediction_band='1 +/- sqrt(var_pred) / pred',
        original_DATA_files_opened=0, nominal_DATA_A_evaluated=False,
        output_png=str(png.relative_to(study)), output_csv=str(csv.relative_to(study)))
    (supplement / 'both_channels_vr_closure_ratio_validation.json').write_text(
        json.dumps(validation, indent=2) + '\n')
    print(png)
    print(pd.concat(rows, ignore_index=True)[
        ['channel', 'plane', 'mass_low', 'mass_high', 'kappa',
         'ratio_obs_error', 'prediction_relative_error']].to_string(index=False))


# Source panels for the CMS-labelled slides

def _both_channels_nominal_mc_2d(out, target):
    source = out / "tables/shared_plane_mc_cells.csv"
    data = pd.read_csv(source, float_precision="round_trip")
    rows = [
        (
            "two_mu",
            "two_mu",
            CASES[0][2],
            "2Mu2E_800GeV_1p2GeV_1p2mm",
            r"$2\mu2e$",
            r"$m_{\mathcal{B}}=800$ GeV,  $m_{Z_d}=1.2$ GeV,  $c\tau=1.2$ mm",
        ),
        (
            "four_mu_current",
            "four_mu",
            CASES[1][2],
            "4Mu_800GeV_5p0GeV_5p0mm",
            r"$4\mu$",
            r"$m_{\mathcal{B}}=800$ GeV,  $m_{Z_d}=5$ GeV,  $c\tau=5$ mm",
        ),
    ]
    with plt.rc_context(
        {
            "font.size": 13,
            "axes.labelsize": 14,
            "xtick.labelsize": 12,
            "ytick.labelsize": 12,
            "figure.dpi": 110,
            "savefig.facecolor": "white",
        }
    ):
        fig = plt.figure(figsize=(16, 9), facecolor="white")
        grid = fig.add_gridspec(
            2,
            4,
            width_ratios=[1, 0.038, 1, 0.038],
            left=0.072,
            right=0.95,
            bottom=0.125,
            top=0.815,
            wspace=0.14,
            hspace=0.52,
        )
        plots = []
        for i, (case, channel, spec, benchmark, label, description) in enumerate(rows):
            pair = []
            for j, sample in enumerate([benchmark, "Background MC"]):
                frame = data.loc[data.case.eq(case) & data.plane.eq("DD") & data["sample"].eq(sample)].copy()
                assert len(frame) == 16 and not frame.duplicated(["ix", "iy"]).any()
                assert set(frame.xlow) | set(frame.xhigh) == set(X_EDGES)
                assert set(frame.ylow) | set(frame.yhigh) == set(Y_EDGES)
                np.testing.assert_allclose(
                    frame.value,
                    frame.in_range_before_fold_value + frame.folded_overflow_value,
                    rtol=1e-12,
                    atol=1e-12,
                )
                ax = fig.add_subplot(grid[i, j * 2])
                cbax = fig.add_subplot(grid[i, j * 2 + 1])
                mesh = _draw_plane(ax, frame, spec, channel)
                expected = frame.pivot(index="iy", columns="ix", values="value").to_numpy()
                np.testing.assert_allclose(
                    np.ma.getdata(mesh.get_array()).reshape(4, 4), expected, rtol=0, atol=0
                )
                ax.set(xlabel="", ylabel="")
                ax.tick_params(axis="both", labelsize=12)
                if j:
                    ax.tick_params(axis="y", labelleft=False)
                for annotation in ax.texts:
                    annotation.set_fontsize(13)
                colorbar = fig.colorbar(mesh, cax=cbax)
                colorbar.ax.tick_params(labelsize=11, pad=3)
                pair.append(ax)
            plots.append(pair)
            top = pair[0].get_position().y1
            bottom = pair[0].get_position().y0
            fig.text(0.072, top + 0.027, label, fontsize=17, fontweight="bold", ha="left", va="center")
            fig.text(0.16, top + 0.027, description, fontsize=13, ha="left", va="center")
            fig.text(
                0.505,
                bottom - 0.037,
                ISO_LABEL if channel == "two_mu" else LEADING_ISO_LABEL,
                fontsize=14,
                ha="center",
                va="center",
            )
        fig.text(
            0.5,
            0.978,
            "Signal and background in the nominal ABCD plane",
            fontsize=21,
            ha="center",
            va="center",
            fontweight="bold",
        )
        fig.text(
            0.5,
            0.937,
            r"Nominal DD MC, $M_{\mathrm{LJ,LJ}}\geq150$ GeV",
            fontsize=15,
            ha="center",
            va="center",
        )
        for j, label in enumerate(["Signal benchmark", "Background MC"]):
            pos = plots[0][j].get_position()
            fig.text((pos.x0 + pos.x1) / 2, 0.889, label, fontsize=17, ha="center", va="center")
        fig.text(0.02, 0.475, ANGLE_LABEL, fontsize=15, rotation=90, ha="center", va="center")
        fig.text(
            0.987,
            0.475,
            "Expected events / displayed bin",
            fontsize=13,
            rotation=90,
            ha="center",
            va="center",
        )
        fig.text(
            0.5,
            0.033,
            r"Common $4\times4$ grid; isolation $\geq2$ is included in the last displayed bin.",
            fontsize=11.5,
            ha="center",
            va="center",
            color=".3",
        )
        fig.savefig(target, dpi=200, facecolor="white")
        plt.close(fig)


def _both_channels_vr_data_2d(out, target):
    source = out / "tables/shared_plane_data_cells.csv"
    cells = pd.read_csv(source, float_precision="round_trip")
    with plt.rc_context(
        {
            "font.size": 13,
            "axes.labelsize": 14,
            "xtick.labelsize": 12,
            "ytick.labelsize": 12,
            "savefig.facecolor": "white",
        }
    ):
        fig = plt.figure(figsize=(16, 9), facecolor="white")
        grid = fig.add_gridspec(
            2,
            4,
            width_ratios=[1, 1, 1, 0.045],
            left=0.125,
            right=0.91,
            bottom=0.16,
            top=0.78,
            wspace=0.17,
            hspace=0.5,
        )
        axes = []
        for i, (case, channel, spec) in enumerate(CASES):
            rows = cells.loc[cells.case.eq(case)].copy()
            assert len(rows) == 48 and not (~rows.display_allowed & ~rows.is_buffer).any()
            norm = Normalize(vmin=0.0, vmax=max(1.0, float(rows.loc[rows.display_allowed, "data"].max())))
            assert norm.vmax == (1303.0 if i == 0 else 274.0)
            rescued = int((rows.display_allowed & rows.rescued_by_signal_lt1).sum())
            assert rescued == (1 if i == 0 else 9)
            if channel == "four_mu":
                assert not rows.is_buffer.any()
            pair = []
            for j, state in enumerate(["PP", "PD", "DP"]):
                selected = rows.loc[rows.plane.eq(state)].copy()
                assert len(selected) == 16 and not selected.duplicated(["ix", "iy"]).any()
                assert selected.plane.eq(state).all() and selected.mass_low.eq(150.0).all()
                high = 400.0 if i == 1 or state == "DP" else 800.0
                assert selected.mass_high.eq(high).all()
                ax = fig.add_subplot(grid[i, j])
                pair.append(ax)
                mesh = _draw_plane(ax, selected, spec, channel, data=True, norm=norm)
                expected = selected.pivot(index="iy", columns="ix", values="data").to_numpy()
                np.testing.assert_allclose(
                    np.ma.getdata(mesh.get_array()).reshape(4, 4), expected, rtol=0, atol=0, equal_nan=True
                )
                np.testing.assert_array_equal(
                    np.ma.getmaskarray(mesh.get_array()).reshape(4, 4), ~np.isfinite(expected)
                )
                ax.set(xlabel="", ylabel="")
                ax.tick_params(axis="both", labelsize=12)
                if j:
                    ax.tick_params(axis="y", labelleft=False)
                for text in ax.texts:
                    text.set_fontsize(13)
                for patch in ax.patches:
                    if not patch.get_fill() and patch.get_linestyle() == "--":
                        patch.set_linewidth(1.45)
                        patch.set_zorder(6)
                ax.set_title(
                    r"$150\leq M_{\mathrm{LJ,LJ}}<" + str(int(high)) + r"$ GeV", fontsize=12.5, pad=8
                )
            axes.append(pair)
            cbax = fig.add_subplot(grid[i, 3])
            cbar = fig.colorbar(mesh, cax=cbax)
            cbar.set_label("Data events / displayed bin", fontsize=12, labelpad=8)
            cbar.ax.tick_params(labelsize=11, pad=3)
            pos = pair[0].get_position()
            center = (pos.y0 + pos.y1) / 2
            fig.text(
                0.038,
                center,
                r"$2\mu2e$" if i == 0 else r"$4\mu$",
                fontsize=21,
                fontweight="bold",
                ha="center",
                va="center",
            )
            fig.text(
                0.507,
                pos.y0 - 0.038,
                ISO_LABEL if i == 0 else LEADING_ISO_LABEL,
                fontsize=14,
                ha="center",
                va="center",
            )
        fig.text(
            0.5, 0.969, "Validation Region Data", fontsize=22, fontweight="bold", ha="center", va="center"
        )
        fig.text(
            0.5,
            0.915,
            r"Common $4\times4$ grid; isolation $\geq2$ included in the last displayed bin",
            fontsize=12,
            ha="center",
            va="center",
            color=".25",
        )
        for j, state in enumerate(["PP", "PD", "DP"]):
            pos = axes[0][j].get_position()
            fig.text(
                (pos.x0 + pos.x1) / 2, 0.852, state, fontsize=18, fontweight="bold", ha="center", va="center"
            )
        fig.text(0.091, 0.47, ANGLE_LABEL, fontsize=15, rotation=90, ha="center", va="center")
        handles = [
            Patch(
                facecolor="#FFE6A7",
                edgecolor="#B38B35",
                hatch="////",
                label=r"Excluded angular buffer ($2\mu2e$)",
            ),
            Patch(
                facecolor="none",
                edgecolor="#B38B35",
                linestyle="--",
                linewidth=1.45,
                label=r"Additional bins released by $S_{\max}<1$",
            ),
        ]
        fig.legend(
            handles=handles,
            loc="center",
            bbox_to_anchor=(0.515, 0.074),
            ncol=2,
            frameon=False,
            fontsize=12.5,
            handlelength=2.4,
            columnspacing=2.7,
        )
        fig.text(
            0.5,
            0.025,
            "Color scales differ by channel; compare yields using the respective colorbars.",
            fontsize=11.5,
            ha="center",
            va="center",
            color=".35",
        )
        fig.savefig(target, dpi=200, facecolor="white")
        plt.close(fig)


def _both_channels_vr_closure_ratio(out, target):
    paths = [out / "tables/two_mu_vr_abcd_uncertainties.csv", out / "tables/four_mu_baseline_vr_yields.csv"]
    frames = [pd.read_csv(p, float_precision="round_trip") for p in paths]
    frames[1] = frames[1].loc[frames[1].case.eq("current")].copy()
    with plt.rc_context(
        {
            "font.size": 14,
            "axes.labelsize": 16,
            "xtick.labelsize": 14,
            "ytick.labelsize": 13,
            "savefig.facecolor": "white",
        }
    ):
        fig, axes = plt.subplots(1, 2, figsize=(16, 9), sharey=True)
        fig.subplots_adjust(left=0.086, right=0.976, bottom=0.21, top=0.79, wspace=0.13)
        for index, (ax, frame, label) in enumerate(zip(axes, frames, [r"$2\mu2e$", r"$4\mu$"])):
            frame = frame.set_index("plane").loc[["PP", "PD", "DP"]].reset_index()
            assert len(frame) == 3 and frame.mass_low.eq(150.0).all()
            if index:
                assert frame.display_allowed.all() and frame.mc_gate_pass.all()
            ratio, obs_error, pred_error, valid = _ratio_moments(frame)
            assert valid.all()
            pred = frame.B * frame.C / frame.D
            var_pred = (
                (frame.C / frame.D) ** 2 * frame.B
                + (frame.B / frame.D) ** 2 * frame.C
                + (frame.B * frame.C / frame.D**2) ** 2 * frame.D
            )
            np.testing.assert_allclose(ratio, frame.A / pred, rtol=1e-12)
            np.testing.assert_allclose(obs_error, np.sqrt(frame.A) / pred, rtol=1e-12)
            np.testing.assert_allclose(pred_error, np.sqrt(var_pred) / pred, rtol=1e-12)
            ax.axhline(1.0, color=SCAN_PREDICTION_COLOR, linewidth=1.2, zorder=2)
            for x, relative in enumerate(pred_error):
                ax.fill_between(
                    [x - 0.34, x + 0.34],
                    1 - relative,
                    1 + relative,
                    color=SCAN_PREDICTION_COLOR,
                    alpha=SCAN_PREDICTION_ALPHA,
                    linewidth=0,
                    zorder=1,
                )
            ax.errorbar(
                np.arange(3),
                ratio,
                yerr=obs_error,
                fmt="o",
                color="#222222",
                markersize=7,
                capsize=4,
                elinewidth=1.5,
                zorder=3,
            )
            ticks = [state + "\n150–" + str(int(high)) for state, high in zip(frame.plane, frame.mass_high)]
            ax.set(xlim=(-0.55, 2.55), ylim=(-0.25, 2.25), xticks=range(3), xticklabels=ticks)
            ax.set_yticks(np.arange(0, 2.01, 0.5))
            style_scan_axes(ax)
            ax.tick_params(axis="x", labelsize=15, pad=10)
            ax.tick_params(axis="y", labelsize=14)
            ax.set_title(label, fontsize=22, pad=15)
            assert (1 - pred_error).min() > ax.get_ylim()[0] and (1 + pred_error).max() < ax.get_ylim()[1]
        axes[0].set_ylabel("Observed / predicted", fontsize=16, labelpad=13)
        fig.text(
            0.5, 0.957, "Validation Region Closure", fontsize=23, fontweight="bold", ha="center", va="center"
        )
        handles = [
            Line2D(
                [],
                [],
                color="#222222",
                marker="o",
                linestyle="none",
                markersize=7,
                label="Observed / predicted (observation-only stat.)",
            ),
            Patch(
                facecolor=SCAN_PREDICTION_COLOR,
                alpha=SCAN_PREDICTION_ALPHA,
                label="B/C/D prediction uncertainty (stat.)",
            ),
        ]
        fig.legend(
            handles=handles,
            loc="center",
            bbox_to_anchor=(0.53, 0.882),
            ncol=2,
            frameon=False,
            fontsize=14,
            handlelength=2.3,
            columnspacing=2.2,
        )
        fig.text(0.53, 0.081, r"$M_{\mathrm{LJ,LJ}}$ range [GeV]", fontsize=14, ha="center", va="center")
        fig.savefig(target, dpi=200, facecolor="white")
        plt.close(fig)


def _draw_scan_ratio(ax, x, ratio, observed, prediction, good, adopted, marker_size):
    """Draw the defined scan points, prediction band and adopted working point."""
    ax.plot(x, np.where(good, ratio, np.nan), "-", color="#222222", lw=1)
    ax.errorbar(x[good], ratio[good], yerr=observed[good], fmt="o", color="#222222",
                capsize=2, ms=marker_size, lw=1, clip_on=False, zorder=3)
    band = ax.fill_between(x, np.where(good, 1 - prediction, np.nan),
                           np.where(good, 1 + prediction, np.nan),
                           color=SCAN_PREDICTION_COLOR, alpha=SCAN_PREDICTION_ALPHA,
                           lw=0, zorder=1)
    for path in band.get_paths():
        if len(path.vertices):
            low, high = path.vertices[:, 0].min(), path.vertices[:, 0].max()
            assert not np.any((x[~good] > low) & (x[~good] < high))
    chosen = good & np.isclose(x, adopted, rtol=0, atol=1e-12)
    assert chosen.sum() == 1
    ax.errorbar(x[chosen], ratio[chosen], yerr=observed[chosen], fmt="D",
                color="#222222", capsize=3, ms=5, lw=1.2, zorder=4)
    ax.axhline(1.0, color=SCAN_PREDICTION_COLOR, lw=1)
    ax.axvline(adopted, color=".45", ls=":", lw=1)


def _both_channels_angular_scan_summary(out, target):
    paths = [out / "tables/two_mu_phiL_vr_data.csv", out / "tables/four_mu_angular_vr_data_coarsened.csv"]
    frames = [pd.read_csv(p, float_precision="round_trip") for p in paths]
    frames[1] = frames[1].loc[frames[1].case.eq("current")].copy()
    assert len(frames[0]) == 21 and len(frames[1]) == 33 and frames[1].scan_value.max() == 3.0
    with plt.rc_context(
        {
            "font.size": 11,
            "axes.labelsize": 11,
            "xtick.labelsize": 9.5,
            "ytick.labelsize": 10,
            "savefig.facecolor": "white",
        }
    ):
        fig = plt.figure(figsize=(16, 9), facecolor="white")
        definitions = [
            (0.55, 0.77, 2.4, dict(a_iso=0.3, b_iso=0.3, a_phi=2.6, c_phi=2.4)),
            (0.15, 0.37, 2.0, dict(a_iso=0.3, b_iso=0.3, a_phi=2.0, c_phi=2.0)),
        ]
        totals = dict(points=0, defined=0, rescued=0, zero=0, adopted=0)
        for row, (frame, definition) in enumerate(zip(frames, definitions)):
            bottom, top, adopted, spec = definition
            grid = fig.add_gridspec(
                1,
                4,
                left=0.067,
                right=0.985,
                bottom=bottom,
                top=top,
                width_ratios=[0.75, 1, 1, 1],
                wspace=0.15,
            )
            cartoon = fig.add_subplot(grid[0, 0])
            if row == 0:
                _symbolic_axes(cartoon, spec, two_mu=True, low_position=0.25, lower_label=r"$\phi_L=2.2$")
                cartoon.axhline(0.4, color=".6", ls=":", lw=1)
                cartoon.annotate(
                    "",
                    xy=(0.92, 0.25),
                    xytext=(0.92, 0.4),
                    arrowprops=dict(arrowstyle="->", color="#B32424", lw=1.7),
                )
                cartoon.text(0.98, 0.63, "fixed", ha="right", fontsize=8.5, color="#245E84")
                cartoon.text(0.02, 0.405, r"$2.4$ adopted", va="bottom", fontsize=7.5, color=".35")
                cartoon.set_title(r"Example: $\phi_L=2.2$ rad", fontsize=9.5, pad=8)
                for text in cartoon.texts:
                    if text.get_text() == "Excluded angular interval":
                        text.set_text("Excluded\nangular interval")
                        text.set_position((0.5, 0.51))
                        text.set_fontsize(8)
                    elif text.get_text().startswith("A (SR)"):
                        text.set_text("A")
                        text.set_fontsize(20)
                    elif text.get_text() in ["B", "C", "D"]:
                        text.set_fontsize(20)
                        if text.get_text() in ["C", "D"]:
                            text.set_y(0.12)
                footer = r"Excluded: $\phi_L\leq|\Delta\phi_{\mathrm{LJ,LJ}}|<2.6$"
                conditions = r"Fix $\phi_H=2.6$ rad and scan the buffer lower edge $\phi_L$. Adopted value: $\phi_L=2.4$ rad."
            else:
                _symbolic_axes(cartoon, spec, two_mu=False)
                cartoon.set_yticks([0, 0.55, 1], ["0", "2.0", r"$\pi$"])
                cartoon.annotate(
                    "",
                    xy=(0.93, 0.70),
                    xytext=(0.93, 0.35),
                    arrowprops=dict(arrowstyle="<->", color="#B32424", lw=1.7),
                )
                cartoon.set_title("Move the common threshold", fontsize=9.5, pad=8)
                for text in cartoon.texts:
                    if text.get_text().startswith("A (SR)"):
                        text.set_text("A")
                        text.set_fontsize(20)
                    elif text.get_text() in ["B", "C", "D"]:
                        text.set_fontsize(20)
                footer = "No angular buffer"
                conditions = "Scan the common angular boundary without a buffer. Current reference: 2.0 rad."
            cartoon.set_aspect("auto")
            cartoon.set_xlabel("")
            cartoon.set_ylabel(ANGLE_LABEL, fontsize=9.5, labelpad=3)
            cartoon.tick_params(axis="both", labelsize=8.5, pad=2)
            pos = cartoon.get_position()
            fig.text(
                (pos.x0 + pos.x1) / 2,
                bottom - 0.045,
                ISO_LABEL if row == 0 else LEADING_ISO_LABEL,
                fontsize=9.5,
                ha="center",
                va="center",
            )
            fig.text(
                (pos.x0 + pos.x1) / 2,
                bottom - 0.084,
                footer,
                fontsize=8.8,
                ha="center",
                va="center",
                color="#735014" if row == 0 else ".35",
            )
            scan_axes = []
            for col, state in enumerate(["PP", "PD", "DP"]):
                ax = fig.add_subplot(grid[0, col + 1])
                scan_axes.append(ax)
                part = frame.loc[frame.plane.eq(state)].sort_values("scan_value")
                assert len(part) == (7 if row == 0 else 11) and not part.scan_value.duplicated().any()
                x = part.scan_value.to_numpy(float)
                allowed = (part.mc_gate_pass & part.display_allowed).to_numpy(bool)
                assert allowed.all()
                ratio, observed, prediction, defined = _ratio_moments(part)
                good = allowed & defined
                counts = part[list("BCD")].to_numpy(float)
                zero = allowed & np.isfinite(counts).all(axis=1) & (counts == 0).any(axis=1)
                rescued = allowed & part.rescued_by_signal_lt1.to_numpy(bool)
                assert np.array_equal(~defined, zero)
                totals["points"] += len(part)
                totals["defined"] += int(good.sum())
                totals["zero"] += int(zero.sum())
                totals["rescued"] += int(rescued.sum())
                _draw_scan_ratio(ax, x, ratio, observed, prediction, good,
                                 adopted=adopted, marker_size=3.8)
                totals["adopted"] += 1
                ax.set(ylim=(-0.6, 3.3), xlim=(0.4475, 2.6525) if row == 0 else (0.4375, 3.0625))
                ticks = [0.5, 1.0, 1.5, 2.0, 2.4, 2.6] if row == 0 else [0.5, 1.0, 1.5, 2.0, 2.5, 3.0]
                ax.set_xticks(ticks, [f"{v:g}" for v in ticks])
                ax.set_yticks([0, 1, 2, 3])
                style_scan_axes(ax)
                ax.tick_params(axis="x", labelsize=9.5)
                ax.tick_params(axis="y", labelsize=10, labelleft=col == 0)
                if col == 0:
                    ax.set_ylabel("Obs./Pred.", fontsize=11)
                high = int(part.mass_high.iloc[0])
                ax.set_title(f"{state} · 150–{high} GeV", fontsize=11, pad=8)
                np.testing.assert_allclose(
                    ratio[good], part.A.to_numpy()[good] / part.pred.to_numpy()[good], rtol=1e-12
                )
                np.testing.assert_allclose(
                    observed[good],
                    np.sqrt(part.var_A.to_numpy()[good]) / part.pred.to_numpy()[good],
                    rtol=1e-12,
                )
                assert (ratio[good] - observed[good]).min() > -0.6 and (
                    ratio[good] + observed[good]
                ).max() < 3.3
                assert (1 - prediction[good]).min() > -0.6 and (1 + prediction[good]).max() < 3.3
                position = ax.get_position()
                strip = fig.add_axes([position.x0, bottom - 0.084, position.width, 0.024], sharex=ax)
                strip.set(ylim=(0, 1), yticks=[])
                strip.set_facecolor("#F6F6F6")
                strip.spines[:].set_visible(False)
                strip.tick_params(axis="x", which="both", bottom=False, labelbottom=False)
                strip.axhline(0.5, color=".87", lw=0.5)
                if rescued.any():
                    strip.plot(
                        x[rescued], np.full(rescued.sum(), 0.22), "*", color="#16804A", ms=6.8, clip_on=False
                    )
                if zero.any():
                    strip.scatter(
                        x[zero],
                        np.full(zero.sum(), 0.78),
                        marker="v",
                        facecolors="none",
                        edgecolors=".4",
                        s=31,
                        clip_on=False,
                    )
            first, last = scan_axes[0].get_position(), scan_axes[-1].get_position()
            fig.text(
                (first.x0 + last.x1) / 2,
                bottom - 0.045,
                r"Buffer lower edge $\phi_L$ [rad]" if row == 0 else "Common angular threshold [rad]",
                fontsize=11.5,
                ha="center",
                va="center",
            )
            fig.text(
                0.067,
                top + 0.055,
                r"$2\mu2e$" if row == 0 else r"$4\mu$",
                fontsize=17,
                fontweight="bold",
                ha="left",
                va="center",
            )
            fig.text(0.175, top + 0.055, conditions, fontsize=12, ha="left", va="center")
        fig.text(
            0.5, 0.972, "Angular Boundary Scans", fontsize=22, fontweight="bold", ha="center", va="center"
        )
        adopted_handle = (
            Line2D([], [], color="#222222", marker="D", ls="", ms=5),
            Line2D([], [], color=".45", marker="|", ms=13, ls=""),
        )
        handles = [
            Line2D([], [], color="#222222", marker="o", ls="", ms=5),
            Patch(facecolor=SCAN_PREDICTION_COLOR, alpha=SCAN_PREDICTION_ALPHA),
            adopted_handle,
            Line2D([], [], color="#16804A", marker="*", ms=8, ls=""),
            Line2D([], [], color=".4", marker="v", mfc="none", ms=6, ls=""),
        ]
        labels = [
            "Observed (observation-only stat.)",
            "B/C/D prediction uncertainty",
            "Reference boundary",
            r"Additional VR points: $S_{\max}<1$",
            "Zero control yield; ratio undefined",
        ]
        fig.legend(
            handles,
            labels,
            handler_map={tuple: HandlerTuple(ndivide=None)},
            loc="center",
            bbox_to_anchor=(0.53, 0.899),
            ncol=3,
            frameon=False,
            fontsize=10.8,
            handlelength=2.0,
            columnspacing=2.2,
            labelspacing=1.0,
        )
        fig.text(
            0.5,
            0.018,
            "Status symbols are below the scans; undefined ratios are not interpolated.  4μ: the 3.0 rad boundary retains the full angular tail.",
            fontsize=9.5,
            ha="center",
            va="center",
            color=".35",
        )
        assert totals == dict(points=54, defined=51, rescued=9, zero=3, adopted=6), totals
        fig.savefig(target, dpi=220, facecolor="white")
        plt.close(fig)


def _both_channels_isolation_scan_summary(out, target):
    paths = [
        out / "tables/two_mu_iso_vr_data_coarsened.csv",
        out / "tables/four_mu_iso_vr_data_coarsened.csv",
    ]
    frames = [pd.read_csv(p, float_precision="round_trip") for p in paths]
    frames[1] = frames[1].loc[frames[1].case.eq("current")].copy()
    assert all(len(f) == 27 and f.scan_value.max() == 0.75 for f in frames)
    with plt.rc_context(
        {
            "font.size": 12,
            "axes.labelsize": 13,
            "xtick.labelsize": 11,
            "ytick.labelsize": 11,
            "savefig.facecolor": "white",
        }
    ):
        fig = plt.figure(figsize=(16, 9), facecolor="white")
        totals = dict(points=0, defined=0, rescued=0, zero=0, blocked=0, adopted=0)
        for row, frame in enumerate(frames):
            bottom, top = (0.525, 0.755) if row == 0 else (0.135, 0.365)
            grid = fig.add_gridspec(1, 3, left=0.075, right=0.985, bottom=bottom, top=top, wspace=0.12)
            axes = []
            for col, state in enumerate(["PP", "PD", "DP"]):
                ax = fig.add_subplot(grid[0, col])
                axes.append(ax)
                part = frame.loc[frame.plane.eq(state)].sort_values("scan_value")
                assert len(part) == 9 and not part.scan_value.duplicated().any()
                np.testing.assert_array_equal(part.a_iso, part.scan_value)
                np.testing.assert_array_equal(part.b_iso, part.scan_value)
                np.testing.assert_allclose(part.a_phi, 2.6 if row == 0 else 2.0)
                np.testing.assert_allclose(part.c_phi, 2.4 if row == 0 else 2.0)
                x = part.scan_value.to_numpy(float)
                gate = part.mc_gate_pass.to_numpy(bool)
                allowed = gate & part.display_allowed.to_numpy(bool)
                ratio, observed, prediction, defined = _ratio_moments(part)
                good = allowed & defined
                counts = part[list("BCD")].to_numpy(float)
                zero = allowed & np.isfinite(counts).all(axis=1) & (counts == 0).any(axis=1)
                blocked = ~gate
                rescued = allowed & part.rescued_by_signal_lt1.to_numpy(bool)
                assert not (~good & ~zero & ~blocked).any()
                totals["points"] += len(part)
                totals["defined"] += int(good.sum())
                totals["rescued"] += int(rescued.sum())
                totals["zero"] += int(zero.sum())
                totals["blocked"] += int(blocked.sum())
                _draw_scan_ratio(ax, x, ratio, observed, prediction, good,
                                 adopted=0.3, marker_size=4)
                totals["adopted"] += 1
                ax.set(xscale="log", xlim=(0.045, 0.80), ylim=(-0.3, 2.3))
                ax.xaxis.set_major_locator(FixedLocator([0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.75]))
                ax.xaxis.set_major_formatter(FuncFormatter(lambda value, position: f"{value:g}"))
                ax.set_yticks([0, 0.5, 1.0, 1.5, 2.0])
                style_scan_axes(ax)
                ax.tick_params(axis="x", labelsize=11)
                ax.tick_params(axis="y", labelsize=11, labelleft=col == 0)
                if col == 0:
                    ax.set_ylabel("Obs./Pred.", fontsize=13)
                ax.set_title(f"{state} · 150–{int(part.mass_high.iloc[0])} GeV", fontsize=12, pad=8)
                np.testing.assert_allclose(
                    ratio[good], part.A.to_numpy()[good] / part.pred.to_numpy()[good], rtol=1e-12
                )
                np.testing.assert_allclose(
                    observed[good],
                    np.sqrt(part.var_A.to_numpy()[good]) / part.pred.to_numpy()[good],
                    rtol=1e-12,
                )
                assert min((ratio[good] - observed[good]).min(), (1 - prediction[good]).min()) > -0.3
                assert max((ratio[good] + observed[good]).max(), (1 + prediction[good]).max()) < 2.3
                position = ax.get_position()
                strip = fig.add_axes([position.x0, bottom - 0.085, position.width, 0.023], sharex=ax)
                strip.set(ylim=(0, 1), yticks=[])
                strip.set_facecolor("#F6F6F6")
                strip.spines[:].set_visible(False)
                strip.tick_params(axis="x", which="both", bottom=False, labelbottom=False)
                strip.axhline(0.5, color=".87", lw=0.5)
                if rescued.any():
                    strip.plot(
                        x[rescued], np.full(rescued.sum(), 0.22), "*", color="#16804A", ms=7, clip_on=False
                    )
                if zero.any():
                    strip.scatter(
                        x[zero],
                        np.full(zero.sum(), 0.78),
                        marker="v",
                        facecolors="none",
                        edgecolors=".4",
                        s=32,
                        clip_on=False,
                    )
                if blocked.any():
                    strip.plot(
                        x[blocked], np.full(blocked.sum(), 0.5), "x", color=".5", ms=5.5, clip_on=False
                    )
            fig.text(
                0.53,
                bottom - 0.045,
                ISO_LABEL if row == 0 else LEADING_ISO_LABEL,
                fontsize=13,
                ha="center",
                va="center",
            )
            fig.text(
                0.075,
                top + 0.055,
                r"$2\mu2e$" if row == 0 else r"$4\mu$",
                fontsize=18,
                fontweight="bold",
                ha="left",
                va="center",
            )
            description = (
                r"Scan the $\mu$-LJ isolation threshold, with $\phi_H=2.6$ rad and $\phi_L=2.4$ rad fixed."
                if row == 0
                else r"Scan the leading $\mu$-LJ isolation threshold, with the angular boundary fixed at $2.0$ rad."
            )
            fig.text(0.18, top + 0.055, description, fontsize=12, ha="left", va="center")
        fig.text(
            0.5, 0.974, "Isolation Boundary Scans", fontsize=22, fontweight="bold", ha="center", va="center"
        )
        fig.text(
            0.5,
            0.923,
            r"$A,C:\ I_{\mathrm{scan}}<t\qquad B,D:\ I_{\mathrm{scan}}\geq t\qquad 0\leq I_{\mathrm{partner}}<0.5\ \mathrm{(fixed)}$",
            fontsize=15,
            ha="center",
            va="center",
        )
        adopted_handle = (
            Line2D([], [], color="#222222", marker="D", ls="", ms=5),
            Line2D([], [], color=".45", marker="|", ms=13, ls=""),
        )
        handles = [
            Line2D([], [], color="#222222", marker="o", ls="", ms=5),
            Patch(facecolor=SCAN_PREDICTION_COLOR, alpha=SCAN_PREDICTION_ALPHA),
            adopted_handle,
            Line2D([], [], color="#16804A", marker="*", ms=8, ls=""),
            Line2D([], [], color=".4", marker="v", mfc="none", ms=6, ls=""),
            Line2D([], [], color=".5", marker="x", ms=6, ls=""),
        ]
        labels = [
            "Observed (observation-only stat.)",
            "B/C/D prediction uncertainty",
            r"Reference boundary: $t=0.30$",
            r"Additional VR points: $S_{\max}<1$",
            "Zero control yield; ratio undefined",
            "MC screening not passed",
        ]
        fig.legend(
            handles,
            labels,
            handler_map={tuple: HandlerTuple(ndivide=None)},
            loc="center",
            bbox_to_anchor=(0.535, 0.858),
            ncol=3,
            frameon=False,
            fontsize=10.6,
            handlelength=2.0,
            columnspacing=2.0,
            labelspacing=0.9,
        )
        fig.text(
            0.5,
            0.014,
            r"The last threshold $t=0.75$ retains the full B/D isolation tail. Status symbols are below the scans; undefined ratios are not interpolated.",
            fontsize=9.5,
            ha="center",
            va="center",
            color=".35",
        )
        assert totals == dict(points=54, defined=49, rescued=8, zero=1, blocked=4, adopted=6), totals
        fig.savefig(target, dpi=220, facecolor="white")
        plt.close(fig)


def _both_channels_vr_composition(out, target):
    root = out.parent
    two = pd.read_csv(
        root / "02_2MU2E_AN_extended_MJJ_outputs/tables/an_background_composition_table.csv",
        float_precision="round_trip",
    )
    four = _four_mu_components(root / "03_4MU_AN_outputs/cache/native_4mu.pkl")
    frames = [two, four]
    processes = ["QCD", "DY", "TTJets", "Diboson"]
    colors = ["#832db6", "#b9ac70", "#3f90da", "#717581"]
    frames[0] = frames[0].loc[frames[0].component.isin(processes)].copy()
    frames[0]["mass_high"] = frames[0].mass_high.fillna(np.inf)
    for channel, frame in zip(["two_mu", "four_mu"], frames):
        assert len(frame) == 64 and not frame.duplicated(["state", "region", "component"]).any()
        canonical = pd.read_csv(
            out / "tables" / (channel + "_cases_mc_regions.csv"), float_precision="round_trip"
        )
        canonical = canonical.loc[
            canonical["case"].eq("fixed_A_angle_buffer" if channel == "two_mu" else "current")
        ].set_index(["plane", "region"])
        for (state, region), part in frame.groupby(["state", "region"]):
            source = canonical.loc[(state, region)]
            np.testing.assert_allclose(
                [part.sumw.sum(), part.sumw2.sum()],
                [source.background, source.var_background],
                rtol=1e-12,
                atol=1e-12,
            )
            np.testing.assert_allclose(part.fraction, part.sumw / part.sumw.sum(), rtol=1e-12, atol=1e-14)
            assert (part.sumw >= 0).all() and part.mass_low.eq(150.0).all()
            high = (
                np.inf if state == "DD" else 800.0 if channel == "two_mu" and state in ("PP", "PD") else 400.0
            )
            assert part.mass_high.eq(high).all()
    with plt.rc_context(
        {
            "font.size": 12,
            "axes.labelsize": 12,
            "axes.titlesize": 12,
            "xtick.labelsize": 11,
            "ytick.labelsize": 11,
            "savefig.bbox": None,
        }
    ):
        fig = plt.figure(figsize=(16.0, 9.0), facecolor="white")
        axes = []
        for row, frame in enumerate(frames):
            bottom, top = (0.50, 0.755) if row == 0 else (0.115, 0.37)
            grid = fig.add_gridspec(1, 4, left=0.075, right=0.985, bottom=bottom, top=top, wspace=0.15)
            for col, state in enumerate(["DD", "PP", "PD", "DP"]):
                ax = fig.add_subplot(grid[0, col])
                axes.append(ax)
                part = frame.loc[frame.state.eq(state)]
                heights = np.zeros(4)
                for component, color in zip(processes, colors):
                    values = (
                        part.loc[part.component.eq(component)]
                        .set_index("region")
                        .loc[list("ABCD"), "fraction"]
                        .to_numpy(float)
                    )
                    bars = ax.bar(
                        range(4),
                        values,
                        bottom=heights,
                        color=color,
                        label=component,
                        width=0.64,
                        edgecolor="white",
                        linewidth=0.5,
                    )
                    np.testing.assert_allclose(
                        [bar.get_height() for bar in bars], values, rtol=1e-14, atol=1e-14
                    )
                    heights += values
                np.testing.assert_allclose(heights, 1.0, rtol=1e-12)
                ax.set(xticks=range(4), xticklabels=list("ABCD"), ylim=(0, 1.05))
                ax.set_yticks(np.linspace(0, 1, 6))
                ax.tick_params(labelleft=col == 0)
                ax.set_axisbelow(True)
                ax.grid(axis="y", color="0.88", linewidth=0.6)
                for spine in ax.spines.values():
                    spine.set_color(".3")
                    spine.set_linewidth(0.8)
                high = part.mass_high.iloc[0]
                mass = (
                    r"$M_{\mathrm{LJ,LJ}}\geq150$ GeV"
                    if state == "DD"
                    else rf"$150\leq M_{{\mathrm{{LJ,LJ}}}}<{high:g}$ GeV"
                )
                ax.set_title(mass, color="#B32424" if state == "DD" else "black", fontsize=11, pad=9)
                if row == 0:
                    pos = ax.get_position()
                    fig.text(
                        (pos.x0 + pos.x1) / 2,
                        0.846,
                        "Nominal DD" if state == "DD" else state,
                        ha="center",
                        va="center",
                        fontsize=17,
                        fontweight="bold",
                        color="#B32424" if state == "DD" else "black",
                    )
            fig.text(
                0.075,
                top + 0.060,
                r"$2\mu2e$" if row == 0 else r"$4\mu$",
                fontsize=19,
                ha="left",
                va="center",
            )
        fig.text(
            0.5,
            0.965,
            "Simulated Background Composition",
            ha="center",
            va="center",
            fontsize=23,
            fontweight="bold",
        )
        fig.legend(
            handles=[Patch(facecolor=color, label=label) for label, color in zip(processes, colors)],
            loc="center",
            bbox_to_anchor=(0.5, 0.905),
            ncol=4,
            frameon=False,
            fontsize=13,
            handlelength=1.8,
            columnspacing=2.0,
        )
        fig.text(0.021, 0.46, "Background MC fraction", rotation=90, ha="center", va="center", fontsize=13)
        fig.text(
            0.5,
            0.035,
            "MC statistics are limited, particularly in C and DP.",
            ha="center",
            va="center",
            fontsize=11,
            color=".4",
        )
        assert len(axes) == 8
        fig.canvas.draw()
        bounds = fig.get_tightbbox(fig.canvas.get_renderer())
        assert bounds.x0 >= 0 and bounds.y0 >= 0 and bounds.x1 <= 16 and bounds.y1 <= 9
        fig.savefig(target, dpi=200, bbox_inches=None, facecolor="white")
        plt.close(fig)


def _four_mu_nominal_control_signal_yield(out, target):
    ref = out / "figures/two_mu_nominal_control_contamination.png"
    with Image.open(ref) as im:
        size = im.size
        rgb = np.asarray(im.convert("RGB"))
    dark = rgb.max(axis=2) < 120
    cols = np.flatnonzero(dark.sum(axis=0) > 400)
    rows = np.flatnonzero(dark.sum(axis=1) > 600)
    left, right = int(cols[1]), int(cols[-1])
    top, bottom = int(rows[1]), int(rows[-1])
    width, height = size
    frame = pd.read_csv(out / "tables/four_mu_nominal_data_MC_gate.csv").set_index("region").loc[list("BCD")]
    with plt.rc_context({"font.size": 11, "axes.labelsize": 12, "figure.dpi": 110, "savefig.bbox": None}):
        fig = plt.figure(figsize=(width / 160, height / 160))
        ax = fig.add_axes(
            [left / width, (height - bottom) / height, (right - left) / width, (bottom - top) / height]
        )
        ax.errorbar(
            np.arange(3), frame.signal_max, yerr=frame.signal_error, fmt="o", color="#0072B2", capsize=3
        )
        ax.axhline(1, color="#009E73", ls="--", lw=1)
        ax.set(
            xticks=range(3),
            xticklabels=list("BCD"),
            xlim=(-0.1, 2.1),
            yscale="log",
            ylim=(4e-5, 10),
            ylabel="Max. expected signal yield [events]",
        )
        ax.text(
            0.025,
            0.97,
            r"$4\mu$" + "\n" + r"$M_{\mathrm{LJ,LJ}}\geq150$ GeV, DD" + "\n120 signal hypotheses",
            transform=ax.transAxes,
            va="top",
            ha="left",
            fontsize=11,
        )
        ax.grid(True, color="0.9", linewidth=0.65)
        ax.set_axisbelow(True)
        np.testing.assert_array_equal(ax.containers[0].lines[0].get_ydata(), frame.signal_max)
        fig.savefig(target, dpi=160, bbox_inches=None, facecolor="white")
        plt.close(fig)


def _both_channels_baseline_with_companion_cuts(out, target):
    base = out.parent
    bench = {"two_mu": "2Mu2E_800GeV_1p2GeV_1p2mm", "four_mu": "4Mu_800GeV_5p0GeV_5p0mm"}
    with (base / "02_2MU2E_AN_extended_MJJ_outputs/cache/full_mc.pkl").open("rb") as f:
        mc = pickle.load(f)["result"]
    planes = {
        "two_mu": {
            "Background MC": mc["backgrounds"][("DD", "nominal")],
            bench["two_mu"]: mc["signals"][("DD", "nominal")][bench["two_mu"]],
        }
    }
    del mc
    with (base / "03_4MU_AN_outputs/cache/native_4mu.pkl").open("rb") as f:
        inputs = pickle.load(f)["inputs"]
    keys = [k for k in inputs["native_backgrounds"] if k[0] == "DD" and k[1] >= 150.0]
    planes["four_mu"] = {}
    for sample in ["Background MC", bench["four_mu"]]:
        items = [
            inputs["native_backgrounds"][k]
            if sample == "Background MC"
            else inputs["native_signals"][k][sample]
            for k in keys
        ]
        planes["four_mu"][sample] = {field: sum(p[field] for p in items) for field in ["values", "variances"]}
        planes["four_mu"][sample].update(xedges=items[0]["xedges"], yedges=items[0]["yedges"])
    del inputs, items
    images = []
    with plt.rc_context(
        {
            "font.size": 11,
            "axes.titlesize": 12,
            "axes.labelsize": 12,
            "legend.fontsize": 9,
            "figure.dpi": 110,
            "savefig.facecolor": "white",
        }
    ):
        for ch, label, phi_cut in [("two_mu", r"$2\mu2e$", 2.6), ("four_mu", r"$4\mu$", 2.0)]:
            for axis, var in [(0, "mu_iso"), (1, "abs_dphi")]:
                fig, ax = plt.subplots(figsize=(8.2, 4.8), layout="constrained")
                positive = []
                uppers = []
                lowers = []
                for sample, color in [("Background MC", "#0072B2"), (bench[ch], "#D55E00")]:
                    p = planes[ch][sample]
                    ix = np.flatnonzero(np.isclose(p["xedges"], 0.3))[0] + 1
                    iy = np.flatnonzero(np.isclose(p["yedges"], phi_cut))[0] + 1
                    selection = (slice(None), slice(iy, None)) if axis == 0 else (slice(1, ix), slice(None))
                    v = p["values"][selection].sum(axis=1 - axis)[1:-1]
                    e = np.sqrt(p["variances"][selection].sum(axis=1 - axis)[1:-1])
                    edges = p["xedges" if axis == 0 else "yedges"]
                    positive.extend(v[v > 0])
                    uppers.extend(v + e)
                    # Treat roundoff-sized lower error endpoints as zero on the log axis.
                    lower = v - e
                    lowers.extend(lower[lower > 1e-12 * max(float(v.max()), 1.0)])
                    ax.stairs(v, edges, color=color, label=sample, linewidth=1.5)
                    ax.errorbar((edges[:-1] + edges[1:]) / 2, v, yerr=e, fmt="none", ecolor=color, alpha=0.4)
                if axis == 0:
                    ax.axvline(
                        0.3, color="#B32424", ls="--" if ch == "two_mu" else ":", lw=1.3, label="Boundary 0.3"
                    )
                    xlabel = ISO_LABEL if ch == "two_mu" else LEADING_ISO_LABEL
                    cut = rf"$|\Delta\phi_{{\mathrm{{LJ,LJ}}}}|\geq{phi_cut:.1f}$ rad applied"
                else:
                    for boundary, color in (
                        [(2.4, "#0072B2"), (2.6, "#B32424")] if ch == "two_mu" else [(2.0, "#B32424")]
                    ):
                        ax.axvline(
                            boundary,
                            color=color,
                            ls="--" if boundary == 2.4 else ":",
                            lw=1.3,
                            label=f"Boundary {boundary:g}",
                        )
                    xlabel = ANGLE_LABEL
                    cut = (
                        r"$0\leq I_\mu<0.30$ applied"
                        if ch == "two_mu"
                        else r"Leading $0\leq I_\mu<0.30$ applied"
                    )
                ax.set(
                    xlabel=xlabel,
                    ylabel="Expected events / stored bin",
                    yscale="log",
                    ylim=(min(positive + lowers) / 2, max(uppers) * 2),
                    title=label + r" · nominal DD MC · $M_{\mathrm{LJ,LJ}}\geq150$ GeV" + "\n" + cut,
                )
                ax.legend(frameon=False, fontsize=9)
                style_scan_axes(ax)
                with BytesIO() as stream:
                    fig.savefig(stream, format="png", dpi=300, bbox_inches="tight", facecolor="white")
                    with Image.open(stream) as panel:
                        images.append(np.array(panel.convert("RGBA")))
                plt.close(fig)
    width, height = 4988, 2948
    with plt.rc_context({"savefig.bbox": None}):
        fig = plt.figure(figsize=(width / 300, height / 300), dpi=300, facecolor="white")
        for row in range(2):
            for col in range(2):
                ax = fig.add_axes([col / 2, (1 - row) / 2, 0.5, 0.5])
                ax.imshow(images[2 * row + col], interpolation="none", aspect="auto")
                ax.set_axis_off()
        fig.savefig(target, dpi=300, bbox_inches=None, pad_inches=0, facecolor="white")
        plt.close(fig)


def build_presentation_sources(notebook_dir):
    """Prepare the original nine panels from the current 05 release for CMS labelling."""
    root = Path(notebook_dir)
    output = root / "05_LLP_update_outputs"
    destination = output / "presentation_sources"
    destination.mkdir(parents=True, exist_ok=True)
    sources = {
        "two_mu_nominal_control_contamination": output / "figures/two_mu_nominal_control_contamination.png"
    }
    # Standalone historical renderers used Matplotlib defaults before applying each figure's styling.
    defaults = {key: value for key, value in mpl.rcParamsDefault.items() if key != "backend"}
    with mpl.rc_context(defaults):
        panels = {
            "both_channels_nominal_mc_2d": _both_channels_nominal_mc_2d,
            "both_channels_vr_data_2d": _both_channels_vr_data_2d,
            "both_channels_vr_closure_ratio": _both_channels_vr_closure_ratio,
            "both_channels_angular_scan_summary": _both_channels_angular_scan_summary,
            "both_channels_isolation_scan_summary": _both_channels_isolation_scan_summary,
            "four_mu_nominal_control_signal_yield": _four_mu_nominal_control_signal_yield,
            "both_channels_baseline_with_companion_cuts": _both_channels_baseline_with_companion_cuts,
            "both_channels_vr_composition": _both_channels_vr_composition,
        }
        for stem, render in panels.items():
            path = destination / (stem + ".png")
            render(output, path)
            sources[stem] = path
    return sources


# CMS labels and final slide exports

# Pixel positions on the original slide canvases, before any blank bands are inserted.
_LAYOUTS = {
    'both_channels_baseline_with_companion_cuts': dict(dpi=300, font=10, bands=(156, 1630), x=(210, 2704)),
    'four_mu_nominal_control_signal_yield': dict(dpi=160, font=9.5, bands=(0,), x=(116,)),
    'two_mu_nominal_control_contamination': dict(dpi=160, font=9.5, bands=(0,), x=(116,)),
    'both_channels_nominal_mc_2d': dict(dpi=200, font=10, positions=((230, 210), (1680, 210), (230, 960), (1680, 960))),
    'both_channels_vr_composition': dict(dpi=200, font=10, positions=tuple(
        (x, y) for y in (360, 1053) for x in (240, 993, 1745, 2498))),
    'both_channels_vr_data_2d': dict(data=True, dpi=200, font=10, positions=tuple(
        (x, y) for y in (295, 968) for x in (400, 1226, 2053))),
    'both_channels_vr_closure_ratio': dict(data=True, dpi=200, font=11, positions=((275, 325), (1786, 325))),
    'both_channels_angular_scan_summary': dict(data=True, dpi=220, font=9.5, bands=(390, 1180), x=(236, 926, 1809, 2693)),
    'both_channels_isolation_scan_summary': dict(data=True, dpi=220, font=9.5, bands=(420, 1195), x=(264, 1371, 2479)),
}


def _cms_label_image(data, dpi, fontsize):
    """Render a tightly cropped mplhep label at the resolution of its slide."""
    width, height = 1000, 160
    with plt.rc_context():
        plt.rcdefaults()
        fig = plt.figure(figsize=((width + 1e-6) / dpi, (height + 1e-6) / dpi), dpi=dpi, facecolor='white')
        try:
            ax = fig.add_axes([.005, .10, .99, .15])
            ax.set_axis_off()
            labels = hep.cms.label('Work in progress' if data else '', data=data,
                                   rlabel='', loc=0, fontsize=fontsize, ax=ax)
            assert [label.get_text() for label in labels[:2]] == ['CMS', 'Work in progress' if data else 'Simulation']
            fig.canvas.draw()
            rgba = np.asarray(fig.canvas.buffer_rgba()).copy()
        finally:
            plt.close(fig)
    y, x = np.where((rgba[:, :, :3] < 255).any(axis=2))
    return rgba[y.min() - 1:y.max() + 2, x.min() - 1:x.max() + 2]


def render_cms_labels(sources, destination):
    """Save the nine presentation copies and return their paths in notebook order."""
    destination = Path(destination)
    destination.mkdir(parents=True, exist_ok=True)
    saved = []
    for name, layout in _LAYOUTS.items():
        with Image.open(sources[name]) as image:
            source = np.array(image.convert('RGBA'))
        patch = _cms_label_image(layout.get('data', False), layout['dpi'], layout['font'])
        height, width = patch.shape[:2]
        if 'bands' in layout:
            blank = np.full((height + 8, source.shape[1], 4), 255, dtype=np.uint8)
            pieces, positions = [], []
            previous = 0
            for index, cut in enumerate(layout['bands']):
                if not (source[cut, :, :3] == 255).all():
                    raise ValueError(f'{name} has content at label band {cut}')
                pieces.extend((source[previous:cut], blank))
                positions.extend((x, cut + index * len(blank) + 4) for x in layout['x'])
                previous = cut
            canvas = np.concatenate([*pieces, source[previous:]], axis=0)
        else:
            canvas = source
            positions = layout['positions']
        for x, y in positions:
            area = canvas[y:y + height, x:x + width]
            if area.shape != patch.shape or not (area[:, :, :3] == 255).all():
                raise ValueError(f'{name} has no blank label area at {(x, y)}')
            area[:] = patch
        target = destination / (name + '.png')
        mpimg.imsave(target, canvas, dpi=layout['dpi'])
        saved.append(target)
    return sorted(saved)
