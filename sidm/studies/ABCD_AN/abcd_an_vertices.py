"""Render the reconstructed background and signal vertex previews in notebook 02."""

from functools import lru_cache
import hashlib
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon
import numpy as np
import pandas as pd


UNIT_TO_M = {'m': 1., 'cm': .01, 'mm': .001}
REGION_COLORS = {'A': '#D55E00', 'B': '#0072B2', 'C': '#009E73', 'D': '#CC79A7'}
FIT_COLLECTIONS = {
    'PatMuonVertex': ('o', 'PF–PF'),
    'PatDSAMuonVertex': ('s', 'PF–DSA'),
    'DSAMuonVertex': ('^', 'DSA–DSA'),
}
VERTEX_PRODUCER_SOURCE = ('https://raw.githubusercontent.com/kerstinlovisa/LLPNanoAOD/main/'
                          'LLPnanoAOD/plugins/MuonVertexTableProducer.cc')
CTAU_PALETTE = ['#0072B2', '#E69F00', '#009E73', '#D55E00', '#CC79A7']
PLANES = {'DD': (150., None), 'PP': (150., 800.),
          'PD': (150., 800.), 'DP': (150., 400.)}
DAUGHTER_MASSES = (.25, 1.2, 5.)


@lru_cache(maxsize=1)
def detector_geometry():
    """Load polygons in meters extracted from the pinned CMSSW XML geometry."""
    from abcd_an_common import an_vertex_reference_dir

    path = an_vertex_reference_dir() / 'detector_geometry_2018.json'
    data = json.loads(path.read_text())
    shapes = [dict(entry, polygon=np.asarray(entry['polygon'])) for entry in data['detector_envelopes']]
    return shapes, data['tracker_limits_m'], data['xml_sha256']


def _file_sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _fit_positions(frame):
    """Return coordinates, fit-validity flags and coordinate-finiteness flags."""
    valid = pd.Series(True, index=frame.index)
    for field in ('valid', 'fit_valid'):
        if field in frame:
            valid &= frame[field].astype(str).str.strip().str.lower().isin(('true', '1', '1.0', 'yes'))
    xyz = frame[['x', 'y', 'z']].apply(pd.to_numeric, errors='coerce').to_numpy(float)
    return xyz, valid, np.isfinite(xyz).all(axis=1)


def _save_vertex_figure(figure, path):
    """Save the preview as a 170 dpi PNG and release the Matplotlib figure."""
    try:
        figure.savefig(path, dpi=170, bbox_inches='tight', facecolor='white')
    finally:
        plt.close(figure)


def _event_summary(events, metadata):
    if events is None:
        return {key: metadata.get(key) for key in ('n_selected_events', 'sumw', 'sumw2')}
    events = pd.DataFrame(events)
    if 'event_uid' not in events or not events.event_uid.is_unique:
        raise ValueError('Event table must contain exactly one row per unique event_uid.')
    weight_column = 'event_weight' if 'event_weight' in events else 'weight'
    if weight_column not in events:
        raise ValueError('Event table needs event_weight (or weight).')
    weights = pd.to_numeric(events[weight_column], errors='raise').to_numpy(float)
    if not np.isfinite(weights).all():
        raise ValueError('Event weights must be finite.')
    return dict(n_selected_events=len(events), sumw=float(weights.sum()),
                sumw2=float(np.square(weights).sum()))


def _draw_detector(ax, shapes, zoom=False):
    for shape in shapes:
        ax.add_patch(Polygon(shape['polygon'], closed=True, facecolor=shape['facecolor'],
                             edgecolor=shape['edgecolor'], alpha=.45 if not zoom else .27,
                             linewidth=.8, zorder=0))
    if not zoom:
        labels = [('Tracker', (.85, .68)), ('ECAL', (1.55, 1.49)),
                  ('Calorimeters', (1.4, 2.38)), ('Solenoid', (4.4, 3.39)),
                  ('Muon system', (3.3, 7.3))]
        for label, (z, r) in labels:
            ax.text(z, r, label, color='#596471', fontsize=9, ha='center',
                    va='center', zorder=1)
    ax.set_axisbelow(True)
    ax.grid(alpha=.18, linewidth=.6)
    ax.tick_params(direction='in', top=True, right=True)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color('#414950')


def prepare_reco_region_points(points, events, position_unit):
    """Keep valid muon-pair fits and unique selected-event denominators separate."""
    if position_unit not in UNIT_TO_M:
        raise ValueError('Explicit position_unit must be m, cm or mm.')
    frame = pd.DataFrame(points).copy().reset_index(drop=True)
    event_frame = pd.DataFrame(events).copy().reset_index(drop=True)
    required = {'event_uid', 'sample', 'region', 'x', 'y', 'z'}
    if required-set(frame):
        raise ValueError('Missing point columns: ' + ', '.join(sorted(required-set(frame))))
    if not {'event_uid', 'sample', 'region'}.issubset(event_frame):
        raise ValueError(
            'Selected-event table requires event_uid, sample and region, including events without valid fits.')
    if not event_frame.event_uid.is_unique or event_frame.event_uid.isna().any():
        raise ValueError('Selected-event table must have exactly one row per nonmissing event_uid.')
    if 'valid' not in frame and 'fit_valid' not in frame:
        raise ValueError('Point rows require an explicit valid or fit_valid flag.')
    for table in (frame, event_frame):
        table['region'] = table.region.astype(str).str.strip().str.upper()
        if not table.region.isin([*REGION_COLORS, 'BUFFER']).all():
            raise ValueError('Regions must be A/B/C/D or buffer.')
    reference = event_frame.set_index('event_uid')
    if not frame.event_uid.isin(reference.index).all():
        raise ValueError('Every point must refer to an event in the selected-event table.')
    for field in ('sample', 'region'):
        expected = reference[field].reindex(frame.event_uid).to_numpy()
        if not (frame[field].to_numpy() == expected).all():
            raise ValueError('Point and event tables disagree about ' + field + '.')
    xyz, valid, finite = _fit_positions(frame)
    display_mask = np.asarray(valid & finite & ~frame.region.eq('BUFFER'))
    displayed = frame.loc[display_mask].copy()
    positions = xyz[display_mask]*UNIT_TO_M[position_unit]
    displayed['r_m'] = np.hypot(positions[:, 0], positions[:, 1])
    displayed['abs_z_m'] = np.abs(positions[:, 2])
    if 'fit_collection' not in displayed:
        displayed['fit_collection'] = 'Muon-pair fit'
    displayed['fit_collection'] = displayed.fit_collection.fillna('Muon-pair fit').astype(str)
    stats = []
    for region in [*REGION_COLORS, 'BUFFER']:
        event_rows = event_frame.loc[event_frame.region.eq(region)]
        point_rows = frame.region.eq(region)
        shown = displayed.loc[displayed.region.eq(region)]
        valid_event_count = shown.event_uid.nunique()
        associated_event_count = frame.loc[point_rows, 'event_uid'].nunique()
        stats.append(dict(region=region, selected_events=len(event_rows),
                          displayed_vertices=len(shown), events_with_valid_vertices=valid_event_count,
                          events_with_associated_stored_vertex=associated_event_count,
                          events_without_associated_stored_vertex=(len(event_rows)-associated_event_count
                                                                   if region != 'BUFFER' else None),
                          events_without_valid_vertex=(len(event_rows)-valid_event_count
                                                       if region != 'BUFFER' else None),
                          invalid_fit_flag_rows=int((point_rows & ~valid).sum()),
                          invalid_xyz_rows=int((point_rows & valid & ~finite).sum()),
                          buffer_valid_vertex_rows_excluded=(int((point_rows & valid & finite).sum())
                                                             if region == 'BUFFER' else 0)))
    return displayed, event_frame, pd.DataFrame(stats)


def make_reco_region_figure(points, events, metadata=None, *, position_unit=None,
                            zoom_limits_m=None):
    """Return a reco-only ABCD overview/zoom figure and auditable counts.

    Points need event_uid, sample, region, x/y/z, valid or fit_valid; optional
    fit_collection selects marker shape. All selected events, including events
    lacking a valid fit, belong in the unique-event table. Buffer events are
    counted but no buffer vertex is drawn. Multiple fits never multiply event
    counts or event weights. Baseline validation defaults to False.
    """
    metadata = dict(metadata or {})
    position_unit = position_unit or metadata.get('position_unit')
    displayed, event_frame, stats = prepare_reco_region_points(points, events, position_unit)
    shapes, tracker_limits, geometry_sources = detector_geometry()
    limits = tuple(zoom_limits_m or tracker_limits)
    if len(limits) != 2 or not np.isfinite(limits).all() or min(limits) <= 0:
        raise ValueError('zoom_limits_m must be positive (max_abs_z, max_r).')
    outside_by_panel = {}
    event_weights = None
    if 'event_weight' in event_frame or 'weight' in event_frame:
        selected_events = event_frame.loc[~event_frame.region.eq('BUFFER')]
        event_weights = _event_summary(selected_events, {})
    with plt.rc_context():
        # Match the original standalone renderer when called from a styled notebook.
        plt.rcdefaults()
        plt.rcParams.update({'font.size': 11, 'axes.labelsize': 11, 'axes.titlesize': 12})
        fig, axes = plt.subplots(1, 2, figsize=(15.2, 8.1), layout='constrained')
        fig.get_layout_engine().set(rect=(0, .25, 1, .53), h_pad=.08, w_pad=.10)
        for column, ax in enumerate(axes):
            zoom = bool(column)
            _draw_detector(ax, shapes, zoom=zoom)
            for (region, collection), group in displayed.groupby(['region', 'fit_collection'], sort=True):
                marker = FIT_COLLECTIONS.get(collection, ('o', collection))[0]
                ax.scatter(group.abs_z_m, group.r_m, s=48 if zoom else 38,
                           marker=marker, color=REGION_COLORS[region], alpha=.84,
                           edgecolors='white', linewidths=.45, zorder=4)
            max_z, max_r = limits if zoom else (15., 10.)
            ax.set(xlim=(0, max_z), ylim=(0, max_r), xlabel=r'$|z|$ [m]',
                   ylabel=r'$r=\sqrt{x^2+y^2}$ [m]',
                   title=('Central tracker zoom' if max_z < tracker_limits[0] else 'Tracker zoom')
                   if zoom else 'CMS detector overview')
            ax.set_box_aspect(.72)
            inside = displayed.abs_z_m.le(max_z) & displayed.r_m.le(max_r)
            outside = len(displayed)-int(inside.sum())
            outside_by_panel['tracker_zoom' if zoom else 'cms_overview'] = outside
            nonbuffer_stats = stats.loc[~stats.region.eq('BUFFER')]
            excluded_flags = int(nonbuffer_stats.invalid_fit_flag_rows.sum())
            excluded_xyz = int(nonbuffer_stats.invalid_xyz_rows.sum())
            ax.text(.98, .97, f'Within axes: {int(inside.sum())}/{len(displayed)} valid vertices'
                    + f'\nOutside axes: {outside}'
                    + f'\nExcluded rows: flag {excluded_flags} / XYZ {excluded_xyz}',
                    transform=ax.transAxes, ha='right', va='top',
                    fontsize=9, bbox=dict(facecolor='white', edgecolor='#cbd0d5', alpha=.94))
            if displayed.empty:
                ax.text(.5, .45, 'No valid muon-pair vertices in this extraction',
                        transform=ax.transAxes, ha='center', color='#6b7280')
        validated = bool(metadata.get('baseline_validated', False))
        preview = bool(metadata.get('preview', not validated))
        status = ('MC SUBSAMPLE TEST — not the notebook-02 nominal/VR sample'
                  if not validated else ('PREVIEW' if preview else ''))
        if metadata.get('synthetic', False):
            status = 'SYNTHETIC LAYOUT TEST — NOT MC DATA'
            fig.text(.5, .49, 'SYNTHETIC TEST — NOT MC DATA', ha='center', va='center',
                     rotation=17, fontsize=27, weight='bold', color='#c43b3b', alpha=.3)
        title = metadata.get('title', 'Background MC reconstructed muon-pair vertices · ABCD grouping')
        fig.text(.5, .985, title, ha='center', va='top', fontsize=15, weight='medium')
        fig.text(.5, .945, status, ha='center', va='top', fontsize=12,
                 color='#955315' if not validated else '#374151')
        selection = metadata.get('selection_text', 'Selection definition not supplied')
        fig.text(.5, .905, selection, ha='center', va='top', fontsize=10.5)
        coverage = metadata.get('coverage_text', metadata.get(
            'sample_scope', 'Extraction coverage not supplied'))
        fig.text(.5, .872, str(coverage), ha='center', va='top', fontsize=10, color='#596471')
        counts = stats.set_index('region')
        handles = [Line2D([], [], ls='', marker='o', color=REGION_COLORS[region], markersize=8,
                          label=(f'{region}: {int(counts.loc[region,"selected_events"])} '
                                 + ('sampled event' if counts.loc[region,
                                    'selected_events'] == 1 else 'sampled events')
                                 + f', {int(counts.loc[region,"displayed_vertices"])} '
                                 + ('fit' if counts.loc[region, 'displayed_vertices'] == 1 else 'fits')))
                   for region in REGION_COLORS]
        fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(.5, .196),
                   ncol=4, frameon=False, fontsize=10)
        fit_handles = [Line2D([], [], ls='', marker=FIT_COLLECTIONS.get(name, ('o', name))[0],
                              color='#4b5563', markersize=6,
                              label=FIT_COLLECTIONS.get(name, ('o', name))[1])
                       for name in sorted(displayed.fit_collection.unique())]
        if fit_handles:
            fig.legend(handles=fit_handles, loc='lower center', bbox_to_anchor=(.5, .166),
                       ncol=min(3, len(fit_handles)), frameon=False, fontsize=9)
        unavailable = '; '.join(f'{region}: {int(counts.loc[region,"events_without_associated_stored_vertex"])}'
                                for region in REGION_COLORS)
        buffer_count = int(counts.loc['BUFFER', 'selected_events'])
        fig.text(.5, .144, 'No associated stored vertex — ' + unavailable
                 + f'.  Buffer: {buffer_count} '
                 + ('event' if buffer_count == 1 else 'events') + ' (not plotted).',
                 ha='center', fontsize=9)
        pair_text = 'Each point is one valid muon-pair fit; multiple pairs may belong to the same event.'
        if metadata.get('show_event_weights', False) and event_weights is not None:
            pair_text += (f'  Unique-event Σw = {event_weights["sumw"]:.4g}'
                          + f' ± {np.sqrt(event_weights["sumw2"]):.4g}.')
        fig.text(.5, .117, pair_text, ha='center', fontsize=9)
        fig.text(.5, .089, metadata.get('fit_quality_text',
                 'Valid fits linked to selected μ-LJ constituent indices; no additional fit-quality cut.'),
                 ha='center', fontsize=9, color='#596471')
        fig.text(.5, .062, 'Reconstructed fit positions do not identify particle production '
                 'or detector-material interaction locations.', ha='center', fontsize=9, color='#596471')
        fig.text(.5, .035, 'CMS Run-2 XML envelopes; no material-budget model. '
                 '±z folded; φ structure omitted.', ha='center', fontsize=9, color='#596471')
    event_counts = stats.astype(object).where(pd.notna(stats), None).to_dict('records')
    result = dict(position_unit=position_unit, event_counts=event_counts,
                  unique_event_weight_summary=event_weights,
                  displayed_vertices=len(displayed), outside_axes=outside_by_panel,
                  zoom_limits_m=list(limits), geometry_xml_sha256=geometry_sources,
                  baseline_validated=validated, preview=preview,
                  synthetic=bool(metadata.get('synthetic', False)),
                  coordinate_unit_producer_source=metadata.get('coordinate_unit_producer_source',
                                                               VERTEX_PRODUCER_SOURCE),
                  selection_text=selection, coverage_text=str(coverage))
    return fig, result


def _validate_background_tables(points, events):
    for frame in (points, events):
        if 'plane' not in frame or not frame.plane.isin(PLANES).all():
            raise ValueError('Explicit DD/PP/PD/DP plane column is required.')
    if not events.event_uid.is_unique:
        raise ValueError('Each physical extraction event needs one plane and event row.')
    for plane, (low, high) in PLANES.items():
        selected = events.loc[events.plane.eq(plane)]
        if not selected.mass.ge(low).all() or (high is not None and not selected.mass.lt(high).all()):
            raise ValueError('Wrong MJJ window for plane '+plane)
        if not (selected.mu_iso.ge(0) & selected.egm_iso.ge(0) & selected.egm_iso.lt(.5)).all():
            raise ValueError('Common isolation cuts are not satisfied.')
        mu_d = selected.mu_pixhits.le(2.)
        egm_d = selected.egm_losthits.ge(1.)
        expected = pd.Series(np.where(mu_d, 'D', 'P'), index=selected.index) + np.where(egm_d, 'D', 'P')
        if not expected.eq(plane).all():
            raise ValueError('Displacement classification disagrees with '+plane)
        expected_region = np.select(
            [selected.mu_iso.lt(.30) & selected.abs_dphi.ge(2.6),
             selected.mu_iso.ge(.30) & selected.abs_dphi.ge(2.6),
             selected.mu_iso.lt(.30) & selected.abs_dphi.lt(2.4),
             selected.mu_iso.ge(.30) & selected.abs_dphi.lt(2.4)],
            ['A', 'B', 'C', 'D'], default='buffer')
        if not selected.region.astype(str).str.upper().eq(pd.Series(expected_region, index=selected.index).str.upper()).all():
            raise ValueError('ABCD region assignment disagrees with current boundaries.')
    for plane in PLANES:
        p = points.loc[points.plane.eq(plane)]
        e = events.loc[events.plane.eq(plane)]
        if not p.event_uid.isin(e.event_uid).all():
            raise ValueError('Point plane does not match its event plane.')


def render_background_vertices(points_csv, events_csv, metadata_json, output_dir, *,
                               zoom_limits_m=(1.30, 1.30)):
    """Render the DD, PP, PD and DP background previews and return their validation report."""
    points_csv, events_csv, metadata_json = map(Path, (points_csv, events_csv, metadata_json))
    points, events = pd.read_csv(points_csv), pd.read_csv(events_csv)
    _validate_background_tables(points, events)
    if not len(points):
        raise ValueError('No actual vertex points are available; do not substitute a synthetic plot.')
    source = json.loads(metadata_json.read_text())
    files = source.get('files', [])
    failures = source.get('failures', [])
    samples = {record['sample'] for record in files if record.get('sample')}
    full_events = source.get('display_reference_only', {}).get('full_MC_processed_events')
    fraction = (f' / {full_events:,} ({100*source.get("events_read",0)/full_events:.3f}%)'
                if full_events else '')
    coverage = (f'MC subsample: {source.get("events_read",0):,}'+fraction+' input events; '
                f'{len(files)} successful files / {len(failures)} failed file(s); '
                f'{len(samples)} samples; derived inclusive baseline')
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    audits = {}
    for plane, (_, high) in PLANES.items():
        nominal = plane == 'DD'
        label = plane+' MC subsample'
        mass = r'$M_{JJ}\geq150$ GeV' if high is None else rf'$150\leq M_{{JJ}}<{int(high)}$ GeV'
        metadata = dict(title=label+' — reconstructed muon-pair vertices',
                        baseline_validated=False, preview=True, synthetic=False,
                        selection_text=(f'{plane}, '+mass+r', $0\leq I_{\rm EGM}<0.5$; '
                                        r'ABCD: $I_\mu=0.30$, $\phi_H=2.6$, $\phi_L=2.4$'),
                        coverage_text=coverage, position_unit='cm', show_event_weights=False)
        filename = ('nominal_' if nominal else 'vr_')+plane+'_reco_vertices_preview.png'
        figure, audits[plane] = make_reco_region_figure(
            points.loc[points.plane.eq(plane)], events.loc[events.plane.eq(plane)],
            metadata, position_unit='cm', zoom_limits_m=zoom_limits_m)
        _save_vertex_figure(figure, output_dir / filename)
    report = dict(input_sha256={str(path): _file_sha256(path)
                                for path in (points_csv, events_csv, metadata_json)},
                  common_zoom_limits_m=list(zoom_limits_m), plane_audits=audits,
                  original_data_A_accessed=False, genpart_accessed=source.get('genpart_accessed'),
                  baseline_validated=False, preview=True)
    (output_dir/'plot_validation.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    return report


def prepare_signal_points(points, events, *, position_unit, lifetimes_mm=None):
    """Validate distinct event and vertex rows, retaining the actual z sign."""
    if position_unit not in UNIT_TO_M:
        raise ValueError('Explicit position_unit must be m, cm or mm.')
    frame = pd.DataFrame(points).copy().reset_index(drop=True)
    event_frame = pd.DataFrame(events).copy().reset_index(drop=True)
    required = {'event_uid', 'sample', 'ctau_mm', 'x', 'y', 'z'}
    if required-set(frame):
        raise ValueError('Missing point fields: '+', '.join(sorted(required-set(frame))))
    if not {'event_uid', 'sample', 'ctau_mm'}.issubset(event_frame):
        raise ValueError(
            'Events need event_uid, sample and ctau_mm, including events without a stored vertex.')
    if event_frame.event_uid.isna().any() or not event_frame.event_uid.is_unique:
        raise ValueError('One row per nonmissing event_uid is required.')
    if 'fit_valid' not in frame and 'valid' not in frame:
        raise ValueError('An explicit valid or fit_valid flag is required.')
    for table in (frame, event_frame):
        table['ctau_mm'] = pd.to_numeric(table.ctau_mm, errors='raise').astype(float)
        if not (np.isfinite(table.ctau_mm) & table.ctau_mm.ge(0)).all():
            raise ValueError('Proper lifetimes must be finite nonnegative values in mm.')
    lifetimes = (sorted(set(float(value) for value in lifetimes_mm)) if lifetimes_mm is not None
                 else sorted(set(frame.ctau_mm) | set(event_frame.ctau_mm)))
    if not lifetimes or len(lifetimes) > len(CTAU_PALETTE):
        raise ValueError(
            'Supply one to five proper lifetimes; all five may be listed even if some have zero selected events.')
    if not np.isfinite(lifetimes).all() or min(lifetimes) < 0:
        raise ValueError('Metadata lifetimes must be finite nonnegative mm values.')
    if not frame.ctau_mm.isin(lifetimes).all() or not event_frame.ctau_mm.isin(lifetimes).all():
        raise ValueError('A row has a proper lifetime outside the requested model set.')
    reference = event_frame.set_index('event_uid')
    if not frame.event_uid.isin(reference.index).all():
        raise ValueError('A vertex points to an event missing from the selected-event table.')
    for field in ('sample', 'ctau_mm'):
        expected = reference[field].reindex(frame.event_uid).to_numpy()
        if not (expected == frame[field].to_numpy()).all():
            raise ValueError('Event/vertex rows disagree about '+field)
    if {'fit_collection', 'pair_id'}.issubset(frame):
        if frame.duplicated(['event_uid', 'fit_collection', 'pair_id']).any():
            raise ValueError('Duplicate stored muon-pair vertices would duplicate scatter points.')
    xyz, valid, finite = _fit_positions(frame)
    keep = np.asarray(valid & finite)
    shown = frame.loc[keep].copy()
    positions = xyz[keep]*UNIT_TO_M[position_unit]
    shown['z_m'] = positions[:, 2]
    # y==0 belongs to the positive half-plane. An actual r=0 point stays zero.
    shown['signed_r_m'] = np.where(positions[:, 1] >= 0, 1., -1.)*np.hypot(positions[:, 0], positions[:, 1])
    if 'fit_collection' not in shown:
        shown['fit_collection'] = 'Muon-pair fit'
    shown['fit_collection'] = shown.fit_collection.fillna('Muon-pair fit').astype(str)
    stats = []
    for ctau in lifetimes:
        event_rows = event_frame.loc[event_frame.ctau_mm.eq(ctau)]
        listed = frame.ctau_mm.eq(ctau)
        vertices = shown.loc[shown.ctau_mm.eq(ctau)]
        stats.append(dict(ctau_mm=ctau, selected_events=len(event_rows), displayed_vertices=len(vertices),
                          events_with_valid_vertices=vertices.event_uid.nunique(),
                          events_without_associated_stored_vertex=len(
                              event_rows)-frame.loc[listed, 'event_uid'].nunique(),
                          invalid_fit_flag_rows=int((listed & ~valid).sum()),
                          invalid_xyz_rows=int((listed & valid & ~finite).sum())))
    return shown, event_frame, pd.DataFrame(stats), lifetimes


def _signed_detector(ax, shapes):
    """Reflect only XML detector envelopes to the four signed-RZ quadrants."""
    for shape in shapes:
        for z_sign in (-1., 1.):
            for r_sign in (-1., 1.):
                polygon = shape['polygon']*np.array([z_sign, r_sign])
                ax.add_patch(Polygon(polygon, closed=True, facecolor=shape['facecolor'],
                             edgecolor=shape['edgecolor'], alpha=.38, linewidth=.65, zorder=0))
    ax.axhline(0, color='#707780', lw=.55, zorder=1)
    ax.axvline(0, color='#707780', lw=.55, zorder=1)
    ax.set_axisbelow(True)
    ax.grid(alpha=.17, lw=.6)
    ax.tick_params(direction='in', top=True, right=True)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color('#414950')


def _display_subset(frame, lifetimes, max_points_per_lifetime):
    """Select a reproducible, order-independent subset; never alter raw statistics."""
    if max_points_per_lifetime is not None and (
            not isinstance(max_points_per_lifetime, int) or max_points_per_lifetime <= 0):
        raise ValueError('max_points_per_lifetime must be a positive integer or None.')
    selected = []
    for ctau in lifetimes:
        group = frame.loc[frame.ctau_mm.eq(ctau)].copy()
        if max_points_per_lifetime is not None and len(group) > max_points_per_lifetime:
            fields = ['event_uid', 'sample', 'fit_collection']
            if 'pair_id' in group:
                fields.append('pair_id')
            else:
                fields.extend(field for field in ('idx1', 'idx2',
                              'idx1_is_dsa', 'idx2_is_dsa') if field in group)
                fields.extend(['x', 'y', 'z'])
            keys = group[fields].fillna('').astype(str).agg('|'.join, axis=1)
            group['_display_hash'] = keys.map(lambda key: hashlib.sha256(
                ('signal-vertex-display-v1|'+key).encode()).hexdigest())
            group = group.sort_values('_display_hash', kind='stable').iloc[:max_points_per_lifetime]
        selected.append(group)
    return pd.concat(selected, ignore_index=True) if selected else frame.iloc[:0].copy()


def _metadata_value_by_ctau(values, ctau):
    for key, value in dict(values or {}).items():
        if float(key) == ctau:
            return value
    return None


def make_signal_vertex_figure(points, events, metadata=None, *, position_unit=None,
                              overview_limits_m=(15., 10.), zoom_limits_m=(3.1, 1.3),
                              marker_by_collection=False, max_points_per_lifetime=2500):
    """Return (Figure, audit): one reconstructed vertex point per view.

    Points: event_uid,sample,ctau_mm,x,y,z,fit_valid(or valid); optional
    fit_collection,pair_id. Events: one row/event with event_uid,sample,ctau_mm.
    Metadata lifetimes_mm may list the full five-value catalog, including
    samples that have no selected event. Model labels come from metadata.
    No weight normalization, proper lifetime inference or truth position is used.
    """
    metadata = dict(metadata or {})
    position_unit = position_unit or metadata.get('position_unit')
    shown, _, stats, lifetimes = prepare_signal_points(
        points, events, position_unit=position_unit, lifetimes_mm=metadata.get('lifetimes_mm'))
    if shown.empty and not metadata.get('allow_empty', False):
        raise ValueError(
            'No actual reconstructed vertex positions; do not substitute an empty or synthetic result.')
    for limits in (overview_limits_m, zoom_limits_m):
        if len(limits) != 2 or not np.isfinite(limits).all() or min(limits) <= 0:
            raise ValueError('View limits must be positive (max_abs_z,max_abs_signed_r).')
    shapes, tracker_limits, geometry_sources = detector_geometry()
    raw = shown
    displayed = _display_subset(raw, lifetimes, max_points_per_lifetime)
    stats['raw_valid_vertices'] = stats.displayed_vertices
    stats['displayed_vertices'] = [int(displayed.ctau_mm.eq(ctau).sum()) for ctau in lifetimes]
    stats['displayed_events'] = [displayed.loc[displayed.ctau_mm.eq(ctau), 'event_uid'].nunique()
                                 for ctau in lifetimes]
    stats['input_events'] = [_metadata_value_by_ctau(metadata.get('input_events_by_ctau'), ctau)
                             for ctau in lifetimes]
    radial_reference = tracker_limits[1]
    stats['outside_tracker_envelope_radius_vertices'] = [int((raw.ctau_mm.eq(ctau)
                                                             & raw.signed_r_m.abs().gt(radial_reference)).sum()) for ctau in lifetimes]
    stats['outside_tracker_envelope_radius_fraction'] = [
        (count/n if n else None) for count, n in zip(stats.outside_tracker_envelope_radius_vertices,
                                                     stats.raw_valid_vertices)]
    for row in stats.itertuples(index=False):
        if pd.notna(row.input_events) and (row.input_events < row.selected_events or row.input_events < 0):
            raise ValueError('Input event coverage is smaller than the selected-event count.')
    colors = dict(zip(lifetimes, CTAU_PALETTE))
    outside = {}
    raw_outside = {}
    raw_outside_fraction = {}
    with plt.rc_context():
        # Match the original standalone renderer when called from a styled notebook.
        plt.rcdefaults()
        plt.rcParams.update({'font.size': 11, 'axes.labelsize': 11, 'axes.titlesize': 12})
        fig, axes = plt.subplots(1, 2, figsize=(15.8, 10.2), layout='constrained')
        fig.get_layout_engine().set(rect=(0, .32, 1, .48), h_pad=.08, w_pad=.10)
        for column, ax in enumerate(axes):
            _signed_detector(ax, shapes)
            for ctau in lifetimes:
                group = displayed.loc[displayed.ctau_mm.eq(ctau)]
                groups = group.groupby('fit_collection', sort=True) if marker_by_collection else [
                    ('all', group)]
                for collection, vertices in groups:
                    marker = FIT_COLLECTIONS.get(collection, ('o', collection))[
                        0] if marker_by_collection else 'o'
                    ax.scatter(vertices.z_m, vertices.signed_r_m, marker=marker, color=colors[ctau],
                               s=23 if column == 0 else 30, alpha=.78, edgecolors='white',
                               linewidths=.35, zorder=4)
            z_limit, r_limit = overview_limits_m if column == 0 else zoom_limits_m
            ax.set(xlim=(-z_limit, z_limit), ylim=(-r_limit, r_limit),
                   xlabel=r'Vertex $z$ [m]', ylabel=r'Signed $r_s=s_y\sqrt{x^2+y^2}$ [m]',
                   title='CMS detector overview' if column == 0 else 'Central tracker zoom')
            ax.set_box_aspect(r_limit/z_limit)
            key = 'cms_overview' if column == 0 else 'tracker_zoom'
            inside = displayed.z_m.abs().le(z_limit) & displayed.signed_r_m.abs().le(r_limit)
            raw_inside = raw.z_m.abs().le(z_limit) & raw.signed_r_m.abs().le(r_limit)
            outside[key] = len(displayed)-int(inside.sum())
            raw_outside[key] = len(raw)-int(raw_inside.sum())
            raw_outside_fraction[key] = raw_outside[key]/len(raw) if len(raw) else None
            outside_percent = (f'{100.*raw_outside_fraction[key]:.2g}%'
                               if raw_outside_fraction[key] is not None else 'n/a')
            ax.text(.98, .97, f'Raw within axes: {int(raw_inside.sum())}/{len(raw)} vertices'
                    + f'\nShown within axes: {int(inside.sum())}/{len(displayed)}'
                    + f'\nRaw outside axes: {raw_outside[key]} ({outside_percent})',
                    transform=ax.transAxes, ha='right', va='top', fontsize=9,
                    bbox=dict(facecolor='white', edgecolor='#cbd0d5', alpha=.94))
            if column == 0:
                for text, z, r in [('Tracker', 1.2, 1.), ('ECAL', 2., 1.6), ('Calorimeters', 2.7, 2.5),
                                   ('Solenoid', 4.5, 3.4), ('Muon system', 4.0, 7.2)]:
                    ax.text(z, r, text, ha='center', va='center', fontsize=8.5, color='#626d79', zorder=1)
        title = metadata.get('title', 'Signal MC — reconstructed dimuon fit positions')
        status = metadata.get('status_text', 'PREVIEW — bounded MC sample')
        if metadata.get('synthetic', False):
            status = 'SYNTHETIC LAYOUT TEST — NOT MC DATA'
            fig.text(.5, .52, 'SYNTHETIC TEST — NOT MC DATA', ha='center', va='center',
                     rotation=17, fontsize=27, weight='bold', color='#c43b3b', alpha=.3)
        fig.text(.5, .985, title, ha='center', va='top', fontsize=15, weight='medium')
        fig.text(.5, .945, status, ha='center', va='top', fontsize=11.5, color='#955315')
        fig.text(.5, .907, metadata.get('selection_text', 'Reco selection definition not supplied'),
                 ha='center', va='top', fontsize=10.5)
        fig.text(.5, .873, metadata.get('coverage_text', 'Sample coverage not supplied'),
                 ha='center', va='top', fontsize=10, color='#596471')
        handles = []
        for row in stats.itertuples(index=False):
            input_text = (f'{int(row.input_events):,}' if pd.notna(row.input_events) else 'not supplied')
            handles.append(Line2D([], [], ls='', marker='o', color=colors[row.ctau_mm], markersize=7,
                           label=(rf'$c\tau={row.ctau_mm:g}$ mm — input {input_text}; '
                                  + f'selected {int(row.selected_events):,}\n'
                                  + f'Fits {int(row.raw_valid_vertices):,}; shown {int(row.displayed_vertices):,}')))
        columns = min(3, len(handles))
        rows = int(np.ceil(len(handles)/columns))
        display_order = [row*columns+column for column in range(columns) for row in range(rows)
                         if row*columns+column < len(handles)]
        fig.legend(handles=[handles[index] for index in display_order], loc='lower center',
                   bbox_to_anchor=(.5, .205), ncol=columns, frameon=False, fontsize=9.5)
        if marker_by_collection:
            collection_handles = [Line2D([], [], ls='', marker=FIT_COLLECTIONS.get(name, ('o', name))[0],
                                         color='#4b5563', markersize=6, label=FIT_COLLECTIONS.get(name, ('o', name))[1])
                                  for name in sorted(displayed.fit_collection.unique())]
            if collection_handles:
                fig.legend(handles=collection_handles, loc='lower center', bbox_to_anchor=(.5, .175),
                           ncol=min(3, len(collection_handles)), frameon=False, fontsize=9)
        absent = '; '.join(f'{row.ctau_mm:g} mm: {row.events_without_associated_stored_vertex}'
                           for row in stats.itertuples(index=False))
        fig.text(.5, .153, 'No associated stored vertex — '+absent+'.', ha='center', fontsize=9)
        thinning_text = (f'At most {max_points_per_lifetime:,} vertices per lifetime shown; '
                         if max_points_per_lifetime is not None else 'All valid vertices shown; ')
        fig.text(.5, .126, thinning_text+'all counts and outlier fractions use the full selected data.',
                 ha='center', fontsize=9)
        fig.text(.5, .099, r'$s_y=+1$ for $y\geq0$, $s_y=-1$ for $y<0$; '
                 'azimuth halves are folded onto signed radius; actual z sign is retained.',
                 ha='center', fontsize=9, color='#596471')
        fig.text(.5, .072, 'Each stored reconstructed vertex appears once per view; only detector '
                 'envelopes are reflected to four quadrants.', ha='center', fontsize=9, color='#596471')
        fig.text(.5, .045, 'Unweighted spatial shapes, not relative rates or efficiencies. '
                 'Reconstructed fit positions; CMS XML envelopes are not a material-budget model.',
                 ha='center', fontsize=9, color='#596471')
    counts = stats.astype(object).where(pd.notna(stats), None).to_dict('records')
    result = dict(position_unit=position_unit, lifetimes_mm=lifetimes,
                  event_vertex_counts=counts, raw_valid_vertices=len(raw), displayed_vertices=len(displayed),
                  outside_axes=outside, raw_outside_axes=raw_outside, raw_outside_fraction=raw_outside_fraction,
                  radial_reference_m=radial_reference,
                  display_thinning=dict(max_points_per_lifetime=max_points_per_lifetime,
                                        algorithm='SHA256(signal-vertex-display-v1|event_uid|sample|fit_collection|pair_id), ascending'),
                  overview_limits_m=list(overview_limits_m),
                  zoom_limits_m=list(zoom_limits_m), geometry_xml_sha256=geometry_sources,
                  signed_radius_definition='r_s=+hypot(x,y) if y>=0 else -hypot(x,y); actual signed z',
                  vertex_mirroring=False, unweighted_positions=True, event_weights_used=False,
                  synthetic=bool(metadata.get('synthetic', False)),
                  model_label=metadata.get('model_label'),
                  coordinate_unit_producer_source=metadata.get('coordinate_unit_producer_source'))
    return fig, result


def _model_frame(frame, catalog):
    """Validate every model tag against the authoritative selected catalog."""
    for field in ('sample', 'parent_mass_GeV', 'daughter_mass_GeV', 'ctau_mm'):
        if field not in frame:
            raise ValueError('Missing model field '+field)
    if not frame['sample'].isin(catalog.index).all():
        raise ValueError('Input rows contain a model outside the requested 15 samples.')
    result = frame.copy()
    for field in ('parent_mass_GeV', 'daughter_mass_GeV', 'ctau_mm'):
        expected = catalog[field].reindex(frame['sample']).to_numpy(float)
        actual = pd.to_numeric(frame[field], errors='raise').to_numpy(float)
        if not np.isclose(actual, expected, rtol=1e-12, atol=1e-15).all():
            raise ValueError('Input model parameters disagree with catalog field '+field)
        # Use the exact catalog parameter for grouping, rather than a decimal
        # CSV round-trip variant. Position coordinates are not changed.
        result[field] = expected
    return result


def render_signal_vertices(points_csv, events_csv, metadata_json, catalog_json, output_dir, *,
                           expected_raw_events=10000):
    """Render the three signal mass previews and return the per-lifetime audit."""
    paths = list(map(Path, (points_csv, events_csv, metadata_json, catalog_json)))
    points_csv, events_csv, metadata_json, catalog_json = paths
    source = json.loads(metadata_json.read_text())
    catalog_source = json.loads(catalog_json.read_text())
    catalog = pd.DataFrame(catalog_source['samples'])
    catalog = catalog.loc[catalog.parent_mass_GeV.eq(800.)
                          & catalog.daughter_mass_GeV.isin(DAUGHTER_MASSES)].set_index('sample')
    if len(catalog) != 15 or not catalog.index.is_unique:
        raise ValueError('Expected exactly 15 unique mB=800 GeV samples.')
    if not catalog.groupby('daughter_mass_GeV').ctau_mm.nunique().eq(5).all():
        raise ValueError('Every requested daughter mass requires its five stored lifetimes.')
    if _file_sha256(catalog_json) != source['source_catalog_sha256']:
        raise ValueError('The extraction and plot catalog SHA do not match.')
    if source.get('genpart_accessed') is not False:
        raise ValueError('This task excludes generator-coordinate processing.')
    if source.get('no_additional_DD_MJJ_ABCD_selection') is not True:
        raise ValueError('The extraction must use the requested inclusive reco selection.')
    if source.get('pilot_2000_merged') is not False or source.get('full_scan') is not False:
        raise ValueError('Use the fresh bounded pilot, not a merged or full-population result.')
    if source.get('events_successfully_processed') != expected_raw_events:
        raise ValueError('Successful raw event count does not equal the requested pilot budget.')
    coverage = pd.DataFrame(source['model_samples']).set_index('sample')
    if set(coverage.index) != set(catalog.index) or not coverage.index.is_unique:
        raise ValueError('Model coverage must contain precisely the requested 15 samples.')
    budgets = coverage.processed_raw_events.astype(int)
    low = expected_raw_events//15
    if budgets.sum() != expected_raw_events or not budgets.isin([low, low+1]).all():
        raise ValueError('The pilot event budget is not balanced over the 15 models.')
    if not budgets.eq(coverage.raw_event_budget.astype(int)).all():
        raise ValueError('Not every individual model quota was met.')
    if coverage.events_with_unknown_vertex_io.astype(int).sum():
        raise ValueError('Unknown vertex I/O must be resolved before it can be labeled as absent association.')
    events = _model_frame(pd.read_csv(events_csv), catalog)
    points = _model_frame(pd.read_csv(points_csv), catalog)
    if not events.event_uid.is_unique:
        raise ValueError('Duplicate event ledger rows.')
    if 'unavailable_vertex_collections' in events:
        if events.unavailable_vertex_collections.fillna('').astype(str).str.strip().ne('').any():
            raise ValueError('Event ledger contains unknown vertex I/O.')
    if len(events) != source['selected_events'] or len(points) != source['fit_points']:
        raise ValueError('Table row totals disagree with extraction provenance.')
    selected_counts = events.groupby('sample').size().reindex(catalog.index, fill_value=0)
    fit_counts = points.groupby('sample').size().reindex(catalog.index, fill_value=0)
    if not selected_counts.eq(coverage.selected_events.reindex(catalog.index)).all():
        raise ValueError('A model selected-event count disagrees with extraction metadata.')
    if not fit_counts.eq(coverage.raw_fit_points.reindex(catalog.index)).all():
        raise ValueError('A model vertex count disagrees with extraction metadata.')
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    # Both audit fields identify this module, which defines the geometry and the plot.
    helper_sha256 = _file_sha256(__file__)
    report = dict(input_sha256={str(path): _file_sha256(path) for path in paths},
                  expected_raw_events=expected_raw_events, processed_raw_events=int(budgets.sum()),
                  samples=15, inclusive_reco_only=True, genpart_accessed=False,
                  luminosity_normalized=False, position_unit='cm',
                  coordinate_unit_producer_source=source.get('position_unit_source'),
                  plot_helper_sha256=helper_sha256,
                  geometry_helper_sha256=helper_sha256,
                  parent_mass_GeV=800., daughter_audits={})
    for mass in DAUGHTER_MASSES:
        models = catalog.loc[catalog.daughter_mass_GeV.eq(mass)].sort_values('ctau_mm')
        model_coverage = coverage.reindex(models.index)
        input_events_by_ctau = {float(catalog.loc[name, 'ctau_mm']): int(coverage.loc[name, 'processed_raw_events'])
                                for name in models.index}
        raw_total = int(model_coverage.processed_raw_events.sum())
        per_model = model_coverage.processed_raw_events.astype(int)
        each = (str(per_model.iloc[0]) if per_model.nunique() == 1
                else f'{per_model.min()}–{per_model.max()}')
        metadata = dict(title=(rf'MC signal — $m_B=800$ GeV, $m_{{Z_D}}={mass:g}$ GeV: '
                               'reconstructed dimuon fit positions'),
                        status_text='BALANCED 10k MC PILOT — partial MC sample',
                        selection_text='Inclusive reconstructed μ-LJ/EGM-LJ selection; no DD, MJJ or ABCD cuts',
                        coverage_text=(f'{expected_raw_events:,} input events across 15 models; '
                                       f'this daughter mass: {raw_total:,} events, five lifetimes, {each} per model'),
                        lifetimes_mm=models.ctau_mm.astype(float).tolist(),
                        input_events_by_ctau=input_events_by_ctau,
                        position_unit='cm', synthetic=False, model_label=dict(parent_mass_GeV=800.,
                                                                              daughter_mass_GeV=mass),
                        coordinate_unit_producer_source=source.get('position_unit_source'))
        p = points.loc[points.daughter_mass_GeV.eq(mass)]
        e = events.loc[events.daughter_mass_GeV.eq(mass)]
        filename = 'signal_mB800_mZD'+f'{mass:g}'.replace('.', 'p')+'_reco_vertices_10k.png'
        figure, audit = make_signal_vertex_figure(
            p, e, metadata, position_unit='cm', overview_limits_m=(15., 10.),
            zoom_limits_m=(3.1, 1.3), max_points_per_lifetime=None)
        _save_vertex_figure(figure, output_dir / filename)
        audit['png'] = filename
        audit['source_model_coverage'] = model_coverage.reset_index().to_dict('records')
        audit['model_parameter_columns_validated_against_catalog'] = True
        report['daughter_audits'][f'{mass:g}'] = audit
    if sum(a['raw_valid_vertices'] for a in report['daughter_audits'].values()) != len(points):
        raise AssertionError('Not every valid point is represented in one daughter-mass figure.')
    (output_dir/'signal_reco_10k_plot_audit.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    return report
