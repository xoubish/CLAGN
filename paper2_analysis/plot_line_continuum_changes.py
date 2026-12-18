"""Exploratory, uncalibrated line/continuum changes for the 19 rich histories.

Uses paired flux measurements from an identical fit family at both endpoints.
No pooled correlation, significance, lag, or population inference is made.
"""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, NullFormatter
from astropy.time import Time
from analysis import integration_weights

HERE = Path(__file__).resolve().parent
BASE = HERE/'outputs/palomar_history_screen_20261212'
SPEC = HERE/'outputs/full_spectrum_review_20261108'
OUT = HERE/'outputs/line_continuum_changes_20261212'
INPUTS = []


def read(path):
    INPUTS.append(path)
    return pd.read_csv(path)


def load_measurements():
    selected = read(BASE/'input_line_measurements.csv')
    selected = selected[selected.line.isin(['Hb', 'MgII'])].copy()
    selected['pipeline'] = selected.quality_tier.map(lambda s:
        'legacy' if s.startswith('legacy') else
        'followup' if s.startswith('fresh multi') else
        'december' if s.startswith('December') else 'atlas')
    frames = []
    for line, prefix, ref in [('Hb', 'hb', 5100), ('MgII', 'mgii', 2800)]:
        d = read(HERE/f'outputs/full_sample/{prefix}_fit_results.csv')
        d['line'] = line
        d = d.rename(columns={f'{prefix}_flux': 'broad_flux',
                              f'agn{ref}': 'agn_continuum', f'total{ref}': 'continuum'})
        d['pipeline'] = 'legacy'
        frames.append(d)
    for pipeline, path in [
        ('atlas', HERE/'outputs/evolution_atlas_20261108/measurements.csv'),
        ('followup', HERE/'outputs/evolution_followup_20261108/best_fits.csv'),
        ('december', BASE/'P15439_refits/best_fits.csv')]:
        d = read(path)
        d['pipeline'] = pipeline
        if pipeline == 'atlas':
            d['variant'] = 'baseline'
        frames.append(d)
    cols = ['epoch_id', 'line', 'variant', 'pipeline', 'broad_flux',
            'continuum', 'agn_continuum', 'optimizer_success', 'reduced_chi2']
    fits = pd.concat([d[cols] for d in frames], ignore_index=True)
    keys = ['epoch_id', 'line', 'variant', 'pipeline']
    assert not fits.duplicated(keys).any()
    d = selected.merge(fits, on=keys, validate='one_to_one')
    epochs = read(SPEC/'epochs.csv')
    d = d.merge(epochs[['epoch_id', 'z']], on='epoch_id', validate='many_to_one')
    # Require support for nearby continuum, in addition to the existing line mask.
    gates = []
    for (eid, line), g in d.groupby(['epoch_id', 'line']):
        path = SPEC/'spectra'/f'{eid}.npz'
        INPUTS.append(path)
        a = np.load(path)
        windows = [(5085, 5115)] if line == 'Hb' else [(2650, 2700), (3000, 3050)]
        good = a['good'] & np.isfinite(a['flux']) & np.isfinite(a['error']) & (a['error'] > 0)
        coverage = [integration_weights(a['wave_rest'], good, [w])[1] for w in windows]
        gates.append(dict(epoch_id=eid, line=line, continuum_support=min(coverage)))
    d = d.merge(pd.DataFrame(gates), on=['epoch_id', 'line'], validate='many_to_one')
    d['eligible'] = (d.optimizer_success.eq(True) & d.continuum_support.ge(.8)
                     & np.isfinite(d.continuum) & d.continuum.gt(0)
                     & np.isfinite(d.broad_flux) & d.broad_flux.gt(0)
                     & d.ew.ge(3))
    # EW >= 3 is only a display screen against near-zero fitted ratios, not a detection test.
    d.to_csv(OUT/'measurement_audit.csv', index=False)
    return d


def make_intervals(d):
    rows = []
    variant_rows = []
    skipped = []
    base = d[d.variant.eq('baseline') & d.eligible]
    for (name, line), g in base.groupby(['name', 'line']):
        g = g.sort_values(['mjd', 'epoch_id'])
        for a, b in zip(g.iloc[:-1].itertuples(), g.iloc[1:].itertuples()):
            if a.max_mjd >= b.min_mjd or a.pipeline != b.pipeline:
                skipped.append(dict(name=name, line=line, old_epoch=a.epoch_id,
                                    new_epoch=b.epoch_id, reason='overlap or different fit pipeline'))
                continue
            common = d[d.epoch_id.eq(a.epoch_id) & d.line.eq(line) & d.eligible].merge(
                d[d.epoch_id.eq(b.epoch_id) & d.line.eq(line) & d.eligible],
                on=['line', 'variant', 'pipeline'], suffixes=('_old', '_new'), validate='one_to_one')
            assert 'baseline' in common.variant.to_list()
            variants = []
            for v in common.itertuples():
                record = dict(name=name, line=line, old_epoch=a.epoch_id, new_epoch=b.epoch_id,
                              variant=v.variant, pipeline=v.pipeline,
                              continuum_ratio=v.continuum_new/v.continuum_old,
                              line_ratio=v.broad_flux_new/v.broad_flux_old,
                              agn_continuum_ratio=v.agn_continuum_new/v.agn_continuum_old
                              if v.agn_continuum_old > 0 else np.nan)
                record['relative_response'] = record['line_ratio']/record['continuum_ratio']
                variants.append(record)
                variant_rows.append(record)
            r = next(v.copy() for v in variants if v['variant'] == 'baseline')
            r.update(old_mjd=a.mjd, new_mjd=b.mjd, old_source=a.source, new_source=b.source,
                     old_date=Time(a.mjd, format='mjd').iso[:10],
                     new_date=Time(b.mjd, format='mjd').iso[:10],
                     rest_years=(b.mjd-a.mjd)/(1+a.z)/365.25,
                     ends_palomar=b.source == 'NGPS', legacy=a.pipeline == 'legacy',
                     old_ew=a.ew, new_ew=b.ew, n_variants=len(variants))
            for key in ['continuum_ratio', 'line_ratio', 'relative_response']:
                r[key+'_min'] = min(v[key] for v in variants)
                r[key+'_max'] = max(v[key] for v in variants)
            rows.append(r)
    result = pd.DataFrame(rows)
    result.to_csv(OUT/'consecutive_intervals.csv', index=False)
    pd.DataFrame(variant_rows).to_csv(OUT/'same_family_ratios.csv', index=False)
    pd.DataFrame(skipped).to_csv(OUT/'skipped_intervals.csv', index=False)
    return result


def guides(ax, limits):
    ax.set(xscale='log', yscale='log', xlim=limits, ylim=limits)
    ax.axhline(1, color='0.60', lw=.8)
    ax.axvline(1, color='0.60', lw=.8)
    ax.plot(limits, limits, color='0.45', ls='--', lw=1)
    ticks = [x for x in [.125, .25, .5, 1, 2, 4, 8, 16] if limits[0] <= x <= limits[1]]
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    for axis in [ax.xaxis, ax.yaxis]:
        axis.set_major_formatter(FuncFormatter(lambda x, pos: f'{x:g}×'))
        axis.set_minor_formatter(NullFormatter())
    ax.grid(alpha=.12, which='major')
    ax.set_aspect('equal', adjustable='box')


def plot_overview(d):
    fig, axes = plt.subplots(1, 2, figsize=(13, 7.6))
    fig.subplots_adjust(left=.08, right=.89, bottom=.23, top=.81, wspace=.20)
    norm = LogNorm(vmin=max(.001, d.rest_years.min()*.95), vmax=d.rest_years.max()*1.05)
    cmap = plt.colormaps['viridis']
    low = min(d.continuum_ratio.min(), d.line_ratio.min())*.8
    high = max(d.continuum_ratio.max(), d.line_ratio.max())*1.2
    limits = (min(.45, low), max(2.2, high))
    for ax, line, title, ref in zip(axes, ['Hb', 'MgII'], ['Hβ', 'Mg II'], [5100, 2800]):
        q = d[d.line.eq(line)]
        guides(ax, limits)
        for pal in [False, True]:
            p = q[q.ends_palomar.eq(pal)]
            for legacy in [False, True]:
                s = p[p.legacy.eq(legacy)]
                colors = cmap(norm(s.rest_years))
                ax.scatter(s.continuum_ratio, s.line_ratio, marker='*' if pal else 'o',
                           s=150 if pal else 27, facecolors='none' if legacy else colors,
                           edgecolors=colors, lw=1.1 if pal else .9, alpha=.95 if pal else .65,
                           zorder=4 if pal else 2)
        for r in q[q.ends_palomar & q.name.isin(['P15439', 'P12124', 'P8823', 'P8879'])].itertuples():
            ax.annotate(r.name, (r.continuum_ratio, r.line_ratio), xytext=(6, 5),
                        textcoords='offset points', fontsize=8)
        ax.set_title(f'{title}: {len(q)} intervals, {q.name.nunique()} objects', fontsize=13, pad=12)
        ax.set_xlabel(f'Continuum at {ref} Å: later / earlier', fontsize=11)
        ax.text(.03, .97, f'{int(q.ends_palomar.sum())} intervals end with Palomar',
                transform=ax.transAxes, va='top', fontsize=9, color='.3')
    axes[0].set_ylabel('Broad-line flux: later / earlier', fontsize=11)
    cax = fig.add_axes([.92, .28, .015, .48])
    fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, label='Rest-frame interval [years]')
    fig.suptitle('Do the broad lines change with the continuum?', fontsize=18, y=.97)
    fig.text(.5, .915, 'First look at the 19 rich histories • existing fits, before cross-instrument flux calibration',
             ha='center', fontsize=11, color='.3')
    handles = [Line2D([], [], marker='o', ls='', color='.4', label='Earlier interval'),
               Line2D([], [], marker='*', ms=12, ls='', color='.4', label='Ends at Palomar'),
               Line2D([], [], marker='o', ls='', markerfacecolor='none', color='.4', label='Open: legacy fits'),
               Line2D([], [], ls='--', color='.4', label='Equal fractional change')]
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(.5, .135), ncol=4, frameon=False, fontsize=9)
    fig.text(.5, .075, '1× means unchanged. Right/up means brighter; left/down means fainter.\n'
             'Consecutive usable epochs share measurements and are not independent. No correlation or slope fitted.\n'
             'Continuum includes host light. Common calibration errors move points along the diagonal; errors are not shown.',
             ha='center', va='center', fontsize=9, linespacing=1.6)
    for suffix in ['png', 'pdf']:
        fig.savefig(OUT/f'line_continuum_changes.{suffix}', dpi=180)
    plt.close(fig)


def plot_cases(d):
    cases = [('P12124', 'Hb'), ('P8205', 'MgII'), ('P15439', 'MgII')]
    fig, axes = plt.subplots(1, 3, figsize=(13, 5.8))
    fig.subplots_adjust(left=.07, right=.98, top=.80, bottom=.28, wspace=.27)
    for ax, (name, line) in zip(axes, cases):
        q = d[d.name.eq(name) & d.line.eq(line)]
        guides(ax, (.35, 2.9))
        old = q[~q.ends_palomar]
        ax.scatter(old.continuum_ratio, old.line_ratio, color='#8996a5', s=35, zorder=3)
        for r in q[q.ends_palomar].itertuples():
            variants = pd.read_csv(OUT/'same_family_ratios.csv')
            v = variants[variants.old_epoch.eq(r.old_epoch) & variants.new_epoch.eq(r.new_epoch) & variants.line.eq(line)]
            ax.scatter(v.continuum_ratio, v.line_ratio, marker='o', facecolors='none',
                       edgecolors='#cc641b', s=45, lw=1.2, zorder=4)
            ax.scatter([r.continuum_ratio], [r.line_ratio], marker='*', color='#cc641b', s=220, zorder=5)
            ax.text(.03, .97, f'{r.old_date} → {r.new_date}\n'
                    f'{r.rest_years:.2f} rest-frame years', transform=ax.transAxes, fontsize=9,
                    va='top', bbox=dict(facecolor='white', alpha=.9, edgecolor='none'))
        ax.set_title(f'{name} · '+('Hβ' if line == 'Hb' else 'Mg II'), fontsize=13)
        ax.set_xlabel('Continuum: later / earlier')
    axes[0].set_ylabel('Broad-line flux: later / earlier')
    fig.suptitle('Start with three histories', fontsize=18, y=.97)
    fig.text(.5, .905, 'Each point compares two spectra of the same object', ha='center', fontsize=11)
    fig.legend(handles=[Line2D([], [], color='#8996a5', marker='o', ls='', label='Earlier intervals'),
                        Line2D([], [], color='#cc641b', marker='*', ms=12, ls='', label='Latest archive → Palomar'),
                        Line2D([], [], color='#cc641b', marker='o', mfc='none', ls='', label='Other matched fit families')],
               loc='lower center', bbox_to_anchor=(.5, .14), frameon=False, ncol=3, fontsize=10)
    fig.text(.5, .075, 'Exploratory observed-flux ratios; host light and calibration remain.\n'
             'Open orange circles show model sensitivity, not confidence intervals. No physical response law has been fitted.',
             ha='center', va='center', fontsize=9, linespacing=1.6)
    for suffix in ['png', 'pdf']:
        fig.savefig(OUT/f'three_case_changes.{suffix}', dpi=180)
    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    d = load_measurements()
    intervals = make_intervals(d)
    assert (intervals.new_mjd > intervals.old_mjd).all()
    assert (intervals.rest_years > 0).all()
    assert not intervals.duplicated(['old_epoch', 'new_epoch', 'line']).any()
    assert np.allclose(intervals.relative_response, intervals.line_ratio/intervals.continuum_ratio)
    plot_overview(intervals)
    plot_cases(intervals)
    inventory = read(BASE/'rich_history_inventory.csv')
    counts = []
    for name in inventory.name:
        for line in ['Hb', 'MgII']:
            q = intervals[intervals.name.eq(name) & intervals.line.eq(line)]
            counts.append(dict(name=name, line=line, intervals=len(q), palomar_intervals=int(q.ends_palomar.sum())))
    pd.DataFrame(counts).to_csv(OUT/'coverage_by_object.csv', index=False)
    (OUT/'provenance.json').write_text(json.dumps(dict(
        method='Consecutive usable baseline-fit epochs; identical pipeline and model family at both endpoints. Non-overlapping date spans.',
        selection='Previously retained native-error fits with line-mask coverage and reduced chi2 <=5; optimizer_success, continuum support >=80%, positive flux, EW>=3 A.',
        continuum='Total fitted continuum (AGN + host), rest 5100 A for Hbeta or 2800 A for MgII. MgII support requires both 2650–2700 and 3000–3050 A.',
        weak_line_note='EW>=3 A excludes poorly constrained near-zero fits from this ratio display; it is not a detection significance threshold.',
        limitations=['Not calibrated between instruments/apertures or independently checked with photometry.',
                     'Legacy fits include cache/convergence concerns despite success flags; marked open.',
                     'Ratio ranges use identical variants at both endpoints, are not confidence intervals, and omit calibration uncertainty.',
                     'Consecutive intervals share endpoints, are not independent, and have different baselines.',
                     'Additional flagged spectra excluded. No correlation coefficient, response slope, lag or population fraction inferred.'],
        inputs={str(p.relative_to(HERE)): hashlib.sha256(p.read_bytes()).hexdigest() for p in set(INPUTS)},
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()), indent=2))
    print(intervals.groupby('line').agg(intervals=('name', 'size'), objects=('name', 'nunique'), palomar=('ends_palomar', 'sum')).to_string())
    print(intervals[intervals.ends_palomar][['name', 'line', 'continuum_ratio', 'line_ratio', 'relative_response', 'rest_years', 'legacy']].to_string(index=False))


if __name__ == '__main__':
    main()
