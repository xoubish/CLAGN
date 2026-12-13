"""Expand exploratory line-continuum comparisons to all 95 eligible sources.

The primary figure gives each source one archive-to-Palomar interval per line.
Weak fits remain in an audit, not converted to unvalidated upper limits.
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
import plot_line_continuum_changes as P

HERE = Path(__file__).resolve().parent
SPEC = P.SPEC
OUT = HERE/'outputs/full_sample_changes_20261212'
INPUTS = set()


def read(path):
    INPUTS.add(path)
    return pd.read_csv(path)


def measurements(sample):
    cols = ['name', 'epoch_id', 'line', 'variant', 'pipeline', 'broad_flux',
            'continuum', 'agn_continuum', 'ew', 'optimizer_success',
            'reduced_chi2', 'is_native_error', 'fit_supported']
    frames = []
    for line, prefix, ref in [('Hb', 'hb', 5100), ('MgII', 'mgii', 2800)]:
        d = read(HERE/f'outputs/full_sample/{prefix}_fit_results.csv')
        d = d.rename(columns={f'{prefix}_flux': 'broad_flux', f'total{ref}': 'continuum',
                              f'agn{ref}': 'agn_continuum', f'{prefix}_ew_total_cont': 'ew',
                              f'{prefix}_supported': 'fit_supported'})
        d['line'] = line
        d['pipeline'] = 'legacy'
        frames.append(d[cols])
    d = pd.concat(frames, ignore_index=True)
    for pipeline, path in [
        ('atlas', HERE/'outputs/evolution_atlas_20261108/measurements.csv'),
        ('followup', HERE/'outputs/evolution_followup_20261108/best_fits.csv'),
        ('december', P.BASE/'P15439_refits/best_fits.csv')]:
        new = read(path)
        new = new[new.line.isin(['Hb', 'MgII'])].copy()
        # Replacement happens before quality filtering, preventing fallback to stale fits.
        keys = set(zip(new.name, new.line))
        d = d.loc[[k not in keys for k in zip(d.name, d.line)]]
        new['pipeline'] = pipeline
        if pipeline == 'atlas':
            new['variant'] = 'baseline'
            new['fit_supported'] = new.line_supported.eq(True)
            new.loc[new.name.eq('P14388') & new.line.eq('MgII'), 'fit_supported'] = False
        elif pipeline == 'december':
            new['fit_supported'] = new.status.eq('fit')
        else:
            new['fit_supported'] = True
        d = pd.concat([d, new[cols]], ignore_index=True)
    epochs = read(SPEC/'epochs.csv')
    d = d[d.name.isin(sample.name)].merge(
        epochs[['epoch_id', 'source', 'mjd', 'min_mjd', 'max_mjd', 'z']],
        on='epoch_id', validate='many_to_one')
    assert not d.duplicated(['epoch_id', 'line', 'variant']).any()
    gates = []
    for eid, g in d.groupby('epoch_id'):
        path = SPEC/'spectra'/f'{eid}.npz'
        INPUTS.add(path)
        a = np.load(path)
        good = a['good'] & np.isfinite(a['flux']) & np.isfinite(a['error']) & (a['error'] > 0)
        for line in g.line.unique():
            window = (4750, 4950) if line == 'Hb' else (2720, 2880)
            cont = [(5085, 5115)] if line == 'Hb' else [(2650, 2700), (3000, 3050)]
            gates.append(dict(epoch_id=eid, line=line,
                line_support=integration_weights(a['wave_rest'], good, [window])[1],
                continuum_support=min(integration_weights(a['wave_rest'], good, [w])[1] for w in cont)))
    d = d.merge(pd.DataFrame(gates), on=['epoch_id', 'line'], validate='many_to_one')
    def reasons(r):
        reasons = []
        if not r.is_native_error == True: reasons.append('non-native errors')
        if not r.fit_supported == True: reasons.append('fit unsupported')
        if not r.optimizer_success == True: reasons.append('optimizer not successful')
        if not 0 < r.reduced_chi2 <= 5: reasons.append('fit residual screen')
        if r.line_support < (.9 if r.line == 'Hb' else .92): reasons.append('line masked/uncovered')
        if r.continuum_support < .8: reasons.append('continuum masked/uncovered')
        if not np.isfinite(r.continuum) or r.continuum <= 0: reasons.append('invalid continuum')
        if not np.isfinite(r.broad_flux) or not np.isfinite(r.ew): reasons.append('missing line fit')
        return '; '.join(reasons)
    d['quality_reasons'] = [reasons(r) for r in d.itertuples()]
    d['quality_ok'] = d.quality_reasons.eq('')
    d['weak_fit'] = d.ew.lt(3) | d.broad_flux.le(0)
    d['eligible'] = d.quality_ok & ~d.weak_fit
    d.to_csv(OUT/'measurement_audit.csv', index=False)
    return d


def pair(a, b, kind):
    name = a['name'] if isinstance(a, pd.Series) else a.name
    return dict(name=name, line=a.line, old_epoch=a.epoch_id, new_epoch=b.epoch_id,
                old_source=a.source, new_source=b.source, old_mjd=a.mjd, new_mjd=b.mjd,
                old_date=Time(a.mjd, format='mjd').iso[:10], new_date=Time(b.mjd, format='mjd').iso[:10],
                rest_years=(b.mjd-a.mjd)/(1+a.z)/365.25,
                continuum_ratio=b.continuum/a.continuum, line_ratio=b.broad_flux/a.broad_flux,
                relative_response=(b.broad_flux/a.broad_flux)/(b.continuum/a.continuum),
                old_ew=a.ew, new_ew=b.ew, pipeline=a.pipeline, legacy=a.pipeline == 'legacy',
                ends_palomar=b.source == 'NGPS', kind=kind)


def intervals(d, sample):
    base = d[d.variant.eq('baseline')].copy()
    primary, historical, audit, weak = [], [], [], []
    for name in sample.name:
        for line in ['Hb', 'MgII']:
            q = base[base.name.eq(name) & base.line.eq(line)].sort_values(['mjd', 'epoch_id'])
            good = q[q.quality_ok]
            pal = good[good.source.eq('NGPS')]
            entry = dict(name=name, line=line)
            if pal.empty:
                entry.update(status='no quality-qualified Palomar fit',
                             detail=' | '.join(q[q.source.eq('NGPS')].quality_reasons.fillna('').unique()))
            else:
                b = pal.iloc[-1]
                old = good[good.source.ne('NGPS') & good.max_mjd.lt(b.min_mjd)]
                entry['palomar_epoch'] = b.epoch_id
                if old.empty:
                    entry.update(status='no quality-qualified earlier archive',
                                 detail=' | '.join(q[q.source.ne('NGPS')].quality_reasons.fillna('').unique()))
                else:
                    a = old.iloc[-1]
                    entry['archive_epoch'] = a.epoch_id
                    if a.weak_fit or b.weak_fit:
                        entry.update(status='weak endpoint; validated limit required',
                                     detail=f'archive EW={a.ew:.3g}; Palomar EW={b.ew:.3g} A')
                        weak.append(dict(name=name, line=line, old_epoch=a.epoch_id, new_epoch=b.epoch_id,
                                         old_ew=a.ew, new_ew=b.ew, old_flux=a.broad_flux, new_flux=b.broad_flux))
                    elif a.pipeline != b.pipeline:
                        entry.update(status='different fit pipelines', detail='')
                    else:
                        primary.append(pair(a, b, 'archive_to_palomar'))
                        entry.update(status='plotted', detail='')
            audit.append(entry)
            # Keep weak endpoints in the chronological sequence; never bridge over them.
            for a, b in zip(good.iloc[:-1].itertuples(), good.iloc[1:].itertuples()):
                if a.weak_fit or b.weak_fit or a.max_mjd >= b.min_mjd or a.pipeline != b.pipeline:
                    continue
                historical.append(pair(a, b, 'consecutive'))
    primary, historical, audit = map(pd.DataFrame, [primary, historical, audit])
    rich = set(read(P.BASE/'rich_history_inventory.csv').name)
    for frame, filename in [(primary, 'archive_to_palomar.csv'), (historical, 'consecutive_intervals.csv')]:
        frame['original_19'] = frame.name.isin(rich)
        frame.to_csv(OUT/filename, index=False)
    audit.to_csv(OUT/'coverage_by_object.csv', index=False)
    pd.DataFrame(weak).to_csv(OUT/'weak_endpoint_pairs.csv', index=False)
    variants = []
    for r in primary.itertuples():
        a = d[d.epoch_id.eq(r.old_epoch) & d.line.eq(r.line) & d.eligible]
        b = d[d.epoch_id.eq(r.new_epoch) & d.line.eq(r.line) & d.eligible]
        common = a.merge(b, on=['line', 'pipeline', 'variant'], suffixes=('_old', '_new'), validate='one_to_one')
        for v in common.itertuples():
            variants.append(dict(name=r.name, line=r.line, old_epoch=r.old_epoch, new_epoch=r.new_epoch,
                                 variant=v.variant, continuum_ratio=v.continuum_new/v.continuum_old,
                                 line_ratio=v.broad_flux_new/v.broad_flux_old))
    pd.DataFrame(variants).to_csv(OUT/'primary_same_family_ratios.csv', index=False)
    return primary, historical, audit


def plot(d, primary=True):
    fig, axes = plt.subplots(1, 2, figsize=(13, 7.8))
    fig.subplots_adjust(left=.08, right=.89, bottom=.25, top=.81, wspace=.20)
    norm = LogNorm(vmin=max(.001, d.rest_years.min()*.95), vmax=d.rest_years.max()*1.05)
    cmap = plt.colormaps['viridis']
    limits = (min(.45, d[['continuum_ratio', 'line_ratio']].min().min()*.8),
              max(2.2, d[['continuum_ratio', 'line_ratio']].max().max()*1.25))
    for ax, line, title, ref in zip(axes, ['Hb', 'MgII'], ['Hβ', 'Mg II'], [5100, 2800]):
        q = d[d.line.eq(line)]
        P.guides(ax, limits)
        ticks = [2.**n for n in range(-9, 10) if limits[0] <= 2.**n <= limits[1]]
        if len(ticks) > 9: ticks = ticks[::2]
        ax.set_xticks(ticks); ax.set_yticks(ticks)
        for original in [False, True]:
            for legacy in [True, False]:
                s = q[q.original_19.eq(original) & q.legacy.eq(legacy)]
                colors = cmap(norm(s.rest_years))
                ax.scatter(s.continuum_ratio, s.line_ratio, marker='D' if original else 'o',
                           s=47 if primary else 24, facecolors='none' if legacy else colors,
                           edgecolors=colors, lw=1.1, alpha=.95 if primary else .65, zorder=3)
        ax.set_title(f'{title}: {len(q)} '+('objects' if primary else f'intervals · {q.name.nunique()} objects'),
                     fontsize=13, pad=12)
        ax.set_xlabel(f'Continuum at {ref} Å: later / earlier', fontsize=11)
        ax.text(.03, .97, f'{int((~q.original_19).sum())} '+('objects' if primary else 'intervals')+' added beyond original 19',
                transform=ax.transAxes, va='top', fontsize=9, color='.3')
        if primary:
            for r in q[q.name.isin(['P15439', 'P21422'])].itertuples():
                ax.annotate(r.name, (r.continuum_ratio, r.line_ratio), xytext=(6, 6),
                            textcoords='offset points', fontsize=8)
    axes[0].set_ylabel('Broad-line flux: later / earlier', fontsize=11)
    cax = fig.add_axes([.92, .30, .015, .46])
    fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, label='Rest-frame interval [years]')
    fig.suptitle('The broader sample: one archival → Palomar comparison per object' if primary else
                 'The broader sample: all consecutive usable comparisons', fontsize=16, y=.97)
    fig.text(.5, .915, '95 targets screened · 85 have archival spectra · line and continuum quality cuts applied',
             ha='center', fontsize=11, color='.3')
    handles = [Line2D([], [], marker='o', ls='', color='.4', label='Added beyond original 19'),
               Line2D([], [], marker='D', ls='', color='.4', label='From original 19'),
               Line2D([], [], marker='o', ls='', mfc='none', color='.4', label='Open: legacy fits'),
               Line2D([], [], ls='--', color='.4', label='Equal fractional change')]
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(.5, .15), ncol=4, frameon=False, fontsize=9)
    fig.text(.5, .08, 'Exploratory fitted flux ratios; host light and cross-instrument calibration remain. Errors are not shown.\n'
             'Weak endpoints are listed separately pending validated limits; this plot cannot count turn-on/off events.\n'
             + ('One point per object per line; the two panels share some objects.' if primary else
                'Intervals share measurements and are not independent; heavily observed objects contribute more points.'),
             ha='center', va='center', fontsize=9, linespacing=1.6)
    stem = 'archive_to_palomar' if primary else 'all_consecutive_intervals'
    for suffix in ['png', 'pdf']:
        fig.savefig(OUT/f'{stem}.{suffix}', dpi=180)
    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    sample = read(SPEC/'source_inventory.csv')
    assert len(sample) == 95 and sample.archival.gt(0).sum() == 85
    d = measurements(sample)
    primary, history, audit = intervals(d, sample)
    assert not primary.duplicated(['name', 'line']).any()
    assert primary.name.isin(sample.name).all() and history.name.isin(sample.name).all()
    assert primary.ends_palomar.all() and primary.old_source.ne('NGPS').all()
    for frame in [primary, history]:
        assert frame.rest_years.gt(0).all()
        assert np.isfinite(frame[['continuum_ratio', 'line_ratio']]).all().all()
        assert (frame[['continuum_ratio', 'line_ratio']] > 0).all().all()
    plot(primary)
    plot(history, primary=False)
    counts = audit.groupby(['line', 'status']).size().unstack(fill_value=0)
    counts.to_csv(OUT/'selection_counts.csv')
    print('Primary:\n', primary.groupby('line').agg(objects=('name', 'size'), original_19=('original_19', 'sum')).to_string())
    print('History:\n', history.groupby('line').agg(intervals=('name', 'size'), objects=('name', 'nunique')).to_string())
    print('Selection:\n', counts.to_string())
    print('Unique primary objects:', primary.name.nunique())
    print('Weak pairs:\n', audit[audit.status.str.startswith('weak')].to_string(index=False))
    (OUT/'provenance.json').write_text(json.dumps(dict(
        sample=95, with_archive=85,
        primary='Latest quality-qualified Palomar vs latest quality-qualified strictly earlier archive, per object and line. Weak endpoints are not bypassed.',
        history='Consecutive quality-qualified epochs, excluding overlapping date spans and weak-endpoint pairs. Do not bridge weak states.',
        quality='Retained epoch, native errors, supported successful fit, 0<reduced_chi2<=5, frozen line mask >=90% Hb /92% MgII, continuum support >=80%.',
        weak='EW<3 A or nonpositive broad flux is a ratio-display flag, not a nondetection test. No validated upper limits exist in the input measurements.',
        continuum='Total fitted AGN+host continuum at 5100 A (Hb) or 2800 A (MgII).',
        limitations=['Legacy fits remain provisional; success flags do not independently validate caches.',
                     'No photometric cross-calibration, aperture correction, uniform errors, or physical response inference.',
                     'Conservative atmospheric masks can exclude potentially recoverable measurements.',
                     'Weak-state omission selects against extreme transitions; no incidence inference.'],
        inputs={str(p.relative_to(HERE)): hashlib.sha256(p.read_bytes()).hexdigest() for p in INPUTS},
        scripts={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in [Path(__file__), Path(P.__file__)]}), indent=2))


if __name__ == '__main__': main()
