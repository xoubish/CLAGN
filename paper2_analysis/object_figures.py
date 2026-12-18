"""Paper data-section figures: one page per object with image, manifold position, light curves and every spectrum.

Panels: SDSS colour image; position in the WISE light-curve embedding; SPHEREx spectra per pass;
ZTF light curve; 3.4 um light curve (NEOWISE then SPHEREx); all archival and Palomar spectra.
Usage: python object_figures.py [name ...]
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from astropy.time import Time
from astropy.coordinates import SkyCoord
import astropy.units as u
import infrared_story as IS

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SPEC = HERE/'outputs/full_spectrum_review_20261108'
SX = HERE/'outputs/spherex_euclid_20261213'
OUT = HERE/'outputs/object_figures_20261215'
# colour-blind-checked roles (dataviz validator, all pairs): g, r, SPHEREx; Palomar is ink, archive is grey
G, R, AQUA, INK, MUTED, GRID = '#257de0', '#f47230', '#00b894', '#191919', '#666666', '#e6e6e6'
CHOSEN = {'P24541': 'a fade and a return', 'CLAGN_0816': 'a flare and its dust echo', 'P21841': 'a response still in progress',
          'P14388': 'a long fade', 'P1823': 'fifteen spectra through a brightening'}
OPTICAL = {'Mg II': 2798, '[O II]': 3728, 'Hγ': 4341, 'Hβ': 4861, '[O III]': 5007, 'Hα': 6563}
INFRARED = {'Hα': .6563, 'He I': 1.083, 'Paβ': 1.282, 'Paα': 1.875}
year = lambda m: Time(np.asarray(m, float), format='mjd').decimalyear

plt.rcParams.update({'font.size': 8, 'font.family': 'DejaVu Sans', 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': MUTED,
                     'axes.labelcolor': INK, 'xtick.color': MUTED, 'ytick.color': MUTED, 'xtick.labelcolor': INK, 'ytick.labelcolor': INK,
                     'axes.linewidth': .6, 'xtick.major.width': .6, 'ytick.major.width': .6, 'legend.frameon': False, 'pdf.fonttype': 42})


def slit_angles():
    """Slit position angle and width per target, from the raw NGPS science-frame headers (cached)."""
    path = OUT/'slit_angles.csv'
    if path.exists():
        return pd.read_csv(path).set_index('name')
    from astropy.io import fits
    rows = []
    for folder in ['sep23_data', 'oct26_data', 'oct27_data']:
        for f in sorted((ROOT/folder).rglob('ngps_*.fits')):
            try:
                h = fits.getheader(f)
            except Exception:
                continue
            if h.get('IMGTYPE') == 'SCI' and (h.get('EXPTIME') or 0) > 100:
                rows.append(dict(name=str(h.get('NAME')), night=folder[:5], slit_angle=h.get('SLITA'), slit_width=h.get('SLITW')))
    t = pd.DataFrame(rows).groupby('name').agg(night=('night', 'last'), slit_angle=('slit_angle', 'last'), slit_width=('slit_width', 'median'), frames=('slit_angle', 'size'))
    OUT.mkdir(exist_ok=True); t.to_csv(path); return t


class Data:
    def __init__(self):
        self.objects = pd.read_csv(HERE/'outputs/objects.csv').set_index('name')
        self.targets = pd.read_csv(SX/'targets.csv').set_index('name')
        self.epochs = pd.read_csv(SPEC/'epochs.csv')
        self.optical = IS.optical_history(); self.wise = IS.wise_history()
        self.bands = pd.read_csv(SX/'spherex_bands.csv'); self.offset = pd.read_csv(SX/'infrared_summary.csv').offset.iloc[0]
        self.states = pd.read_csv(SX/'infrared_summary.csv').set_index('name').state
        self.phot = IS.load(); self.slits = slit_angles()
        v = pd.read_csv(HERE/'outputs/flux_scale_20261213/visit_scale.csv'); self.scale = v[v.calibration.eq('primary')].set_index('epoch_id').log_scale
        m = pd.read_csv(ROOT/'data/master_list_scored.csv', low_memory=False, usecols=['name', 'ra', 'dec', 'umap_x', 'umap_y']).dropna()
        self.manifold = m; sky = SkyCoord(m.ra.to_numpy()*u.deg, m.dec.to_numpy()*u.deg)
        t = self.targets; i, sep, _ = SkyCoord(t.ra.to_numpy()*u.deg, t.dec.to_numpy()*u.deg).match_to_catalog_sky(sky)
        self.position = pd.DataFrame(dict(x=m.umap_x.to_numpy()[i], y=m.umap_y.to_numpy()[i]), index=t.index)[sep.arcsec < 2]


def image_panel(ax, d, name):
    path = next((p for a in d.objects.aliases[name].split(';') if (p := ROOT/'data/cutouts'/f'{a}_sdss.jpg').exists()), None)
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(False)
    if path is None:
        ax.text(.5, .5, 'no image', ha='center', va='center', transform=ax.transAxes, color=MUTED); return
    im = plt.imread(path); full = im.shape[0]; field = 24.; k = int(round(full*(1-field/40.)/2)); im = im[k:full-k, k:full-k]; n = im.shape[0]; ax.imshow(im, origin='upper', interpolation='bicubic'); ax.set_anchor('N')
    ax.plot([.07*n, .07*n+5/field*n], [.93*n]*2, color='w', lw=1.5); ax.text(.07*n+2.5/field*n, .9*n, '5″', color='w', ha='center', va='bottom', fontsize=7)
    ax.set_title('SDSS image and apertures', loc='left', fontsize=8, color=INK)
    from matplotlib.patches import Circle, Rectangle
    c = (n-1)/2; px = n/field; handles = []
    side = 6.2*px; ax.add_patch(Rectangle((c-side/2, c-side/2), side, side, fill=False, ec=AQUA, lw=1.1, ls=(0, (4, 2))))
    handles.append(Line2D([], [], color=AQUA, lw=1.1, ls=(0, (4, 2)), label='SPHEREx pixel 6.2″ (WISE beam similar)'))
    ep = d.epochs[d.epochs.name.eq(name)]; fibres = []
    if ((ep.source == 'SDSS') & (ep.mjd < 55100)).any(): fibres.append((3., 'SDSS fibre 3″'))
    if ((ep.source == 'SDSS') & (ep.mjd >= 55100)).any(): fibres.append((2., 'BOSS / SDSS-V fibre 2″'))
    if (ep.source == 'DESI').any(): fibres.append((1.5, 'DESI fibre 1.5″'))
    for (diam, label), style in zip(fibres, ['-', (0, (1, 1.2)), (0, (3, 1, 1, 1))]):
        ax.add_patch(Circle((c, c), diam/2*px, fill=False, ec='#c9b3f5', lw=1, ls=style)); handles.append(Line2D([], [], color='#b79be8', lw=1, ls=style, label=label))
    key = next((k for a in d.objects.aliases[name].split(';') for k in (a, 'J'+a) if k in d.slits.index), None)
    if key is not None and np.isfinite(d.slits.slit_angle[key]):
        th = np.radians(d.slits.slit_angle[key]); u_ = np.array([-np.sin(th), -np.cos(th)]); v_ = np.array([u_[1], -u_[0]]); half = d.slits.slit_width[key]/2*px
        for sgn in (-1, 1):
            p0, p1 = np.array([c, c])+sgn*half*v_-2*n*u_, np.array([c, c])+sgn*half*v_+2*n*u_
            ax.plot([p0[0], p1[0]], [p0[1], p1[1]], color='w', lw=.8, alpha=.9)
        handles.append(Line2D([], [], color=INK, lw=.8, label=f'Palomar slit {d.slits.slit_width[key]:.1f}″ (white)'))
    ax.set_xlim(-.5, n-.5); ax.set_ylim(n-.5, -.5)
    ax.legend(handles=handles, fontsize=5.6, loc='upper left', bbox_to_anchor=(-.03, -.02), borderpad=0, handlelength=1.9, labelspacing=.25)


def manifold_panel(ax, d, name):
    m = d.manifold; ax.scatter(m.umap_x, m.umap_y, s=.4, color='#c9c9c9', linewidths=0, rasterized=True)
    p = d.position; ax.scatter(p.x, p.y, s=5, color=MUTED, linewidths=0)
    if name in p.index:
        ax.scatter(p.x[name], p.y[name], s=70, facecolor=R, edgecolor='w', linewidths=1.2, zorder=5)
    else:
        ax.text(.5, .04, 'not in the embedding', transform=ax.transAxes, ha='center', color=MUTED, fontsize=7)
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(False)
    ax.set_title('WISE light-curve embedding', loc='left', fontsize=8, color=INK)
    ax.legend(handles=[Line2D([], [], marker='o', ls='', ms=2, color='#c9c9c9', label='all quasars'), Line2D([], [], marker='o', ls='', ms=3, color=MUTED, label='sample'),
                       Line2D([], [], marker='o', ls='', ms=6, color=R, label='this object')], fontsize=6, loc='upper center', ncol=3, handletextpad=.1, columnspacing=.7, borderpad=0, bbox_to_anchor=(.5, .02))


def spherex_panel(ax, d, name, z):
    q = d.phot[d.phot.name.eq(name)]; passes = sorted(q.passid.unique()); shades = plt.cm.colors.LinearSegmentedColormap.from_list('aqua', ['#9be3d3', '#00b894', '#00574a'])
    colors = {}
    for i, p in enumerate(passes):
        g = IS.clip(q[q.passid.eq(p)]); lam = g.wavelength_um.to_numpy(); k = np.digitize(lam, np.geomspace(.74, 5.05, 60))
        t = pd.DataFrame(dict(k=k, lam=lam, f=g.flux_mjy.to_numpy(), w=1/g.flux_err_mjy.to_numpy()**2))
        b = t.groupby('k').apply(lambda s: pd.Series(dict(lam=s.lam.mean(), f=(s.f*s.w).sum()/s.w.sum())), include_groups=False)
        colors[p] = shades(i/max(len(passes)-1, 1)); ax.plot(b.lam/(1+z), 2.998*b.f/b.lam, lw=1.1, color=colors[p], label=f'{year(g.mjd.median()):.1f}')
    for label, rest in INFRARED.items():
        if .76 < rest*(1+z) < 4.9:
            ax.axvline(rest, color=GRID, lw=.8, zorder=0); ax.text(rest, 1.0, label, transform=ax.get_xaxis_transform(), fontsize=6, ha='center', va='bottom', color=MUTED)
    ax.set_xscale('log'); ax.set_xlabel('rest wavelength (µm)'); ax.set_ylabel('λF$_λ$ (10⁻¹² erg s⁻¹ cm⁻²)'); ax.set_ylim(bottom=0)
    ticks = [t for t in [.5, .7, 1, 1.5, 2, 3, 4] if .74/(1+z) < t < 5.05/(1+z)]; ax.set_xticks(ticks); ax.set_xticklabels([f'{t:g}' for t in ticks]); ax.minorticks_off()
    ax.legend(fontsize=6, title='SPHEREx pass', title_fontsize=6, loc='best', handlelength=1.2)
    ax.set_title('SPHEREx spectra', loc='left', fontsize=8, color=INK, pad=12)
    return colors


def nightly(q):
    q = q.assign(night=np.floor(q.mjd)); return q.groupby('night').agg(mjd=('mjd', 'mean'), value=('value', 'median')).reset_index()


def epoch_marks(ax, ep, greys, x0):
    early = []
    for e in ep.itertuples():
        t = year(e.mjd)
        if t < x0:
            early.append(f'{t:.0f}'); continue
        ax.axvline(t, color=INK if e.source == 'NGPS' else greys[e.epoch_id], lw=1.3 if e.source == 'NGPS' else 1, ls='-' if e.source == 'NGPS' else (0, (3, 2)), zorder=0)
    return early


def figure(d, name, tag=''):
    z = d.targets.z[name]; ep = d.epochs[d.epochs.name.eq(name)].sort_values('mjd')
    old = ep[ep.source.ne('NGPS')]; ramp = plt.cm.colors.LinearSegmentedColormap.from_list('plum', ['#dccdf2', '#8f6fd0', '#3a1d78'])
    greys = {e: ramp(i/max(len(old)-1, 1)) for i, e in enumerate(old.epoch_id)}
    fig = plt.figure(figsize=(7.3, 8.6)); gs = fig.add_gridspec(3, 3, height_ratios=[1.25, 1.75, 1.5], width_ratios=[1, 1, 1.5], hspace=.3, wspace=.28, left=.085, right=.985, top=.945, bottom=.055)
    head = fig.text(.085, .975, f'{name}', fontsize=11, weight='bold', color=INK, va='center')
    fig.canvas.draw(); x1 = head.get_window_extent().x1/fig.bbox.width
    fig.text(x1+.015, .975, f'z = {z:.3f}' + (f'   ·   {tag}' if tag else ''), fontsize=9, color=MUTED, va='center')
    image_panel(fig.add_subplot(gs[0, 0]), d, name); manifold_panel(fig.add_subplot(gs[0, 1]), d, name)
    pass_colors = spherex_panel(fig.add_subplot(gs[0, 2]), d, name, z)
    # optical light curve
    lc = gs[1, :].subgridspec(2, 1, height_ratios=[1.15, 1], hspace=.32); x0 = 2013.5; a = fig.add_subplot(lc[0]); o = d.optical[d.optical.name.eq(name)]
    for b, c in [('g', G), ('r', R)]:
        q = nightly(o[o.band.eq(b)])
        if len(q):
            a.plot(year(q.mjd), q.value, 'o', ms=1.8, color=c, alpha=.75, mew=0)
    a.invert_yaxis(); a.set_ylabel('ZTF (AB mag)'); a.set_xlim(x0, 2027.2); a.tick_params(labelbottom=False); a.grid(axis='y', color=GRID, lw=.5)
    early = epoch_marks(a, ep, greys, x0)
    a.legend(handles=[Line2D([], [], marker='o', ls='', ms=4, color=G, label='g'), Line2D([], [], marker='o', ls='', ms=4, color=R, label='r'),
                      Line2D([], [], color='#8f6fd0', ls=(0, (3, 2)), label='archival spectrum'), Line2D([], [], color=INK, lw=1.3, label='Palomar spectrum')],
             fontsize=6.5, ncol=4, loc='lower left', bbox_to_anchor=(0, 1.0), borderpad=0, columnspacing=1.2, handlelength=1.6)
    if early:
        a.text(.995, 1.03, 'earlier spectra: '+', '.join(early), transform=a.transAxes, ha='right', fontsize=6.5, color=MUTED)
    # infrared light curve
    c = fig.add_subplot(lc[1], sharex=a); w = d.wise[d.wise.name.eq(name) & d.wise.band.eq('W1')].sort_values('mjd')
    if len(w):
        w = w.assign(visit=(w.mjd.diff().fillna(0) > 30).cumsum()).groupby('visit').agg(mjd=('mjd', 'mean'), value=('value', 'median'))
        c.plot(year(w.mjd), w.value, 'o', ms=3.4, color=MUTED, mew=0)
    s = d.bands[d.bands.name.eq(name) & d.bands.w1_mag.notna()]
    for r in s.itertuples():
        c.errorbar(year(r.mjd), r.w1_mag-d.offset, 1.086*np.hypot(r.w1_err/r.w1, IS.SYS), fmt='D', ms=5, color=pass_colors.get(r.passid, AQUA), mec='w', mew=.6, ecolor=MUTED, elinewidth=.6)
    c.invert_yaxis(); c.set_ylabel('3.4 µm (Vega mag)'); c.set_xlabel('year'); c.grid(axis='y', color=GRID, lw=.5); epoch_marks(c, ep, greys, x0)
    c.legend(handles=[Line2D([], [], marker='o', ls='', ms=4, color=MUTED, label='NEOWISE W1'), Line2D([], [], marker='D', ls='', ms=4, color=AQUA, label='SPHEREx, on the W1 scale')],
             fontsize=6.5, ncol=2, loc='lower left', bbox_to_anchor=(0, 1.0), borderpad=0, columnspacing=1.2)
    # spectra
    b = fig.add_subplot(gs[2, :]); top = []; grid = np.arange(2000, 9600, 4.)
    for e in ep.itertuples():
        f = np.load(SPEC/'spectra'/f'{e.epoch_id}.npz'); good = f['good'].astype(bool) & np.isfinite(f['flux'])
        wave, flux = f['wave_rest'][good], f['flux'][good]*(1+z)
        scaled = e.source == 'NGPS' and np.isfinite(d.scale.get(e.epoch_id, np.nan))
        if scaled:
            flux = flux*10**d.scale[e.epoch_id]
        k = np.digitize(wave, grid); t = pd.DataFrame(dict(k=k, w=wave, f=flux)).groupby('k').agg(w=('w', 'mean'), f=('f', 'median'), n=('f', 'size')); t = t[t.n >= 2]
        if len(t) < 20:
            continue
        gap = np.flatnonzero(np.diff(t.w.to_numpy()) > 40)+1; ww, ff = np.insert(t.w.to_numpy(), gap, np.nan), np.insert(t.f.to_numpy(), gap, np.nan)
        palomar = e.source == 'NGPS'
        b.plot(ww, ff, lw=.9 if palomar else .7, color=INK if palomar else greys[e.epoch_id], zorder=3 if palomar else 2,
               label=f'{year(e.mjd):.1f}' + ('  Palomar' + ('' if scaled else ' (no slit-loss correction)') if palomar else ('' if e.source == 'SDSS' else f'  {e.source}')))
        inner = t[(t.w > np.percentile(t.w, 4)) & (t.w < np.percentile(t.w, 96))].f.rolling(2, min_periods=2).min(); top.append(inner.max())
    lo, hi = np.nanmin([np.load(SPEC/'spectra'/f'{e}.npz')['wave_rest'].min() for e in ep.epoch_id]), np.nanmax([np.load(SPEC/'spectra'/f'{e}.npz')['wave_rest'].max() for e in ep.epoch_id])
    b.set_xlim(max(lo, 2000), min(hi, 9500)); many = len(ep) > 6; b.set_ylim(0, (1.3 if many else 1.08)*np.nanmax(top))
    for label, rest in OPTICAL.items():
        if b.get_xlim()[0]+40 < rest < b.get_xlim()[1]-40:
            b.axvline(rest, color=GRID, lw=.8, zorder=0); b.text(rest, 1.0, label+' ' if label == 'Hβ' else (' '+label if label == '[O III]' else label), transform=b.get_xaxis_transform(), fontsize=6.5, ha={'Hβ': 'right', '[O III]': 'left'}.get(label, 'center'), va='bottom', color=MUTED)
    b.set_xlabel('rest wavelength (Å)'); b.set_ylabel('flux density (10⁻¹⁷ erg s⁻¹ cm⁻² Å⁻¹)')
    b.legend(fontsize=6.5, loc='upper right', ncol=int(np.ceil(len(ep)/3)) if many else 1, handlelength=1.2, columnspacing=1, title='spectra (SDSS unless noted)', title_fontsize=6.5)
    return fig


def main(names=None):
    OUT.mkdir(exist_ok=True); d = Data()
    for name in names or CHOSEN:
        fig = figure(d, name, CHOSEN.get(name, '')); fig.savefig(OUT/f'{name}.pdf', dpi=300); fig.savefig(OUT/f'{name}.png', dpi=200); plt.close(fig); print('wrote', name)


if __name__ == '__main__':
    main(sys.argv[1:] or None)
