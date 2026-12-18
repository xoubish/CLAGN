"""Builds one notebook per example-object figure (Figures 2 to 4)."""
FIGURES = [('02', 'P1823', 'fifteen spectra through a slow brightening'), ('03', 'P11530', 'a flare and its infrared echo'), ('04', 'P14388', 'broad lines that appear and then fade')]
TEMPLATE = r'''
import nbformat as nbf
nb = nbf.v4.new_notebook(); C = nb.cells
md = lambda s: C.append(nbf.v4.new_markdown_cell(s)); code = lambda s: C.append(nbf.v4.new_code_cell(s))
md("""# Figure NUM: OBJ, STORY

**What the figure shows.** All the data in hand for one Palomar quasar: the SDSS image with every aperture, the ZTF and 3.4 micron light curves with the spectrum dates marked, the SPHEREx spectra, and every archival and Palomar spectrum.

**Objects (decided 2026-12-18).** Three example objects, one figure each: P1823, P11530 and P14388, chosen to span the sample in redshift and behaviour. They are marked with stars in Figure 1.

The panels follow `object_figures.py`; this notebook arranges them. Edit the style block in the figure cell to change the look.""")
code("""from pathlib import Path
import sys, numpy as np, pandas as pd
ROOT = Path.cwd().resolve()
while not (ROOT/'data'/'master_list_scored.csv').exists(): ROOT = ROOT.parent
HERE = ROOT/'paper2_analysis'; OUT = HERE/'outputs'; FIG = ROOT/'paper/figures'; sys.path.insert(0, str(HERE))
import object_figures as OF
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from astropy.coordinates import SkyCoord
import astropy.units as u
d = OF.Data()
extra = d.slits[[k.upper() not in d.slits.index for k in d.slits.index]]; extra.index = extra.index.str.upper(); d.slits = pd.concat([d.slits, extra])   # some targets were typed in lower case at the telescope""")
md("## The figure")
code("""# ---- style: edit here ----
OBJECTS = ['OBJ']
IMAGE_FIELD = 14.                       # arcseconds across the image panel (the stored cutouts are 40)
SX_BINS = 34                            # SPHEREx wavelength bins per pass (log-spaced over 0.74-5.05 micron)
WIDTH, HEIGHT = 7.1, 4.7                # inches
X0, X1 = 2013.5, 2027.2                 # light-curve years
# --------------------------
INK, MUTED, GRID, G, R, AQUA = OF.INK, OF.MUTED, OF.GRID, OF.G, OF.R, OF.AQUA; year = OF.year

def image_panel(ax, name):
    # as object_figures.image_panel, with the field of view as a setting
    from matplotlib.patches import Circle, Rectangle
    path = next((q for a in d.objects.aliases[name].split(';') if (q := ROOT/'data/cutouts'/f'{a}_sdss.jpg').exists()), None)
    ax.set_xticks([]); ax.set_yticks([]); ax.set_title('SDSS image', loc='left', fontsize=7, color=INK); ax.set_anchor('N')
    for sp in ax.spines.values(): sp.set_visible(False)
    if path is None: ax.text(.5, .5, 'no image', ha='center', va='center', transform=ax.transAxes, color=MUTED); return []
    im = plt.imread(path); full = im.shape[0]; k = int(round(full*(1-IMAGE_FIELD/40.)/2)); im = im[k:full-k, k:full-k]; n = im.shape[0]; ax.imshow(im, origin='upper', interpolation='bicubic')
    bar = 2. if IMAGE_FIELD < 18 else 5.; ax.plot([.07*n, .07*n+bar/IMAGE_FIELD*n], [.93*n]*2, color='w', lw=1.5); ax.text(.07*n+bar/2/IMAGE_FIELD*n, .9*n, f'{bar:g}″', color='w', ha='center', va='bottom', fontsize=6.5)
    c = (n-1)/2; px = n/IMAGE_FIELD; side = 6.2*px; ax.add_patch(Rectangle((c-side/2, c-side/2), side, side, fill=False, ec=AQUA, lw=1.1, ls=(0, (4, 2))))
    handles = [Line2D([], [], color=AQUA, lw=1.1, ls=(0, (4, 2)), label='SPHEREx pixel 6.2″')]; ep = d.epochs[d.epochs.name.eq(name)]; fibres = []
    if ((ep.source == 'SDSS') & (ep.mjd < 55100)).any(): fibres.append((3., 'SDSS fibre 3″'))
    if ((ep.source == 'SDSS') & (ep.mjd >= 55100)).any(): fibres.append((2., 'BOSS / SDSS-V fibre 2″'))
    if (ep.source == 'DESI').any(): fibres.append((1.5, 'DESI fibre 1.5″'))
    for (diam, label), style in zip(fibres, ['-', (0, (1, 1.2)), (0, (3, 1, 1, 1))]):
        ax.add_patch(Circle((c, c), diam/2*px, fill=False, ec='#c9b3f5', lw=1, ls=style)); handles.append(Line2D([], [], color='#b79be8', lw=1, ls=style, label=label))
    key = next((k for a in d.objects.aliases[name].split(';') for k in (a, 'J'+a) if k in d.slits.index), None)
    if key is not None and np.isfinite(d.slits.slit_angle[key]):
        th = np.radians(d.slits.slit_angle[key]); u_ = np.array([-np.sin(th), -np.cos(th)]); v_ = np.array([u_[1], -u_[0]]); half = d.slits.slit_width[key]/2*px
        for sgn in (-1, 1):
            p0, p1 = np.array([c, c])+sgn*half*v_-2*n*u_, np.array([c, c])+sgn*half*v_+2*n*u_; ax.plot([p0[0], p1[0]], [p0[1], p1[1]], color='w', lw=.8, alpha=.9)
        handles.append(Line2D([], [], color=INK, lw=.8, label=f'Palomar slit {d.slits.slit_width[key]:.1f}″'))
    ax.set_xlim(-.5, n-.5); ax.set_ylim(n-.5, -.5); return handles

def spherex_panel(ax, name, z):
    # one binned spectrum per SPHEREx pass with its 1-sigma band; the W1 band is shaded because the light-curve diamonds are these spectra through W1
    q = d.phot[d.phot.name.eq(name)]; passes = sorted(q.passid.unique()); shades = plt.cm.colors.LinearSegmentedColormap.from_list('aqua', ['#9be3d3', '#00b894', '#00574a']); colors = {}; top = 0
    for i, p in enumerate(passes):
        g = OF.IS.clip(q[q.passid.eq(p)]); lam = g.wavelength_um.to_numpy(); w = 1/g.flux_err_mjy.to_numpy()**2
        tb = pd.DataFrame(dict(k=np.digitize(lam, np.geomspace(.74, 5.05, SX_BINS+1)), lam=lam, fw=g.flux_mjy.to_numpy()*w, w=w)).groupby('k').agg(lam=('lam', 'mean'), fw=('fw', 'sum'), w=('w', 'sum'), n=('w', 'size'))
        tb = tb.reindex(range(tb.index.min(), tb.index.max()+1))                      # empty bins stay empty, so the line breaks at gaps in coverage
        x = tb.lam/(1+z); y = 2.998*tb.fw/tb.w/tb.lam; e = 2.998/np.sqrt(tb.w)/tb.lam; colors[p] = shades(i/max(len(passes)-1, 1))
        ax.fill_between(x, y-e, y+e, color=colors[p], alpha=.22, lw=0); ax.plot(x, y, lw=1, color=colors[p], marker='o', ms=1.6, mew=0, label=f'{year(g.mjd.median()):.1f}'); top = max(top, np.nanpercentile(y, 97))
    ax.axvspan(2.8/(1+z), 3.9/(1+z), color='#efefef', lw=0, zorder=0); ax.text(3.3/(1+z), .03, 'W1', transform=ax.get_xaxis_transform(), ha='center', fontsize=5.5, color=MUTED)
    for label, rest in {'Hα': .6563, 'Paβ': 1.282, 'Paα': 1.875}.items():
        if .76 < rest*(1+z) < 4.9: ax.axvline(rest, color=GRID, lw=.8, zorder=0); ax.text(rest, 1.0, label, transform=ax.get_xaxis_transform(), fontsize=5.5, ha='center', va='bottom', color=MUTED)
    ax.set_xscale('log'); ax.set_xlim(.74/(1+z)*.97, 5.05/(1+z)*1.03); ax.set_ylim(0, 1.38*top); ax.set_xlabel('rest wavelength (µm)', labelpad=1); ax.set_ylabel('λF$_λ$ (10⁻¹² erg s⁻¹ cm⁻²)')
    ticks = [v for v in [.5, .7, 1, 1.5, 2, 3, 4] if .74/(1+z) < v < 5.05/(1+z)]; ax.set_xticks(ticks); ax.set_xticklabels([f'{v:g}' for v in ticks]); ax.minorticks_off()
    ax.legend(fontsize=5.3, loc='upper right', ncol=len(passes), handlelength=.8, columnspacing=.5, handletextpad=.25, borderpad=.1, borderaxespad=.2)
    ax.set_title('SPHEREx spectra', loc='left', fontsize=7, color=INK, pad=9); return colors

def light_curves(fig, cell, name, ep, greys, pass_colors, legend):
    lc = cell.subgridspec(2, 1, hspace=.12); a = fig.add_subplot(lc[0]); o = d.optical[d.optical.name.eq(name)]
    for b, col in [('g', G), ('r', R)]:
        q = OF.nightly(o[o.band.eq(b)])
        if len(q): a.plot(year(q.mjd), q.value, 'o', ms=1.6, color=col, alpha=.75, mew=0)
    a.invert_yaxis(); a.set_ylabel('ZTF (AB)'); a.set_xlim(X0, X1); a.set_xticks(range(2014, 2027, 2)); a.tick_params(labelbottom=False); a.grid(axis='y', color=GRID, lw=.5)
    early = OF.epoch_marks(a, ep, greys, X0)
    if early: a.text(.995, 1.03, 'earlier spectra: '+', '.join(sorted(set(early))), transform=a.transAxes, ha='right', fontsize=5.5, color=MUTED)
    c = fig.add_subplot(lc[1], sharex=a); w = d.wise[d.wise.name.eq(name) & d.wise.band.eq('W1')].sort_values('mjd')
    if len(w):
        w = w.assign(visit=(w.mjd.diff().fillna(0) > 30).cumsum()).groupby('visit').agg(mjd=('mjd', 'mean'), value=('value', 'median')); c.plot(year(w.mjd), w.value, 'o', ms=3, color=MUTED, mew=0)
    for r in d.bands[d.bands.name.eq(name) & d.bands.w1_mag.notna()].itertuples():
        c.errorbar(year(r.mjd), r.w1_mag-d.offset, 1.086*np.hypot(r.w1_err/r.w1, OF.IS.SYS), fmt='D', ms=4.5, color=pass_colors.get(r.passid, AQUA), mec='w', mew=.6, ecolor=MUTED, elinewidth=.6)
    c.invert_yaxis(); c.set_ylabel('3.4 µm (Vega)'); c.set_xlabel('year', labelpad=1); c.grid(axis='y', color=GRID, lw=.5); OF.epoch_marks(c, ep, greys, X0)
    if legend:
        fig.legend(handles=[Line2D([], [], marker='o', ls='', ms=3.5, color=G, label='ZTF g'), Line2D([], [], marker='o', ls='', ms=3.5, color=R, label='ZTF r'), Line2D([], [], marker='o', ls='', ms=3.5, color=MUTED, label='WISE W1'),
                          Line2D([], [], marker='D', ls='', ms=3.5, color=AQUA, label='SPHEREx as W1'), Line2D([], [], color='#8f6fd0', ls=(0, (3, 2)), label='archive spectrum'), Line2D([], [], color=INK, lw=1.3, label='Palomar spectrum')],
                 fontsize=6, ncol=6, loc='upper right', bbox_to_anchor=(.995, .998), borderpad=0, columnspacing=1, handlelength=1.5, handletextpad=.3)

def spectra_panel(b, name, z, ep, greys):
    top = []; grid = np.arange(2000, 9600, 4.)
    for e in ep.itertuples():
        f = np.load(OF.SPEC/'spectra'/f'{e.epoch_id}.npz'); good = f['good'].astype(bool) & np.isfinite(f['flux']); wave, flux = f['wave_rest'][good], f['flux'][good]*(1+z)
        palomar = e.source == 'NGPS'; scaled = palomar and np.isfinite(d.scale.get(e.epoch_id, np.nan))
        if scaled: flux = flux*10**d.scale[e.epoch_id]
        t = pd.DataFrame(dict(k=np.digitize(wave, grid), w=wave, f=flux)).groupby('k').agg(w=('w', 'mean'), f=('f', 'median'), n=('f', 'size')); t = t[t.n >= 2]
        if len(t) < 20: continue
        gap = np.flatnonzero(np.diff(t.w.to_numpy()) > 40)+1; ww, ff = np.insert(t.w.to_numpy(), gap, np.nan), np.insert(t.f.to_numpy(), gap, np.nan)
        b.plot(ww, ff, lw=.9 if palomar else .6, color=INK if palomar else greys[e.epoch_id], zorder=3 if palomar else 2,
               label=f'{year(e.mjd):.1f}' + ('  Palomar' if palomar else ('' if e.source == 'SDSS' else f'  {e.source}')))
        top.append(t[(t.w > np.percentile(t.w, 4)) & (t.w < np.percentile(t.w, 96))].f.rolling(2, min_periods=2).min().max())
    ends = [np.load(OF.SPEC/'spectra'/f'{e}.npz')['wave_rest'] for e in ep.epoch_id]; b.set_xlim(max(min(x.min() for x in ends), 2000), min(max(x.max() for x in ends), 9500))
    many = len(ep) > 6; b.set_ylim(0, (1.45 if many else 1.08)*np.nanmax(top))
    for label, rest in OF.OPTICAL.items():
        if b.get_xlim()[0]+40 < rest < b.get_xlim()[1]-40:
            b.axvline(rest, color=GRID, lw=.8, zorder=0); b.text(rest, 1.0, label+' ' if label == 'Hβ' else (' '+label if label == '[O III]' else label), transform=b.get_xaxis_transform(), fontsize=6, ha={'Hβ': 'right', '[O III]': 'left'}.get(label, 'center'), va='bottom', color=MUTED)
    b.set_xlabel('rest wavelength (Å)', labelpad=1); b.set_ylabel('flux density\\n(10⁻¹⁷ erg s⁻¹ cm⁻² Å⁻¹)')
    b.legend(fontsize=5.8, loc='upper right', ncol=int(np.ceil(len(ep)/3)) if many else 1, handlelength=1.1, columnspacing=.9, labelspacing=.25, title='spectra (SDSS unless noted)', title_fontsize=5.8)

plt.rcParams.update({'font.size': 7, 'axes.labelsize': 7, 'xtick.labelsize': 6.5, 'ytick.labelsize': 6.5})
fig = plt.figure(figsize=(WIDTH, HEIGHT)); outer = fig.add_gridspec(len(OBJECTS), 1, left=.095, right=.99, top=.885, bottom=.085, hspace=.2)
for k, name in enumerate(OBJECTS):
    z = d.targets.z[name]; ep = d.epochs[d.epochs.name.eq(name)].sort_values('mjd'); old = ep[ep.source.ne('NGPS')]
    ramp = plt.cm.colors.LinearSegmentedColormap.from_list('plum', ['#dccdf2', '#8f6fd0', '#3a1d78']); greys = {e: ramp(i/max(len(old)-1, 1)) for i, e in enumerate(old.epoch_id)}
    blk = outer[k].subgridspec(2, 1, height_ratios=[1, 1.15], hspace=.36); top = blk[0].subgridspec(1, 3, width_ratios=[1.0, 3.0, 1.8], wspace=.3)
    a = fig.add_subplot(top[0]); h = image_panel(a, name)
    if k == 0 and h: a.legend(handles=h, fontsize=5, loc='upper left', bbox_to_anchor=(-.04, -.03), borderpad=0, handlelength=1.6, labelspacing=.2)
    y = a.get_position().y1; head = fig.text(.095, y+.055, name, fontsize=9.5, weight='bold', color=INK); fig.canvas.draw(); fig.text(head.get_window_extent().x1/fig.bbox.width+.01, y+.055, f'z = {z:.3f}', fontsize=8, color=MUTED)
    colors = spherex_panel(fig.add_subplot(top[2]), name, z)
    light_curves(fig, top[1], name, ep, greys, colors, legend=(k == 0))
    spectra_panel(fig.add_subplot(blk[1]), name, z, ep, greys)
fig.savefig(FIG/'figNUM_object_OBJ.pdf', dpi=300); fig.savefig(FIG/'figNUM_object_OBJ.png', dpi=200)
from IPython.display import Image; Image(str(FIG/'figNUM_object_OBJ.png'), width=800)""")

nbf.write(nb, 'figNUM_object_OBJ.ipynb')
'''
for num, obj, story in FIGURES:
    exec(TEMPLATE.replace('NUM', num).replace('OBJ', obj).replace('STORY', story))
