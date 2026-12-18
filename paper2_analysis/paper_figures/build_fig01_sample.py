import nbformat as nbf
nb = nbf.v4.new_notebook(); C = nb.cells
md = lambda s: C.append(nbf.v4.new_markdown_cell(s)); code = lambda s: C.append(nbf.v4.new_code_cell(s))
md("""# Figure 1: the sample

**What the figure shows.** Where the Palomar quasars and the literature changing-look objects sit on the two-band WISE light-curve map, how the Palomar quasars compare with the reference sample in redshift and luminosity, and which broad lines each one has.

**Sample rule (decided 2026-12-16, upper limit added 2026-12-18).** Quasars at redshift 0.1 to 0.8, the range of the reference sample. This removes the nearby fillers, the standard star, the two nearby galaxies and the one quasar at redshift 0.9.

The first cells build the sample table, the last cell draws the figure. Edit the style block in the last cell to change the look.""")
code("""from pathlib import Path
import numpy as np, pandas as pd, matplotlib.pyplot as plt, matplotlib as mpl, matplotlib.patheffects as pe
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.cosmology import Planck18
ROOT = Path.cwd().resolve()
while not (ROOT/'data'/'master_list_scored.csv').exists(): ROOT = ROOT.parent
OUT = ROOT/'paper2_analysis/outputs'; FIG = ROOT/'paper/figures'""")
md("## 1. The Palomar quasars")
code("""objects = pd.read_csv(OUT/'objects.csv')
s = objects[(objects.population == 'AGN sample') & objects.z.between(0.1, 0.8)].copy()
s = s[['name', 'aliases', 'ra', 'dec', 'z', 'region', 'umap_x', 'umap_y', 'n_NGPS', 'n_archive']].reset_index(drop=True)
print(len(s), 'quasars, redshift', round(s.z.min(), 2), 'to', round(s.z.max(), 2))""")
md("""## 2. Positions on the published W1 map (used for target selection)

These are kept in the sample table because the targets were chosen on this map. The figure itself uses the new two-band map (section 4).

The object table matched by name and missed six objects listed under another name. Matching by sky position to the scored pool recovers them. CLAGN_0045 was never in the pool, so it was projected with the saved model of Hemmati et al. (2026) from its unWISE light curve (`scripts/15c_project_expanded_pool.py`, batch `wise_paper_clagn0045`).""")
code("""pool = pd.read_csv(ROOT/'data/master_list_scored.csv', low_memory=False).dropna(subset=['umap_x'])
i, sep, _ = SkyCoord(s.ra.values*u.deg, s.dec.values*u.deg).match_to_catalog_sky(SkyCoord(pool.ra.values*u.deg, pool.dec.values*u.deg))
ok = sep.arcsec < 2; hit = pool.iloc[i].reset_index(drop=True)
for c in ['umap_x', 'umap_y']: s[c] = np.where(ok, hit[c], s[c])
s['r_mag'] = np.where(ok, hit.r_mag, np.nan)
s['in_zeltyn'] = np.where(ok, hit.in_region_zeltyn, np.nan); s['in_literature'] = np.where(ok, hit.in_region_clagn, np.nan)
new = pd.read_csv(ROOT/'data/reselection_2026-09-20/wise_paper_clagn0045/projected.csv').set_index('name')
s.loc[s.name.eq('CLAGN_0045'), ['umap_x', 'umap_y']] = new.loc['CLAGN_0045', ['umap_x', 'umap_y']].values
# Region of the two objects outside the pool: Zeltyn membership is recorded in the object table,
# and the projected object takes the majority flag of its 10 nearest pool neighbours.
s.loc[s.region.eq('Zeltyn') & s.in_zeltyn.isna(), ['in_zeltyn', 'in_literature']] = [1, 0]
for k in s.index[s.in_zeltyn.isna()]:
    near = pool.iloc[np.argsort(np.hypot(pool.umap_x-s.umap_x[k], pool.umap_y-s.umap_y[k]))[:10]]
    s.loc[k, ['in_zeltyn', 'in_literature']] = [round(near.in_region_zeltyn.mean()), round(near.in_region_clagn.mean())]
s['where'] = np.where(s.in_zeltyn.eq(1) | s.in_literature.eq(1), 'Known changing-look regions', 'Elsewhere')
print('with a position:', s.umap_x.notna().sum()); print(s['where'].value_counts().to_string())""")
md("""## 3. Luminosity and line coverage

Luminosity is the absolute r magnitude from the SDSS point-source magnitude and the redshift, with no K-correction, computed the same way for both samples. The two objects outside the pool use their median ZTF r magnitude.""")
code("""phot = pd.read_csv(OUT/'photometry.csv', low_memory=False)
ztf_r = phot[phot.band.eq('r') & phot.stream.eq('ZTF survey')].groupby('name').value.median()
s['r_mag'] = s.r_mag.fillna(s.name.map(ztf_r))
s['M_r'] = s.r_mag - Planck18.distmod(s.z.values).value

lines = pd.read_csv(OUT/'line_indices.csv'); lines = lines[lines.variant.eq('nominal') & lines.valid]
lines['palomar'] = lines.source.eq('NGPS')
for line in ['Ha', 'Hb', 'MgII']:
    g = lines[lines.line.eq(line)]
    now = set(g[g.palomar].name); before = set(g[~g.palomar].name)
    s[line+'_palomar'] = s.name.isin(now); s[line+'_both'] = s.name.isin(now & before)
s.to_csv(OUT/'paper_sample.csv', index=False)
print(s[[c for c in s if c.endswith('_palomar') or c.endswith('_both')]].sum().to_string())
print('archival spectrum:', (s.n_archive > 0).sum(), '| missing magnitude:', s.M_r.isna().sum())""")
md("""## 4. The reference sample, the new map and the literature objects

**Reference sample (decided 2026-12-17).** DR16 quasars with a DESI DR1 spectrum that pass the direct Hβ and [O III] cuts (`sdss_desi_pairs.py`, `sdss_desi_tail.py`). All public.

**Map (decided 2026-12-17).** unWISE W1 and W2 light curves of 18,453 objects, compared with one time-warp for both bands, laid out by UMAP in three dimensions (30 neighbours, minimum distance 0.25; `manifold_two_band_v2.py`, `manifold_two_band_final.py`). Each band is resampled around its own mean level (corrected 2026-12-18: the earlier recipe let the curve sag toward zero in the 2011-2013 WISE gap). The axes are arbitrary; panels (a) and (b) are two views of the same cloud.

**Literature objects.** The compilation in `data/literature_clagn_20261216.csv` (Camus & Panda 2026 plus earlier lists), with the published direction of the change.""")
code("""G = ROOT/'data/manifold_grid_full_dep2_20261218'
m = pd.read_csv(G/'embedding_3d_s3.csv')                                   # name, x, y, z for every object on the map
lit = pd.read_csv(ROOT/'data/literature_clagn_20261216.csv')
lit['key'] = np.where(lit.pool_name.isin(set(m.name)), lit.pool_name, lit.name)
m['direction'] = m.name.map(lit.drop_duplicates('key').set_index('key').direction)
# Palomar objects carry their pool name (matched by position) or their own name
pool_all = pd.read_csv(ROOT/'data/master_list_scored.csv', low_memory=False); pool_all = pool_all[pool_all.source_catalog.eq('DR16_QSO') & pool_all.poolid.notna()]
i, sep, _ = SkyCoord(s.ra.values*u.deg, s.dec.values*u.deg).match_to_catalog_sky(SkyCoord(pool_all.ra.values*u.deg, pool_all.dec.values*u.deg))
s['map_name'] = np.where(sep.arcsec < 2, 'P' + pool_all.poolid.values[i].astype(int).astype(str), s.name)
pal = s.merge(m[['name', 'x', 'y', 'z']].rename(columns={'name': 'map_name', 'x': 'm1', 'y': 'm2', 'z': 'm3'}), on='map_name', how='left')
print('Palomar quasars on the map:', pal.m1.notna().sum(), 'of', len(pal), '| missing:', pal.name[pal.m1.isna()].tolist())
print('literature objects on the map:', m.direction.value_counts().to_dict())

ref = pd.read_csv(OUT/'sdss_desi_20261217/sample.csv')
cache = OUT/'sdss_desi_20261217/sample_psfmag.csv'
if not cache.exists():                                                       # SDSS point-source r magnitude, from SkyServer by spectrum id (network, once)
    import io, sys, requests; sys.path.insert(0, str(ROOT/'paper2_analysis')); import sdss_desi_pairs as P
    ids = [P.sid(r.plate, r.sdss_mjd, r.fiber, 26 if r.plate < 3510 else 1302) for r in ref.itertuples()]; ids = [str(i+(1 << 64) if i < 0 else i) for i in ids]; got = []
    for k in range(0, len(ids), 150):
        q = 'SELECT s.specobjid, p.psfMag_r FROM SpecObjAll s JOIN PhotoObjAll p ON p.objid = s.bestobjid WHERE s.specobjid IN (' + ','.join(ids[k:k+150]) + ')'
        got.append(pd.read_csv(io.StringIO(requests.get('https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch', params={'cmd': q, 'format': 'csv'}, timeout=120).text), comment='#', dtype={'specobjid': str}))
    mag = pd.concat(got).drop_duplicates('specobjid').set_index('specobjid').psfMag_r
    pd.DataFrame({'name': ref.name, 'psfmag_r': [mag.get(i, np.nan) for i in ids]}).to_csv(cache, index=False)
ref = ref.merge(pd.read_csv(cache), on='name'); ref = ref[ref.psfmag_r.between(10, 25)]
ref['z'] = ref.Z_DR16Q; ref['M_r'] = ref.psfmag_r - Planck18.distmod(ref.z.values).value
print(len(ref), 'reference quasars, redshift', ref.z.quantile([.02, .98]).round(2).values)""")
md("## 5. The figure")
code("""# ---- style: edit here ----
C_ON, C_OFF, C_OTHER = '#0072B2', '#D55E00', '#7fbfa6'      # literature turn-on, turn-off, other or unspecified
GREY_MAP, GREY_REF = '#dcdcdc', '#9a9a9a'
PAL = dict(s=20, facecolor='#F0E442', edgecolor='k', linewidths=.6, zorder=4)   # Palomar quasars
EXAMPLES = ['P1823', 'P11530', 'P14388']          # the objects of Figures 2 to 4, marked with stars
LABEL_SHIFT = {}     # label offsets in points where the default (5, 5) collides
STAR = dict(marker='*', s=150, facecolor='#F0E442', edgecolor='k', linewidths=.8, zorder=6)
LINE_ROWS = [('MgII', 'Mg II'), ('Hb', r'H$\\beta$'), ('Ha', r'H$\\alpha$')]
VIEWS = [('x', 'y', 'm1', 'm2', '(a)'), ('x', 'z', 'm1', 'm3', '(b)')]              # two views of the 3-D map
mpl.rcParams.update({'font.size': 9, 'axes.linewidth': .7, 'xtick.direction': 'in', 'ytick.direction': 'in',
                     'xtick.top': True, 'ytick.right': True, 'pdf.fonttype': 42})
# --------------------------

fig = plt.figure(figsize=(7.1, 6.3))
top = fig.add_gridspec(1, 2, left=.02, right=.985, bottom=.47, top=.985, wspace=.04)
low = fig.add_gridspec(2, 1, left=.30, right=.80, bottom=.07, top=.43, height_ratios=[2.4, 1], hspace=0)
for k, (cx, cy, px, py, tag) in enumerate(VIEWS):
    a = fig.add_subplot(top[0, k])
    a.scatter(m[cx], m[cy], s=1, color=GREY_MAP, linewidths=0, rasterized=True)
    for d, col in [('other', C_OTHER), ('off', C_OFF), ('on', C_ON)]:
        g = m[m.direction.eq(d)]; a.scatter(g[cx], g[cy], s=3.5, color=col, linewidths=0, alpha=.8, rasterized=True)
    a.scatter(pal[px], pal[py], **PAL)
    for r in pal[pal.name.isin(EXAMPLES)].itertuples():
        a.scatter(getattr(r, px), getattr(r, py), **STAR)
        a.annotate(r.name, (getattr(r, px), getattr(r, py)), xytext=LABEL_SHIFT.get((tag, r.name), (5, 5)), textcoords='offset points', fontsize=6, zorder=7, path_effects=[pe.withStroke(linewidth=2, foreground='w')])
    a.set_xticks([]); a.set_yticks([]); a.text(.03, .96, tag, transform=a.transAxes, va='top')
    if k == 0:
        n = m.direction.value_counts()
        for lab, kw in [(f'Palomar quasars ({pal.m1.notna().sum()})', PAL), ('Examples in Figs. 2-4', dict(STAR, s=60)), (f"Literature turn-on ({n['on']})", dict(s=10, color=C_ON)), (f"Literature turn-off ({n['off']})", dict(s=10, color=C_OFF)),
                        (f"Literature, other ({n['other']})", dict(s=10, color=C_OTHER)), (f'All quasars on the map ({len(m):,})', dict(s=10, color=GREY_MAP))]:
            a.scatter([], [], label=lab, **{q: v for q, v in kw.items() if q != 'zorder'})
        a.legend(fontsize=6.5, frameon=False, loc='lower left', handletextpad=.2, borderaxespad=.2)

b = fig.add_subplot(low[0]); c = fig.add_subplot(low[1], sharex=b)
b.scatter(ref.z, ref.M_r, s=1.5, color=GREY_REF, linewidths=0, rasterized=True, label=f'Reference sample ({len(ref):,})')
b.scatter(s.z, s.M_r, **PAL); e = s[s.name.isin(EXAMPLES)]; b.scatter(e.z, e.M_r, **STAR); b.invert_yaxis(); b.set_ylabel(r'$M_r$ (no K-correction)'); b.tick_params(labelbottom=False)
b.legend(fontsize=6.5, frameon=False, loc='lower right', markerscale=3, handletextpad=.2); b.text(.03, .94, '(c)', transform=b.transAxes, va='top')
for row, (line, label) in enumerate(LINE_ROWS):
    both = s[s[line+'_both']]; only = s[s[line+'_palomar'] & ~s[line+'_both']]
    c.scatter(both.z, np.full(len(both), row), marker='|', s=90, color='k', linewidths=1)
    c.scatter(only.z, np.full(len(only), row), marker='|', s=90, color='#bbbbbb', linewidths=1)
    c.text(.985, row, f'{len(both)}', transform=c.get_yaxis_transform(), va='center', ha='right', fontsize=7)
c.set_yticks(range(3)); c.set_yticklabels([l for _, l in LINE_ROWS]); c.set_ylim(-.6, 2.6)
c.set_xlabel('Redshift'); c.set_xlim(0.05, 0.85); c.tick_params(axis='y', length=0); c.text(.03, .1, '(d)', transform=c.transAxes, va='bottom')

fig.savefig(FIG/'fig01_sample.pdf', dpi=300); fig.savefig(FIG/'fig01_sample.png', dpi=200)
print('Panels (a), (b): two views of the 3-D map; axes are arbitrary. Panel (d): black ticks = line measured at Palomar and in an archival spectrum (number at right); grey = Palomar only.')""")
nbf.write(nb, 'fig01_sample.ipynb')
