"""What SPHEREx adds to each Palomar object's history.

From the per-exposure photometry of spherex_euclid.py:
  passes     - group exposures into survey passes (about six months apart)
  bands      - per pass: synthetic W1/W2 (to extend the WISE light curve), rest-frame
               1 um and 2.2 um continuum, observed 0.80-0.95 um flux (overlaps NGPS)
  lines      - per pass: broad-line fluxes (H-alpha, Pa-alpha, Pa-beta, He I 1.083) from a
               local fit that accounts for the SPHEREx channel width
  changes    - pass-to-pass changes with significance, and the WISE-to-SPHEREx change

Run:  python infrared_story.py [atlas]      Outputs: outputs/spherex_euclid_20261213/
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE/'outputs/spherex_euclid_20261213'
C = 2.99792458e5
LINES = dict(Ha=.65646, HeI=1.0833, Pab=1.28216, Paa=1.87561)
W1_ZP, W2_ZP = 309.54e3, 171.787e3          # mJy, Vega
BROAD_FWHM = 4000.                           # km/s, assumed intrinsic width of the blend
SYS = .03                                    # fractional calibration floor per pass


def load(path=None):
    d = pd.read_csv(path or OUT/'spherex_photometry.csv')
    d = d[(d.psf_fraction > .9) & np.isfinite(d.flux_mjy) & (d.flux_err_mjy > 0)].copy()
    d['passid'] = -1
    for n, g in d.groupby('name'):
        g = g.sort_values('mjd')
        d.loc[g.index, 'passid'] = (g.mjd.diff() > 40).cumsum().to_numpy()
    return d


def clip(g, width=.12, nsig=5):
    """Drop single exposures far from the running median of their spectral neighbours."""
    g = g.sort_values('wavelength_um')
    w, f, e = g.wavelength_um.to_numpy(), g.flux_mjy.to_numpy(), g.flux_err_mjy.to_numpy()
    keep = np.ones(len(g), bool)
    for i in range(len(g)):
        k = (abs(np.log(w/w[i])) < width) & (np.arange(len(g)) != i)
        if k.sum() >= 4:
            med = np.median(f[k])
            sc = max(1.4826*np.median(abs(f[k]-med)), e[i])
            keep[i] = abs(f[i]-med) < nsig*sc+.5*abs(med)        # generous: emission lines must survive
    return g[keep]


def band(g, lo, hi, minimum=3):
    k = g[(g.wavelength_um > lo) & (g.wavelength_um < hi)]
    if len(k) < minimum:
        return np.nan, np.nan, len(k)
    med = k.flux_mjy.median()                                    # drop single bad exposures before averaging
    mad = max(1.4826*(k.flux_mjy-med).abs().median(), k.flux_err_mjy.median())
    k = k[(k.flux_mjy-med).abs() < 4*mad]
    w = 1/k.flux_err_mjy**2
    mean = (w*k.flux_mjy).sum()/w.sum()
    scatter = 1.4826*np.median(abs(k.flux_mjy-np.median(k.flux_mjy)))/np.sqrt(len(k))
    return mean, max(1/np.sqrt(w.sum()), scatter), len(k)


def line_fit(g, rest, z, half=.16):
    """Linear continuum + one broadened line on the irregular SPHEREx samples; flux in 1e-15 erg/s/cm2."""
    l0 = rest*(1+z)
    k = g[abs(g.wavelength_um/l0-1) < half]
    if len(k) < 8 or (k.wavelength_um < l0).sum() < 3 or (k.wavelength_um > l0).sum() < 3:
        return None
    lam, f, e = k.wavelength_um.to_numpy(), k.flux_mjy.to_numpy(), k.flux_err_mjy.to_numpy()
    sig = np.hypot(l0*BROAD_FWHM/C/2.355, 2*k.wavelength_half_width_um.to_numpy()/2.355)
    prof = np.exp(-.5*((lam-l0)/sig)**2)*(l0*BROAD_FWHM/C/2.355)/sig      # peak dilution by the channel
    if prof.max() < .3:
        return None
    A = np.column_stack([np.ones(len(k)), lam/l0-1, prof])
    e = np.hypot(e, SYS*abs(f))
    cov = np.linalg.inv((A/e[:, None]).T@(A/e[:, None]))
    b = cov@(A/e[:, None]).T@(f/e)
    chi = (((f-A@b)/e)**2).sum()/max(len(k)-3, 1)
    cov = cov*max(chi, 1)
    sig0 = l0*BROAD_FWHM/C/2.355                                    # intrinsic sigma, um
    to_flux = 1e-26*np.sqrt(2*np.pi)*sig0*C*1e9/(l0**2)/1e-15       # mJy peak -> 1e-15 erg/s/cm2  (c in um/s = C*1e9)
    return dict(flux=b[2]*to_flux, flux_err=np.sqrt(cov[2, 2])*to_flux, cont_mjy=b[0], cont_err=np.sqrt(cov[0, 0]),
                ew_rest_A=b[2]*np.sqrt(2*np.pi)*sig0/b[0]*1e4/(1+z) if b[0] > 0 else np.nan, n=len(k), chi2=chi)


def measure(d, targets):
    z = targets.set_index('name').z
    bands, lines = [], []
    for (name, p), g in d.groupby(['name', 'passid']):
        g = clip(g)
        zz = z[name]
        row = dict(name=name, passid=p, mjd=g.mjd.median(), collection=g.collection.mode().iloc[0], exposures=len(g))
        for key, lo, hi in [('w1', 3.0, 3.8), ('w2', 4.1, 5.0), ('ngps', .80, .95), ('rest1um', .95*(1+zz), 1.05*(1+zz)),
                            ('rest2um', 2.0*(1+zz), 2.4*(1+zz)), ('blue', .75, .80), ('j', 1.15, 1.35), ('k', 2.0, 2.3)]:
            row[key], row[key+'_err'], row[key+'_n'] = band(g, lo, hi)
        row['w1_mag'] = -2.5*np.log10(row['w1']/W1_ZP) if row['w1'] > 0 else np.nan
        row['w2_mag'] = -2.5*np.log10(row['w2']/W2_ZP) if row['w2'] > 0 else np.nan
        bands.append(row)
        for key, rest in LINES.items():
            if not .76 < rest*(1+zz) < 4.9:
                continue
            m = line_fit(g, rest, zz)
            if m:
                lines.append(dict(name=name, passid=p, mjd=row['mjd'], line=key, **m))
    b, l = pd.DataFrame(bands), pd.DataFrame(lines)
    b.to_csv(OUT/'spherex_bands.csv', index=False)
    l.to_csv(OUT/'spherex_lines.csv', index=False)
    return b, l


def changes(b, l):
    """First-to-last pass change per object, in dex, with significance."""
    rows = []
    for name, g in b.groupby('name'):
        g = g.sort_values('mjd')
        if len(g) < 2:
            continue
        a, c = g.iloc[0], g.iloc[-1]
        row = dict(name=name, passes=len(g), mjd_first=a.mjd, mjd_last=c.mjd)
        for key in ['w1', 'w2', 'rest1um', 'rest2um', 'ngps']:
            if a[key] > 0 and c[key] > 0:
                row[key] = np.log10(c[key]/a[key])
                row[key+'_err'] = np.sqrt((a[key+'_err']/a[key])**2+(c[key+'_err']/c[key])**2+2*SYS**2)/np.log(10)
        for key in l.line.unique() if len(l) else []:
            q = l[(l.name == name) & (l.line == key)].sort_values('mjd')
            if len(q) >= 2:
                x, y = q.iloc[0], q.iloc[-1]
                row[key+'_first'], row[key+'_last'] = x.flux, y.flux
                row[key+'_diff_sigma'] = (y.flux-x.flux)/np.hypot(x.flux_err, y.flux_err)
        rows.append(row)
    c = pd.DataFrame(rows)
    c.to_csv(OUT/'spherex_changes.csv', index=False)
    return c


# ----------------------------------------------------------------------------- histories

def wise_history():
    """NEOWISE W1/W2 visits (Vega mag) for the sample, from the workspace photometry table."""
    p = pd.read_csv(HERE/'outputs/photometry.csv', low_memory=False)
    return p[p.band.isin(['W1', 'W2']) & p.units.astype(str).str.contains('Vega')][['name', 'band', 'mjd', 'value', 'error']]


def optical_history():
    """ZTF g/r light curves: the workspace table plus the alert and forced photometry that reaches late 2026."""
    a = pd.read_csv(HERE/'outputs/photometry.csv', low_memory=False)
    a = a[a.band.isin(['g', 'r'])][['name', 'band', 'mjd', 'value']]
    n = pd.read_csv(HERE/'outputs/flux_scale_20261213/nightly_photometry.csv')[['name', 'band', 'mjd', 'value']]
    return pd.concat([a, n]).drop_duplicates(['name', 'band', 'mjd'])


def states(b, wise=None, offset=0.):
    """Where each object is in late 2026 relative to its own WISE history.

    recent   : SPHEREx W1 (last pass) minus the last year of NEOWISE, mag (negative = brighter)
    trend    : slope across the SPHEREx passes, mag/yr
    position : 0 = at its WISE-era brightest, 1 = at its faintest (can fall outside 0..1)
    before   : NEOWISE change over its final four years, mag (the direction it was heading)
    """
    wise = wise_history() if wise is None else wise
    rows = []
    for name, g in b[np.isfinite(b.w1_mag)].groupby('name'):
        g = g.sort_values('mjd')
        w = wise[(wise.name == name) & (wise.band == 'W1')].sort_values('mjd')
        row = dict(name=name, passes=len(g), sx_first=g.w1_mag.iloc[0]-offset, sx_last=g.w1_mag.iloc[-1]-offset, mjd_last=g.mjd.iloc[-1])
        e = 2.5/np.log(10)*np.hypot(g.w1_err/g.w1, SYS)
        row['sx_err'] = float(e.iloc[-1])
        if len(g) >= 2:
            t = (g.mjd-g.mjd.mean())/365.25
            wgt = 1/e**2
            row['trend'] = float((wgt*t*(g.w1_mag-np.average(g.w1_mag, weights=wgt))).sum()/(wgt*t*t).sum())
            row['trend_err'] = float(1/np.sqrt((wgt*t*t).sum()))
        if len(w) >= 6:
            last = w[w.mjd > w.mjd.max()-400].value
            row.update(wise_last=last.median(), wise_last_err=max(last.std()/np.sqrt(len(last)) if len(last) > 1 else .03, .02),
                       wise_bright=w.value.quantile(.05), wise_faint=w.value.quantile(.95),
                       before=last.median()-w[(w.mjd > w.mjd.max()-1900) & (w.mjd < w.mjd.max()-1400)].value.median())
            row['recent'] = row['sx_last']-row['wise_last']
            row['recent_err'] = float(np.hypot(row['sx_err'], row['wise_last_err']))
            span = row['wise_faint']-row['wise_bright']
            row['position'] = (row['sx_last']-row['wise_bright'])/span if span > .05 else np.nan
        rows.append(row)
    s = pd.DataFrame(rows)

    def label(r):
        rec = r.get('recent', np.nan)/r.get('recent_err', np.nan)
        tr = r.get('trend', np.nan)/r.get('trend_err', np.nan)
        up = (rec < -3 and r.recent < -.15) or (tr < -3 and r.trend < -.10)
        down = (rec > 3 and r.recent > .15) or (tr > 3 and r.trend > .10)
        if up and down:
            return 'turning over'
        if up:
            return 'rising after a fade' if r.get('before', 0) > .15 else 'rising'
        if down:
            return 'fading after a rise' if r.get('before', 0) < -.15 else 'fading'
        return 'steady'
    s['state'] = s.apply(label, axis=1)
    s.to_csv(OUT/'infrared_states.csv', index=False)
    return s


def story(name, d, b, wise, epochs, optical, z, ax=None):
    """Two panels for one object: light curves with spectral epochs, and the SPHEREx spectrum per pass."""
    import matplotlib.pyplot as plt
    from astropy.time import Time
    yr = lambda m: Time(np.asarray(m, float), format='mjd').decimalyear
    if ax is None:
        _, ax = plt.subplots(1, 2, figsize=(13, 3.6), gridspec_kw=dict(width_ratios=[1.5, 1]))
    a = ax[0]
    o = optical[(optical.name == name) & optical.band.isin(['g', 'r'])]
    for band, color in [('g', 'tab:green'), ('r', 'tab:red')]:
        q = o[o.band == band]
        if len(q):
            a.plot(yr(q.mjd), q.value, '.', ms=2, color=color, alpha=.35, label=f'ZTF {band}')
    a.invert_yaxis()
    a.set(xlabel='year', ylabel='optical (AB mag)', xlim=(2009.5, 2027.3))
    a2 = a.twinx()
    w = wise[(wise.name == name) & (wise.band == 'W1')]
    a2.plot(yr(w.mjd), w.value, 'o', ms=3.5, color='k', label='WISE W1')
    g = b[(b.name == name) & np.isfinite(b.w1_mag)]
    if len(g):
        a2.errorbar(yr(g.mjd), g.w1_mag, 2.5/np.log(10)*np.hypot(g.w1_err/g.w1, SYS), fmt='*', ms=11, color='tab:orange', mec='k', label='SPHEREx 3.4 µm')
    a2.invert_yaxis()
    a2.set_ylabel('W1 (Vega mag)')
    for e in epochs[epochs.name == name].itertuples():
        a.axvline(yr(e.mjd), color='tab:blue' if e.source == 'NGPS' else '0.6', lw=1.4 if e.source == 'NGPS' else .7, ls='-' if e.source == 'NGPS' else '--')
    a.set_title(f'{name}  z={z:.3f}   (dashed: archival spectra, blue: Palomar)', fontsize=9, loc='left')
    h1, l1 = a.get_legend_handles_labels()
    h2, l2 = a2.get_legend_handles_labels()
    a.legend(h1+h2, l1+l2, fontsize=7, loc='lower left', ncol=2)
    c = ax[1]
    for i, (p, q) in enumerate(d[d.name == name].groupby('passid')):
        q = clip(q)
        lam = q.wavelength_um.to_numpy()
        edges = np.geomspace(.74, 5.05, 60)
        k = np.digitize(lam, edges)
        m = pd.DataFrame(dict(k=k, lam=lam, f=q.flux_mjy, w=1/q.flux_err_mjy**2)).groupby('k').apply(
            lambda t: pd.Series(dict(lam=t.lam.mean(), f=(t.f*t.w).sum()/t.w.sum())), include_groups=False)
        c.plot(m.lam/(1+z), 2.998*m.f/m.lam, '-', lw=1.2, color=f'C{i}', label=f'{yr(q.mjd.median()):.1f}')
    for key, rest in LINES.items():
        if .75 < rest*(1+z) < 5:
            c.axvline(rest, color='0.7', lw=.6)
            c.text(rest, .98, {'Ha': 'Hα', 'HeI': 'He I', 'Pab': 'Paβ', 'Paa': 'Paα'}[key], transform=c.get_xaxis_transform(), fontsize=6, ha='center', va='top')
    c.set(xscale='log', xlabel='rest wavelength (µm)', ylabel='SPHEREx λF$_λ$ (10⁻¹² erg s⁻¹ cm⁻²)')
    c.legend(fontsize=7, title='pass', title_fontsize=7)
    return ax


def halpha(l):
    """Combined H-alpha flux per object and a test for change across passes."""
    rows = []
    for n, g in l[l.line == 'Ha'].groupby('name'):
        g = g.sort_values('mjd')
        w = 1/g.flux_err**2
        mean = (w*g.flux).sum()/w.sum()
        a, c = g.iloc[0], g.iloc[-1]
        rows.append(dict(name=n, passes=len(g), flux=mean, snr=mean*np.sqrt(w.sum()), ew_rest_A=np.average(g.ew_rest_A, weights=w),
                         chi2=(((g.flux-mean)/g.flux_err)**2).sum(), dof=len(g)-1,
                         diff_sigma=(c.flux-a.flux)/np.hypot(a.flux_err, c.flux_err) if len(g) > 1 else np.nan))
    h = pd.DataFrame(rows)
    h.to_csv(OUT/'spherex_halpha.csv', index=False)
    return h


def ngps_overlap(b):
    """Palomar red-channel flux density at 0.80-0.95 um against the nearest SPHEREx pass."""
    ep = pd.read_csv(HERE/'outputs/full_spectrum_review_20261108/epochs.csv')
    v = pd.read_csv(HERE/'outputs/flux_scale_20261213/visit_scale.csv')
    v = v[v.calibration.eq('primary')].set_index('epoch_id')
    rows = []
    for e in ep[ep.source.eq('NGPS')].itertuples():
        path = HERE/f'outputs/full_spectrum_review_20261108/spectra/{e.epoch_id}.npz'
        q = b[(b.name == e.name) & np.isfinite(b.ngps)]
        if not path.exists() or q.empty:
            continue
        z = np.load(path, allow_pickle=True)
        w, f = z['wave_observed'], z['flux']
        k = z['good'].astype(bool) & np.isfinite(f) & (w > 8000) & (w < 9500)
        if k.sum() < 200:
            continue
        j = (q.mjd-e.mjd).abs().idxmin()
        rows.append(dict(name=e.name, epoch_id=e.epoch_id, night=e.night, palomar_mjy=3.34e7*np.median(f[k]*w[k]**2)*1e-17,
                         spherex_mjy=q.ngps[j], spherex_err=q.ngps_err[j], days=q.mjd[j]-e.mjd,
                         scale09=v.log_scale.get(e.epoch_id, np.nan)))
    r = pd.DataFrame(rows)
    r['log_ratio'] = np.log10(r.spherex_mjy/r.palomar_mjy)
    r.to_csv(OUT/'ngps_overlap.csv', index=False)
    return r


def atlas(d, b, m, targets, offset):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    wise = wise_history()
    ep = pd.read_csv(HERE/'outputs/full_spectrum_review_20261108/epochs.csv')
    opt = optical_history()
    z = targets.set_index('name').z
    bb = b.assign(w1_mag=b.w1_mag-offset)
    rank = {'rising after a fade': 0, 'rising': 1, 'fading after a rise': 2, 'fading': 3, 'steady': 4}
    order = m.assign(k=m.state.map(rank)).sort_values(['k', 'recent']).name.tolist()
    with PdfPages(OUT/'infrared_histories.pdf') as pdf:
        for i in range(0, len(order), 4):
            fig, ax = plt.subplots(4, 2, figsize=(13, 13.5), gridspec_kw=dict(width_ratios=[1.5, 1]))
            for j in range(4):
                if i+j < len(order):
                    n = order[i+j]
                    story(n, d, bb, wise, ep, opt, z[n], ax[j])
                    ax[j][1].set_title(m.set_index('name').state[n], fontsize=9, loc='right')
                else:
                    ax[j][0].axis('off')
                    ax[j][1].axis('off')
            fig.tight_layout()
            pdf.savefig(fig, dpi=80)
            plt.close(fig)


if __name__ == '__main__':
    t = pd.read_csv(OUT/'targets.csv')
    d = load()
    b, l = measure(d, t)
    c = changes(b, l)
    wise = wise_history()
    s0 = states(b, wise)
    first = b[np.isfinite(b.w1_mag)].sort_values('mjd').drop_duplicates('name').set_index('name').w1_mag
    offset = float((first-s0.set_index('name').wise_last).median())      # SPHEREx 3.4 um minus WISE W1, sample median
    s = states(b, wise, offset=offset)
    keep = ['name', 'w1', 'w1_err', 'rest1um', 'rest1um_err', 'rest2um', 'rest2um_err', 'ngps', 'ngps_err']
    m = s.merge(c[[k for k in keep if k in c]], on='name', how='left').merge(t[['name', 'z', 'jwst_id']], on='name')
    m['offset'] = offset
    m.to_csv(OUT/'infrared_summary.csv', index=False)
    h, r = halpha(l), ngps_overlap(b)
    if 'atlas' in sys.argv:
        atlas(d, b, m, t, offset)
    print(len(b), 'pass spectra for', b.name.nunique(), 'targets; offset', round(offset, 3), '; states', m.state.value_counts().to_dict())
