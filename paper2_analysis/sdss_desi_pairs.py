"""Public two-epoch reference sample: DR16 quasars with a DESI DR1 spectrum, measured with the direct H-beta/[O III] integration.

  select : pairs at z 0.1-0.8 passing the first-epoch catalogue cuts; attach SDSS plate/fibre and DESI target id
  sdss   : download the DR16 spectrum of each pair from the public SAS and measure it
  desi   : retrieve the DESI DR1 coadd of each pair through SPARCL and measure it
  table  : join the two epochs -> outputs/sdss_desi_20261217/pairs_measured.csv
Rest-frame 4650-5150 A cut-outs of every spectrum are kept in data/sdss_desi_20261217/cutouts_*.npz for inspection.
"""
import sys, io, time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd
from astropy.io import fits
import direct_hbeta as D
HERE = Path(__file__).resolve().parent; DATA = HERE.parent/'data'; W = DATA/'sdss_desi_20261217'; W.mkdir(exist_ok=True)
OUT = HERE/'outputs/sdss_desi_20261217'; OUT.mkdir(exist_ok=True)
GRID = np.arange(4650, 5150.5, 1.0)


def cut(w, fl, iv):
    return np.interp(GRID, w, fl, left=np.nan, right=np.nan).astype(np.float32), np.interp(GRID, w, iv, left=0, right=0).astype(np.float32)


def select():
    import astropy.units as u; from astropy.coordinates import SkyCoord
    p = pd.read_csv(DATA/'external/dr16q_x_desi_dr1_pairs.csv'); p = p[p.Z_DR16Q.between(.1, .8) & (p.HBETA_BR_sn > 10) & (p.OIII5007_sn > 5)].reset_index(drop=True)
    with fits.open(DATA/'external/dr16q_prop_Oct23_2022.fits', memmap=True) as h:
        q = pd.DataFrame({c: np.asarray(h[1].data[c]).astype(t) for c, t in [('RA', float), ('DEC', float), ('PLATE', int), ('MJD', int), ('FIBERID', int)]})
    i, sep, _ = SkyCoord(p.RA.values*u.deg, p.DEC.values*u.deg).match_to_catalog_sky(SkyCoord(q.RA.values*u.deg, q.DEC.values*u.deg)); assert sep.arcsec.max() < .01
    p['plate'], p['fiber'], p['sdss_mjd'] = q.PLATE.values[i], q.FIBERID.values[i], q.MJD.values[i]
    d = pd.read_csv(DATA/'external/desi_dr1_qso_zlt0p9.csv', dtype={'targetid': str})
    j, sep, _ = SkyCoord(p.RA.values*u.deg, p.DEC.values*u.deg).match_to_catalog_sky(SkyCoord(d.ra.values*u.deg, d.dec.values*u.deg)); assert sep.arcsec.max() < 1.01
    for c in ['targetid', 'survey', 'program']: p[c] = d[c].values[j]
    p['name'] = ['D%05d' % k for k in range(len(p))]; p.to_csv(W/'pairs.csv', index=False); print(len(p), 'pairs | DESI survey/program', p.groupby(['survey', 'program']).size().to_dict())


def sid(plate, mjd, fiber, run):
    """SDSS spectrum id as SPARCL stores it: a signed 64-bit integer, so plates above 8191 come out negative."""
    v = (int(plate) << 50) | (int(fiber) << 38) | ((int(mjd)-50000) << 24) | (run << 10); return v-(1 << 64) if v >= (1 << 63) else v


def sdss(batch=200, prefix=''):
    """First-epoch spectra through SPARCL (SDSS-DR17 / BOSS-DR17), addressed by spectrum id; the SAS itself was timing out on 2026-12-17."""
    from sparcl.client import SparclClient
    p = pd.read_csv(W/'pairs.csv'); (W/'sdss_parts').mkdir(exist_ok=True); p['specid'] = [sid(r.plate, r.sdss_mjd, r.fiber, 26 if r.plate < 3510 else 1302) for r in p.itertuples()]
    key = {r.specid: r for r in p.itertuples(index=False)}; full = p
    if prefix:      # second pass: only the pairs the first pass did not return
        have = set(pd.concat([pd.read_csv(f) for f in (W/'sdss_parts').glob('*.csv')]).name); p = p[~p.name.isin(have)]; print('filling', len(p), flush=True)
    for s in range(0, len(p), batch):
        part = W/'sdss_parts'/f'{prefix}{s:05d}.npz'
        if part.exists(): continue
        sub = p.iloc[s:s+batch]; res = []; g = None
        for attempt in range(4):
            try:
                c = SparclClient(connect_timeout=30); f = c.find(outfields=['sparcl_id', 'specid'], constraints={'data_release': ['SDSS-DR17', 'BOSS-DR17'], 'specid': [int(x) for x in sub.specid]}, limit=20000)
                g = c.retrieve(uuid_list=f.ids, dataset_list=['SDSS-DR17', 'BOSS-DR17'], include=['specid', 'flux', 'wavelength', 'ivar'], limit=20000); break
            except Exception as e: print('retry', s, type(e).__name__, flush=True); time.sleep(20*(attempt+1))
        if g is None: continue
        for r in g.records:
            t = key.get(int(r.specid))
            if t is None: continue
            w = np.asarray(r.wavelength, float)/(1+t.Z_DR16Q); fl = np.asarray(r.flux, float); iv = np.asarray(r.ivar, float); iv[~np.isfinite(fl)] = 0; fl[~np.isfinite(fl)] = 0
            res.append((t.name, D.measure(w, fl, iv), cut(w, fl, iv)))
        np.savez_compressed(part, names=np.array([x[0] for x in res]), flux=np.array([x[2][0] for x in res]), ivar=np.array([x[2][1] for x in res]))
        pd.DataFrame([dict(name=x[0], **(x[1] or {})) for x in res]).to_csv(part.with_suffix('.csv'), index=False); print(s, len(res), 'of', len(sub), flush=True)
    parts = sorted((W/'sdss_parts').glob('*.csv')); pd.concat([pd.read_csv(f) for f in parts]).drop_duplicates('name').to_csv(W/'measure_sdss.csv', index=False)
    z = [np.load(f) for f in sorted((W/'sdss_parts').glob('*.npz'))]; z = [a for a in z if len(a['names'])]
    np.savez_compressed(W/'cutouts_sdss.npz', names=np.concatenate([a['names'] for a in z]), flux=np.vstack([a['flux'] for a in z]), ivar=np.vstack([a['ivar'] for a in z]), wave=GRID)
    print('SDSS spectra measured', len(pd.read_csv(W/'measure_sdss.csv')), 'of', len(full))


def save(res, tag):
    pd.DataFrame([dict(name=n, **(m or {})) for n, m, _ in res]).to_csv(W/f'measure_{tag}.csv', index=False)
    np.savez_compressed(W/f'cutouts_{tag}.npz', names=np.array([n for n, _, _ in res]), flux=np.array([c[0] for _, _, c in res]), ivar=np.array([c[1] for _, _, c in res]), wave=GRID)


def desi(batch=200):
    from sparcl.client import SparclClient
    p = pd.read_csv(W/'pairs.csv', dtype={'targetid': str}); (W/'desi_parts').mkdir(exist_ok=True); key = {(r.targetid, r.survey, r.program): r for r in p.itertuples(index=False)}
    for s in range(0, len(p), batch):
        part = W/'desi_parts'/f'{s:05d}.npz'
        if part.exists(): continue
        sub = p.iloc[s:s+batch]; res = []
        for attempt in range(4):
            try:
                c = SparclClient(); f = c.find(outfields=['sparcl_id', 'specid'], constraints={'data_release': ['DESI-DR1'], 'specid': [int(x) for x in sub.targetid]}, limit=20000)
                g = c.retrieve(uuid_list=f.ids, dataset_list=['DESI-DR1'], include=['specid', 'survey', 'program', 'mean_mjd', 'flux', 'wavelength', 'ivar'], limit=20000); break
            except Exception as e: print('retry', s, type(e).__name__, flush=True); time.sleep(20*(attempt+1)); g = None
        if g is None: continue
        for r in g.records:
            t = key.get((str(r.specid), str(r.survey), str(r.program)))
            if t is None: continue
            w = np.asarray(r.wavelength, float)/(1+t.Z_DR16Q); fl = np.asarray(r.flux, float); iv = np.asarray(r.ivar, float); iv[~np.isfinite(fl)] = 0; fl[~np.isfinite(fl)] = 0
            res.append((t.name, D.measure(w, fl, iv), cut(w, fl, iv), float(r.mean_mjd)))
        np.savez_compressed(part, names=np.array([x[0] for x in res]), flux=np.array([x[2][0] for x in res]), ivar=np.array([x[2][1] for x in res]), mjd=np.array([x[3] for x in res]))
        pd.DataFrame([dict(name=x[0], **(x[1] or {})) for x in res]).to_csv(part.with_suffix('.csv'), index=False); print(s, len(res), 'of', len(sub), flush=True)
    parts = sorted((W/'desi_parts').glob('*.csv')); pd.concat([pd.read_csv(f) for f in parts]).to_csv(W/'measure_desi.csv', index=False)
    z = [np.load(f) for f in sorted((W/'desi_parts').glob('*.npz'))]; np.savez_compressed(W/'cutouts_desi.npz', names=np.concatenate([a['names'] for a in z]), flux=np.vstack([a['flux'] for a in z if len(a['names'])]), ivar=np.vstack([a['ivar'] for a in z if len(a['names'])]), wave=GRID)


def table():
    p = pd.read_csv(W/'pairs.csv'); a = pd.read_csv(W/'measure_sdss.csv').add_suffix('0').rename(columns={'name0': 'name'}); b = pd.read_csv(W/'measure_desi.csv').drop_duplicates('name').add_suffix('1').rename(columns={'name1': 'name'})
    h = p.merge(a, on='name', how='left').merge(b, on='name', how='left')
    for k in '01': h[f'sn_b{k}'] = h[f'broad{k}']/h[f'broad_err{k}']; h[f'sn_o{k}'] = h[f'o3{k}']/h[f'o3_err{k}']
    h['both'] = h.broad0.notna() & h.broad1.notna()
    h['ok'] = (h.broad0 > 0) & (h.broad1 > 0) & (h.o30 > 0) & (h.o31 > 0) & (h.sn_b0 > 10) & (h.sn_o0 > 5) & (h.sn_o1 > 5)       # same cuts as the SDSS-V reference sample
    h['d'] = np.where(h.ok, np.log10((h.broad1/h.o31)/(h.broad0/h.o30)), np.nan); h['derr'] = np.sqrt(1/h.sn_b0**2+1/h.sn_b1**2+1/h.sn_o0**2+1/h.sn_o1**2)/np.log(10)
    h.to_csv(OUT/'pairs_measured.csv', index=False); print(len(h), 'pairs | measured at both epochs', int(h.both.sum()), '| passing the direct cuts', int(h.ok.sum()))


if __name__ == '__main__':
    for s in sys.argv[1:]: dict(select=select, sdss=sdss, sdss_fill=lambda: sdss(prefix='fill_'), desi=desi, table=table)[s]()
