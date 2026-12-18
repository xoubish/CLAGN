"""The H-beta delay (notebook 13 method, direct measurement) on the public SDSS x DESI sample.

  ztf   : ZTF g, r light curves up to the DESI epoch for every pair in the sample -> data/ztf_cache/sdss_desi/
  flux  : r-band flux of the first-epoch SDSS spectrum from the SDSS catalogue (SpecObjAll.spectroFlux_r)
  build : look-back curves ending at the DESI epoch; X = continuum now / continuum at the first epoch; Y = change in broad H-beta/[O III]
  scan  : loss against delay, as continuum_memory.run_scan
"""
import sys, io, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd, requests
import continuum_memory as CM, sdss_desi_pairs as P
Z = P.DATA/'ztf_cache/sdss_desi'; OUT = P.OUT/'memory'
S = lambda: pd.read_csv(P.OUT/'sample.csv')


def ztf(workers=8):
    Z.mkdir(parents=True, exist_ok=True); s = S()
    def one(r):
        f = Z/f'{r.name}.csv'
        if f.exists(): return
        for attempt in range(3):
            try:
                g = requests.get('https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves', params={'POS': f'CIRCLE {r.RA:.6f} {r.DEC:.6f} 0.00083', 'BANDNAME': 'g,r', 'FORMAT': 'csv', 'BAD_CATFLAGS_MASK': 32768, 'TIME': '58000 59800'}, timeout=600); g.raise_for_status()
                d = pd.read_csv(io.StringIO(g.text)) if g.text.strip() and not g.text.lstrip().startswith('<') else pd.DataFrame()
                (d[['oid', 'mjd', 'mag', 'magerr', 'catflags', 'filtercode']] if len(d) else pd.DataFrame(columns=['mjd'])).to_csv(f, index=False); return
            except Exception: time.sleep(5*(attempt+1))
    with ThreadPoolExecutor(workers) as ex: list(ex.map(one, s.itertuples(index=False)))
    print('light curves on disk', len(list(Z.glob('*.csv'))), 'of', len(s))


def flux(batch=150):
    s = S(); ids = np.array([P.sid(a.plate, a.sdss_mjd, a.fiber, 26 if a.plate < 3510 else 1302) for a in s.itertuples()], dtype=object); ids = [i+(1 << 64) if i < 0 else i for i in ids]; out = []
    for k in range(0, len(ids), batch):
        q = 'SELECT specobjid,spectroFlux_g,spectroFlux_r FROM SpecObjAll WHERE specobjid IN ('+','.join(map(str, ids[k:k+batch]))+')'
        for attempt in range(4):
            try:
                g = requests.get('https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch', params={'cmd': q, 'format': 'csv'}, timeout=120); g.raise_for_status()
                out.append(pd.read_csv(io.StringIO(g.text), comment='#', dtype={'specobjid': str})); break
            except Exception: time.sleep(5*(attempt+1))
    f = pd.concat(out).drop_duplicates('specobjid').set_index('specobjid'); s['pipe_r'] = [22.5-2.5*np.log10(f.spectroFlux_r.get(str(i), np.nan)) if f.spectroFlux_r.get(str(i), -1) > 0 else np.nan for i in ids]
    s[['name', 'pipe_r']].to_csv(P.W/'spectroflux.csv', index=False); print('first-epoch r flux for', int(s.pipe_r.notna().sum()), 'of', len(s))


def curve(name, band):
    f = Z/f'{name}.csv'
    if not f.exists(): return None
    d = pd.read_csv(f)
    if 'mag' not in d: return None
    d = d[d.filtercode.eq(CM.BANDS[band]) & d.catflags.eq(0) & (d.magerr < .2)]
    if d.empty: return None
    d = d[d.oid.eq(d.oid.value_counts().index[0])]; return d.mjd.to_numpy(), d.mag.to_numpy()


def build(band='r'):
    s = S().merge(pd.read_csv(P.W/'spectroflux.csv'), on='name'); rows, curves = [], []
    for r in s.itertuples(index=False):
        lc = curve(r.name, band)
        if lc is None: continue
        now, c = CM.history(lc[0], 10**(-.4*lc[1]), r.desi_mjd)
        if c is None: continue
        rows.append(dict(name=r.name, z=r.Z_DR16Q, mjd0=r.sdss_mjd, mjd1=r.desi_mjd, LOGL5100=r.LOGL5100, LOGLEDD_RATIO=r.LOGLEDD_RATIO, Y=r.dc, derr=r.derr, pipe_r=r.pipe_r, ztf_now=-2.5*np.log10(now))); curves.append(c)
    t = pd.DataFrame(rows); t['X'] = -.4*(t.ztf_now-t.pipe_r); keep = (np.isfinite(t.X) & np.isfinite(t.Y) & (abs(t.X) < 1.5)).to_numpy()   # r only: the first-epoch flux is the r band of the spectrum
    OUT.mkdir(exist_ok=True); t[keep].to_csv(OUT/f'sample_Hb_{band}.csv', index=False); np.save(OUT/f'curves_Hb_{band}.npy', np.array(curves)[keep])
    print(band, 'pairs', len(s), '| with ZTF at the DESI epoch and a first-epoch flux', int(keep.sum()), '| look-back available (rest days, median)', int(np.median([np.isfinite(c).sum() for c in np.array(curves)[keep]]/(1+t.z[keep]))))


def scan():
    CM.OUT = OUT; CM.LINES = ['Hb']; CM.run_scan()


if __name__ == '__main__':
    for a in sys.argv[1:]: dict(ztf=ztf, flux=flux, build=build, scan=scan)[a]()
