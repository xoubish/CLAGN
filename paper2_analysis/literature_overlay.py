"""Literature changing-look objects measured the same way as the reference sample (direct H-beta/[O III]).

Every public SDSS-I..IV and DESI DR1 spectrum of the 904 objects with two public spectra at z 0.1-0.8 is retrieved through
SPARCL and measured; the change is taken between the first and last measured epochs. SDSS-V (DR19) epochs are not in SPARCL
and are left out for now.
  fetch : data/sdss_desi_20261217/literature_epochs_measured.csv + cut-outs
  table : outputs/sdss_desi_20261217/literature_measured.csv
"""
import sys, time
import numpy as np, pandas as pd
import direct_hbeta as D, sdss_desi_pairs as P
W, OUT, DATA = P.W, P.OUT, P.DATA


def epochs():
    L = pd.read_csv(DATA/'literature_clagn_20261216.csv'); s = pd.read_csv(DATA/'spectra_summary_lit20261216.csv').set_index('name')
    L['zz'] = L.z.fillna(L.name.map(s.z_spec_median)); L = L[L.zz.between(.1, .8)]
    e = pd.read_csv(DATA/'spectra_epochs_lit20261216.csv', dtype={'specobjid': str, 'targetid': str}, low_memory=False); e = e[e.name.isin(L.name)].merge(L[['name', 'zz']], on='name')
    a = e[e.source.eq('SDSS') & e.sdss_phase.isin([3, 4]) & ~e.is_coadd.astype(bool) & e.specobjid.notna()].copy()
    a['key'] = [int(float(x)) if 'e' in x.lower() else int(x.split('.')[0]) for x in a.specobjid]; a['key'] = [k-(1 << 64) if k >= (1 << 63) else k for k in a.key]; a['release'] = 'SDSS'
    b = e[e.source.eq('DESI') & e.targetid.notna()].copy(); b['key'] = [int(x.split('.')[0]) for x in b.targetid]; b['release'] = 'DESI'
    return pd.concat([a, b])[['name', 'zz', 'mjd', 'release', 'key', 'survey', 'program']].drop_duplicates(['name', 'release', 'key', 'mjd'])


def fetch(batch=200):
    from sparcl.client import SparclClient
    e = epochs(); print(len(e), 'spectra of', e.name.nunique(), 'objects', e.release.value_counts().to_dict(), flush=True); (W/'lit_parts').mkdir(exist_ok=True)
    for rel, sets in [('SDSS', ['SDSS-DR17', 'BOSS-DR17'])]:
        q = e[e.release.eq(rel)].reset_index(drop=True); byk = q.groupby('key')
        for s in range(0, len(q), batch):
            part = W/'lit_parts'/f'{rel}_{s:05d}.csv'
            if part.exists(): continue
            sub = q.iloc[s:s+batch]; g = None
            for attempt in range(4):
                try:
                    c = SparclClient(connect_timeout=30); f = c.find(outfields=['sparcl_id', 'specid'], constraints={'data_release': sets, 'specid': [int(k) for k in sub.key.unique()]}, limit=20000)
                    g = c.retrieve(uuid_list=f.ids, dataset_list=sets, include=['specid', 'flux', 'wavelength', 'ivar', 'dateobs_center'] + (['survey', 'program', 'mean_mjd'] if rel == 'DESI' else []), limit=20000); break
                except Exception as x: print('retry', rel, s, type(x).__name__, flush=True); time.sleep(20*(attempt+1))
            if g is None: continue
            rows, fl_, iv_ = [], [], []
            for r in g.records:
                if int(r.specid) not in byk.groups: continue
                for t in byk.get_group(int(r.specid)).itertuples():
                    if rel == 'DESI' and (str(r.survey) != str(t.survey) or str(r.program) != str(t.program)): continue
                    w = np.asarray(r.wavelength, float)/(1+t.zz); fl = np.asarray(r.flux, float); iv = np.asarray(r.ivar, float); iv[~np.isfinite(fl)] = 0; fl[~np.isfinite(fl)] = 0
                    m = D.measure(w, fl, iv) or {}; c = P.cut(w, fl, iv); rows.append(dict(name=t.name, mjd=t.mjd, release=rel, key=t.key, **m)); fl_.append(c[0]); iv_.append(c[1])
            pd.DataFrame(rows).to_csv(part, index=False); np.savez_compressed(part.with_suffix('.npz'), flux=np.array(fl_), ivar=np.array(iv_)); print(rel, s, len(rows), 'of', len(sub), flush=True)
    desi_by_position()
    pd.concat([pd.read_csv(f) for f in sorted((W/'lit_parts').glob('*.csv')) if f.stat().st_size > 5]).to_csv(W/'literature_epochs_measured.csv', index=False)


def desi_by_position(batch=100):
    """The inventory stored DESI target ids as floats, which loses digits, so DESI spectra are found again by position (1.5 arcsec)."""
    from sparcl.client import SparclClient
    from concurrent.futures import ThreadPoolExecutor
    L = pd.read_csv(DATA/'literature_clagn_20261216.csv').set_index('name'); e = epochs(); q = e[e.release.eq('DESI')].drop_duplicates('name').reset_index(drop=True); c = SparclClient(connect_timeout=30)
    def ids(t):
        ra, dec = L.ra[t.name], L.dec[t.name]; dr = 1.5/3600
        for attempt in range(3):
            try: return [(x.sparcl_id, t.name, t.zz) for x in c.find(outfields=['sparcl_id', 'specid'], constraints={'data_release': ['DESI-DR1'], 'ra': [ra-dr/np.cos(np.deg2rad(dec)), ra+dr/np.cos(np.deg2rad(dec))], 'dec': [dec-dr, dec+dr]}, limit=20).records]
            except Exception: time.sleep(5)
        return []
    for s in range(0, len(q), batch):
        part = W/'lit_parts'/f'DESIpos_{s:05d}.csv'
        if part.exists(): continue
        with ThreadPoolExecutor(4) as ex: found = [x for l in ex.map(ids, q.iloc[s:s+batch].itertuples()) for x in l]
        who = {i: (n, z) for i, n, z in found}; rows, fl_, iv_ = [], [], []
        if found:
            g = c.retrieve(uuid_list=list(who), dataset_list=['DESI-DR1'], include=['sparcl_id', 'specid', 'flux', 'wavelength', 'ivar', 'mean_mjd'], limit=20000)
            for r in g.records:
                n, z = who[r.sparcl_id]; w = np.asarray(r.wavelength, float)/(1+z); fl = np.asarray(r.flux, float); iv = np.asarray(r.ivar, float); iv[~np.isfinite(fl)] = 0; fl[~np.isfinite(fl)] = 0
                m = D.measure(w, fl, iv) or {}; k = P.cut(w, fl, iv); rows.append(dict(name=n, mjd=float(r.mean_mjd), release='DESI', key=int(r.specid), **m)); fl_.append(k[0]); iv_.append(k[1])
        pd.DataFrame(rows).to_csv(part, index=False); np.savez_compressed(part.with_suffix('.npz'), flux=np.array(fl_), ivar=np.array(iv_)); print('DESI by position', s, len(rows), flush=True)


def table():
    m = pd.read_csv(W/'literature_epochs_measured.csv').drop_duplicates(['name', 'mjd', 'release']); L = pd.read_csv(DATA/'literature_clagn_20261216.csv').set_index('name'); z = epochs().drop_duplicates('name').set_index('name').zz
    m['sn_b'] = m.broad/m.broad_err; m['sn_o'] = m.o3/m.o3_err; m = m[m.o3.gt(0) & m.sn_o.gt(5)].sort_values(['name', 'mjd']); rows = []
    for n, g in m.groupby('name'):
        a, b = g.iloc[0], g.iloc[-1]; yrs = (b.mjd-a.mjd)/365.25/(1+z[n])
        if yrs < 1: continue
        ra, rb = a.broad/a.o3, b.broad/b.o3      # either epoch may have no broad line left: keep the sign, floor the ratio at its error
        ea, eb = a.broad_err/a.o3, b.broad_err/b.o3; fa, fb = max(ra, ea), max(rb, eb)
        rows.append(dict(name=n, z=z[n], direction=L.direction[n], confirmed=L.confirmed[n], mjd0=a.mjd, mjd1=b.mjd, rel0=a.release, rel1=b.release, years=yrs, n_epochs=len(g),
                         ratio0=ra, ratio1=rb, sn_b0=a.sn_b, sn_b1=b.sn_b, d=np.log10(fb/fa), limit=(ra < ea) or (rb < eb)))
    t = pd.DataFrame(rows); t.to_csv(OUT/'literature_measured.csv', index=False)
    print(len(t), 'literature objects with a measured change |', t.direction.value_counts().to_dict(), '| limits', int(t.limit.sum())); print(t.groupby('direction').d.describe().round(2).to_string())


if __name__ == '__main__':
    for s in sys.argv[1:]: dict(fetch=fetch, table=table)[s]()
