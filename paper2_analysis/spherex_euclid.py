"""SPHEREx spectra and Euclid photometry/spectra for the Palomar sample.

SPHEREx: level-2 cutouts from IRSA for two public collections,
  spherex_dr1  (first-year surveys, to April 2026)
  spherex_qr3  (autumn 2026, within weeks of the October Palomar nights)
PSF-weighted photometry on every exposure, following jwst_proposal/spherex_extract.py
but for the DR1/QR3 cutout layout (EPSF table instead of a PSF cube).

Euclid: DR1 MER catalogue match and NISP spectra where the survey covers a target.

Stages:  targets  index  fetch  collect  euclid
Outputs: outputs/spherex_euclid_20261213/   (git-ignored)
"""
import gzip, hashlib, io, json, sys, threading, time, warnings
from collections import namedtuple
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from itertools import zip_longest
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.wcs import WCS
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import shift as ndshift

warnings.filterwarnings('ignore')
from astropy import log as _log
_log.setLevel('ERROR')
import logging
logging.getLogger('astropy').setLevel(logging.ERROR)
HERE = Path(__file__).resolve().parent
OUT = HERE/'outputs/spherex_euclid_20261213'
COLLECTIONS = ['spherex_qr3', 'spherex_dr1']
PIX_ARCSEC = 6.15
MJY_PER_MJYSR = (PIX_ARCSEC/206264.806)**2*1e9
BAD_BITS = [0, 1, 2, 6, 7, 9, 10, 11, 15, 17, 19]       # transient, overflow, ramp error, dead, dichroic, missing, hot, cold, nonlinear, persistence, outlier
BAD_MASK = sum(1 << b for b in BAD_BITS)
SOURCE_BIT = 1 << 21
LOCAL = threading.local()


def targets():
    import analysis as A
    t = A.census()[0]
    e = pd.read_csv(HERE/'outputs/full_spectrum_review_20261108/epochs.csv')
    t = t[t.name.isin(e.name.unique())][['name', 'z', 'ra', 'dec', 'jwst_id']].reset_index(drop=True)
    OUT.mkdir(exist_ok=True)
    t.to_csv(OUT/'targets.csv', index=False)
    return t


def psf_weights(psf, over, xc, yc, shape):
    """PSF fraction in each cutout pixel for a point source at (xc, yc), from one oversampled EPSF zone."""
    psf = np.asarray(psf, float)
    psf = psf/psf.sum()
    c = (psf.shape[0]-1)/2.
    sh = ndshift(psf, ((yc-np.floor(yc))*over, (xc-np.floor(xc))*over), order=1, mode='constant', cval=0.)   # pixel centres are integers
    w = np.zeros(shape)
    half = over/2.
    for j in range(shape[0]):
        for i in range(shape[1]):
            y0 = (j-np.floor(yc))*over+c-half+.5
            x0 = (i-np.floor(xc))*over+c-half+.5
            ys = slice(int(max(y0, 0)), int(max(min(y0+over, psf.shape[0]), 0)))
            xs = slice(int(max(x0, 0)), int(max(min(x0+over, psf.shape[1]), 0)))
            if ys.stop > ys.start and xs.stop > xs.start:
                w[j, i] = sh[ys, xs].sum()
    return w


def photometry(img, flags, var, x, y, w, lam, bw, hdr):
    yy, xx = np.mgrid[:img.shape[0], :img.shape[1]]
    rr = np.hypot(xx-x, yy-y)
    good = np.isfinite(img) & ((flags & BAD_MASK) == 0) & np.isfinite(var) & (var > 0)
    sky = good & ((flags & SOURCE_BIT) == 0) & (rr > 2.5) & (rr < 7)
    if sky.sum() < 15 or not good[int(round(y)), int(round(x))]:
        return None
    bkg = np.median(img[sky])
    bkg_var = (1.2533*np.std(img[sky])/np.sqrt(sky.sum()))**2
    wa = w*(good & (rr <= 3.2))
    norm = (wa**2/var).sum()
    if norm <= 0 or wa.sum() < .5:
        return None
    flux = ((img-bkg)*wa/var).sum()/norm
    err = np.sqrt(1/norm+bkg_var*(wa/var).sum()**2/norm**2)
    return dict(wavelength_um=float(lam), wavelength_half_width_um=float(bw)/2, flux_mjy=float(flux*MJY_PER_MJYSR),
                flux_err_mjy=float(err*MJY_PER_MJYSR), mjd=float(hdr.get('MJD-AVG', hdr.get('MJD-OBS'))), detector=int(hdr.get('DETECTOR')),
                obsid=hdr.get('OBSID'), psf_fraction=float(wa.sum()),
                neighbours=int(((flags & SOURCE_BIT) > 0)[(rr > 2.5) & (rr < 7)].sum()))


def wavelength(tab, xa, ya):
    X, Y, V = tab['X'][0], tab['Y'][0], tab['VALUES'][0]
    return RegularGridInterpolator((Y, X), V, bounds_error=False, fill_value=None)((ya, xa))


def extract(path_or_bytes, ra, dec):
    """One IRSA cutout -> dict(wavelength, flux in mJy, error, mjd ...) or None if unusable."""
    with fits.open(path_or_bytes) as h:
        img = h['IMAGE'].data.astype(float)
        hdr = h['IMAGE'].header
        flags = h['FLAGS'].data
        var = h['VARIANCE'].data.astype(float)
        x, y = [float(v) for v in WCS(hdr).all_world2pix(ra, dec, 0)]
        if not (2 <= x <= img.shape[1]-3 and 2 <= y <= img.shape[0]-3):
            return None
        xa, ya = [float(v) for v in WCS(hdr, fobj=h, key='A').all_pix2world(x, y, 0)]
        lam, bw = wavelength(h['WCS-WAVE'].data, xa, ya)
        e = h['EPSF']
        k = int(np.argmin(np.hypot(e.data['XCENTER']-xa, e.data['YCENTER']-ya)))
        w = psf_weights(e.data['EPSF'][k], int(e.header['OVSMPX']), x, y, img.shape)
    return photometry(img, flags, var, x, y, w, lam, bw, hdr)


import aiohttp
TIMEOUT = aiohttp.ClientTimeout(total=45)       # a stalled read fails fast and is retried
S3 = 'https://nasa-irsa-spherex.s3.amazonaws.com/'
HALF = 8                                     # 16 x 16 pixel box, as the 100 arcsec cutout


def extract_cloud(url, ra, dec):
    """Same measurement from the public S3 copy with plain byte-range requests.

    Only the IMAGE header, the 16 x 16 pixel box of IMAGE and VARIANCE, the 16 compressed FLAGS
    rows, one EPSF zone and the wavelength table are transferred (about 0.15 MB of a 66 MB file).
    The fixed header sizes of the DR1/QR3 layout are checked; anything unexpected raises.
    """
    s3 = S3+url.split('/ibe/data/spherex/')[1].split('?')[0]
    get = lambda a, n: _range(s3, a, n)
    pad = lambda n: (n+2879)//2880*2880
    raw = get(0, 2880*12)
    end = next(i for i in range(2880, len(raw), 2880) if b'END     ' in [raw[i+j:i+j+8] for j in range(0, 2880, 80)])+2880
    hdr = fits.Header.fromstring(raw[2880:end].decode('ascii', 'replace'))
    nx, ny = hdr['NAXIS1'], hdr['NAXIS2']
    npix = 4*nx*ny
    X, Y = [float(v) for v in WCS(hdr).all_world2pix(ra, dec, 0)]
    if not (2 <= X <= nx-3 and 2 <= Y <= ny-3):
        return None
    x0, y0 = int(np.clip(round(X)-HALF, 0, nx-2*HALF)), int(np.clip(round(Y)-HALF, 0, ny-2*HALF))
    rows = lambda start: np.array([np.frombuffer(get(start+4*((y0+j)*nx+x0), 8*HALF), '>f4') for j in range(2*HALF)], float)
    img = rows(end)
    f0 = end+pad(npix)                                               # FLAGS: tile-compressed, one row per tile
    fh = fits.Header.fromstring(get(f0, 2880*6).decode('ascii', 'replace'))
    if fh.get('EXTNAME') != 'FLAGS' or fh['NAXIS1'] != 8 or fh['ZTILE2'] != 1:
        raise ValueError('unexpected FLAGS layout')
    fdata = f0+2880*6
    desc = np.frombuffer(get(fdata+8*y0, 16*HALF), '>i4').reshape(-1, 2)
    lo, hi = int(desc[:, 1].min()), int((desc[:, 1]+desc[:, 0]).max())
    heap = get(fdata+8*ny+lo, hi-lo)
    mh = fh.copy()
    mh['NAXIS2'], mh['ZNAXIS2'], mh['PCOUNT'] = 2*HALF, 2*HALF, len(heap)
    mh.remove('THEAP', ignore_missing=True)
    table = np.column_stack([desc[:, 0], desc[:, 1]-lo]).astype('>i4').tobytes()
    body = table+heap
    mini = fits.PrimaryHDU().header.tostring(padding=True).encode()+mh.tostring(padding=True).encode()+body+b'\0'*(pad(len(body))-len(body))
    with fits.open(io.BytesIO(mini)) as m:
        flags = np.asarray(m[1].data)[:, x0:x0+2*HALF]
    v0 = f0+2880*6+pad(8*ny+fh['PCOUNT'])                             # VARIANCE, then ZODI, EPSF, WCS-WAVE
    vdata = v0+2880*4
    if b'END     ' not in [get(vdata-2880, 2880)[j:j+8] for j in range(0, 2880, 80)]:
        raise ValueError('unexpected VARIANCE header size')
    var = rows(vdata)
    e0 = vdata+pad(npix)+2880*4+pad(npix)
    eh = fits.Header.fromstring(get(e0, 2880*2).decode('ascii', 'replace'))
    if eh.get('EXTNAME') != 'EPSF':
        raise ValueError('unexpected EPSF position')
    width, nrow, over = eh['NAXIS1'], eh['NAXIS2'], int(eh['OVSMPX'])
    xa, ya = [float(v) for v in WCS(hdr, key='A').all_pix2world(X, Y, 0)]
    nxz, nyz = {441: (21, 21), 451: (11, 41)}.get(nrow, (0, 0))      # zone grid, x-fast then y
    ok = False
    if nxz:
        k = int(np.clip(ya//(2040/nyz), 0, nyz-1))*nxz+int(np.clip(xa//(2040/nxz), 0, nxz-1))
        zone = get(e0+5760+k*width, width)
        xc, yc = np.frombuffer(zone[8:16], '>f4')
        ok = abs(xc-xa) <= 2040/nxz/2+1 and abs(yc-ya) <= 2040/nyz/2+1
    if not ok:                                                       # unknown grid: read the whole table once
        tab = np.frombuffer(get(e0+5760, width*nrow), dtype=np.dtype([('h', 'S8'), ('xc', '>f4'), ('yc', '>f4'), ('rest', f'S{width-16}')]))
        k = int(np.argmin(np.hypot(tab['xc']-xa, tab['yc']-ya)))
        zone = tab[k].tobytes()
    psf = np.frombuffer(zone[-1089*8:], '>f8').reshape(33, 33)
    w0 = e0+5760+pad(width*nrow)
    wraw = get(w0, 2880*2)
    with fits.open(io.BytesIO(fits.PrimaryHDU().header.tostring(padding=True).encode()+wraw)) as m:
        lam, bw = wavelength(m[1].data, xa, ya)
    w = psf_weights(psf, over, X-x0, Y-y0, img.shape)
    return photometry(img, flags, var, X-x0, Y-y0, w, lam, bw, hdr)


def _range(url, start, n):
    r = session().get(url, headers={'Range': f'bytes={start}-{start+n-1}'}, timeout=(10, 30))
    r.raise_for_status()
    if len(r.content) != n:
        raise IOError('short read')
    return r.content


def session():
    if not hasattr(LOCAL, 's'):
        LOCAL.s = requests.Session()
    return LOCAL.s


def index(row, collection):
    from astropy.io.votable import parse_single_table
    path = OUT/'index'/f'{row.name}_{collection}.csv'
    if path.exists():
        return pd.read_csv(path)
    r = requests.get('https://irsa.ipac.caltech.edu/SIA', params=dict(COLLECTION=collection, POS=f'CIRCLE {row.ra} {row.dec} 0.00001'), timeout=120)
    r.raise_for_status()
    d = parse_single_table(io.BytesIO(r.content)).to_table(use_names_over_ids=True).to_pandas()
    for c in d.select_dtypes('object'):
        d[c] = d[c].map(lambda v: v.decode() if isinstance(v, bytes) else v)
    d = d[['obs_id', 'access_url', 'dataproduct_subtype', 't_min', 't_max', 'em_min', 'em_max', 'energy_bandpassname']] if len(d) else pd.DataFrame(columns=['access_url'])
    path.parent.mkdir(exist_ok=True)
    d.to_csv(path, index=False)
    return d


Row = namedtuple('Row', 'name ra dec')


def fetch(item):
    row, collection, url = item
    row = Row(*row)
    key = hashlib.sha256(url.encode()).hexdigest()[:20]
    folder = OUT/'images'/row.name
    folder.mkdir(parents=True, exist_ok=True)
    record = folder/f'{key}.json'
    if record.exists():
        try:
            old = json.loads(record.read_text())
            if old['status'] in ('accepted', 'quality_rejected'):
                return old
        except (ValueError, KeyError):
            pass
    cut = url.split('?')[0]+f'?center={row.ra},{row.dec}&size=100arcsec&gzip=true'
    result = dict(name=row.name, collection=collection, url=cut, status='error')
    for attempt in range(3):
        try:
            m = extract_cloud(url, row.ra, row.dec)
            result.update(status='accepted' if m else 'quality_rejected', measurement=m, method='s3 ranges')
            result.pop('error', None)
            break
        except Exception as e:
            result['error'] = f'{type(e).__name__}: {e}'[:300]
            time.sleep(2*(attempt+1))
    tmp = record.with_suffix('.tmp')
    tmp.write_text(json.dumps(result))
    tmp.replace(record)
    return result


def run_index(t):
    rows = []
    jobs = [(r, c) for r in t.itertuples() for c in COLLECTIONS]
    with ThreadPoolExecutor(4) as pool:
        fut = {pool.submit(index, r, c): (r, c) for r, c in jobs}
        for f in as_completed(fut):
            r, c = fut[f]
            try:
                d = f.result()
                rows.append(dict(name=r.name, collection=c, images=len(d), first=d.t_min.min() if len(d) else np.nan, last=d.t_max.max() if len(d) else np.nan))
            except Exception as e:
                rows.append(dict(name=r.name, collection=c, images=-1, error=str(e)[:200]))
    s = pd.DataFrame(rows).sort_values(['name', 'collection'])
    s.to_csv(OUT/'coverage.csv', index=False)
    print(s.groupby('collection').images.agg(['sum', 'median', lambda v: (v > 0).sum()]))
    return s


def run_fetch(t, workers=150):
    tasks = []
    for c in COLLECTIONS:                                    # newest collection first, round-robin over targets
        groups = []
        for r in t.itertuples():
            d = index(r, c)
            groups.append([((r.name, r.ra, r.dec), c, u) for u in sorted(set(d.access_url.dropna()))] if len(d) else [])
        tasks += [x for batch in zip_longest(*groups) for x in batch if x is not None]
    done = errors = 0
    t0 = time.time()
    with ThreadPoolExecutor(workers) as pool:                  # latency-bound (many small range reads per file), so many threads
        for f in as_completed([pool.submit(fetch, x) for x in tasks]):
            done += 1
            errors += f.result()['status'] == 'error'
            if done % 500 == 0:
                print(f'{done}/{len(tasks)} errors {errors} {time.time()-t0:.0f}s', flush=True)
    print(f'finished {done}/{len(tasks)} errors {errors}', flush=True)


def run_collect(t):
    rows, status = [], []
    for r in t.itertuples():
        rec = [json.loads(f.read_text()) for f in (OUT/'images'/r.name).glob('*.json')] if (OUT/'images'/r.name).exists() else []
        for x in rec:
            if x['status'] == 'accepted':
                rows.append(dict(name=r.name, collection=x['collection'], **x['measurement']))
        for c in COLLECTIONS:
            k = [x for x in rec if x['collection'] == c]
            status.append(dict(name=r.name, collection=c, processed=len(k), accepted=sum(x['status'] == 'accepted' for x in k),
                               rejected=sum(x['status'] == 'quality_rejected' for x in k), errors=sum(x['status'] == 'error' for x in k)))
    d = pd.DataFrame(rows).sort_values(['name', 'mjd', 'wavelength_um'])
    d.to_csv(OUT/'spherex_photometry.csv', index=False)
    s = pd.DataFrame(status)
    s.to_csv(OUT/'spherex_status.csv', index=False)
    print(len(d), 'measurements for', d.name.nunique(), 'targets')
    print(s.groupby('collection')[['processed', 'accepted', 'rejected', 'errors']].sum())


if __name__ == '__main__':
    stages = sys.argv[1:]
    sys.path.insert(0, str(HERE))
    t = targets() if 'targets' in stages or not (OUT/'targets.csv').exists() else pd.read_csv(OUT/'targets.csv')
    if 'index' in stages:
        run_index(t)
    if 'fetch' in stages:
        run_fetch(t)
    if 'collect' in stages:
        run_collect(t)
