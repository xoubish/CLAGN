"""Does a manifold trained only on quasars know more than the published one?

Reruns the notebook 20 tests with positions from the retrained map (retrain_manifold.py) next to the
published positions, for the same objects. Writes outputs/manifold_retrained_20261216/.
"""
from pathlib import Path
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import manifold_map as MM

HERE = Path(__file__).resolve().parent; DATA = HERE.parent/'data'; O = HERE/'outputs'
NEW = DATA/'manifold_quasar_20261216'; OUT = O/'manifold_retrained_20261216'; OUT.mkdir(exist_ok=True)
QUANT = MM.QUANT+[('direct_size', 'size of Hβ/[O III] change, direct (dex)'), ('direct', 'Hβ/[O III] change, direct, signed (dex)')]


def positions():
    tr = pd.read_csv(NEW/'training_embedding.csv'); pr = pd.read_csv(NEW/'projected.csv')
    held = pr[pr.set.eq('pool held out')].rename(columns=dict(id='poolid'))[['poolid', 'x', 'y']]
    p = pd.concat([tr.assign(trained=True), held.assign(trained=False)]); p['name'] = 'P'+p.poolid.astype(float).astype(int).astype(str)
    return p.rename(columns=dict(x='new_x', y='new_y')), pr


def run():
    pos, pr = positions(); t = MM.reference()
    d = pd.read_csv(O/'tail_checks_20261215/direct_sample.csv')[['name', 'd']].rename(columns=dict(d='direct')); d['direct_size'] = abs(d.direct)
    t = t.merge(d, on='name', how='left').merge(pos[['name', 'new_x', 'new_y', 'trained']], on='name', how='left')
    print('reference objects', len(t), '| with a new position', t.new_x.notna().sum()); t = t.dropna(subset=['new_x'])
    rows = []
    for y, label in QUANT:
        n, old, p_old = MM.skill(t, y, ['umap_x', 'umap_y'], shuffles=200); _, new, p_new = MM.skill(t, y, ['new_x', 'new_y'], shuffles=200)
        _, wise, _ = MM.skill(t, y, ['ampW1', 'dW1_full'])
        rows.append(dict(quantity=label, n=n, r2_published=old, p_published=p_old, r2_retrained=new, p_retrained=p_new, r2_two_wise_numbers=wise))
    r = pd.DataFrame(rows); r.to_csv(OUT/'skill.csv', index=False); pd.set_option('display.width', 250); print(r.round(3).to_string())
    t.to_csv(OUT/'reference.csv', index=False)
    # the transform check: training objects sent back through the projection
    c = pr[pr.set.eq('training check')].copy(); c['poolid'] = c.id.astype(float).astype(int); c = c.merge(pos, on='poolid'); off = np.hypot(c.x-c.new_x, c.y-c.new_y)
    span = np.hypot(np.ptp(pos.new_x), np.ptp(pos.new_y)); print('projection check: median offset', round(off.median(), 2), '90th percentile', round(off.quantile(.9), 2), 'map diagonal', round(span, 1))
    # where the known changing-look objects fall on the new map
    a = pd.read_csv(DATA/'sampleA_embedding_objectid.csv')[['objectid', 'labels', 'is_known_clagn']]
    pub = pr[pr.set.eq('published training sample')].copy(); pub['objectid'] = pub.id.astype(float).astype(int); pub = pub.merge(a, on='objectid')
    z = pd.read_csv(DATA/'zeltyn_embedding_full.csv'); print(list(z.columns)[:12])
    sample = pd.read_csv(O/'paper_sample.csv'); m = pd.read_csv(DATA/'master_list_scored.csv', low_memory=False); m = m[m.source_catalog.eq('DR16_QSO')]
    import astropy.units as u; from astropy.coordinates import SkyCoord
    i, sep, _ = SkyCoord(sample.ra.values*u.deg, sample.dec.values*u.deg).match_to_catalog_sky(SkyCoord(m.ra.values*u.deg, m.dec.values*u.deg))
    sample['pool_name'] = np.where(sep.arcsec < 2, m.name.values[i], ''); sample = sample.merge(pos[['name', 'new_x', 'new_y']].rename(columns=dict(name='pool_name')), on='pool_name', how='left')
    extra = pr[pr.set.eq('extra')].set_index('id')
    for n in extra.index: sample.loc[sample.name.eq(n), ['new_x', 'new_y']] = extra.loc[n, ['x', 'y']].values
    sample.to_csv(OUT/'palomar.csv', index=False); pub.to_csv(OUT/'published_sample_on_new_map.csv', index=False)
    print('Palomar with a new position:', sample.new_x.notna().sum(), 'of', len(sample))
    # how concentrated are the known changing-look objects? share of them inside the densest tenth of the map by their own density
    from sklearn.neighbors import NearestNeighbors
    def concentration(xy_all, xy_cl, k=50):
        nn = NearestNeighbors(n_neighbors=k).fit(np.vstack([xy_all, xy_cl])); lab = np.r_[np.zeros(len(xy_all)), np.ones(len(xy_cl))]
        _, idx = nn.kneighbors(xy_cl); frac = lab[idx[:, 1:]].mean(axis=1); return frac.mean()/(len(xy_cl)/(len(xy_all)+len(xy_cl)))
    cl = pub[pub.is_known_clagn]; rest = pub[~pub.is_known_clagn]
    ao = pd.read_csv(DATA/'sampleA_embedding_objectid.csv'); co = ao[ao.is_known_clagn]; ro = ao[~ao.is_known_clagn]
    print('clustering of the', len(cl), 'labelled changing-look objects among the published training sample (1 = none):',
          'published map', round(concentration(ro[['umap_x', 'umap_y']].values, co[['umap_x', 'umap_y']].values), 2),
          '| retrained map', round(concentration(rest[['x', 'y']].values, cl[['x', 'y']].values), 2))
    figure(t, pos, sample, pub)


def figure(t, pos, sample, pub):
    fig, ax = plt.subplots(2, 3, figsize=(13, 8.2)); ax = ax.ravel()
    def base(a): a.scatter(pos.new_x, pos.new_y, s=1, color='#dddddd', linewidths=0, rasterized=True); a.set_xticks([]); a.set_yticks([])
    a = ax[0]; base(a); cl = pub[pub.is_known_clagn]
    a.scatter(cl.x, cl.y, s=10, color='#0072B2', linewidths=0, label=f'Labelled turn-on/off ({len(cl)})')
    a.scatter(sample.new_x, sample.new_y, s=20, color='#D55E00', edgecolor='k', linewidths=.4, label=f'Palomar ({sample.new_x.notna().sum()})')
    a.set_title('Retrained map: 17,227 quasars', fontsize=10); a.legend(fontsize=7, frameon=False)
    for a, (y, label, signed) in zip(ax[1:], [('z', 'Redshift', False), ('LOGL5100', 'log L5100', False), ('ampW1', 'W1 amplitude', False), ('direct_size', 'Size of Hβ/[O III] change (dex)', False), ('direct', 'Hβ/[O III] change, signed (dex)', True)]):
        base(a); d = t.dropna(subset=[y]); lo, hi = np.percentile(d[y], [5, 95])
        if signed: hi = max(abs(lo), abs(hi)); lo = -hi
        hb = a.hexbin(d.new_x, d.new_y, C=d[y], reduce_C_function=np.median, gridsize=20, mincnt=4, cmap='RdBu_r' if signed else 'viridis', vmin=lo, vmax=hi, linewidths=0)
        fig.colorbar(hb, ax=a, fraction=.045, pad=.01); a.set_title(label, fontsize=10)
    fig.tight_layout(); fig.savefig(OUT/'retrained_maps.png', dpi=150); plt.close(fig)


if __name__ == '__main__':
    run()
