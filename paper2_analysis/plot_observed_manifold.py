"""Overlay delivered Palomar targets on the existing WISE embedding (no refit)."""
from pathlib import Path
import hashlib
import json
import re

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(__file__).resolve().parent / 'outputs/observed_manifold'


def main():
    inputs = {}
    def track(path):
        inputs[str(path.relative_to(ROOT))] = hashlib.sha256(path.read_bytes()).hexdigest()
        return path
    text = track(ROOT / 'docs/index.html').read_text()
    payload = json.loads(re.search(r'<script id="candidate-data"[^>]*>(.*?)</script>', text, re.S)[1])
    page = pd.DataFrame(payload['targets']).rename(columns={'ux': 'umap_x', 'uy': 'umap_y'})
    page['catalog'] = 'observing page'
    master = pd.read_csv(track(ROOT / 'data/master_list_scored.csv'), low_memory=False)
    master['catalog'] = 'master_list_scored.csv'
    zeltyn = pd.read_csv(track(ROOT / 'data/zeltyn_embedding_full.csv')).rename(columns={'Name': 'name'})
    zeltyn['catalog'] = 'zeltyn_embedding_full.csv'
    cols = ['name', 'ra', 'dec', 'umap_x', 'umap_y', 'catalog']
    pool = pd.concat([page[cols], master[cols], zeltyn[cols]], ignore_index=True)
    pool = pool[np.isfinite(pool[['ra', 'dec', 'umap_x', 'umap_y']]).all(axis=1)].reset_index(drop=True)
    positions = SkyCoord(pool.ra.to_numpy()*u.deg, pool.dec.to_numpy()*u.deg)
    visits = []
    nights = [('sep23', 'sep23_p330e', 'observed_targets.csv'),
              ('oct26', 'oct26_feige34', 'observed_oct26_targets.csv'),
              ('oct27', 'oct27_bd284211', 'observed_oct27_targets.csv')]
    for night, folder, filename in nights:
        coords = pd.read_csv(track(ROOT / 'docs/targets' / filename)).set_index('NAME')
        for v in json.loads(track(ROOT / 'docs/observed' / folder / 'manifest.json').read_text()):
            name = v['name']
            alias = name if name in coords.index else 'J' + name
            r = coords.loc[alias]
            sky = SkyCoord(r.RA, r.DECL, unit=(u.hourangle, u.deg))
            visits.append(dict(name=name, night=night, ra=sky.ra.deg, dec=sky.dec.deg))
    visits = pd.DataFrame(visits)
    rows = []
    for name, group in visits.groupby('name', sort=True):
        first = group.iloc[0]
        sky = SkyCoord(first.ra*u.deg, first.dec*u.deg)
        sep = sky.separation(positions).arcsec
        candidates = pool[sep <= 1.5].copy()
        candidates['separation_arcsec'] = sep[sep <= 1.5]
        status = 'no stored embedding within 1.5 arcsec'
        result = dict(umap_x=np.nan, umap_y=np.nan, matched_alias='', catalog='', separation_arcsec=np.nan,
                      alternate_embedding_spread=np.nan)
        if len(candidates):
            # Prefer exact IDs with verified sky positions, then the observing-page
            # embedding. Never identify Sample A rows by the integer in a pool ID.
            candidates['exact'] = candidates.name.eq(name)
            candidates['priority'] = candidates.catalog.map({'observing page': 0, 'master_list_scored.csv': 1,
                                                              'zeltyn_embedding_full.csv': 2})
            chosen = candidates.sort_values(['priority', 'exact', 'separation_arcsec'], ascending=[True, False, True]).iloc[0]
            spread = np.hypot(candidates.umap_x-chosen.umap_x, candidates.umap_y-chosen.umap_y).max()
            # Separate catalog projections can differ for the same sky object.
            # Preserve the observing-page/master position rather than average them.
            result = dict(umap_x=chosen.umap_x, umap_y=chosen.umap_y, matched_alias=chosen['name'],
                          catalog=chosen.catalog, separation_arcsec=chosen.separation_arcsec,
                          alternate_embedding_spread=spread)
            status = 'matched'
        rows.append(dict(name=name, ra=first.ra, dec=first.dec, nights=';'.join(group.night),
                         visits=len(group), status=status, **result))
    objects = pd.DataFrame(rows)
    matched = objects[objects.status.eq('matched')]
    missing = objects[objects.status.ne('matched')]
    OUT.mkdir(parents=True, exist_ok=True)
    objects.to_csv(OUT / 'palomar_observed_manifold_matches.csv', index=False)

    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11,
                         'axes.spines.top': False, 'axes.spines.right': False})
    fig = plt.figure(figsize=(14, 8.5), facecolor='white')
    ax = fig.add_axes([.07, .12, .68, .73])
    bg = np.asarray(payload['manifold']['background'])
    ax.scatter(bg[:, 0], bg[:, 1], s=12, color='#c6ccd3', alpha=.65, linewidths=0, zorder=1)
    styles = [('sep23', 'Sep 23 only', '#2678b8', 'o'),
              ('oct26', 'Oct 26 only', '#ec8b23', '^'),
              ('oct27', 'Oct 27 only', '#158c80', 's')]
    handles = [Line2D([], [], marker='o', ls='', color='#c6ccd3', markersize=6,
                      label=f'WISE manifold background ({len(bg):,})')]
    for night, label, color, marker in styles:
        g = matched[matched.nights.eq(night)]
        ax.scatter(g.umap_x, g.umap_y, s=66, marker=marker, c=color,
                   edgecolors='white', linewidths=.65, zorder=3)
        handles.append(Line2D([], [], marker=marker, ls='', color=color, markersize=8,
                              label=f'{label} ({len(g)})'))
    repeats = matched[matched.visits > 1]
    ax.scatter(repeats.umap_x, repeats.umap_y, s=185, marker='*', c='#b43181',
               edgecolors='white', linewidths=.7, zorder=5)
    handles.append(Line2D([], [], marker='*', ls='', color='#b43181', markersize=13,
                          label=f'Observed in Sep + Oct ({len(repeats)})'))
    offsets = {'P21422': (9, 14), 'P9506': (-60, 9), 'P7947': (10, -19),
               'P9694': (10, -20), 'P14388': (12, 14), 'P17881': (-66, -19)}
    for name, offset in offsets.items():
        g = matched[matched.name.eq(name)]
        if len(g):
            r = g.iloc[0]
            ax.annotate(name, (r.umap_x, r.umap_y), xytext=offset, textcoords='offset points',
                        fontsize=9, color='#25374a', zorder=7,
                        bbox=dict(boxstyle='round,pad=.2', fc='white', ec='none', alpha=.85),
                        arrowprops=dict(arrowstyle='-', color='#64748b', lw=.7))
    ax.set(xlabel='UMAP 1', ylabel='UMAP 2')
    ax.grid(alpha=.12)
    ax.set_axisbelow(True)
    fig.text(.07, .94, 'Our Palomar targets on the WISE manifold', fontsize=23, weight='bold', color='#172b42')
    fig.text(.07, .89, f'{len(objects)} distinct targets · {len(visits)} delivered visits · September–October 2026',
             fontsize=13, color='#536477')
    fig.legend(handles=handles, loc='upper left', bbox_to_anchor=(.77, .85), frameon=False,
               fontsize=10, labelspacing=1.1, borderaxespad=0)
    fig.text(.78, .57, f'{len(matched)} / {len(objects)} located', fontsize=19, weight='bold', color='#172b42')
    fig.text(.78, .52, f'{len(missing)} without a stored position:\n\n' + '\n'.join(missing.name),
             fontsize=10, color='#536477', va='top', linespacing=1.35)
    fig.text(.07, .04, 'Existing WISE embedding; no UMAP refit. Each target is plotted once.\n'
             'Unmatched targets are listed, not assigned invented positions. Labels highlight selected science cases.',
             fontsize=10, color='#536477')
    fig.savefig(OUT / 'palomar_on_wise_manifold.png', dpi=190)
    fig.savefig(OUT / 'palomar_on_wise_manifold.pdf')
    plt.close(fig)
    (OUT / 'provenance.json').write_text(json.dumps(dict(input_sha256=inputs,
        unique_observed=len(objects), delivered_visits=len(visits), matched=len(matched),
        missing=missing.name.tolist(), coordinate_match_radius_arcsec=1.5,
        background='docs/index.html candidate-data manifold.background; unchanged embedding'), indent=2))
    print(json.dumps(dict(observed=len(objects), visits=len(visits), matched=len(matched),
                         missing=missing.name.tolist(), output=str(OUT)), indent=2))


if __name__ == '__main__':
    main()
