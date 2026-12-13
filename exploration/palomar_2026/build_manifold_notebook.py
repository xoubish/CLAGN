"""Offline interactive manifold explorer and executed-notebook source."""
import html
import json
import numpy as np
import pandas as pd
import nbformat as nb
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import plotly.graph_objects as go
from manifold_inputs import HERE, ROOT, OUT


def read():
    d=pd.read_csv(OUT/'source_features.csv');a=pd.read_csv(ROOT/'data/sampleA_embedding_objectid.csv')
    registry=pd.read_csv(OUT/'feature_registry.csv')
    return d,a,registry


def panel(ax,d,a,key,label,annotate=False):
    ax.scatter(a.umap_x,a.umap_y,s=2,c='#bec5ce',alpha=.35,rasterized=True)
    mapped=d.umap_x.notna()&d.umap_y.notna();valid=mapped&d[key].notna();missing=mapped&~valid
    ax.scatter(d.loc[missing,'umap_x'],d.loc[missing,'umap_y'],s=22,c='#e0e0e0',edgecolors='#888',linewidths=.4)
    vals=d.loc[valid,key]
    if len(vals):
        lo,hi=vals.quantile([.05,.95])
        if lo==hi:lo,hi=vals.min(),vals.max()+1e-6
        for tag,marker in [('main','o'),('JWST','^')]:
            q=d.loc[valid&d.program_tag.eq(tag)]
            sc=ax.scatter(q.umap_x,q.umap_y,c=q[key],s=35,marker=marker,cmap='viridis',vmin=lo,vmax=hi,edgecolors='black',linewidths=.35)
        plt.colorbar(sc,ax=ax,shrink=.75,extend='both')
    if annotate:
        for r in d.loc[d.name.isin(['P1823','P8205','P12889','P9694'])&mapped].itertuples():
            ax.annotate(r.name,(r.umap_x,r.umap_y),xytext=(4,5),textcoords='offset points',fontsize=7)
    ax.set_title(label+f'\n{valid.sum()} measured / {mapped.sum()} mapped',fontsize=9)
    ax.set_xlabel('Frozen UMAP 1');ax.set_ylabel('Frozen UMAP 2');ax.set_aspect('equal',adjustable='datalim')


def figures(d,a,registry):
    selected=[('z','Redshift'),('fvar_w1','W1 fractional variability: original GP'),
        ('input_w1_delta_mag','Historical W1 change (+ = fading)'),('pal_index__MgII','Palomar Mg II pseudo-EW [Å]'),
        ('delta_latest__MgII','Δ Mg II pseudo-EW vs latest archive [Å]'),('delta_fit_latest__hb','Δ broad Hβ EW: conditional model [Å]')]
    fig,axes=plt.subplots(2,3,figsize=(15,9),layout='constrained')
    for ax,(key,label) in zip(axes.flat,selected):panel(ax,d,a,key,label,key=='z')
    fig.suptitle('Palomar sample on the frozen WISE W1 manifold\nCircles: main; triangles: JWST; gray outlined points: unavailable metric. Two targets remain unmapped.',fontsize=12)
    fig.savefig(OUT/'manifold_overview.png',dpi=160);fig.savefig(OUT/'manifold_overview.pdf');plt.close(fig)
    fig,ax=plt.subplots(figsize=(10,6),layout='constrained')
    ax.scatter(a.umap_x,a.umap_y,s=3,c='#c8ced7',alpha=.45)
    for group,color in [('Zeltyn region only','#cb7930'),('turn-on/off region only','#1c8097'),('neither predefined region','#7d5daf')]:
        q=d.loc[d.frozen_region.eq(group)]
        for tag,marker in [('main','o'),('JWST','^')]:
            s=q.loc[q.program_tag.eq(tag)]
            ax.scatter(s.umap_x,s.umap_y,c=color,marker=marker,s=45,edgecolors='black',linewidths=.4,label=f'{group}; {tag} (n={len(s)})')
    ax.legend(fontsize=8,loc='upper left');ax.set_xlabel('Frozen UMAP 1');ax.set_ylabel('Frozen UMAP 2')
    ax.set_title('Observed sources in the predefined WISE selection regions\n93 mapped; two JWST targets remain unmapped')
    ax.set_aspect('equal',adjustable='datalim');fig.savefig(OUT/'region_map.png',dpi=160);plt.close(fig)
    groups=[x for x in ['Zeltyn region only','turn-on/off region only','both predefined regions','neither predefined region'] if x in set(d.frozen_region)]
    labels={'Zeltyn region only':'Zeltyn\nregion','turn-on/off region only':'Turn-on/off\nregion',
            'both predefined regions':'Both','neither predefined region':'Neither'}
    fig,axes=plt.subplots(1,4,figsize=(14,4),layout='constrained')
    for ax,(key,title) in zip(axes,[('z','Redshift'),('fvar_w1','Input W1 fractional variability'),('input_w1_delta_mag','Input W1 change (+ = fading)'),('pal_index__MgII','Palomar Mg II pseudo-EW [Å]')]):
        vals=[d.loc[d.frozen_region.eq(g),key].dropna().to_numpy() for g in groups]
        ax.boxplot(vals,tick_labels=[labels[g]+f'\nn={len(v)}' for g,v in zip(groups,vals)],showfliers=False)
        rng=np.random.default_rng(81)
        for i,v in enumerate(vals):ax.scatter(i+1+rng.uniform(-.16,.16,len(v)),v,s=12,alpha=.6)
        ax.set_title(title,fontsize=10);ax.tick_params(axis='x',labelsize=8)
    fig.suptitle('Pre-existing selection regions: descriptive comparisons, not newly discovered physical classes',fontsize=11)
    fig.savefig(OUT/'regional_comparisons.png',dpi=150);plt.close(fig)
    ranking=pd.read_csv(OUT/'same_sample_context_ranking.csv')
    labels=dict(zip(registry.key,registry.label))
    fig,ax=plt.subplots(figsize=(11,4.5),layout='constrained')
    ax.barh([labels[k] for k in ranking.key],ranking.moran_I,color=['#d98630' if k=='z' else '#286a80' for k in ranking.key])
    ax.invert_yaxis();ax.set_xlabel('Rank spatial association (Moran I); not a variance fraction or causal importance')
    ax.set_title(f'What most closely follows the map? Same {ranking.n.iloc[0]} sources for every variable',fontsize=11)
    fig.savefig(OUT/'same_sample_ranking.png',dpi=150);plt.close(fig)
    phot=pd.read_csv(HERE/'outputs/photometry.csv')
    fig,axes=plt.subplots(len(groups),1,figsize=(11,2.5*len(groups)),sharex=True,layout='constrained')
    for ax,group in zip(np.atleast_1d(axes),groups):
        for name in d.loc[d.frozen_region.eq(group),'name']:
            q=phot.loc[phot.name.eq(name)&phot.band.eq('W1')&phot.stream.eq('NEOWISE visits')].sort_values('mjd')
            if len(q)>5:
                ax.plot(q.mjd,10**(-.4*(q.value-q.value.median())),lw=.7,alpha=.35)
        ax.set_ylabel('W1 / median flux');ax.set_title(group,fontsize=10);ax.grid(alpha=.15)
    np.atleast_1d(axes)[-1].set_xlabel('MJD; NEOWISE histories, extending later than the original unWISE input')
    fig.suptitle('Light-curve diversity within each pre-existing region\nThese display curves are median-normalized; they are not the GP inputs used to construct the manifold.',fontsize=11)
    fig.savefig(OUT/'regional_wise_histories.png',dpi=150);plt.close(fig)
    comparisons=[('fvar_w1','pal_index__MgII',False),('input_w1_delta_mag','pal_index__MgII',False),
        ('fvar_w1','pal_fit__hb',False),('input_w1_delta_mag','pal_fit__hb',False),
        ('w1_delta_last3_first3','delta_latest__MgII',False),('w1_amplitude_90_10','delta_fit_latest__hb',True)]
    fig,axes=plt.subplots(2,3,figsize=(15,9),layout='constrained')
    for ax,(x,y,absolute) in zip(axes.flat,comparisons):
        q=d.dropna(subset=[x,y,'z'])
        for tag,marker in [('main','o'),('JWST','^')]:
            s=q.loc[q.program_tag.eq(tag)]
            sc=ax.scatter(s[x],s[y].abs() if absolute else s[y],c=s.z,vmin=0,vmax=d.z.max(),cmap='viridis',marker=marker,s=25,edgecolors='black',linewidths=.3)
        ax.set_xlabel(labels[x],fontsize=8);ax.set_ylabel(('Absolute ' if absolute else '')+labels[y],fontsize=8)
        ax.set_title(f'{len(q)} usable sources',fontsize=10);plt.colorbar(sc,ax=ax,shrink=.8,label='Redshift')
    fig.suptitle('Direct WISE–spectral comparisons: exploratory indices and conditional models\nCircles: main; triangles: JWST. No spectral association survives the comparison correction.',fontsize=12)
    fig.savefig(OUT/'direct_wise_spectral.png',dpi=150);plt.close(fig)


def interactive(d,a,registry):
    rows=[]
    for r in registry.itertuples():
        n=int((d.umap_x.notna()&d[r.key].notna()).sum())
        if n:rows.append((r.key,r.label,n,r.detail))
    # Keep all points visible; measured/missing traces update with the selector.
    def payload(key):
        valid=d.umap_x.notna()&d[key].notna();missing=d.umap_x.notna()&~valid
        arrays=[]
        for mask in [missing,valid]:
            q=d.loc[mask]
            arrays.append(dict(x=q.umap_x.tolist(),y=q.umap_y.tolist(),
                customdata=q[['name','program_tag','z','frozen_region','palomar_epoch']].values.tolist(),
                symbol=np.where(q.program_tag.eq('JWST'),'triangle-up','circle').tolist()))
        assert len(arrays[0]['x'])+len(arrays[1]['x'])==93
        vals=d.loc[valid,key];lo,hi=vals.quantile([.05,.95])
        if lo==hi:lo,hi=vals.min(),vals.max()+1e-6
        return arrays,vals.tolist(),float(lo),float(hi)
    ar,values,lo,hi=payload('z')
    fig=go.Figure()
    fig.add_trace(go.Scattergl(x=a.umap_x,y=a.umap_y,mode='markers',name='Frozen training background',
        marker=dict(size=3,color='#ccd2dc',opacity=.4),hoverinfo='skip'))
    hover='<b>%{customdata[0]}</b><br>Program: %{customdata[1]}<br>z=%{customdata[2]:.4f}<br>%{customdata[3]}<br>%{customdata[4]}<extra></extra>'
    for i,(item,name) in enumerate(zip(ar,['Unavailable metric','Observed sample'])):
        marker=dict(size=10,symbol=item['symbol'],line=dict(width=.7,color='#243245'))
        if i:marker.update(color=values,colorscale='Viridis',cmin=lo,cmax=hi,showscale=True,colorbar=dict(title='Value'))
        else:marker.update(color='#ddd')
        fig.add_trace(go.Scatter(x=item['x'],y=item['y'],customdata=item['customdata'],mode='markers',name=name,
            marker=marker,hovertemplate=hover.replace('<extra></extra>',('<br>Value: %{marker.color:.4g}' if i else '<br>Selected measurement unavailable')+'<extra></extra>')))
    buttons=[]
    for key,label,n,detail in rows:
        ar,values,lo,hi=payload(key)
        update={'x':[ar[0]['x'],ar[1]['x']],'y':[ar[0]['y'],ar[1]['y']],
            'customdata':[ar[0]['customdata'],ar[1]['customdata']],
            'marker.symbol':[ar[0]['symbol'],ar[1]['symbol']],
            'marker.color':['#ddd',values],'marker.cmin':[None,lo],'marker.cmax':[None,hi]}
        buttons.append(dict(label=f'{label} (n={n})',method='update',args=[update,{'title':{'text':label+f'<br><sup>{n} usable objects; colors clipped at 5–95%; hover for actual value</sup>'}},[1,2]]))
    fig.update_layout(title='Redshift — all 95 accounted for; 93 mapped',height=740,template='plotly_white',
        xaxis_title='Frozen UMAP 1',yaxis_title='Frozen UMAP 2',
        updatemenus=[dict(buttons=buttons,direction='down',x=0,y=1.13,xanchor='left',yanchor='top')],
        legend=dict(orientation='h',y=-.12),margin=dict(t=145,b=90),uirevision='frozen_manifold')
    fig.update_yaxes(scaleanchor='x',scaleratio=1)
    body=fig.to_html(full_html=False,include_plotlyjs=True,div_id='manifold-map')
    unmapped=d.loc[d.umap_x.isna(),['name','z','program_tag']].to_html(index=False)
    source_links=d[['name','program_tag','z','frozen_region','coordinate_source']].copy()
    source_links['name']=source_links.name.map(lambda n:f'<a href="../full_spectrum_review_20261108/sources/{html.escape(n)}.html">{html.escape(n)}</a>')
    assert all((OUT.parent/'full_spectrum_review_20261108/sources'/f'{n}.html').exists() for n in d.name)
    (OUT/'explorer_validation.json').write_text(json.dumps(dict(source_count=len(d),mapped=93,selectors=len(rows),all_selectors_preserve_mapped_objects=True,all_source_links_exist=True),indent=2))
    header='''<!doctype html><html><head><meta charset="utf-8"><title>Palomar on the WISE manifold</title>
<style>body{font:16px system-ui;color:#243245;max-width:1450px;margin:2rem auto;padding:0 1rem;line-height:1.5}table{border-collapse:collapse}td,th{padding:.35rem .6rem;border-bottom:1px solid #ddd}a{color:#176485}.note{background:#eef3f7;padding:1rem;border-radius:6px}</style></head><body>
<h1>Palomar spectroscopy on the frozen WISE W1 manifold</h1>
<p>All 95 eligible targets are accounted for: 93 have valid coordinates. Choose a color variable, hover for source identity and redshift, and click a target for its full-spectrum page. Circles mark main-tagged targets; triangles mark JWST targets. Gray outlined points lack the selected measurement.</p>
<p class="note">This is an exploratory view. Line indices are blended-region proxies; existing broad-line fits are conditional models. Flux proxies are not calibrated luminosities. The first/latest reference spectra are chosen by date before looking at line changes. The map is frozen; its pre-existing region labels are not classifications of the new spectra. Apparent distances and islands are not proof of distinct physical populations.</p>
<p><a href="../../MANIFOLD_REVIEW_20261112.md">Methods and findings</a> · <a href="../html/07_wise_manifold_and_spectra.html">Executed notebook in HTML</a> · <a href="source_features.csv">All source measurements</a> · <a href="spatial_associations.csv">Association tests and unavailable cases</a></p>'''
    footer='''<p id="selected-source">Click an observed point to open its source link here.</p>
<script>document.getElementById('manifold-map').on('plotly_click', function(e){let d=e.points[0].customdata;if(!d)return;let p=document.getElementById('selected-source');p.textContent='Selected: '+d[0]+' — ';let a=document.createElement('a');a.textContent='Open full spectral history';a.href='../full_spectrum_review_20261108/sources/'+encodeURIComponent(d[0])+'.html';a.target='_blank';p.appendChild(a);});</script>'''
    (OUT/'manifold_explorer.html').write_text(header+body+footer+'<h2>Unmapped targets</h2><p>Both have 16 unWISE W1 samples. The original GP/clip-max preprocessing gives a degenerate normalization; no substitute coordinates are assigned.</p>'+unmapped+'<h2>All 95 sources</h2>'+source_links.to_html(index=False,escape=False)+'</body></html>')


def notebook():
    md=nb.v4.new_markdown_cell;code=nb.v4.new_code_cell
    cells=[md('''# WISE manifold, redshift, and spectral evolution across all 95 Palomar targets

Start with the [interactive manifold explorer](../outputs/manifold_review_20261112/manifold_explorer.html): select redshift, WISE variability, Palomar indices/conditional fits, or changes from dated archival epochs. Hover identifies each source; clicking links to its full spectral history. [Methods and findings](../MANIFOLD_REVIEW_20261112.md).

The original **W1-only** model is frozen. 87 coordinates were recovered from existing records, six objects were projected through the same saved model and preprocessing, and two are explicitly unmapped because that preprocessing failed. All 95 remain in the audit. This is not a newly fitted map of the observed targets.
'''),code('''from pathlib import Path
from notebook_workspace import save_reference
import pandas as pd
import numpy as np
from IPython.display import display, Image
ROOT=next(p for p in [Path.cwd(),*Path.cwd().parents] if (p/'scripts/observed_ngps.py').exists())
OUT=ROOT/'exploration/palomar_2026/outputs/manifold_review_20261112'
sources=pd.read_csv(OUT/'source_features.csv')
registry=pd.read_csv(OUT/'feature_registry.csv')
tests=pd.read_csv(OUT/'spatial_associations.csv')
pd.set_option('display.max_rows',100)
display(sources.groupby(['frozen_region','program_tag']).size().unstack(fill_value=0))
display(sources.loc[sources.umap_x.isna(),['name','z','coordinate_source']])
'''),code('''display(Image(filename=str(OUT/'manifold_overview.png')))
display(Image(filename=str(OUT/'region_map.png')))
display(Image(filename=str(OUT/'regional_comparisons.png')))
'''),md('''## What separates sources most?

The statistic asks whether nearby observed sources have similar values of a property. It is rank-based Moran I with eight neighbors, not a physical axis, causal importance, or fraction of variance explained. All properties in the ranking below use the **same objects**. The W1 descriptors overlap the data that built the map, so their association is an internal description, not an independent prediction.

Region labels were defined before these spectra and influenced selection. They should not be interpreted as newly discovered source classes. The full manifold paper describes the training sample; redshift effects within this selected follow-up sample may differ from those in the training population.
'''),code('''display(Image(filename=str(OUT/'same_sample_ranking.png')))
display(pd.read_csv(OUT/'same_sample_context_ranking.csv'))
display(pd.read_csv(OUT/'regional_properties.csv').query("feature == 'z'"))
display(Image(filename=str(OUT/'regional_wise_histories.png')))
'''),md('''## Current spectra versus historical changes

For each object, the latest Palomar visit is chosen by date. Its first and latest retained archival references are chosen before checking feature availability. Historical SDSS comparisons use the first and last distinct retained SDSS epochs. Missing coverage is never replaced by a zero, and an earlier convenient spectrum is not substituted for a missing endpoint measurement.

Pseudo-EW changes use the saved common-support/resolution comparisons. Broad-line EWs/fluxes are supplementary **existing conditional fits**, requiring native errors, a supported window, optimizer convergence and reduced χ² below 5. Their model-range audit is provided separately; they are not publication-ready decompositions. EW, local flux and broad-component flux are different quantities.
'''),code('''FEATURE='MgII'  # e.g. Hbeta, Hgamma, FeII4570, OIII5008, Gband
keys=[f'pal_index__{FEATURE}',f'delta_latest__{FEATURE}',f'delta_first__{FEATURE}',f'delta_sdss__{FEATURE}']
display(tests.loc[tests.key.isin(keys),['key','mode','n','status','moran_I','p_permutation','q_global']])
display(tests.loc[tests.key.str.contains('mgii'),['key','mode','n','status','moran_I','q_global']])
display(sources[['name','z','frozen_region']+keys].sort_values('name'))
'''),md('''## Redshift and measurement-selection checks

`raw` uses the ranked measured values. `redshift` removes a cubic function of redshift. `extended` additionally accounts for W1 magnitude, Palomar S/N, JWST membership, and (for changes) elapsed rest-frame time; index-change tests also account for the old index. These are exploratory nuisance adjustments, not a physical model of luminosity, host light, cadence or selection.

4,999 residual permutations with nuisance refitting test positive spatial association. `q_global` adjusts across **all tested raw and adjusted spatial hypotheses**; unavailable tests remain in the table. The residual permutation assumes approximate exchangeability and the measurements still have heterogeneous uncertainties. No small nominal p-value should be advertised alone. Spectral absence of significance is not proof of no physical relationship.
'''),code('''display(tests.loc[tests.status.eq('tested')].sort_values('q_global')[
    ['label','family','mode','n','moran_I','p_permutation','q_global']].head(35))
display(tests.groupby(['family','status']).size().unstack(fill_value=0))
sensitivity=pd.read_csv(OUT/'neighborhood_sensitivity.csv')
display(sensitivity.loc[sensitivity.key.isin(['z','fvar_w1','pal_index__MgII','delta_fit_latest__mgii'])])
'''),md('''## Direct WISE–spectral associations

A lack of smooth spatial structure is not itself a test of every line–WISE relationship. These supplementary rank correlations compare four WISE descriptors with Mg II, Balmer, optical Fe II and [O III] indices, and the existing broad-line EWs. Changes are tested both with their sign and as absolute changes. Each test uses one value per source, including unmapped objects when their WISE/spectral measurements exist. Redshift adjustment removes a cubic function of z from both ranked variables. These two-sided tests use 4,999 residual permutations. `q_direct` adjusts this family; `q_all_screen` adjusts jointly with all map tests. No spectral measurement currently survives either correction.
'''),code('''display(Image(filename=str(OUT/'direct_wise_spectral.png')))
direct=pd.read_csv(OUT/'direct_wise_spectral_associations.csv')
display(direct.loc[direct.status.eq('tested')].sort_values('q_all_screen').head(20))
display(direct.loc[direct.key.eq('pal_index__MgII')])
'''),md('''## Inspect an individual object

The comparison dates, relevant time gaps and absent metrics remain visible. WISE history used by the original model largely ends around 2020; the newer NEOWISE context ends around 2024, before Palomar 2026. A map of earlier evolution need not encode the instantaneous 2026 line state. Do not claim a prospective blind test: targeting was influenced by the map and these spectra have been inspected.
'''),code('''SOURCE='P1823'
columns=['name','z','program_tag','coordinate_source','umap_x','umap_y','frozen_region',
    'fvar_w1','input_w1_delta_mag','w1_amplitude_90_10','w1_delta_last3_first3',
    'palomar_epoch','first_archive_epoch','latest_archive_epoch','sdss_first_epoch','sdss_latest_epoch',
    'first_rest_gap_years','latest_rest_gap_years','wise_to_palomar_rest_years',
    'pal_index__MgII','delta_latest__MgII','delta_first__MgII','delta_sdss__MgII']
display(sources.loc[sources.name.eq(SOURCE),columns].T)
display(pd.read_csv(OUT/'conditional_fit_audit.csv').query('name == @SOURCE'))
'''),md('''## How this contributes to the paper

The manifold provides a record of earlier infrared behavior. The new spectroscopy tests how that behavior relates to present line properties and dated changes. The next physical analysis should use calibrated line measurements, continuum/host separation, and matched redshift/brightness/coverage comparisons. The source-level tables here retain all 95 and identify the available comparisons without selecting on interesting line outcomes.

See the [original local manifold paper](../../../reference/papers/Hemmati_2026_ApJ_998_130.pdf) and [UMAP's cautions about interpreting apparent clusters](https://umap-learn.readthedocs.io/en/latest/clustering.html). No training labels or region names establish a changing-look classification for these spectra.
''')]
    book=nb.v4.new_notebook(cells=cells,metadata={'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'}})
    save_reference(book, '07_wise_manifold_and_spectra')


if __name__=='__main__':
    d,a,r=read();figures(d,a,r);interactive(d,a,r);notebook()
    print('Built interactive explorer, six figure sets, and manifold notebook.')
