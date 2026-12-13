"""Build the four current, editable scientific review notebooks."""
from pathlib import Path
from notebook_workspace import save_reference
import nbformat as nb

HERE=Path(__file__).resolve().parent
DEST=HERE/'notebooks/reference'
NAMES=['00_evolution_overview','01_P8205_differential_evolution','02_P12889_halpha_degeneracy','03_all_sources_all_features']
SETUP='''from pathlib import Path
import sys, os, json
ROOT = next(p for p in [Path.cwd(), *Path.cwd().parents] if (p/'scripts/observed_ngps.py').exists())
HERE = ROOT/'exploration/palomar_2026'
os.environ['MPLCONFIGDIR'] = str(HERE/'.cache/matplotlib')
sys.path.insert(0, str(HERE))
import numpy as np
import pandas as pd
import evolution_atlas as E
import evolution_followup as F
import evolution_notebook_plots as V
import matplotlib.pyplot as plt
from IPython.display import display, Markdown, Image
%matplotlib inline
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False})
pd.set_option('display.max_columns', 16)
pd.set_option('display.max_rows', 100)
inventory = pd.read_csv(E.OUT/'epoch_inventory.csv')
measurements = pd.read_csv(E.OUT/'measurements.csv')
best = pd.read_csv(F.OUT/'best_fits.csv')
attempts = pd.read_csv(F.OUT/'all_starts.csv')
comparisons = pd.read_csv(F.OUT/'comparisons.csv')
'''


def md(text):return nb.v4.new_markdown_cell(text.strip())
def code(text):return nb.v4.new_code_cell(text.strip())
def save(name,cells):
    book=nb.v4.new_notebook(cells=cells,metadata={'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'},
        'language_info':{'name':'python','version':'3.12'}})
    save_reference(book, name)


def main():
    DEST.mkdir(parents=True,exist_ok=True)
    from build_full_spectrum_notebooks import overview_cells, feature_cells
    save(NAMES[0],overview_cells())
    save(NAMES[1],[
        md('''# P8205: does differential Hβ/Mg II evolution survive the modeling?
**Answer from this pass:** yes for the long-baseline equivalent-width contrast across the tested choices. Latest/first SDSS Mg II EW is 0.58–0.66; Hβ is 0.94–1.02. The size of the recent Hβ increase is more model dependent (Palomar/latest SDSS 1.05–1.22).

We fit all 17 retained epochs. Each family uses six starting points and identical pixels, masks and errors. The scientific comparison is the same model family across epochs. These ranges are sensitivities, not confidence intervals. No lag, ionizing-continuum reconstruction or absolute luminosity calibration is inferred.

[Overview](00_evolution_overview.ipynb) · [P12889](02_P12889_halpha_degeneracy.ipynb) · [methods and interpretation](../EVOLUTION_FOLLOWUP_20261108.md)'''),code(SETUP),
        code('''SOURCE = 'P8205'
display(inventory[inventory.name.eq(SOURCE)][['epoch_id','source','mjd','error_kind','resolution_status']])
display(pd.DataFrame({'line':['Hb','MgII'], 'tested_families':[', '.join(F.VARIANTS[k]) for k in ['Hb','MgII']]}))'''),
        md('''## 1. The iron templates really differ
`baseline` is the pinned composite distributed with PyQSOFit; `vw01` is the empirical Fe II+Fe III template A of Vestergaard & Wilkes (2001), distributed with QSFit. Both receive an added Gaussian σ=1000 km/s; `wide` uses 2000 km/s. Their intrinsic widths are not removed. They are not fully independent empirical realizations: both ultimately use I Zw 1. The original VW01 template has little/zero emission under Mg II, unlike the composite interpolation there.

`young_host` changes the stellar template; `no_host` tests removal of host components and is a stress test, not a claim of zero host light. `curved` changes the AGN continuum to `exp(alpha*log(λ/λref) + q*log(λ/λref)**2)` with q in [−8,8]. Curvature limits are finite modeling choices, not a physical prior posterior.

[VW01 paper](https://arxiv.org/abs/astro-ph/0104320) · [template documentation](https://github.com/gcalderone/qsfit/blob/ec65e1f6e878fe4a980de0a8570750fa65e30c02/IDL/qsfit/components/VW2001/ReadMe)'''),
        code('''x = np.linspace(2600,3050,1200)
fig,ax = plt.subplots(figsize=(12,4))
for variant in ['baseline','vw01','wide_fe','vw01_wide']:
    basis = F.Basis(x,np.ones(len(x)), 'MgII',variant)
    ax.plot(x,basis.base.fe,label=variant)
ax.axvspan(2720,2880,color='.8',alpha=.25,label='Primary Mg II support window')
ax.set(xlabel='Rest wavelength [Å]',ylabel='Iron template / window mean',title='Actual templates used in the fits');ax.legend()
plt.show()
display(json.loads((F.OUT/'templates/provenance.json').read_text()))'''),
        md('''## 2. Full histories: line, local continuum and EW
Read the EW and continuum panels together. A line EW measures line strength relative to its local continuum; it is not a direct luminosity. Apparent common scaling of both line fluxes at Palomar can arise from throughput. Connecting lines only guide the eye.'''),
        code('''V.history(best,SOURCE,['Hb','MgII']);plt.show()'''),
        md('''## 3. Date-defined comparisons
These endpoints are chosen by date, not by maximizing variability. All variants use the same native data for a given epoch. Flux/continuum ratios remain uncalibrated across apertures/instruments.'''),
        code('''d = comparisons[comparisons.name.eq(SOURCE)]
display(d.pivot_table(index=['line','variant','metric'],columns='comparison',values='ratio').round(3))
display(d[d.metric.eq('ew')].groupby(['line','comparison']).ratio.agg(['min','max']).round(3))
quality = best[best.name.eq(SOURCE)]
display(quality.groupby(['line','variant']).agg(epochs=('epoch_id','size'),median_reduced_chi2=('reduced_chi2','median'),
    median_host_fraction=('host_fraction','median'),converged_starts=('n_converged','sum')).round(3))
display(quality[quality.bound_indices.notna()][['epoch_id','line','variant','bound_indices','ew']].round(3))'''),
        md('''## 4. Inspect the same spectrum with different models
Change `EPOCH` to any ID in the inventory and rerun. The upper panel overlays data and full models; the middle shows broad-line components; the lower shows residuals. `previous_atlas` is the original two-start result, included so changes in the analysis are visible.'''),
        code('''EPOCH = 'P8205_SDSS_61270'  # latest SDSS; also try P8205_SDSS_51783 or P8205_NGPS_oct26
V.inspect_fit(EPOCH,'MgII',['baseline','vw01','vw01_wide','curved','no_host']);plt.show()
V.inspect_fit(EPOCH,'Hb',['baseline','wide_fe','curved','no_host']);plt.show()'''),
        md('''## 5. Every Mg II epoch: check that the conclusion is not driven by one spectrum
These panels expose residual structure in all 17 epochs. A low global χ² does not prove the pseudo-continuum or broad-line decomposition is unique.'''),
        code('''V.all_epoch_residuals(best,SOURCE,'MgII',['baseline','vw01','curved']);plt.show()'''),
        md('''## 6. Every Hβ epoch and the photometric context'''),
        code('''V.all_epoch_residuals(best,SOURCE,'Hb',['baseline','wide_fe','curved']);plt.show()
display(Image(filename=str(E.OUT/'P8205_history.png'),width=1100))
display(pd.read_csv(E.OUT/'photometry_epoch_matches.csv').query('name == @SOURCE and usable_local_anchor == True').round(3))'''),
        md('''## Interpretation and next measurement
The differential **EW history** is robust to the tested UV templates, host choices and continuum curvature. It supports further work on differential broad-line evolution. The fitted flux histories also differ, but their physical amplitudes require calibration checks. The recent Hβ EW increase can shrink from about 20% to about 5% when continuum curvature is allowed; do not quote the smaller old statistical error as covering this model uncertainty.

The next useful step is to compare consistent continuum/host estimates and imaging-supported flux scales at the archival epochs, then test line response using the actual sampling. Inspect the marked UV continuum/EW change between the two 2016 SDSS epochs specifically: the available optical history does not independently calibrate that interval. The present data and tests do not measure a reverberation lag.

### Optional refit
Normal notebook execution reads the completed experiments. Set the switch below only to deliberately recompute all P8205 and P12889 follow-up products. This overwrites that derived follow-up directory; the atlas and original spectra remain separate.'''),
        code('''RUN_REFITS = False
if RUN_REFITS:
    import subprocess
    subprocess.run([sys.executable,str(HERE/'evolution_followup.py'),'--workers','2'],check=True,
                   env={**os.environ,'OPENBLAS_NUM_THREADS':'1'})
else:
    print('Using completed local fits. Shared fitting implementation: evolution_followup.py')'''),
        md('''## Review notes
- Epochs or residual features to revisit:
- Preferred continuum/template checks:
- Is the scientific question sufficiently focused?
''')])
    save(NAMES[2],[
        md('''# P12889: why is the Hα recovery amplitude ambiguous?
**Main result:** the latest SDSS spectrum supports broad-Hα EW solutions near 210 Å and 255 Å within Δχ²≈1.68 of one another **inside the same model family**. They have very different fitted widths. Selecting a single optimizer solution understates the ambiguity.

We refit all 11 retained Hα epochs with six model families and 12 starting points per family. Best-family Palomar/latest-SDSS EW ratios range from 1.01 to 1.24. This does not establish a precisely measured recovery amplitude or breathing.

[Overview](00_evolution_overview.ipynb) · [P8205](01_P8205_differential_evolution.ipynb) · [methods](../EVOLUTION_FOLLOWUP_20261108.md)'''),code(SETUP),
        code('''SOURCE = 'P12889'
ep = inventory[inventory.name.eq(SOURCE)].sort_values('mjd')
sd = ep[ep.source.eq('SDSS')]
KEY_EPOCHS = [sd.iloc[0].epoch_id,sd.iloc[-1].epoch_id,ep[ep.source.eq('NGPS')].iloc[-1].epoch_id]
display(ep[['epoch_id','source','mjd','error_kind','is_native_error']])
display(pd.DataFrame({'variant':F.VARIANTS['Ha'], 'change':[
    'Power law + two hosts + two broad Gaussians; tied narrow kinematics',
    'Younger stellar population template', 'Remove host components (stress test)',
    'Add bounded continuum curvature', 'Add a third broad Gaussian',
    'Allow narrow Hα velocity/width to differ from forbidden lines']}))'''),
        md('''## 1. The whole history under every tested model
The same pixels and errors are used across families. More flexibility can absorb genuine line structure, residual calibration error or noise; a lower χ² by itself does not identify the physically correct decomposition. The DESI epoch has empirical errors, so its fit statistic is not a calibrated goodness-of-fit test.'''),
        code('''V.history(best,SOURCE,['Ha'],metrics=('ew','broad_flux','fwhm'));plt.show()
display(comparisons.query('name == @SOURCE').pivot_table(index=['variant','metric'],columns='comparison',values='ratio').round(3))'''),
        md('''## 2. Show every optimizer start, including the alternatives
Points are different initial conditions; their density is not probability. Δχ² is measured relative to the best converged start **within each family and epoch**. The dotted Δχ²=2 line is a descriptive numerical diagnostic, not a confidence contour. Four of the 2,016 starts across both sources reached the evaluation cap; successful alternatives exist for every family/epoch.'''),
        code('''V.basins(attempts,KEY_EPOCHS);plt.show()
latest = attempts[attempts.epoch_id.eq(KEY_EPOCHS[1])&attempts.variant.eq('baseline')].copy()
latest['delta_chi2'] = latest.chi2 - latest.loc[latest.optimizer_success,'chi2'].min()
display(latest[['start','ew','fwhm','chi2','delta_chi2','optimizer_success','parameters']].sort_values('chi2').round(4))
display(best[best.name.eq(SOURCE)][['epoch_id','variant','ew','ew_near_min','ew_near_max','fwhm','chi2','reduced_chi2','bound_indices','n_converged']].round(3))'''),
        md('''## 3. Reconstruct the two competing baseline solutions
Both use the identical data, mask, iron and host templates. The low-EW solution assigns much more emission to broader narrow Hα and [N II], while the alternative puts more in the broad component. Host allocation also changes, even though the total continuum looks similar. This directly explains why a narrow conditional bootstrap around one solution can miss the competing result.'''),
        code('''a = V.load_fit(KEY_EPOCHS[1],'Ha','baseline')
x=a['wave'];good=a['good'];basis=F.Basis(x,a['lsf'],'Ha','baseline')
low = latest.loc[latest.chi2.idxmin()]
near = latest[latest.optimizer_success & (latest.delta_chi2 <= 2)]
high = near.loc[near.ew.idxmax()]
fig,axs=plt.subplots(3,1,figsize=(13,9),sharex=True,layout='constrained')
axs[0].plot(x,np.where(good,a['flux'],np.nan),color='.6',lw=.7,label='Data')
component_rows=[]
for label,row in [('Minimum χ² solution',low),('Competing high-EW solution',high)]:
    # Refitting from the saved optimum recovers component amplitudes on the same pixels.
    fit=F.fit_once(x,a['flux'],a['error'],good,basis,np.array(json.loads(row.parameters)))
    parts=fit['components'];model=parts.sum(axis=1)
    line=axs[0].plot(x,model,label=f'{label}: EW={row.ew:.1f} Å')[0]
    axs[1].plot(x,parts[:,basis.broad].sum(axis=1),color=line.get_color(),label=label+' broad')
    axs[1].plot(x,parts[:,:3].sum(axis=1),color=line.get_color(),ls=':',label=label+' continuum')
    axs[1].plot(x,parts[:,4:6].sum(axis=1),color=line.get_color(),ls='--',label=label+' narrow Hα+[N II]')
    axs[2].plot(x,np.where(good,(a['flux']-model)/a['error'],np.nan),color=line.get_color(),lw=.7)
    coef=fit['coefficients'];z=float(ep.z.iloc[0])
    component_rows.append({'solution':label,'narrow_sigma_kms':1000*fit['parameters'][1],
        'narrow_Ha_flux':10*coef[4]*(1+z),'NII6585_flux':10*coef[5]*(1+z),
        'broad_Ha_flux':100*coef[9:11].sum()*(1+z),'host_fraction':F.measure(x,fit,'Ha',z,basis)['host_fraction']})
axs[0].legend();axs[1].legend(fontsize=8);axs[0].set(ylabel='Observed fλ [1e−17 cgs/Å]',title=KEY_EPOCHS[1])
axs[1].set(ylabel='Component fλ');axs[2].set(ylabel='Residual / error',xlabel='Rest wavelength [Å]',ylim=(-5,5));axs[2].axhline(0,color='k',lw=.6)
plt.show()
display(pd.DataFrame(component_rows).round(3))  # flux units: 1e-17 erg/s/cm2'''),
        md('''## 4. Compare broader model choices at the latest SDSS and Palomar epochs
The curvature coefficient reaches its allowed boundary in these spectra. The three-broad model can allocate substantially more flux to extended broad components, and Palomar reaches a velocity boundary. These are warnings about identifiability, not reasons to select whichever model has the largest or smallest EW.'''),
        code('''for epoch in KEY_EPOCHS[1:]:
    V.inspect_fit(epoch,'Ha',['baseline','curved','three_broad','free_narrow']);plt.show()'''),
        md('''## 5. All 11 epochs and the original Balmer/photometric context'''),
        code('''V.all_epoch_residuals(best,SOURCE,'Ha',['baseline','curved','three_broad']);plt.show()
display(Image(filename=str(E.OUT/'P12889_history.png'),width=1100))
display(Image(filename=str(E.OUT/'P12889_profiles.png'),width=1100))'''),
        md('''## Interpretation
The new search reproduces both the ≈210 Å and ≈255 Å latest-SDSS solutions and reveals a near-degeneracy. The old single-family bootstrap cannot summarize that ambiguity. A third broad component also changes the apparent long-term EW decline substantially. Therefore the source is interesting for an evolving Balmer profile, but its recovery amplitude and fitted width trend are not presently secure physical measurements.

Next, constrain the host/continuum more broadly and test joint multi-epoch Balmer fits with explicit calibration nuisance parameters. Shared host assumptions must account for different apertures. Independently inspect narrow-line subtraction and the Palomar exposures before tying kinematics. A full uncertainty analysis must explore competing solutions rather than warm-starting every sample at one minimum.

## Review notes
- Which residuals look like model mismatch rather than noise?
- Which continuum or narrow-line constraints can we justify?
- Are the broad wings supported by data in each epoch?
''')])
    save(NAMES[3],feature_cells())
    print('Built:',', '.join(NAMES))


if __name__=='__main__':main()
