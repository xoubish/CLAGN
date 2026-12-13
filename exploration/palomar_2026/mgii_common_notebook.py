"""Notebook discussion of the uniform P15439/P14703 Mg II fits."""
from datetime import datetime, timezone
import zipfile
import nbformat
from refit_mgii_comparison import HERE


def discussion_cells(md,code):
    cells=[md('''## Common-model follow-up: P15439 versus P14703 — 12 December

**This refit revises the provisional comparison above.** The earlier apparent similarity used different iron models for the two sources. Here both have the same continuum, iron, host and line-profile model families, wavelength range, quality rules and six optimizer starts per family.

We freeze the original endpoints: **P15439: SDSS 2022-12-01 → Palomar 2026-10-27**, and **P14703: DESI 2021-10-11 → Palomar 2026-10-27**. Their redshifts are 0.470 and 0.444; the intervals are **2.66 and 3.49 rest-frame years**. Similar redshift does not remove the different archival instruments, apertures or elapsed times.

### 1. What do the common fits say?

The four main models cross two empirical iron templates with a power-law or curved continuum. Each model is applied to both epochs of both objects. We use the total fitted continuum at **rest 2800 Å** and the integrated broad Mg II model flux.

- **P15439:** continuum ratio **0.49–0.57**, broad-line ratio **0.69–1.18**, and **R = 1.21–2.40**. In these models, its line fades less than the continuum; whether the line itself brightens is model-dependent.
- **P14703:** continuum ratio **0.73–0.82**, broad-line ratio **0.61–0.72**, and **R = 0.74–0.99**. These main models give approximately equal fractional fading, or greater fading of the line.

Here **R = (line-flux ratio)/(continuum-flux ratio)**, so R = 1 means equal fractional changes. These are model ranges, **not confidence intervals**. A uniform multiplicative flux offset cancels in R; wavelength-dependent calibration, decomposition and aperture effects remain.
'''),code('''COMMON = OUT/'mgii_common_fits_20261212'
common_ratios = table(COMMON/'same_family_ratios.csv')
display(common_ratios[common_ratios.primary][['name','variant','z','rest_years',
    'continuum_ratio','broad_flux_ratio','R','quality_ok']].round(3))
picture(COMMON/'common_model_changes.png')
'''),md('''### 2. Why this is not yet a secure physical contrast

The fits pass the basic native-error, coverage and residual screens, but passing those screens does not establish an adequate physical model. In particular:

1. **P15439's curved models hit the imposed curvature limits.** Widening those limits from ±8 to ±24 brings its R down to **1.08–1.17**. The inferred contrast therefore depends strongly on the continuum underneath Mg II; this is not a secure factor-two line excess.
2. **P14703 has poorly reproduced structure in the Mg II core.** Several fitted narrow/broad widths also reach their allowed minima. As a diagnostic, excluding the same rest 2785–2815 Å interval in all four spectra gives P14703 R of **1.20–1.56**, reversing its position relative to R = 1. These fits extrapolate an unobserved core, fail the primary full-line coverage rule and are **not replacement measurements or confidence bounds**. They identify the core decomposition as an unresolved issue; they do not establish absorption as its cause.
3. **The proposed match no longer passes its original continuum-change tolerance.** With the four main common models, the difference is **0.157–0.177 dex**, above our predeclared **0.15 dex** limit. We retain the example for model diagnosis and do not relax the tolerance after seeing the outcome.

P15439 has a higher R than P14703 when comparing the same tested model, but the size and significance of that difference are not established. The objects also fade by different amounts. This pair cannot currently isolate the effect of selection history.
'''),code('''picture(COMMON/'model_sensitivity.png')
display(table(COMMON/'between_source_contrast.csv'))
picture(COMMON/'common_model_spectra.png')
'''),md('''### 3. What is the meaningful question now?

**Does P15439 retain stronger Mg II relative to its local UV continuum after we constrain the continuum and line core well enough to measure the change reliably?** P14703 is useful for diagnosing that measurement, but it is no longer a clean match under our original rules.

The next discriminating work is a broader-wavelength continuum/calibration check and an explicit review of the Mg II core, with any absorption or narrow components supported by the native data. A validated joint uncertainty analysis must include these decomposition choices. Photometry should independently establish the brightness evolution. Two endpoints with different rest-frame gaps cannot measure a response lag or isolate an accretion-state change.

This follow-up establishes neither turn-on/turn-off accretion nor an orientation effect, and it does not revise the earlier full-sample figures automatically. Those remain dated snapshots; **use this section for the current P15439/P14703 comparison**.

**Reproducibility:** 4 spectra × 8 main/diagnostic families × 6 starts = **192 optimizer attempts**, all converged. Four main families and two wider-curvature diagnostics retain full line support; the two core-exclusion families deliberately do not. Reduced chi-square is only a residual screen. Near-minimum optimizer ranges are numerical diagnostics, not posterior errors.

[Fit measurements](../outputs/mgii_common_fits_20261212/best_fits.csv) · [All optimizer attempts](../outputs/mgii_common_fits_20261212/all_starts.csv) · [Pixel quality](../outputs/mgii_common_fits_20261212/pixel_quality_audit.csv) · [Ratios](../outputs/mgii_common_fits_20261212/same_family_ratios.csv) · [Methods and input hashes](../outputs/mgii_common_fits_20261212/provenance.json)

Rebuild the fits and plots from the repository root:

    OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR=/private/tmp/palomar_mpl python exploration/palomar_2026/refit_mgii_comparison.py

Notebook execution only reads the saved results.
''')]
    for cell in cells: cell.metadata['tags']=['mgii-common-refit']
    return cells


def append_to_notebook():
    from build_question_notebooks import md,code
    path=HERE/'notebooks/06_does_selection_history_help.ipynb'
    book=nbformat.read(path,as_version=4)
    if any('mgii-common-refit' in c.metadata.get('tags',[]) for c in book.cells):
        print('Preserved existing common-refit cells.');return
    folder=HERE/'outputs/workspace_backups';folder.mkdir(parents=True,exist_ok=True)
    stamp=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    raw=path.read_bytes();backup=folder/f'notebook06_before_common_refit_{stamp}.zip'
    with zipfile.ZipFile(backup,'w',zipfile.ZIP_DEFLATED) as z: z.writestr(path.name,raw)
    with zipfile.ZipFile(backup) as z: assert z.read(path.name)==raw
    index=next((i for i,c in enumerate(book.cells) if 'user-notes' in c.metadata.get('tags',[])),len(book.cells))
    book.cells[index:index]=discussion_cells(md,code)
    nbformat.validate(book);nbformat.write(book,path)
    print('Appended common-refit section; original cells and discussion notes preserved.')


if __name__=='__main__':append_to_notebook()

