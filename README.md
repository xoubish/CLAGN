# Palomar CLAGN observing project

**Current discussion — 12 December:** [eight question notebooks with plots and editable notes](exploration/palomar_2026/README.md) · [read in a browser](exploration/palomar_2026/outputs/html/index.html). Start with reliable contrast changes across the sample (08), archival predictions of Palomar (07), selection and redshift (06), or the expanded line–continuum comparison (03).

**12 November WISE analysis:** [interactive view of the Palomar sample on the frozen manifold](exploration/palomar_2026/outputs/manifold_review_20261112/manifold_explorer.html) · [executed notebook 07](exploration/palomar_2026/notebooks/reference/07_wise_manifold_and_spectra.ipynb) · [findings and limits](exploration/palomar_2026/MANIFOLD_REVIEW_20261112.md). All 95 accounted for; 93 mapped. WISE-history structure persists after redshift adjustment; no corrected spectral association is established yet.

**Start here:** [full-sample, full-spectrum review notebooks](exploration/palomar_2026/README.md) · [browser index](exploration/palomar_2026/outputs/html/index.html) · [all 95 sources and 41 diagnostic windows](exploration/palomar_2026/FULL_SPECTRUM_REVIEW_20261108.md).

**Current paper scope:** [all 95 eligible sources, including JWST targets, with different subsets answering linked evolution questions](exploration/palomar_2026/PAPER_BLUEPRINT_20261108.md) · [sample membership notebook](exploration/palomar_2026/notebooks/reference/06_full_sample_paper_framework.ipynb) · [HTML](exploration/palomar_2026/outputs/html/06_full_sample_paper_framework.html). The [13 matched-state candidates](exploration/palomar_2026/RETURN_STATE_CENSUS_20261108.md) form one sub-analysis within the full paper.

**New evolution analysis:** [six-source findings and next steps](exploration/palomar_2026/EVOLUTION_ATLAS_20261108.md) · [24-page atlas of 64 spectral epochs](exploration/palomar_2026/outputs/evolution_atlas_20261108/six_source_evolution_atlas.pdf) · [browser gallery](exploration/palomar_2026/outputs/evolution_atlas_20261108/index.html).

**Latest science review:** [8 November reassessment of all 95 non-H/Z sources, with main/JWST priorities](exploration/palomar_2026/REASSESSMENT_20261108.md).

**Post-observing science exploration:** [executed notebooks, the 99-source atlas, and the discovery work plan](exploration/palomar_2026/README.md).

**Current JWST proposal for Overleaf: [jwst_proposal/proposal.tex](jwst_proposal/proposal.tex).**
Use it with [Figure 1](jwst_proposal/fig1_targets.pdf),
[Figure 2](jwst_proposal/fig2_miri.pdf), and
[the template style](jwst_proposal/jwstproposaltemplate_v6.sty).
Earlier `.tex` files under `jwst_proposal/older/` are archived drafts.

Start with **[Observing files](observing/README.md)** for the new October 26–27 target packet (40 science targets per night, including JWST coverage), the September 23 sequence, NGPS CSVs, and visibility plots.

| Folder | Contents |
| --- | --- |
| [jwst_proposal/](jwst_proposal/README.md) | Current JWST Cycle 6 `.tex`, figure PDFs, and supporting inputs; no compiled proposal PDF is maintained. |
| [observing/](observing/README.md) | Current September primary/backup packet and links to the three visibility plots. Local observing products are git-ignored. |
| [scripts/](scripts/README.md) | Selection, acquisition, geometry, sensitivity, and page-building code. |
| [data/](data/README.md) | Catalogues, manifold model, spectra, light curves, imaging caches, and private working tables. |
| [docs/](docs/README.md) | Public website served by GitHub Pages. |
| [web/](web/README.md) | Source templates and shared plotting code for the single observer page. |
| [reference/](reference/README.md) | Manifold paper, data-access document, and links to cached NGPS documentation. |
| [research/](research/README.md) | Original AGNzoo work, science notebooks, and background notes. |
| code_src/ | Shared light-curve/manifold library; retained at this path for the saved model and existing imports. |
| requirements/ | Original dependency lists for the research workflows. |
| tests/ | Observability regression checks. |
| [archive/](archive/README.md) | Superseded lists, pages, reports, drivers, and inactive logs; retained locally. |

Python entry points now live in `scripts/`. From the project directory, for example:

```sh
/opt/anaconda3/bin/python scripts/16_candidate_webpage.py
/opt/anaconda3/bin/python scripts/51_observer_page.py
/opt/anaconda3/bin/python -m unittest discover -s tests -v
```

The first command rebuilds cached data payloads; the second renders the single observer page. It does not commit, push, or publish. Rebuilding the September packet is a separate action; see the script guide.

The full bright-parent W1 acquisition and continuation pipeline were still running during the September 20 cleanup. Check the [live pipeline status](data/reselection_2026-09-20/completion_pipeline_status.json); the curated September sequence remains separate from that automatic rebuild.

Folder cleanup did not change the source selection, exposure settings, or observing order. Collaboration data stay in ignored local directories. See the archive guide for the move manifest and pre-cleanup copies.
