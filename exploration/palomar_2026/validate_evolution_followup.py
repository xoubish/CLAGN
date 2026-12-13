"""Validate saved fit accounting, input hashes, notebooks and their local links."""
from pathlib import Path
import hashlib
import json
import re
import zipfile
import nbformat
import numpy as np
import pandas as pd
from build_evolution_notebooks import NAMES

HERE=Path(__file__).resolve().parent
OUT=HERE/'outputs/evolution_followup_20261108'


def main():
    best=pd.read_csv(OUT/'best_fits.csv');attempts=pd.read_csv(OUT/'all_starts.csv')
    assert len(best)==270 and len(attempts)==2016
    assert best.optimizer_success.eq(True).all()
    assert not best.duplicated(['epoch_id','line','variant']).any()
    assert set(best.name)=={'P8205','P12889'}
    assert best[['epoch_id','line']].drop_duplicates().shape[0]==45
    assert len(list((OUT/'fits').glob('*.npz')))==len(best)
    for r in best.itertuples():
        g=attempts[attempts.epoch_id.eq(r.epoch_id)&attempts.line.eq(r.line)&attempts.variant.eq(r.variant)]
        assert len(g)==r.n_starts
        assert np.isclose(r.chi2,g.loc[g.optimizer_success.eq(True),'chi2'].min())
        a=np.load(OUT/'fits'/f'{r.epoch_id}__{r.line}__{r.variant}.npz')
        residual=(a['flux']-a['components'].sum(axis=1))/a['error']
        assert np.isclose(np.sum(residual[a['good']]**2),r.chi2)
    provenance=json.loads((OUT/'provenance.json').read_text())
    for path,digest in provenance['hashes'].items():
        assert hashlib.sha256((HERE/path).read_bytes()).hexdigest()==digest,path
    books=[];missing=[]
    def check_links(text,parent):
        for href in re.findall(r'\]\(([^)]+)\)',text):
            if href.startswith(('https://','http://','#')):continue
            target=href.split('#')[0]
            if not (parent/target).exists():missing.append(str(parent/target))
    for name in NAMES:
        path=HERE/'notebooks/reference'/f'{name}.ipynb';book=nbformat.read(path,as_version=4);nbformat.validate(book)
        cells=[c for c in book.cells if c.cell_type=='code']
        assert all(c.execution_count is not None for c in cells)
        assert not any(o.output_type=='error' for c in cells for o in c.outputs)
        images=sum('image/png' in o.get('data',{}) for c in cells for o in c.outputs)
        assert images>0
        for c in book.cells:
            if c.cell_type=='markdown':check_links(c.source,path.parent)
        htmlpath=HERE/'outputs/html'/f'{name}.html'
        assert htmlpath.stat().st_size>10000
        books.append(dict(name=name,executed_cells=len(cells),embedded_images=images))
    # This validator owns these four notebooks; later scientific notebooks have
    # their own validation and must not invalidate the earlier fit audit.
    assert set(NAMES).issubset({p.stem for p in (HERE/'notebooks/reference').glob('*.ipynb')})
    for name in ['README.md','EVOLUTION_FOLLOWUP_20261108.md']:check_links((HERE/name).read_text(),HERE)
    assert not missing,missing
    with zipfile.ZipFile(HERE/'outputs/retired_notebooks_20261108.zip') as archive:
        assert archive.testzip() is None
        for name,digest in json.loads(archive.read('manifest.json')).items():
            assert hashlib.sha256(archive.read(name)).hexdigest()==digest
            assert not (HERE/name).exists()
    result=dict(model_fits=len(best),optimizer_starts=len(attempts),converged_starts=int(attempts.optimizer_success.sum()),
                all_selected_fits_converged=True,input_hashes_verified=len(provenance['hashes']),notebooks=books,
                retired_notebooks=8,all_local_links_resolve=True,all_checks_passed=True)
    (OUT/'validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
