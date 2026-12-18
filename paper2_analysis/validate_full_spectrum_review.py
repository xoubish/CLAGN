"""Check full-sample accounting, errors, inputs, rendered artifacts and notebooks."""
from pathlib import Path
import hashlib
import json
import re
import numpy as np
import pandas as pd
import nbformat
from pypdf import PdfReader
import full_spectrum_review as R


def main():
    ep=pd.read_csv(R.OUT/'epochs.csv');sources=pd.read_csv(R.OUT/'source_inventory.csv')
    m=pd.read_csv(R.OUT/'feature_measurements.csv');c=pd.read_csv(R.OUT/'feature_comparisons.csv')
    review=pd.read_csv(R.HERE/'outputs/review_20261108/all_source_review.csv')
    assert set(ep.name)==set(sources.name)==set(review.name) and len(sources)==95 and len(ep)==361
    assert ep.epoch_id.is_unique and not ep.name.str.startswith(('H','Z')).any()
    assert ep.source.eq('NGPS').sum()==100 and sources.subset.value_counts().to_dict()=={'main':72,'JWST':23}
    assert len(m)==len(ep)*len(R.FEATURES) and not m.duplicated(['epoch_id','feature']).any()
    assert m.groupby('epoch_id').feature.nunique().eq(len(R.FEATURES)).all()
    ok=m.status.eq('measurable index')
    assert m.loc[~ok,'ew'].isna().all()
    assert m.loc[ok,'coverage'].ge(.9).all() and m.loc[ok,['blue_coverage','red_coverage']].ge(.8).all().all()
    assert m.loc[~m.is_native_error,'ew_error_diagonal'].isna().all()
    assert m.loc[~m.is_native_error,'flux_error_diagonal'].isna().all()
    assert c.reference_epoch.isin(ep.epoch_id).all() and c.new_epoch.isin(ep.epoch_id).all()
    assert c.new_mjd.ge(c.old_mjd).all()
    flagged=c.review_flag.eq(True)
    assert c.loc[flagged,'common_status'].eq('matched shared support').all()
    assert c.loc[flagged,'direction_consistent'].eq(True).all()
    assert c.loc[flagged,'delta_ew_error_diagonal'].notna().all()
    prov=json.loads((R.OUT/'provenance.json').read_text());verified=0
    for name,digest in prov['hashes'].items():
        path=R.ROOT/name
        if path.resolve()==Path(R.__file__).resolve() and 'measurement_code_snapshot' in prov:
            path=R.OUT/prov['measurement_code_snapshot']
        assert hashlib.sha256(path.read_bytes()).hexdigest()==digest,name
        verified+=1
    render=json.loads((R.OUT/'render_provenance.json').read_text())
    assert render['code_sha256']==hashlib.sha256(Path(R.__file__).read_bytes()).hexdigest()
    assert render['measurement_table_sha256']==hashlib.sha256((R.OUT/'feature_measurements.csv').read_bytes()).hexdigest()
    for name in sources.name:
        for suffix in ['_full_spectrum.png','_coverage.png','.html']:assert (R.OUT/'sources'/f'{name}{suffix}').is_file()
    assert len(list((R.OUT/'spectra').glob('*.npz')))==361
    assert len(PdfReader(R.OUT/'all_95_full_spectra.pdf').pages)==190
    books=[];broken=[]
    def links(text,parent):
        for href in re.findall(r'\]\(([^)]+)\)',text):
            if not href.startswith(('https://','http://','#')) and not (parent/href.split('#')[0]).exists():broken.append(href)
    for name in ['00_evolution_overview','03_all_sources_all_features']:
        path=R.HERE/'notebooks/reference'/f'{name}.ipynb';book=nbformat.read(path,as_version=4);nbformat.validate(book)
        cells=[x for x in book.cells if x.cell_type=='code']
        assert all(x.execution_count is not None for x in cells)
        assert not any(o.output_type=='error' for x in cells for o in x.outputs)
        for cell in book.cells:
            if cell.cell_type=='markdown':links(cell.source,path.parent)
        books.append(dict(name=name,executed_cells=len(cells),embedded_images=sum('image/png' in o.get('data',{}) for x in cells for o in x.outputs)))
    for name in ['README.md','FULL_SPECTRUM_REVIEW_20261108.md']:links((R.HERE/name).read_text(),R.HERE)
    assert not broken,broken
    result=dict(sources=len(sources),epochs=len(ep),features=len(R.FEATURES),records=len(m),measurable_indices=int(ok.sum()),
        comparison_rows=len(c),date_defined_epoch_pairs=len(c[['new_epoch','reference_epoch']].drop_duplicates()),
        comparable_indices=int(c.status.eq('compared').sum()),common_support_comparisons=int(c.common_status.eq('matched shared support').sum()),
        input_hashes_verified=verified,pdf_pages=190,source_pages=95,notebooks=books,all_checks_passed=True)
    (R.OUT/'validation.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))


if __name__=='__main__':main()
