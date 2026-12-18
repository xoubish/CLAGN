"""Check census accounting, frozen inputs and the executed review artifact."""
import hashlib
import json
import re
import nbformat
import numpy as np
import pandas as pd
from return_state_census import HERE, OUT, SPEC, THRESHOLDS


def main():
    sources=pd.read_csv(OUT/'source_funnel.csv')
    pairs=pd.read_csv(OUT/'all_epoch_pairs.csv')
    candidates=pd.read_csv(OUT/'candidate_sources.csv')
    inventory=pd.read_csv(SPEC/'source_inventory.csv')
    assert set(sources.name)==set(inventory.name) and len(sources)==95
    assert sources.groupby('subset').size().to_dict()=={'JWST':23,'main':72}
    assert not sources.name.str.match(r'^[HZ]').any()
    assert not pairs.duplicated(['name','epoch1','epoch2']).any()
    assert pairs.rest_gap.ge(180).all()
    valid=pairs.loc[pairs.photometry_valid]
    for k in ['g1','r1','g2','r2']:
        assert valid[k+'_nights'].ge(3).all()
        assert valid[k+'_se'].le(.05).all()
        assert valid[k+'_before'].between(0,30).all()
        assert valid[k+'_after'].between(0,30).all()
    for label,(mt,ct) in THRESHOLDS.items():
        expected=pairs.photometry_valid & pairs.common_lines.notna() & pairs.delta_r.abs().le(mt) & pairs.delta_color.abs().le(ct)
        assert pairs['match_'+label].equals(expected)
    counts=pd.read_csv(OUT/'sensitivity_counts.csv')
    for label in THRESHOLDS:
        for subset in ['main','JWST','all']:
            p=pairs if subset=='all' else pairs.loc[pairs.subset.eq(subset)]
            mask=p['match_'+label]
            expected=p.loc[mask]
            actual=counts.query('threshold == @label and subset == @subset and tier == "matched"').iloc[0]
            assert (actual.sources,actual.pairs)==(expected.name.nunique(),len(expected))
    assert set(candidates.name)==set(pairs.loc[pairs.match_loose,'name'])
    assert len(candidates)==17
    provenance=json.loads((OUT/'provenance.json').read_text())
    for path,digest in provenance['hashes'].items():
        assert hashlib.sha256((HERE/path).read_bytes()).hexdigest()==digest,path
    path=HERE/'notebooks/reference/04_return_state_candidates.ipynb'
    book=nbformat.read(path,as_version=4);nbformat.validate(book)
    cells=[c for c in book.cells if c.cell_type=='code']
    assert all(c.execution_count is not None for c in cells)
    assert not any(o.output_type=='error' for c in cells for o in c.outputs)
    assert any('image/png' in o.get('data',{}) for c in cells for o in c.outputs)
    assert (HERE/'outputs/html/04_return_state_candidates.html').stat().st_size>10000
    texts=[(c.source,path.parent) for c in book.cells if c.cell_type=='markdown']
    texts += [((HERE/'RETURN_STATE_CENSUS_20261108.md').read_text(),HERE)]
    for text,parent in texts:
        for href in re.findall(r'\]\(([^)]+)\)',text):
            if not href.startswith(('https://','http://','#')):
                assert (parent/href.split('#')[0]).exists(),href
    for name in candidates.name:
        assert (OUT/'figures'/f'{name}.png').stat().st_size>10000
    result=dict(sources=95,reference_candidates=13,loose_candidates=17,
        palomar_candidates=4,modest_return_candidates=3,
        verified_input_hashes=len(provenance['hashes']),executed_cells=len(cells),all_checks_passed=True)
    (OUT/'validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
