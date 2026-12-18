"""Rerun the population results on the public half of the reference sample.

Keeps only pairs whose SDSS-V second epoch is inside DR20 (MJD <= 60708) and repeats the
delay scan (notebook 13), the line-change tail (16), the line ratios (18) and the response
slope (11). Nothing in the original output folders is touched.
"""
import shutil
from pathlib import Path
import numpy as np
import pandas as pd
import continuum_memory as CM, variability as V, line_ratios as LR, comparison_population as CP

HERE = Path(__file__).resolve().parent
OUT = HERE/'outputs/dr20_only_20261215'
CUT = 60708
CLEAN = CM.DATA/'sdssv_calibration_lines_clean.csv'
PUBLIC = set(pd.read_csv(CLEAN).query('mjd1 <= @CUT').name)
_read = pd.read_csv


def read_public(path, *a, **k):
    t = _read(path, *a, **k)
    return t[t.name.isin(PUBLIC)].reset_index(drop=True) if Path(str(path)).name == CLEAN.name else t


def main():
    pd.read_csv = read_public
    for sub in ['memory', 'variability', 'line_ratios']:
        (OUT/sub).mkdir(parents=True, exist_ok=True)
    # delay: subset the saved samples and look-back curves, then rescan
    for f in sorted(CM.OUT.glob('sample_*.csv')):
        t = _read(f); k = t.name.isin(PUBLIC).to_numpy()
        t[k].to_csv(OUT/'memory'/f.name, index=False)
        np.save(OUT/'memory'/f.name.replace('sample', 'curves').replace('.csv', '.npy'), np.load(str(f).replace('sample', 'curves').replace('.csv', '.npy'))[k])
    CM.OUT = OUT/'memory'; print('\n== delay =='); CM.run_scan()
    # tail (needs the full-sample light-curve table only for properties)
    V.OUT = OUT/'variability'; print('\n== tail =='); V.lines()
    LR.OUT = OUT/'line_ratios'; print('\n== ratios =='); LR.ordinary()
    print('\n== response slope ==')
    for line in ['Hb', 'MgII']:
        print(line, CP.eta(CP.pairs(line), 'DR20 only'))


if __name__ == '__main__':
    main()
