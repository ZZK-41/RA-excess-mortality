"""Compare a run with the separate reference package, including the prepared tables.
Usage: python3 -I check_against_published.py output ../Research_Data/results
"""
import csv
import json
import math
import sys
from pathlib import Path
import numpy as np
import pandas as pd

if len(sys.argv) != 3:
    sys.exit(__doc__)
A, B = (Path(p).resolve() for p in sys.argv[1:])
if not A.is_dir() or not B.is_dir() or A == B:
    sys.exit('Specify distinct, existing output and reference results directories.')

def jeq(a, b):
    if isinstance(a, dict):
        return isinstance(b, dict) and a.keys() == b.keys() and all(jeq(a[k], b[k]) for k in a)
    if isinstance(a, list):
        return isinstance(b, list) and len(a) == len(b) and all(jeq(p, q) for p, q in zip(a, b))
    if type(a) in (int, float) and type(b) in (int, float):
        return (math.isnan(a) and math.isnan(b)) or math.isclose(a, b, rel_tol=1e-9)
    return type(a) is type(b) and a == b

def compare_csv(f, g, rel):
    x, y = pd.read_csv(f), pd.read_csv(g)
    if x.shape != y.shape or not x.columns.equals(y.columns):
        return False, False
    correction = False
    if rel == Path('figdata/Figure2_ratios.csv'):
        # Earlier references repeated the cohort denominator and ratio in two
        # inapplicable GBD fields. Check the source of both entries explicitly.
        mask = x['group'].eq('Veneto, Italy')
        fields = ['gbd_deaths', 'ratio_vs_gbd']
        if mask.sum() == 1 and y.loc[mask, fields].isna().all().all():
            old = x.loc[mask, fields].to_numpy()
            cohort = x.loc[mask, ['certified', 'ratio']].to_numpy()
            if np.isfinite(old).all() and np.array_equal(old, cohort):
                x.loc[mask, fields] = np.nan
                correction = True
    for c in x.columns:
        if pd.api.types.is_numeric_dtype(x[c]) and pd.api.types.is_numeric_dtype(y[c]):
            ok = np.allclose(y[c], x[c], rtol=1e-9, atol=0, equal_nan=True)
        else:
            ok = x[c].equals(y[c])
        if not ok:
            return False, False
    return True, correction

refs = {f.relative_to(B) for f in B.rglob('*') if f.is_file() and f.suffix in ('.csv', '.json')}
inventory = B.parent / 'File_inventory.csv'
if inventory.is_file():
    with inventory.open(encoding='utf-8-sig', newline='') as stream:
        listed = {Path(r['path']).relative_to('results') for r in csv.DictReader(stream) if r['path'].startswith('results/')}
    if listed != refs:
        sys.exit('Reference results disagree with File_inventory.csv. Check the data package.')
if len(refs) != 49:
    sys.exit(f'Expected 49 reference results. Found {len(refs)}.')

same = close = corrected = diff = 0
for rel in sorted(refs):
    f, g = B / rel, A / rel
    if not g.is_file() or f.samefile(g):
        print('Missing or identical path to reference:', rel)
        diff += 1
        continue
    if f.read_bytes() == g.read_bytes():
        same += 1
        continue
    correction = False
    if f.suffix == '.csv':
        ok, correction = compare_csv(f, g, rel)
    else:
        ok = jeq(json.loads(f.read_bytes()), json.loads(g.read_bytes()))
    if not ok:
        print('DIFFERENT:', rel)
        diff += 1
    elif correction:
        print('Corrected Veneto gbd_deaths and ratio_vs_gbd to NA, remaining values match:', rel)
        corrected += 1
    else:
        print('Equal within relative tolerance 1e-9:', rel)
        close += 1
print(f'Results: {same} identical, {close} within tolerance, {corrected} corrected, {diff} different or missing.')

for name in ('provincial_panel.csv', 'gbd_location_map.csv', 'who_ra_underlying_deaths.csv'):
    f, g = B.parent / 'analysis_data' / name, A / 'prepared' / name
    if f.is_file() and g.is_file() and f.read_bytes() == g.read_bytes():
        print('Prepared table matches reference:', name)
    else:
        print('Prepared table or reference missing or different:', name)
        diff += 1
sys.exit(1 if diff else 0)
