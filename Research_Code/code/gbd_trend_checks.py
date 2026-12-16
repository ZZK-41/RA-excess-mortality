"""Checks of the GBD decomposition and of annual tracking of certified deaths. Args: gbd_annual_dir gbd_2019_2023_dir statcan_zip"""
import sys, io, zipfile
import numpy as np, pandas as pd
gbd_annual, gbd_2019_2023, statcan = sys.argv[1:4]
def rz(p):
    z = zipfile.ZipFile(p); return pd.concat([pd.read_csv(io.BytesIO(z.read(n)), low_memory=False) for n in z.namelist() if n.endswith('.csv')])
P2F, P2G, P2H = [rz(f'{gbd_annual}/IHME-GBD_2023_DATA-{x}-1.zip') for x in ['80a09abe', '4af37d63', '532d5fea']]
R19, R23, A = [rz(f'{gbd_2019_2023}/IHME-GBD_2023_DATA-{x}-1.zip') for x in ['c82898aa', 'aaf6002d', '8e54c028']]
ann = pd.concat([rz(f'{gbd_annual}/IHME-GBD_2023_DATA-{x}-1.zip') for x in ['04c719ed', 'd1117f20', 'f5ad253b']])
prev = pd.concat([rz(f'{gbd_annual}/IHME-GBD_2023_DATA-{x}-1.zip') for x in ['d9e5f203', 'a4d3c489']])
allcause = rz(f'{gbd_annual}/IHME-GBD_2023_DATA-0e1e6620-1.zip')
A40 = [13, 14, 15, 16, 17, 18, 19, 20, 30, 31, 32, 235]
regions = {4, 31, 64, 103, 137, 158, 166}
annual_ids = regions | {1, 67, 71, 78, 79, 80, 86, 89, 93, 95, 101, 102}
country_ids = set(R23.location_id)
assert len(country_ids) == 205 and annual_ids - regions <= country_ids and not regions & country_ids
keys = ['cause_id', 'measure_id', 'metric_id', 'location_id', 'sex_id', 'age_id', 'year']
# The three annual RA batches can overlap. Never silently select conflicting means.
assert not ann.drop_duplicates(keys + ['val']).duplicated(keys).any(), 'conflicting annual GBD means'
ann = ann.drop_duplicates(keys)

def grid(df, cause, measures, locations, years):
    # Annual analyses require five-year ages 40+ and the separate 20+ aggregate.
    x = df[df.age_id.isin(A40 + [37])]
    dims = [{cause}, set(measures), {1, 3}, locations, {1, 2, 3}, set(A40 + [37]), set(years)]
    for k, values in zip(keys, dims):
        assert set(x[k]) == values, f'unexpected GBD dimension: {k}'
    assert len(x) == np.prod([len(v) for v in dims]) and not x.duplicated(keys).any(), 'incomplete GBD grid'
    assert np.isfinite(x.val).all(), 'non-finite GBD input'
    return x.set_index(keys).val

years = range(1990, 2024)
annual_ra = pd.concat([grid(ann, 627, [1, 2, 3, 4], annual_ids, years),
                       grid(prev, 627, [5], annual_ids, years)])
annual_ac = grid(allcause, 294, [1], annual_ids, years)
for yr, ra_file in [(2000, P2F), (2010, P2G), (2019, R19), (2023, R23)]:
    ra_snapshot = grid(ra_file, 627, [1, 3, 4, 5], country_ids, [yr])
    ac_file = P2H if yr in (2000, 2010) else A
    ac_snapshot = grid(ac_file[ac_file.year == yr], 294, [1], country_ids, [yr])
    for series, snap in [(annual_ra, ra_snapshot), (annual_ac, ac_snapshot)]:
        overlap = series.index.intersection(snap.index)
        assert len(overlap) and np.array_equal(series.loc[overlap].values, snap.loc[overlap].values), f'GBD overlap differs in {yr}'
    print(yr, 'GBD snapshots match annual means on all common cells')
pv = prev[(prev.metric_id == 1) & prev.age_id.isin(A40) & prev.sex_id.isin([1, 2])]
idx = ['sex_id', 'age_id', 'year']
total = pv[pv.location_id.isin(regions)].groupby(idx).val.sum()
world = pv[pv.location_id == 1].set_index(idx).val
error = ((total - world).abs() / world).max()
assert error < 1e-9, 'global prevalence differs from sum of super-regions'
print('Maximum relative difference in prevalence:', error)

# High-income (64) is a super-region in the annual series only.
high_ra = pd.concat([ann[ann.location_id == 64], prev[prev.location_id == 64]])
high_ac = allcause[allcause.location_id == 64]
def cells(yr, ages):
    ra = {2000: P2F, 2010: P2G, 2019: R19, 2023: R23}[yr]; ac = P2H if yr in (2000, 2010) else A
    ra = pd.concat([ra, high_ra])
    ac = pd.concat([ac, high_ac])
    ra = ra[(ra.metric_id == 1) & ra.sex_id.isin([1, 2]) & ra.age_id.isin(ages) & (ra.year == yr)]
    p = ra.pivot_table(index=['location_id', 'sex_id', 'age_id'], columns='measure_id', values='val').rename(columns={1: 'd', 5: 'c'})
    a = ac[ac.sex_id.isin([1, 2]) & ac.age_id.isin(ages) & (ac.year == yr)].pivot_table(index=['location_id', 'sex_id', 'age_id'], columns='metric_id', values='val')
    p['m'] = a[3]/1e5; return p.reset_index()
def decomp(loc, ages, wyear):
    cs = {y: cells(y, ages) for y in [2000, 2010, 2019, 2023]}
    w = cs[wyear][cs[wyear].location_id == 1].set_index(['sex_id', 'age_id']).c; w = w/w.sum()
    out = {}
    for y, c in cs.items():
        q = c[c.location_id == loc].set_index(['sex_id', 'age_id']).reindex(w.index)
        assert len(q) == 2 * len(ages) and (q[['d', 'c', 'm']] > 0).all().all(), f'incomplete cells for {loc}, {y}'
        out[y] = ((w*q.d/q.c).sum(), (w*q.m).sum())
    att = 100*(out[2023][0]/out[2000][0] - 1); bg = 100*(out[2023][1]/out[2000][1] - 1)
    att10 = 100*(out[2023][0]/out[2010][0] - 1); bg10 = 100*(out[2023][1]/out[2010][1] - 1)
    return f'RA deaths per case {att:+.1f}%, all-cause {bg:+.1f}% (2000-23); 2010-23: {att10:+.1f}% vs {bg10:+.1f}%'
for lab, loc in [('World', 1), ('High-income', 64), ('Canada', 101)]:
    print(lab, '| ages>=40, 2019 weights:', decomp(loc, A40, 2019)); print(lab, '| ages>=40, 2000 weights:', decomp(loc, A40, 2000))
    print(lab, '| ages 40-79:', decomp(loc, [13, 14, 15, 16, 17, 18, 19, 20], 2019)); print(lab, '| ages >=80:', decomp(loc, [30, 31, 32, 235], 2019))
# Canada annual GBD vs StatCan certified, ages >=40
g = ann[(ann.measure_id == 1) & (ann.metric_id == 1) & (ann.location_id == 101) & (ann.sex_id == 3) & ann.age_id.isin(A40)].groupby('year').val.sum()
sc = pd.read_csv(io.BytesIO(zipfile.ZipFile(statcan).read('13100150.csv')), low_memory=False)
sc = sc[sc['Cause of death (ICD-10)'].isin(['Seropositive rheumatoid arthritis [M05]', 'Other rheumatoid arthritis [M06]']) & sc.Sex.eq('Both sexes')]
sc['age'] = sc['Age group'].map({f'{x} to {x+4} years': x for x in range(40, 90, 5)} | {'90 years and over': 90}); c = sc[sc.age.notna()].groupby('REF_DATE').VALUE.sum()
d = pd.DataFrame({'gbd': g, 'certified': c}).dropna(); d = d.loc[2000:2023]
print('Canada GBD vs certified >=40, 2000-23: ratio median %.3f (%.3f-%.3f); r levels %.3f; r annual changes %.3f' % ((d.gbd/d.certified).median(), (d.gbd/d.certified).min(), (d.gbd/d.certified).max(), np.corrcoef(d.gbd, d.certified)[0, 1], np.corrcoef(np.diff(d.gbd), np.diff(d.certified))[0, 1]))
print(d.loc[2019:2023].round(1).to_string())
# YLL share of GBD RA DALYs, global, ages >=20
y = ann[(ann.metric_id == 1) & (ann.location_id == 1) & (ann.sex_id == 3) & (ann.age_id == 37)].pivot_table(index='year', columns='measure_id', values='val')
for yr in [1990, 2000, 2010, 2023]: print(yr, 'YLL share of RA DALYs (global, 20+): %.1f%%' % (100*y.loc[yr, 4]/y.loc[yr, 2]))
