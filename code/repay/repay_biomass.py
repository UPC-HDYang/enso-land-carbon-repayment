#!/usr/bin/env python3
"""Direction B addendum 3: biomass comparison (docs/ADDENDUM_B3_REPAY_BIOMASS_20261110.md), not pre-specified, read-only.

SMOS-IB L-VOD annual means 2011-2024 (processed/smos_ib/smos_ib_annual_<Y>.npz, made on the Mac by fetch/smos_prep.py, SHA256SUMS
checked), ESA CCI Biomass v7.0 25 km AGB (data/raw/esacci_biomass_v7). EASE-2 cells go to the TransCom region whose 4x5 weight at the
cell centre is >= 0.5; high-biomass subset = nearest CCI cell with 2015 AGB >= 150 Mg/ha; fixed cell set = cells with an annual mean in
every year 2011-2024; region value = mean over cells (equal-area grid). Metrics of addendum item 4; CCI AGB descriptive (cos-lat
weighted, cells valid in all years 2015-2024). Output analysis/repay_biomass.json. Usage: python3 -B repay_biomass.py
"""
import datetime as dt
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import repay_lib as rl  # noqa: E402
io, rp, NC = rl.io, rl.rp, rl.NC
OUT = io.ROOT/'analysis/repay_biomass.json'
ADD_B3_SHA = 'd8ea5acd18b185438b5f343c20111eb197b04b7fcc55bb42b7d8cfdd5b0c853c'
PROC = io.ROOT/'processed/smos_ib'
YEARS = list(range(2011, 2025))
TROPN = ['SA_tropical', 'N_Africa', 'S_Africa', 'Trop_Asia']


def cls(R):
    return None if R is None else ('recovered' if R >= 0.8 else ('not_recovered' if R <= 0.2 else 'partial'))


def weights():
    with NC(rp.WEIGHTS) as f:
        return np.array([np.asarray(f.read('R%02d' % k), float)[0] for k in range(1, 12)])   # (11, 46, 72), south to north


def region_of(lat, lon, W):
    """Index of the TransCom land region (0..10) whose 4x5 weight at (lat, lon) is >= 0.5, else -1."""
    jj = np.clip(np.searchsorted(rp.LAT45, lat, side='right')-1, 0, 45)
    lon2 = np.where(lon >= 177.5, lon-360., lon)
    ii = np.clip(np.searchsorted(rp.LON45, lon2, side='right')-1, 0, 71)
    w = W[:, jj, ii]
    best = w.argmax(axis=0)
    return np.where(w.max(axis=0) >= 0.5, best, -1)


def metrics(V):
    """Addendum item 4 for one region series V (dict year -> value)."""
    sig = float(np.std([V[y] for y in range(2011, 2015)], ddof=1))
    out = {'series': V, 'sigma_2011_2014': sig}
    for tag, vb in (('main_base_2013_2014', (V[2013]+V[2014])/2.), ('sens_base_2014', V[2014])):
        d = V[2016]-vb
        clear = d < 0 and abs(d) > sig
        R = {h: (1.-(V[2016+h]-vb)/d if clear else None) for h in (1, 2, 3)}
        out[tag] = {'baseline': vb, 'deficit_2016': d, 'clear_deficit': bool(clear), 'R': R, 'class_R3': cls(R[3])}
    vb = out['main_base_2013_2014']['baseline']
    ymin = min((2015, 2016, 2017), key=lambda y: V[y])
    out['min_year_2015_2017'] = {'year': ymin, 'deficit': V[ymin]-vb}
    b23 = (V[2021]+V[2022])/2.
    d23 = V[2024]-b23
    out['event_2023'] = {'baseline_2021_2022': b23, 'deficit_2024': d23,
                         'ratio_to_2015_16_deficit': (d23/out['main_base_2013_2014']['deficit_2016']
                                                      if out['main_base_2013_2014']['deficit_2016'] != 0 else None)}
    return out


def load_smos():
    sums = {l.split()[1]: l.split()[0] for l in (PROC/'SHA256SUMS').read_text().split('\n') if l.strip()}
    mean, lat, lon, ndays = {}, None, None, {}
    for y in YEARS:
        p = PROC/('smos_ib_annual_%d.npz' % y)
        h = io.sha(p)
        assert sums[p.name] == h, p
        io.USED[str(p)] = h
        z = np.load(p)
        mean[y] = np.asarray(z['mean'], float)
        ndays[y] = int(z['n_files'])
        if lat is None:
            lat, lon = np.asarray(z['lat'], float), np.asarray(z['lon'], float)
        assert np.array_equal(lat, z['lat']) and np.array_equal(lon, z['lon'])
    return mean, lat, lon, ndays


def main():
    rl.check_docs()
    assert io.sha(io.DOCS/'ADDENDUM_B3_REPAY_BIOMASS_20261110.md') == ADD_B3_SHA
    assert not OUT.exists(), OUT
    W = weights()
    mean, lat, lon, ndays = load_smos()
    LA, LO = np.meshgrid(lat, lon, indexing='ij')
    reg = region_of(LA, LO, W)
    with NC(io.path('esacci_biomass_v7', 'ESACCI-BIOMASS-L4-AGB-MERGED-25000m-fv7.0.nc')) as f:
        agb = np.asarray(f.read('agb'), float)
        clat, clon, ct = np.asarray(f.read('lat'), float), np.asarray(f.read('lon'), float), np.asarray(f.read('time'), float)
    agb[agb == -32768] = np.nan
    cyears = [(dt.date(1990, 1, 1)+dt.timedelta(days=float(t))).year for t in ct]
    assert cyears == list(range(2005, 2013))+list(range(2015, 2025)), cyears
    assert clat[0] > clat[-1] and abs(clat[1]-clat[0]+.25) < 1e-9 and abs(clon[1]-clon[0]-.25) < 1e-9
    ci = np.clip(np.rint((clat[0]-LA)/.25).astype(int), 0, len(clat)-1)
    cj = np.clip(np.rint((LO-clon[0])/.25).astype(int), 0, len(clon)-1)
    agb15 = agb[cyears.index(2015)][ci, cj]
    fixed = np.all([np.isfinite(mean[y]) for y in YEARS], axis=0)
    trop = np.isin(reg, rp.TROP)
    sets = {r: fixed & (reg == rp.REGIONS.index(r)) for r in TROPN}
    sets['tropical_land'] = fixed & trop
    sets['tropical_high_biomass_agb2015_ge150'] = fixed & trop & (agb15 >= 150)
    sets['tropical_other'] = fixed & trop & ~(agb15 >= 150)
    res = {'design_sha256': rl.DESIGN_SHA, 'addendum_b3_sha256': ADD_B3_SHA, 'script_sha256': io.sha(Path(__file__).resolve()),
           'n_daily_files_per_year': ndays, 'n_cells': {k: int(v.sum()) for k, v in sets.items()}, 'lvod': {}, 'cci_agb': {}}
    for k, m in sets.items():
        res['lvod'][k] = metrics({y: float(mean[y][m].mean()) for y in YEARS})
    # CCI AGB (descriptive): 0.25-deg cells assigned by their centres; cos-lat weights; cells valid in every year 2015-2024
    CLA, CLO = np.meshgrid(clat, clon, indexing='ij')
    creg = region_of(CLA, CLO, W)
    idx = [cyears.index(y) for y in range(2015, 2025)]
    cvalid = np.all(np.isfinite(agb[idx]), axis=0)
    wcos = np.cos(np.radians(CLA))
    a15 = agb[cyears.index(2015)]
    csets = {r: cvalid & (creg == rp.REGIONS.index(r)) for r in TROPN}
    csets['tropical_land'] = cvalid & np.isin(creg, rp.TROP)
    csets['tropical_high_biomass_agb2015_ge150'] = csets['tropical_land'] & (a15 >= 150)
    for k, m in csets.items():
        s = {y: float((agb[cyears.index(y)][m]*wcos[m]).sum()/wcos[m].sum()) for y in range(2015, 2025)}
        res['cci_agb'][k] = {'series_Mg_ha': s, 'change_2015_2016': s[2016]-s[2015], 'change_2016_2019': s[2019]-s[2016],
                             'change_2022_2024': s[2024]-s[2022], 'n_cells': int(m.sum())}
    G = json.loads((io.ROOT/'analysis/repay_global.json').read_text())
    P = json.loads((io.ROOT/'analysis/repay_products.json').read_text())
    for n in ('repay_global.json', 'repay_products.json'):
        io.USED[str(io.ROOT/'analysis'/n)] = io.sha(io.ROOT/'analysis'/n)
    res['side_by_side'] = {
        '2015_16': {'lvod_tropical_R3': res['lvod']['tropical_land']['main_base_2013_2014']['R'][3],
                    'lvod_high_biomass_R3': res['lvod']['tropical_high_biomass_agb2015_ge150']['main_base_2013_2014']['R'][3],
                    'atm_global_budget_R3': G['B1_global']['judgement']['2015']['R'],
                    'atm_products_tropical_R3': P['B1_products']['2015']['tropical_land']['R_by_product']},
        '2023_24': {'lvod_tropical_deficit_2024': res['lvod']['tropical_land']['event_2023']['deficit_2024'],
                    'atm_global_budget_R_truncated': {k: v.get('R_18mo') for k, v in G['B4_global']['baselines'].items()}}}
    res['inputs_sha256'] = io.USED
    OUT.write_text(json.dumps(res, indent=1))
    OUT.chmod(0o444)
    for k, v in res['lvod'].items():
        mb = v['main_base_2013_2014']
        print(k, res['n_cells'][k], 'deficit2016 %.4f clear %s R %s class %s | 2024 deficit %.4f' % (
            mb['deficit_2016'], mb['clear_deficit'], {h: (None if r is None else round(r, 2)) for h, r in mb['R'].items()}, mb['class_R3'],
            v['event_2023']['deficit_2024']))
    print('CCI', {k: (round(v['change_2015_2016'], 2), round(v['change_2016_2019'], 2), round(v['change_2022_2024'], 2)) for k, v in res['cci_agb'].items()})
    print('OUTPUT sha256', io.sha(OUT))


if __name__ == '__main__':
    main()
