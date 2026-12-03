#!/usr/bin/env python3
"""Direction B5: slow- and fast-recovery fire in the loss windows (docs/RESEARCH_DESIGN_B_REPAY_20261110.md 5 B5; addendum B1 item 14),
descriptive, read-only.

GFED5.1 ecosystem partitioning 2002-2022 (0.25 deg monthly, g C per cell) and GFED5.1NRT monthly ecosystem files 2023-2025, summed over
the 4 TransCom tropical land regions with the R1 remap. Classes: slow = 02, 03, 07, 12, 15, 16; fast = 04, 05, 08, 09, 10, 11, 14;
other = 01, 06, 13. Climatology = monthly means over ENSO-neutral years 2002-2025; anomalies summed over Jul y0 - Dec y0+1 for
y0 = 2009, 2015, 2023, and as a share of the median tropical-land loss L of the B-mode products (analysis/repay_products.json).
1997: total fire only (GFED5.1 monthly via split_lib.gfed_fire). Output analysis/repay_fire.json. Usage: python3 -B repay_fire.py
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import repay_lib as rl  # noqa: E402
import repay_check as rc  # noqa: E402
io, rp = rl.io, rl.rp
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import r3_fire_peat as fp  # noqa: E402
import split_lib as sl  # noqa: E402
OUT = io.ROOT/'analysis/repay_fire.json'
NAMES16 = ['Tundra', 'Sparse boreal forest', 'Boreal forest', 'Temperate grassland', 'Temperate shrubland', 'Temperate mosaic',
           'Temperate forest', 'Tropical grassland', 'Tropical shrubland', 'Open savanna', 'Woody savanna', 'Tropical forest', 'Other',
           'Cropland', 'Peat', 'Deforestation']
GROUPS = {'slow': [2, 3, 7, 12, 15, 16], 'fast': [4, 5, 8, 9, 10, 11, 14], 'other': [1, 6, 13]}
EV = (2009, 2015, 2023)


def main():
    rl.check_docs()
    rc.require()
    assert not OUT.exists(), OUT
    rm = rp.Remap(np.arange(-90., 90.01, .25), np.arange(-180., 180.01, .25))
    tro = {}                                                   # (y, m) -> 16 class totals over tropical land, PgC
    for y in range(2002, 2023):
        p = io.path('gfed5.1_ecosystem', 'GFED5.1_ecosystem_%d.nc' % y)
        acc = np.zeros((12, 16))
        for c in range(16):
            v = np.nan_to_num(fp.group_var(p, 'carbon_emissions_partitioning', 'C_%02d_%s' % (c+1, NAMES16[c])).astype(float))*1e-15
            acc[:, c] = rm.regions(v)[0][:, rl.TROP].sum(axis=1)
        for m in range(12):
            tro[(y, m+1)] = acc[m]
        print(y, flush=True)
    for y in (2023, 2024, 2025):
        for m in range(1, 13):
            with rl.NC(io.path('gfed5.1nrt_monthly_eco_cmb', 'GFED5NRTeco_CMB_%d-%02d.nc' % (y, m))) as f:
                em = np.nan_to_num(np.asarray(f.read('EM'), float)[0])*1e-15         # (16, lat, lon)
            tro[(y, m)] = rm.regions(em)[0][:, rl.TROP].sum(axis=1)
    aoni = rl.annual_oni()
    neutral = [y for y in range(2002, 2026) if abs(aoni[y]) < 0.5]
    clim = {m: np.mean([tro[(y, m)] for y in neutral], axis=0) for m in range(1, 13)}
    prod = json.loads((io.ROOT/'analysis/repay_products.json').read_text())
    io.USED[str(io.ROOT/'analysis/repay_products.json')] = io.sha(io.ROOT/'analysis/repay_products.json')
    res = {'design_sha256': rl.DESIGN_SHA, 'addendum_b1_sha256': rl.ADD_B1_SHA, 'script_sha256': io.sha(Path(__file__).resolve()),
           'lib_sha256': io.sha(Path(rl.__file__).resolve()), 'neutral_years': neutral, 'groups': GROUPS, 'events': {}}
    for y0 in EV:
        win = [(y0, m) for m in range(7, 13)]+[(y0+1, m) for m in range(1, 13)]
        an = sum(tro[k]-clim[k[1]] for k in win)
        g = {n: float(sum(an[c-1] for c in cs)) for n, cs in GROUPS.items()}
        Ls = {n: d['events'][str(y0)]['tropical_land']['L'] for n, d in prod['products'].items()
              if not d['short_record_descriptive'] and str(y0) in d['events'] and 'tropical_land' in d['events'][str(y0)]}
        Lm = float(np.median(list(Ls.values())))
        res['events'][str(y0)] = {'fire_anomaly_PgC': g, 'total_PgC': float(an.sum()), 'L_tropical_by_product': Ls, 'L_median': Lm,
                                  'share_of_L': {n: v/Lm for n, v in g.items()}, 'by_class_PgC': dict(zip(NAMES16, map(float, an)))}
    months, reg, _ = sl.gfed_fire()
    tot = {mm: float(reg[i, :11][rl.TROP].sum()) for i, mm in enumerate(months)}
    ct = {m: np.mean([tot[(y, m)] for y in neutral]) for m in range(1, 13)}
    w97 = [(1997, m) for m in range(7, 13)]+[(1998, m) for m in range(1, 13)]
    res['events']['1997'] = {'total_PgC': float(sum(tot[k]-ct[k[1]] for k in w97)), 'note': 'total only (no ecosystem partition before 2002)'}
    res['check_total_2015_classes_vs_gfed_monthly'] = {'classes': res['events']['2015']['total_PgC'],
                                                        'gfed_monthly': float(sum(tot[k]-ct[k[1]] for k in [(2015, m) for m in range(7, 13)]+[(2016, m) for m in range(1, 13)]))}
    res['inputs_sha256'] = io.USED
    OUT.write_text(json.dumps(res, indent=1))
    print(json.dumps({y: {k: v for k, v in e.items() if k in ('fire_anomaly_PgC', 'total_PgC', 'L_median', 'share_of_L')} for y, e in res['events'].items()},
                     indent=1, default=str))


if __name__ == '__main__':
    main()
