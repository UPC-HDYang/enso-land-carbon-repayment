#!/usr/bin/env python3
"""Direction B addendum 2: this project's 2025 inversion in B4, descriptive (docs/ADDENDUM_B2_REPAY_OWN2025_20261110.md), read-only.

Annual B0 fluxes of the plan B system (configurations all and noOGind; 11 TransCom land regions): 2023, 2024, 2025 from
planb/y<Y>/analysis_planb/results.json, baseline = mean of 2017, 2018, 2020 from multiyear oco_noind/y<Y>_orig.json (as pb_h2b.py).
a(y) = flux(y) - baseline; L = a(2023) + a(2024); P = -a(2025); R = P/L (L > 0); D = L - P; global land, tropical land, 4 tropical
regions. Calendar-year windows (B4 uses monthly windows). Placed next to the B4 results; does not change the B4 judgement.
Output analysis/repay_own2025.json. Usage: python3 -B repay_own2025.py
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import repay_lib as rl  # noqa: E402
io, rp = rl.io, rl.rp
OUT = io.ROOT/'analysis/repay_own2025.json'
ADD_B2_SHA = 'd167aa4b97dbdde82465c711926a3f07d6134efe689e748f201960595da4ecbb'
NI = (io.ROOT/'external/gcb2d/science_restart_20260929/main_line/multiyear_2015_2020/oco_noind')


def load(p):
    io.USED[str(p)] = io.sha(p)
    return json.loads(Path(p).read_text())


def main():
    rl.check_docs()
    assert io.sha(io.DOCS/'ADDENDUM_B2_REPAY_OWN2025_20261110.md') == ADD_B2_SHA
    assert not OUT.exists(), OUT
    ann = {'all': {}, 'noOGind': {}}
    for y in (2023, 2024, 2025):
        d = load(io.ROOT/('planb/y%d/analysis_planb/results.json' % y))
        assert d['regions'] == rp.REGIONS
        for c in ann:
            ann[c][y] = np.array(d['runs'][c]['B0_production_ind010']['annual_absolute_PgC_yr'])
    for y in (2017, 2018, 2020):
        d = load(NI/('y%d_orig.json' % y))
        assert d['regions'] == rp.REGIONS
        for c in ann:
            ann[c][y] = np.array(d['configs'][c]['B0']['annual_absolute_PgC_yr'])
    G = load(io.ROOT/'analysis/repay_global.json')
    P = load(io.ROOT/'analysis/repay_products.json')
    res = {'design_sha256': rl.DESIGN_SHA, 'addendum_b2_sha256': ADD_B2_SHA, 'script_sha256': io.sha(Path(__file__).resolve()), 'configs': {}}
    series = {'global_land': list(range(11)), 'tropical_land': rp.TROP}
    series.update({rp.REGIONS[i]: [i] for i in rp.TROP})
    for c, A in ann.items():
        base = np.mean([A[y] for y in (2017, 2018, 2020)], axis=0)
        a = {y: A[y]-base for y in (2023, 2024, 2025)}
        out = {}
        for s, cols in series.items():
            L = float(a[2023][cols].sum()+a[2024][cols].sum())
            Pp = -float(a[2025][cols].sum())
            out[s] = {'a2023': float(a[2023][cols].sum()), 'a2024': float(a[2024][cols].sum()), 'a2025': float(a[2025][cols].sum()),
                      'L': L, 'P': Pp, 'R': (Pp/L if L > 0 else None), 'D': L-Pp}
        res['configs'][c] = out
    res['side_by_side_B4'] = {'global_budget_monthly_R': {k: v.get('R_18mo') for k, v in G['B4_global']['baselines'].items()},
                              'products_R': {n: {s: d[s]['R'] for s in ('global_land', 'tropical_land')}
                                             for n, d in P['B4_products']['per_product'].items()}}
    res['inputs_sha256'] = io.USED
    OUT.write_text(json.dumps(res, indent=1))
    OUT.chmod(0o444)
    for c, out in res['configs'].items():
        print(c, {s: (round(v['L'], 2), round(v['P'], 2), None if v['R'] is None else round(v['R'], 2)) for s, v in out.items()})
    print('OUTPUT sha256', io.sha(OUT))


if __name__ == '__main__':
    main()
