#!/usr/bin/env python3
"""Direction B reproduction checks before any result (design section 7; addendum B1 item 15), read-only on the data.

1. Products (CAMS surface, CAMS satellite, Jena, MIP ensemble mean, CT2026): the new monthly code in R1 mode must reproduce the
   2015-16 event-window (Jul 2015 - Jun 2016) tropical-land anomaly of analysis/r1_regional_products.json / r1_regional_ct2026.json.
2. Global: the new annual code with the R1/R3 setting (1980-2024, every neutral year, linear) must reproduce the two-year residual
   land anomalies of analysis/r3_buffer.json (1997, 2015, 2023).
Pass = relative difference < 1e-6. Also writes the regional monthly product series to processed/repay/products_regional.npz so that
the main scripts read exactly the checked arrays. Output analysis/repay_check.json. Usage: python3 -B repay_check.py
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import repay_lib as rl  # noqa: E402
io = rl.io


def rel(a, b):
    return abs(a-b)/max(abs(b), 1e-12)


def main():
    rl.check_docs()
    assert not rl.CHECK_JSON.exists(), rl.CHECK_JSON
    res = {'design_sha256': rl.DESIGN_SHA, 'addendum_b1_sha256': rl.ADD_B1_SHA, 'script_sha256': io.sha(Path(__file__).resolve()),
           'lib_sha256': io.sha(Path(rl.__file__).resolve()), 'check1': {}, 'check2': {}}
    r1p = json.loads((io.ROOT/'analysis/r1_regional_products.json').read_text())
    r1c = json.loads((io.ROOT/'analysis/r1_regional_ct2026.json').read_text())
    for p in ('r1_regional_products.json', 'r1_regional_ct2026.json', 'r3_buffer.json'):
        io.USED[str(io.ROOT/'analysis'/p)] = io.sha(io.ROOT/'analysis'/p)
    store = {}
    win = [(2015, m) for m in range(7, 13)]+[(2016, m) for m in range(1, 7)]
    for name, (reader, base_b, base_r1) in rl.PRODUCTS.items():
        months, reg, diag = reader()
        store[name+'__months'] = np.array(months, int)
        store[name+'__reg'] = np.asarray(reg, float)
        a, nfit = rl.monthly_anom(months, np.asarray(reg, float), base_r1, mode='R1')
        new = rl.window_sum(months, a, rl.TROP, win)
        old = r1c['events']['2015']['event_Jul_y0_Jun_y1']['tropical_land_net'] if name == 'CT2026' else \
            r1p['products'][name]['2015']['event_Jul_y0_Jun_y1']['tropical_land']
        res['check1'][name] = {'new': new, 'stored': old, 'rel_diff': rel(new, old), 'pass': rel(new, old) < 1e-6,
                               'first_month': '%d-%02d' % months[0], 'last_month': '%d-%02d' % months[-1], 'n_fit_R1': nfit}
        print(name, res['check1'][name], flush=True)
    rl.CACHE.parent.mkdir(parents=True, exist_ok=True)
    assert not rl.CACHE.exists(), rl.CACHE
    np.savez(rl.CACHE, **store)
    res['cache_sha256'] = io.sha(rl.CACHE)
    g = io.gcb2025_global()
    ys, s = rl.residual_land(g)
    sel = [i for i, y in enumerate(ys) if 1980 <= y <= 2024]
    ys, s = [ys[i] for i in sel], s[sel]
    fit = rl.annual_fit_mask(ys, rl.annual_oni(), r1=True)
    coef, nfit = rl.annual_coef(ys, s, fit, 'Bm')
    d = s-np.polyval(coef, np.array(ys, float))
    r3 = json.loads((io.ROOT/'analysis/r3_buffer.json').read_text())
    for y0 in (1997, 2015, 2023):
        new = float(d[ys.index(y0)]+d[ys.index(y0+1)])
        old = r3['B']['events'][str(y0)]['two_year_residual_land_anomaly_PgC']
        res['check2'][str(y0)] = {'new': new, 'stored': old, 'rel_diff': rel(new, old), 'pass': rel(new, old) < 1e-6, 'n_fit': nfit}
    print('check2', res['check2'], flush=True)
    res['all_pass'] = all(v['pass'] for c in ('check1', 'check2') for v in res[c].values())
    res['inputs_sha256'] = io.USED
    rl.CHECK_JSON.write_text(json.dumps(res, indent=1))
    print('ALL PASS' if res['all_pass'] else 'CHECK FAILED', flush=True)


def require():
    """Called by the main scripts: the checks passed with the same library and cache (addendum B1 item 15)."""
    c = json.loads(rl.CHECK_JSON.read_text())
    assert c['all_pass'], 'reproduction checks failed'
    assert c['lib_sha256'] == io.sha(Path(rl.__file__).resolve()), 'repay_lib.py changed after the checks'
    assert c['cache_sha256'] == io.sha(rl.CACHE), 'cache changed after the checks'
    z = np.load(rl.CACHE)
    return {n: ([(int(a), int(b)) for a, b in z[n+'__months']], np.asarray(z[n+'__reg'], float)) for n in rl.PRODUCTS}, c


if __name__ == '__main__':
    main()
