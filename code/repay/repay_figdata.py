#!/usr/bin/env python3
"""Direction B figure data, no new analysis: the series behind the frozen results (analysis/repay_global.json, repay_products.json),
recomputed with the frozen repay_lib functions and the checked cache, and verified against the stored sums (relative difference < 1e-9).
Output analysis/repay_figdata.json. Usage: python3 -B repay_figdata.py
"""
import calendar
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import repay_lib as rl  # noqa: E402
import repay_check as rc  # noqa: E402
import repay_global as rg  # noqa: E402
io = rl.io
OUT = io.ROOT/'analysis/repay_figdata.json'


def close(a, b, tol=1e-9):
    assert abs(a-b) <= tol*max(1., abs(b)), (a, b)


def main():
    rl.check_docs()
    prods, chk = rc.require()
    assert not OUT.exists(), OUT
    G = json.loads((io.ROOT/'analysis/repay_global.json').read_text())
    Pj = json.loads((io.ROOT/'analysis/repay_products.json').read_text())
    for n in ('repay_global.json', 'repay_products.json'):
        io.USED[str(io.ROOT/'analysis'/n)] = io.sha(io.ROOT/'analysis'/n)
    g, aoni, nino = io.gcb2025_global(), rl.annual_oni(), io.nino34_ersst()
    ys, s = rl.residual_land(g)
    x, fit = np.array(ys, float), rl.annual_fit_mask(ys, aoni)
    out = {'note': 'figure data only; recomputed with frozen code and checked against the stored results', 'annual': {'years': ys,
           'residual_sink': s.tolist(), 'fit_year': fit.tolist(), 'volcanic': [y in rl.VOLC_YEARS for y in ys],
           'annual_oni': [aoni.get(y) for y in ys], 'N': [rg.nino_annual(nino, y) for y in ys]}}
    for k in ('Bm', 'B2'):
        coef, _ = rl.annual_coef(ys, s, fit, k)
        a = -(s-np.polyval(coef, x))
        out['annual']['anom_'+k] = a.tolist()
        for y0 in ('1987', '1997', '2015'):
            e = rl.annual_event(ys, a, int(y0))
            close(e['L'], G['B1_global']['events'][y0][k]['L'])
            for h, p in e['P'].items():
                close(p, G['B1_global']['events'][y0][k]['P'][str(h)])
    # B4 monthly global budget (same construction as repay_global.b4_global; sums checked against the stored L and P)
    tr = {(int(y), int(m)): t for y, m, t in zip(*(io.noaa_monthly_gl()[q] for q in ('year', 'month', 'trend')))}
    cm, days = rl.carbon_monitor_monthly()
    ratio = float(np.mean([g['fossil emissions excluding carbonation'][y]/sum(cm[(y, m)] for m in range(1, 13)) for y in range(2019, 2025)]))
    close(ratio, G['B4_global']['carbon_monitor_scale_GCB_over_CM_2019_2024'])
    oc = np.polyfit(list(range(2015, 2025)), [g['ocean sink'][y] for y in range(2015, 2025)], 1)
    months = [(2023, m) for m in range(7, 13)]+[(2024, m) for m in range(1, 13)]+[(2025, m) for m in range(1, 13)]+[(2026, m) for m in range(1, 7)]
    yv = lambda d, y: d[min(y, 2024)]  # noqa: E731
    b4 = {'months': ['%d-%02d' % k for k in months]}
    for k in ('Bm', 'B2'):
        coef, _ = rl.annual_coef(ys, s, fit, k, 2023)
        a = []
        for (y, m) in months:
            assert days[(y, m)] == calendar.monthrange(y, m)[1]
            prev = (y-(m == 1), (m-2) % 12+1)
            r = ratio*cm[(y, m)]+(yv(g['land-use change emissions'], y)-yv(g['cement carbonation sink'], y))/12.-(tr[(y, m)]-tr[prev])*io.PGC_PER_PPM \
                - (g['ocean sink'][y] if y <= 2024 else np.polyval(oc, y+(m-.5)/12-.5))/12.
            a.append(-(r-np.polyval(coef, y+(m-.5)/12-.5)/12.))
        close(sum(a[:18]), G['B4_global']['baselines'][k]['L'])
        close(-sum(a[18:]), G['B4_global']['baselines'][k]['P_18mo'])
        b4['anom_'+k] = a
    out['B4_global_monthly'] = b4
    # Products: B-mode monthly anomalies (R1 base for short records), as repay_products.py; sums checked for 2015 and 2023
    pr = {}
    for name, (_, base_b, base_r1) in rl.PRODUCTS.items():
        mo, reg = prods[name]
        a, _ = rl.monthly_anom(mo, reg, base_b, mode='B', min_fit=24)
        short = a is None
        if short:
            a, _ = rl.monthly_anom(mo, reg, base_r1, mode='R1')
        assert short == Pj['products'][name]['short_record_descriptive']
        keep = [i for i, (y, m) in enumerate(mo) if 1997 <= y]
        pr[name] = {'short_record': short, 'months': ['%d-%02d' % mo[i] for i in keep]}
        for sname in ('global_land', 'tropical_land', 'extratropical_land'):
            pr[name][sname] = a[keep][:, rl.SERIES[sname]].sum(axis=1).tolist()
            ev = Pj['products'][name]['events'].get('2015', {}).get(sname)
            if ev:
                close(rl.monthly_event(mo, a, 2015, rl.SERIES[sname])['L'], ev['L'])
    out['products_monthly'] = pr
    out['inputs_sha256'] = io.USED
    OUT.write_text(json.dumps(out))
    OUT.chmod(0o444)
    print('OK', io.sha(OUT))


if __name__ == '__main__':
    main()
