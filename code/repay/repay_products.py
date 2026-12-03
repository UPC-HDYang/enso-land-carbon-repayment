#!/usr/bin/env python3
"""Direction B product analyses (docs/RESEARCH_DESIGN_B_REPAY_20261110.md 5: B1-p, B2 monthly, B3, B4 products; addendum B1), read-only.

Monthly TransCom land fluxes of CAMS surface, Jena r57 v2025, CT2026, CAMS satellite and the OCO-2 v10 MIP ensemble mean, read from
processed/repay/products_regional.npz (written and checked by repay_check.py). B-mode anomalies (addendum items 5-7); products with
fewer than 24 neutral fit months use the R1 baseline and are descriptive only. Per event and series (global, tropical, extratropical
land, the 4 tropical regions): L (Jul y0 - Dec y0+1), P(h), R(h) = P/L if L > sigma18; quadratic and local-trend sensitivities.
Output analysis/repay_products.json. Usage: python3 -B repay_products.py
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import repay_lib as rl  # noqa: E402
import repay_check as rc  # noqa: E402
io = rl.io
OUT = io.ROOT/'analysis/repay_products.json'
H_EVENT = {1987: 2}           # R(3) for every event except 1987 (R(2)), design 6


def series_event(months, a, y0, cols, base):
    ev = rl.monthly_event(months, a, y0, cols)
    if ev is None:
        return None
    sg = rl.sigma18(months, a, cols, base)
    ev.update(sigma18=sg, clear_loss=ev['L'] > sg, R={h: (p/ev['L'] if ev['L'] > sg else None) for h, p in ev['P'].items()})
    return ev


def main():
    rl.check_docs()
    prods, chk = rc.require()
    assert not OUT.exists(), OUT
    res = {'design_sha256': rl.DESIGN_SHA, 'addendum_b1_sha256': rl.ADD_B1_SHA, 'script_sha256': io.sha(Path(__file__).resolve()),
           'lib_sha256': io.sha(Path(rl.__file__).resolve()), 'cache_sha256': chk['cache_sha256'], 'products': {}}
    A = {}
    for name, (_, base_b, base_r1) in rl.PRODUCTS.items():
        months, reg = prods[name]
        a, nfit = rl.monthly_anom(months, reg, base_b, mode='B', min_fit=24)
        short = a is None
        if short:
            a, nfit = rl.monthly_anom(months, reg, base_r1, mode='R1')
        base = base_r1 if short else base_b
        aq = None if short else rl.monthly_anom(months, reg, base_b, mode='B', deg=2, min_fit=24)[0]
        A[name] = (months, a, base, short)
        pe = {}
        for y0 in rl.EVENTS:
            al = None if short else rl.monthly_anom(months, reg, base_b, mode='B', local=(y0-10, y0+10), min_fit=60)[0]
            e = {}
            for sname, cols in rl.SERIES.items():
                ev = series_event(months, a, y0, cols, base)
                if ev is None:
                    continue
                for tag, aa in (('quadratic', aq), ('local', al)):
                    ex = None if aa is None else rl.monthly_event(months, aa, y0, cols)
                    ev['R_'+tag] = None if ex is None else {h: (p/ex['L'] if ex['L'] > ev['sigma18'] else None) for h, p in ex['P'].items()}
                e[sname] = ev
            if e:
                pe[str(y0)] = e
        res['products'][name] = {'short_record_descriptive': short, 'n_fit_months': nfit, 'base_years': list(base),
                                 'first_month': '%d-%02d' % months[0], 'last_month': '%d-%02d' % months[-1], 'events': pe}
        print(name, 'short' if short else 'B mode', nfit, flush=True)
    b1, b3 = {}, {}
    for y0 in rl.EVENTS[:-1]:
        h = H_EVENT.get(y0, 3)
        ok = {n: d['events'][str(y0)] for n, d in res['products'].items()
              if not d['short_record_descriptive'] and str(y0) in d['events'] and h in d['events'][str(y0)]['global_land']['P']}
        if not ok:
            continue
        b1[str(y0)] = {}
        for sname in rl.SERIES:
            Rs = {n: e[sname]['R'][h] for n, e in ok.items() if e[sname]['clear_loss']}
            b1[str(y0)][sname] = {'h': h, 'R_by_product': Rs, 'n_products_covering': len(ok), 'class': rl.classify_products(Rs)}
        ext = {n: e['extratropical_land']['P'][h] > e['tropical_land']['P'][h] for n, e in ok.items()}
        n = len(ext)
        k = sum(ext.values())
        b3[str(y0)] = {'extratropical_payback_larger': ext, 'class': ('too_few_products' if n < 3 else 'mainly_extratropical' if k >= 0.8*n
                                                                     else 'mainly_tropical' if n-k >= 0.8*n else 'undetermined')}
    res['B1_products'], res['B3'] = b1, b3
    nino = io.nino34_ersst()
    b2 = {}
    for name in ('CAMS_surface', 'Jena_r57_v2025'):
        months, a, base, short = A[name]
        assert not short
        idx = [i for i, (y, m) in enumerate(months) if 1980 <= y <= 2024 and not rl.volcanic(y, m)]
        lag = [(y-(m <= rl.LAG), (m-rl.LAG-1) % 12+1) for y, m in (months[i] for i in idx)]
        N = np.array([nino[k] for k in lag])
        b2[name] = {s: rl.asym_boot(12.*a[idx][:, rl.SERIES[s]].sum(axis=1), N, 48) for s in ('global_land', 'tropical_land')}
    res['B2_monthly'] = b2
    loss = [(2023, m) for m in range(7, 13)]+[(2024, m) for m in range(1, 13)]
    b4 = {}
    for name, (months, a, base, short) in A.items():
        if not set(loss) <= set(months):
            continue
        rec = [(2025, m) for m in range(1, 13) if (2025, m) in set(months)]
        if not rec:
            continue
        b4[name] = {'short_record_descriptive': short, 'n_recovery_months': len(rec)}
        for sname in ('global_land', 'tropical_land', 'extratropical_land'):
            cols = rl.SERIES[sname]
            L, sg = rl.window_sum(months, a, cols, loss), rl.sigma18(months, a, cols, base)
            P = -rl.window_sum(months, a, cols, rec)
            d = {'L': L, 'P': P, 'sigma18': sg, 'clear_loss': L > sg, 'R': (P/L if L > sg else None)}
            if name == 'CT2026':
                P9 = -rl.window_sum(months, a, cols, rec[:9])
                d.update(P_jan_sep=P9, R_jan_sep=(P9/L if L > sg else None))
            b4[name][sname] = d
    res['B4_products'] = {'per_product': b4,
                          'class': {s: rl.classify_products({n: d[s]['R'] for n, d in b4.items()
                                                             if not d['short_record_descriptive'] and d[s]['clear_loss']})
                                    for s in ('global_land', 'tropical_land')}}
    res['inputs_sha256'] = io.USED
    OUT.write_text(json.dumps(res, indent=1))
    show = {y0: {s: (v['class'], {n: round(r, 2) for n, r in v['R_by_product'].items()}) for s, v in d.items()} for y0, d in b1.items()}
    print(json.dumps({'B1_products': show, 'B3': {y: v['class'] for y, v in b3.items()},
                      'B2': {n: {s: [round(v['rho'], 2), [round(x, 2) for x in v['rho_90']], round(v['mean_anomaly_PgC_yr'], 3),
                                     [round(x, 3) for x in v['mean_anomaly_90']]] for s, v in d.items()} for n, d in b2.items()},
                      'B4': res['B4_products']['class']}, indent=1))


if __name__ == '__main__':
    main()
