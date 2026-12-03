#!/usr/bin/env python3
"""Direction B global analyses (docs/RESEARCH_DESIGN_B_REPAY_20261110.md 5: B1-g, B2 annual, B4 global, B6; addendum B1), read-only.

B1-g: GCB2025 residual land sink 1959-2024, anomaly a = -(sink - baseline) for baselines Bm / B2 / B3, loss L = a(y0) + a(y0+1),
payback P(h), R(h) = P/L (only if L > sigma2), D(h), R_corr(h) = R(h) - f h; ocean-product ranges; pooled mean R(2) over events.
B2: a_y = c+ N+_y + c- N-_y on non-volcanic years. B4: monthly global budget Jul 2023 - Dec 2024 vs Jan 2025 - Jun 2026.
B6: the same per GCB2025 DGVM (land sink without land-use change), descriptive. Output analysis/repay_global.json.
Usage: python3 -B repay_global.py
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
io = rl.io
OUT = io.ROOT/'analysis/repay_global.json'
KINDS = ('Bm', 'B2', 'B3')


def event_set(ys, s, fit, sig):
    """Per event and baseline: L, P(h), R(h) (L > sig only), D(h)."""
    x = np.array(ys, float)
    out = {}
    for y0 in rl.EVENTS:
        e = {}
        for k in KINDS:
            coef, n = rl.annual_coef(ys, s, fit, k, y0)
            ev = None if coef is None else rl.annual_event(ys, -(s-np.polyval(coef, x)), y0)
            if ev is None:
                e[k] = {'available': False, 'n_fit': n}
                continue
            clear = ev['L'] > sig
            ev.update(available=True, n_fit=n, clear_loss=clear, R={h: (p/ev['L'] if clear else None) for h, p in ev['P'].items()},
                      D={h: ev['L']-p for h, p in ev['P'].items()})
            e[k] = ev
        out[str(y0)] = e
    return out


def hmax(e):
    return max(e['Bm']['P']) if e['Bm'].get('available') and e['Bm']['P'] else None


def nino_annual(nino, y):
    return float(np.mean([nino[(y-1+(m > 12), (m-1) % 12+1)] for m in range(8, 20)]))   # Aug y-1 .. Jul y (R2 definition)


def b4_global(g, coefs, sig, f):
    """Monthly global budget for Jul 2023 - Dec 2024 (loss) and Jan 2025 - Jun 2026 (recovery) (design 5 B4; addendum item 12)."""
    tr = {(int(y), int(m)): t for y, m, t in zip(*(io.noaa_monthly_gl()[k] for k in ('year', 'month', 'trend')))}
    cm, days = rl.carbon_monitor_monthly()
    ann = lambda y: sum(cm[(y, m)] for m in range(1, 13))  # noqa: E731
    ratio = float(np.mean([g['fossil emissions excluding carbonation'][y]/ann(y) for y in range(2019, 2025)]))
    yo = list(range(2015, 2025))
    oc = np.polyfit(yo, [g['ocean sink'][y] for y in yo], 1)
    cmo_m, cmo_v = rl.cams_ocean_monthly('surface', 2015, 2025)
    base = [i for i, (y, m) in enumerate(cmo_m) if y <= 2024]
    oni = io.oni()
    mon = np.array([m for y, m in cmo_m])
    clim = np.array([cmo_v[[i for i in base if cmo_m[i][1] == mm]].mean() for mm in range(1, 13)])
    an = cmo_v-clim[mon-1]
    fitm = [i for i in base if abs(oni.get(cmo_m[i], 9.)) < 0.5]
    an = an-np.polyval(np.polyfit(np.array(fitm, float), an[fitm], 1), np.arange(len(cmo_m), dtype=float))
    cams_d = {cmo_m[i]: float(an[i]) for i in range(len(cmo_m)) if cmo_m[i][0] == 2025}
    yv = lambda d, y: d[min(y, 2024)]  # noqa: E731

    def resid(win, cams=False):
        prev = (win[0][0]-(win[0][1] == 1), (win[0][1]-2) % 12+1)
        for k in win:
            assert days[k] == calendar.monthrange(*k)[1], ('Carbon Monitor month incomplete', k)
        G = (tr[win[-1]]-tr[prev])*io.PGC_PER_PPM
        F = ratio*sum(cm[k] for k in win)
        oth = sum(yv(g['land-use change emissions'], y)-yv(g['cement carbonation sink'], y) for y, m in win)/12.
        O = sum((g['ocean sink'][y] if y <= 2024 else np.polyval(oc, y+(m-.5)/12-.5))/12. for y, m in win)
        return F+oth-G-O+(sum(cams_d.get(k, 0.) for k in win) if cams else 0.)

    loss = [(2023, m) for m in range(7, 13)]+[(2024, m) for m in range(1, 13)]
    rec = [(2025, m) for m in range(1, 13)]+[(2026, m) for m in range(1, 7)]
    out = {'carbon_monitor_scale_GCB_over_CM_2019_2024': ratio, 'ocean_extrapolation_coef': oc.tolist(),
           'cams_ocean_2025_anomaly_upward_PgC': float(sum(cams_d.values())), 'baselines': {}}
    for k, coef in coefs.items():
        if coef is None:
            out['baselines'][k] = {'available': False}
            continue
        bw = lambda win: sum(np.polyval(coef, y+(m-.5)/12-.5)/12. for y, m in win)  # noqa: E731
        L = -(resid(loss)-bw(loss))
        P, Pc = (resid(rec)-bw(rec)), (resid(rec, True)-bw(rec))
        out['baselines'][k] = {'available': True, 'L': L, 'P_18mo': P, 'R_18mo': P/L if L > sig else None, 'D_18mo': L-P,
                               'R_corr_18mo': (P/L-1.5*f) if L > sig else None, 'P_18mo_cams_ocean': Pc,
                               'R_18mo_cams_ocean': Pc/L if L > sig else None}
    out['class'], out['unavailable'] = rl.classify_global({k: v.get('R_18mo') for k, v in out['baselines'].items()}) \
        if out['baselines']['Bm'].get('R_18mo') is not None else ('loss_not_clear', [])
    cal = [(2023, m) for m in range(1, 13)]+[(2024, m) for m in range(1, 13)]
    out['diag_calendar_2023_2024_monthly_vs_annual_Bm'] = -(resid(cal)-sum(np.polyval(coefs['Bm'], y+(m-.5)/12-.5)/12. for y, m in cal))
    return out


def oni_stats(years):
    oni = io.oni()
    v = [oni[(y, m)] for y in years for m in range(1, 13) if (y, m) in oni]
    return (float(np.mean(v)), float(np.min(v))) if v else (None, None)


def main():
    rl.check_docs()
    rc.require()
    assert not OUT.exists(), OUT
    res = {'design_sha256': rl.DESIGN_SHA, 'addendum_b1_sha256': rl.ADD_B1_SHA, 'script_sha256': io.sha(Path(__file__).resolve()),
           'lib_sha256': io.sha(Path(rl.__file__).resolve())}
    g, aoni = io.gcb2025_global(), rl.annual_oni()
    ys, s = rl.residual_land(g)
    x, fit = np.array(ys, float), rl.annual_fit_mask(ys, aoni)
    cm, nm = rl.annual_coef(ys, s, fit, 'Bm')
    am = -(s-np.polyval(cm, x))
    sig = rl.sigma2(ys, am)
    co2 = {int(r.split()[0]): float(r.split()[1]) for r in open(io.path('noaa_co2', 'co2_annmean_gl.txt')) if r.strip() and not r.startswith('#')}
    sink1524 = float(np.mean([s[ys.index(y)] for y in range(2015, 2025)]))
    f = sink1524/((np.mean([co2[y] for y in range(2015, 2025)])-278.)*io.PGC_PER_PPM)
    res['setup'] = {'years': [ys[0], ys[-1]], 'fit_years_Bm': [y for y, k in zip(ys, fit) if k], 'sigma2_PgC': sig,
                    'mean_residual_sink_2015_2024': sink1524, 'reuptake_f_per_yr': f}
    ev = event_set(ys, s, fit, sig)
    b1 = {}
    for y0, e in ev.items():
        h = hmax(e)
        if h is None:
            b1[y0] = {'class': 'no_recovery_window', 'L_Bm': e['Bm'].get('L')}
            continue
        mo, mi = oni_stats(e['Bm']['recovery_years'][:h])
        b1[y0] = {'h': h, 'L_Bm': e['Bm']['L'], 'mean_ONI_recovery': mo, 'min_ONI_recovery': mi}
        if not e['Bm']['clear_loss']:
            b1[y0]['class'] = 'loss_not_clear'
            continue
        Rs = {k: (e[k]['R'].get(h) if e[k].get('available') and e[k]['clear_loss'] else None) for k in KINDS}
        b1[y0]['class'], b1[y0]['unavailable_baselines'] = rl.classify_global(Rs)
        b1[y0].update(R=Rs, R_corr_Bm=Rs['Bm']-f*h, D_Bm=e['Bm']['D'][h])
    res['B1_global'] = {'events': ev, 'judgement': b1}
    alt = {}
    for name, oc in rl.gcb_sheet('Ocean Sink').items():
        if name in rl.OCEAN_AGG:
            continue
        ysk, sk = rl.residual_land(g, ocean=oc)
        fk = rl.annual_fit_mask(ysk, aoni)
        if fk.sum() < 10:
            alt[name] = {'excluded': 'fewer than 10 fit years (%d)' % fk.sum()}
            continue
        ck, _ = rl.annual_coef(ysk, sk, fk, 'Bm')
        ak = -(sk-np.polyval(ck, np.array(ysk, float)))
        alt[name] = {}
        for y0, j in b1.items():
            h = j.get('h')
            if not h or any(y not in ysk for y in [int(y0), int(y0)+1]+rl.recovery_years(int(y0), 2024)[:h]):
                continue
            e = rl.annual_event(ysk, ak, int(y0))
            alt[name][y0] = {'L': e['L'], 'R': (e['P'][h]/e['L'] if e['L'] > sig else None)}
    rng_ = {}
    for y0 in b1:
        v = [d[y0]['R'] for d in alt.values() if y0 in d and d[y0]['R'] is not None]
        if v:
            rng_[y0] = {'min': min(v), 'max': max(v), 'n': len(v)}
    res['B1_global']['ocean_products'] = {'per_product': alt, 'R_range': rng_}
    pool = {y0: ev[y0]['Bm']['R'][2] for y0, j in b1.items() if j.get('class') not in (None, 'loss_not_clear', 'no_recovery_window')}
    rng = np.random.default_rng(rl.SEED)
    vals = np.array(list(pool.values()))
    boot = [float(np.mean(rng.choice(vals, len(vals)))) for _ in range(rl.NBOOT)]
    res['B1_global']['pooled_R2'] = {'events': pool, 'mean': float(vals.mean()), 'p10_p90': [float(np.percentile(boot, 10)), float(np.percentile(boot, 90))]}
    nino = io.nino34_ersst()
    sel = [i for i, y in enumerate(ys) if y not in rl.VOLC_YEARS]
    b2 = rl.asym_boot(am[sel], np.array([nino_annual(nino, ys[i]) for i in sel]), 4)
    b2.update(share_of_period_mean_sink=b2['mean_anomaly_PgC_yr']/float(np.mean(s[sel])), share_of_2015_2024_sink=b2['mean_anomaly_PgC_yr']/sink1524,
              years=[ys[i] for i in sel])
    res['B2_annual_GCB'] = b2
    coefs = {k: rl.annual_coef(ys, s, fit, k, 2023)[0] for k in KINDS}
    res['B4_global'] = b4_global(g, coefs, sig, f)
    res['B4_global']['annual_two_year_2023_2024_Bm'] = float(am[ys.index(2023)]+am[ys.index(2024)])
    b6 = {}
    for name, d in rl.gcb_sheet('Terrestrial Sink').items():
        if name in rl.LAND_AGG and name != 'Multi-model mean':
            continue
        ysj = sorted(d)
        sj = np.array([d[y] for y in ysj])
        fj = rl.annual_fit_mask(ysj, aoni)
        cj, _ = rl.annual_coef(ysj, sj, fj, 'Bm')
        aj = -(sj-np.polyval(cj, np.array(ysj, float)))
        sgj = rl.sigma2(ysj, aj)
        b6[name] = {}
        for y0, j in b1.items():
            e = rl.annual_event(ysj, aj, int(y0))
            h = j.get('h')
            if h and e is not None and h in e['P']:
                b6[name][y0] = {'L': e['L'], 'P': e['P'][h], 'R': (e['P'][h]/e['L'] if e['L'] > 0 else None), 'clear_loss': e['L'] > sgj}
    summ = {}
    for y0 in b1:
        v = [m[y0]['R'] for n, m in b6.items() if n != 'Multi-model mean' and y0 in m and m[y0]['clear_loss'] and m[y0]['R'] is not None]
        if v:
            summ[y0] = {'n_models_clear_loss': len(v), 'median_R': float(np.median(v)), 'q25_q75': [float(np.percentile(v, 25)), float(np.percentile(v, 75))]}
    res['B6_dgvm'] = {'per_model': b6, 'summary': summ}
    res['inputs_sha256'] = io.USED
    OUT.write_text(json.dumps(res, indent=1))
    print(json.dumps({'B1': {y: {k: (round(v, 3) if isinstance(v, float) else v) for k, v in j.items() if k in ('class', 'h', 'L_Bm', 'R_corr_Bm')}
                             for y, j in b1.items()}, 'pooled': res['B1_global']['pooled_R2'], 'ocean_R_range': rng_,
                      'B2': {k: b2[k] for k in ('rho', 'rho_90', 'mean_anomaly_PgC_yr', 'mean_anomaly_90')},
                      'B4': {k: res['B4_global'][k] for k in ('class',)}, 'B6': summ}, indent=1, default=str))


if __name__ == '__main__':
    main()
