#!/usr/bin/env python3
"""Direction B addendum 5 (with 5a): post hoc sensitivity of the repayment and asymmetry results to the budget terms, to the extrapolated
2025-26 terms of the monthly budget, and to the ENSO index, lag, volcanic years and single events (descriptive, not pre-specified).
Runs locally on read-only copies of the analysis workstation inputs in manuscript_merged/external (sha256 checked); the annual and classification
functions are copied line by line from repay_lib.py, and every stored pre-specified result is reproduced before any new number is made.
Output manuscript_merged/source_data/repay_posthoc_b5.json (read-only). Usage (from enso_carbon): python3 -I code/repay/repay_posthoc_b5.py
"""
import sys
import calendar
import hashlib
import json
from pathlib import Path

import numpy as np
import openpyxl

EC = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(EC/'code'))
from design_provenance import frozen_hash

EXT, SD = EC/'manuscript_merged'/'external', EC/'analysis'
OUT = EC/'analysis'/'repay_posthoc_b5.json'
DOCS = {'ADDENDUM_B5_REPAY_REVISION_POSTHOC_20261121.md': '45dc73df13df8a02314048b00a26b4cb5a3d8e39ce5be48358f4c5522663ee70',
        'ADDENDUM_B5a_LUC_CHECK_CORRECTION_20261121.md': 'b69e936b01608c36dfad5f0db8e5beb1ac72f067535dc6bbdd3fa678613cfbd8'}
INPUTS = {'Global_Carbon_Budget_2025_v1.0.xlsx': 'a928cf06c57576b66761d1fec8224c9a41a781eb63442afc03ba902858dd64a9',
          'ersst5.nino.mth.91-20.ascii': 'bedcd0683c07f7ccb2ae358a90cb39d57413dcc8881027e0c30a1811f6d58012',
          'oni.ascii.txt': '118c563331335c8649cdc2677e6be7ae89d1259d901345fcddbc2857af280f7f',
          'carbonmonitor_global_20261105.csv': '4988bbc4877a909d262790cb67bd416e113620a5bee964b7d394626e7308fb54',
          'co2_mm_gl.txt': 'a132ef94e937dcfc3d36aa0abb05fb008f0472fb6be61be0bbcfc11ffd046e68'}
PGC_PER_PPM = 2.124
EVENTS = [1972, 1987, 1997, 2009, 2015, 2023]
CLEAR = (1987, 1997, 2015)                    # events with a clear loss (B1-g), in the pooled R(2)
VOLC_YEARS = {1963, 1964, 1965, 1982, 1983, 1984, 1991, 1992, 1993}
KINDS = ('Bm', 'B2', 'B3')
SEED_B2, NBOOT = 20261110, 10000              # repay_lib
SEED, N_COMB, N_ONE = 20261121, 200, 1000     # addendum 5
SIG_G = 0.2                                   # GtC/yr, GCB2025 note on the atmospheric growth rate
OCEAN_AGG = {'GCB', 'GCB unadjusted', 'Multi-model mean', 'Model Spread (sd)', 'Average fCO2-products', 'sd fCO2-product'}
BOOKKEEPING = ('BLUE', 'OSCAR', 'LUCE')
USED = {}


def external_input(name):
    # Files can be staged together or supplied in their provider directory.
    staged = EXT/name
    if staged.is_file():
        return staged
    directories = {'Global_Carbon_Budget_2025_v1.0.xlsx': 'gcb2025',
                   'ersst5.nino.mth.91-20.ascii': 'enso_indices', 'oni.ascii.txt': 'enso_indices',
                   'carbonmonitor_global_20261105.csv': 'carbon_monitor', 'co2_mm_gl.txt': 'noaa_co2'}
    return EC/'data/raw'/directories[name]/name


def sha(p):
    h = hashlib.sha256(Path(p).read_bytes()).hexdigest()
    USED[str(Path(p).relative_to(EC))] = h
    return h


def check_inputs():
    for n, h in DOCS.items():
        assert frozen_hash(EC/'docs'/n) == h, n
    for n, h in INPUTS.items():
        assert sha(external_input(n)) == h, n
    for line in (SD/'SHA256SUMS').read_text().splitlines():
        if line.strip():
            h, n = line.split()
            if n in ('repay_global.json', 'repay_figdata.json', 'repay_slope_ci.json'):
                assert sha(SD/n) == h, n


def J(n):
    return json.loads((SD/n).read_text())


# ---------------------------------------------------------------- readers (as enso_io.py / repay_lib.py on analysis workstation)
def sheet_rows(name):
    wb = openpyxl.load_workbook(external_input('Global_Carbon_Budget_2025_v1.0.xlsx'), read_only=True, data_only=True)
    rows = [[float(v) if isinstance(v, (int, float)) and not isinstance(v, bool) else v for v in r] for r in wb[name].iter_rows(values_only=True)]
    wb.close()
    return rows


def gcb_global():
    """io.gcb2025_global: 'Global Carbon Budget' sheet, column -> {year: value}."""
    rows = sheet_rows('Global Carbon Budget')
    hi = next(i for i, r in enumerate(rows) if r and r[0] == 'Year')
    hdr = rows[hi]
    out = {h: {} for h in hdr[1:] if h}
    for r in rows[hi+1:]:
        if r and isinstance(r[0], float):
            for h, v in zip(hdr[1:], r[1:]):
                if h and isinstance(v, float):
                    out[h][int(r[0])] = v
    return out


def gcb_sheet(name):
    """repay_lib.gcb_sheet: sheet with a 'year' header row, column -> {year: value}."""
    rows = sheet_rows(name)
    hi = next(i for i, r in enumerate(rows) if r and isinstance(r[0], str) and r[0].strip().lower() == 'year')
    out = {}
    for r in rows[hi+1:]:
        if r and isinstance(r[0], float) and 1958 < r[0] < 2030:
            for j, h in enumerate(rows[hi]):
                if j and isinstance(h, str) and h.strip() and j < len(r) and isinstance(r[j], float):
                    out.setdefault(h.strip(), {})[int(r[0])] = r[j]
    return out


def luc_models():
    """Net land-use change emission of GCB and of the three bookkeeping models (addendum 5a), and the checks of addendum 5a."""
    rows = sheet_rows('Land-Use Change Emissions')
    hi = next(i for i, r in enumerate(rows) if r and r[0] == 'Year')
    grp, sub = rows[hi], rows[hi+1]
    col = {g: j for j, g in enumerate(grp) if g in ('GCB',)+BOOKKEEPING}
    nxt = sorted(col.values())+[len(grp)]
    out, comp = {g: {} for g in col}, {g: {} for g in col}
    peat_col = next(j for j in range(col['GCB'], nxt[1]) if sub[j] == 'peat drainage & peat fires')
    peat = {}
    for r in rows[hi+2:]:
        if not r or not isinstance(r[0], float):
            continue
        y = int(r[0])
        for g, j in col.items():
            end = j+1
            while end < min(len(sub), nxt[nxt.index(j)+1]) and sub[end] not in (None, 'Net'):
                end += 1                                                   # the block's component columns stop at the first empty column
            assert sub[j] == 'Net', (g, sub[j])
            if isinstance(r[j], float):
                out[g][y] = r[j]
                comp[g][y] = sum(r[k] for k in range(j+1, end) if isinstance(r[k], float) and sub[k] != 'peat drainage & peat fires')
        if isinstance(r[peat_col], float):
            peat[y] = r[peat_col]
    ys = sorted(out['GCB'])
    chk_mean = max(abs(out['GCB'][y]-np.mean([out[b][y] for b in BOOKKEEPING])) for y in ys)
    chk_peat = max(abs(out[b][y]-comp[b][y]-peat[y]) for b in BOOKKEEPING for y in ys)
    return out, {'max_abs_GCB_minus_mean_bookkeeping': float(chk_mean), 'max_abs_net_minus_components_minus_GCB_peat': float(chk_peat)}


def oni():
    """io.oni: 3-month ONI assigned to the centre month."""
    seas = ['DJF', 'JFM', 'FMA', 'MAM', 'AMJ', 'MJJ', 'JJA', 'JAS', 'ASO', 'SON', 'OND', 'NDJ']
    out = {}
    for line in open(external_input('oni.ascii.txt')):
        f = line.split()
        if len(f) < 3 or f[0] not in seas:
            continue
        out[(int(f[1]), seas.index(f[0])+1)] = float(f[-1])
    return out


def nino34():
    """io.nino34_ersst: ERSSTv5 monthly Nino-3.4 anomaly (1991-2020 base)."""
    out = {}
    for line in open(external_input('ersst5.nino.mth.91-20.ascii')):
        f = line.split()
        if len(f) == 10 and f[0].isdigit():
            out[(int(f[0]), int(f[1]))] = float(f[9])
    return out


def carbon_monitor():
    """repay_lib.carbon_monitor_monthly: WORLD, sum of the six sectors per month, PgC; and days per month."""
    acc, days = {}, {}
    for line in open(external_input('carbonmonitor_global_20261105.csv')):
        f = line.strip().split(',')
        if len(f) >= 4 and f[0] == '"WORLD"':
            d, m, y = (int(x) for x in f[1].strip('"').split('/'))
            acc[(y, m)] = acc.get((y, m), 0.)+float(f[3].strip('"'))
            days.setdefault((y, m), set()).add(d)
    return {k: v*12.011/44.009/1000. for k, v in acc.items()}, {k: len(v) for k, v in days.items()}


def noaa_trend():
    rows = [line.split() for line in open(external_input('co2_mm_gl.txt')) if line.strip() and not line.startswith('#')]
    return {(int(float(r[0])), int(float(r[1]))): float(r[5]) for r in rows}
# ---------------------------------------------------------------- copied from repay_lib.py (unchanged)
def annual_oni(o):
    acc = {}
    for (y, m), v in o.items():
        acc.setdefault(y, []).append(v)
    return {y: float(np.mean(v)) for y, v in acc.items() if len(v) == 12}


def next_event(y0):
    return min([e for e in EVENTS if e > y0]+[9999])


def recovery_years(y0, last, volcanic_stop=True):
    out = []
    for y in range(y0+2, y0+5):
        if y > last or (volcanic_stop and y in VOLC_YEARS) or y >= next_event(y0):
            break
        out.append(y)
    return out


def annual_fit_mask(years, aoni):
    out = []
    for y in years:
        neutral = abs(aoni.get(y, 9.)) < 0.5
        out.append(neutral and y not in VOLC_YEARS and not any(e <= y <= e+4 for e in EVENTS))
    return np.array(out)


def annual_coef(years, s, fit, kind, y0=None):
    x = np.array(years, float)
    sel = fit.copy()
    if kind == 'B3':
        sel &= (x >= y0-10) & (x <= y0+12)
        if sel.sum() < 5:
            return None, int(sel.sum())
    return np.polyfit(x[sel], s[sel], 2 if kind == 'B2' else 1), int(sel.sum())


def annual_event(years, a, y0, volcanic_stop=True):
    idx = {y: i for i, y in enumerate(years)}
    if y0 not in idx or y0+1 not in idx:
        return None
    rec = recovery_years(y0, years[-1], volcanic_stop)
    return {'L': float(a[idx[y0]]+a[idx[y0+1]]), 'P': {h: -float(sum(a[idx[y]] for y in rec[:h])) for h in range(1, len(rec)+1)},
            'recovery_years': rec}


def sigma2(years, a):
    v = [a[i]+a[i+1] for i in range(len(years)-1)
         if years[i+1] == years[i]+1 and years[i] not in VOLC_YEARS and years[i+1] not in VOLC_YEARS]
    return float(np.std(v, ddof=1))


def cls(R):
    return 'repaid' if R >= 0.8 else ('not_repaid' if R <= 0.2 else 'partial')


def asym(a, N):
    X = np.column_stack([np.maximum(N, 0.), np.minimum(N, 0.)])
    return np.linalg.lstsq(X, a, rcond=None)[0]


def asym_boot(a, N, block=4):
    c = asym(a, N)
    rng = np.random.default_rng(SEED_B2)
    rho, mean, cp, cm = [], [], [], []
    for _ in range(NBOOT):
        i = np.concatenate([np.arange(s, s+block) for s in rng.integers(0, len(a)-block+1, int(np.ceil(len(a)/block)))])[:len(a)]
        cb = asym(a[i], N[i])
        rho.append(cb[1]/cb[0])
        mean.append(a[i].mean())
        cp.append(cb[0])
        cm.append(cb[1])
    q = lambda v: [float(np.percentile(v, 5)), float(np.percentile(v, 95))]  # noqa: E731
    return {'c_plus': float(c[0]), 'c_minus': float(c[1]), 'rho': float(c[1]/c[0]), 'rho_90': q(rho), 'c_plus_90': q(cp),
            'c_minus_90': q(cm), 'mean_anomaly_PgC_yr': float(a.mean()), 'mean_anomaly_90': q(mean), 'n': int(len(a))}


def residual(g, ocean=None, luc=None, fscale=None, gnoise=None):
    """repay_lib.residual_land (fossil excl. carbonation - carbonation + LUC - growth - ocean), with optional replacements: ocean or LUC
    series, a factor on the fossil emissions and an additive error on the atmospheric growth (dict year -> GtC/yr)."""
    fos = g['fossil emissions excluding carbonation'] if fscale is None else {y: v*fscale for y, v in g['fossil emissions excluding carbonation'].items()}
    gro = g['atmospheric growth'] if gnoise is None else {y: v+gnoise[y] for y, v in g['atmospheric growth'].items()}
    terms = (fos, g['cement carbonation sink'], g['land-use change emissions'] if luc is None else luc, gro, g['ocean sink'] if ocean is None else ocean)
    ys = sorted(y for y in gro if all(y in d for d in terms))
    return ys, np.array([terms[0][y]-terms[1][y]+terms[2][y]-terms[3][y]-terms[4][y] for y in ys])


def event_set(ys, s, fit, sig):
    """repay_global.event_set: per event and baseline L, P(h), R(h) (L > sig only), D(h)."""
    x = np.array(ys, float)
    out = {}
    for y0 in EVENTS:
        e = {}
        for k in KINDS:
            coef, n = annual_coef(ys, s, fit, k, y0)
            ev = None if coef is None else annual_event(ys, -(s-np.polyval(coef, x)), y0)
            if ev is None:
                e[k] = {'available': False, 'n_fit': n}
                continue
            clear = ev['L'] > sig
            ev.update(available=True, n_fit=n, clear_loss=clear, R={h: (p/ev['L'] if clear else None) for h, p in ev['P'].items()},
                      D={h: ev['L']-p for h, p in ev['P'].items()})
            e[k] = ev
        out[y0] = e
    return out


def close(a, b, tol=1e-9, what=''):
    assert (a is None and b is None) or abs(a-b) < tol, (what, a, b)
# ---------------------------------------------------------------- 0. reproduction of the stored pre-specified results
def reproduce(g, aoni, G, F):
    ys, s = residual(g)
    assert ys == F['annual']['years']
    for v, w in zip(s, F['annual']['residual_sink']):
        close(v, w, what='residual sink')
    fit = annual_fit_mask(ys, aoni)
    assert [y for y, k in zip(ys, fit) if k] == G['setup']['fit_years_Bm']
    cm, _ = annual_coef(ys, s, fit, 'Bm')
    sig = sigma2(ys, -(s-np.polyval(cm, np.array(ys, float))))
    close(sig, G['setup']['sigma2_PgC'], what='sigma2')
    ev = event_set(ys, s, fit, sig)
    for y0 in EVENTS:
        for k in KINDS:
            a, b = ev[y0][k], G['B1_global']['events'][str(y0)][k]
            assert a['available'] == b['available'], (y0, k)
            if not a['available']:
                continue
            close(a['L'], b['L'], what=(y0, k, 'L'))
            for h in a['P']:
                close(a['P'][h], b['P'][str(h)], what=(y0, k, 'P', h))
                close(a['R'][h], b['R'][str(h)], what=(y0, k, 'R', h))
    pool = [ev[y0]['Bm']['R'][2] for y0 in CLEAR]
    close(float(np.mean(pool)), G['B1_global']['pooled_R2']['mean'], what='pooled')
    return ys, s, fit, sig, ev


def h_of(G):
    return {int(y0): j['h'] for y0, j in G['B1_global']['judgement'].items() if j.get('class') not in (None, 'loss_not_clear', 'no_recovery_window')}


def ocean_products(g, aoni, sig, G, H):
    """B1-g ocean products as in repay_global.py (Bm; >= 10 fit years); reproduces the stored per-product L and R."""
    out = {}
    for name, oc in gcb_sheet('Ocean Sink').items():
        if name in OCEAN_AGG:
            continue
        ysk, sk = residual(g, ocean=oc)
        fk = annual_fit_mask(ysk, aoni)
        stored = G['B1_global']['ocean_products']['per_product'][name]
        if fk.sum() < 10:
            assert 'excluded' in stored, name
            continue
        ck, _ = annual_coef(ysk, sk, fk, 'Bm')
        ak = -(sk-np.polyval(ck, np.array(ysk, float)))
        for y0, j in G['B1_global']['judgement'].items():
            h = j.get('h')
            if not h or any(y not in ysk for y in [int(y0), int(y0)+1]+recovery_years(int(y0), 2024)[:h]):
                assert y0 not in stored, (name, y0)
                continue
            e = annual_event(ysk, ak, int(y0))
            close(e['L'], stored[y0]['L'], what=(name, y0, 'L'))
            close(e['P'][h]/e['L'] if e['L'] > sig else None, stored[y0]['R'], what=(name, y0, 'R'))
        if all(str(y0) in stored for y0 in H):
            out[name] = oc
    return out


def series_events(ys, s, aoni, sig, H, kinds=KINDS):
    """L and P(h) per baseline and event for one residual-sink series (None if fewer than 10 fit years); h as in B1-g."""
    fit = annual_fit_mask(ys, aoni)
    if fit.sum() < 10:
        return None
    x = np.array(ys, float)
    out = {}
    for k in kinds:
        coef = None if k == 'B3' else annual_coef(ys, s, fit, k)[0]
        out[k] = {}
        for y0 in EVENTS:
            c = annual_coef(ys, s, fit, 'B3', y0)[0] if k == 'B3' else coef
            if c is None:
                continue
            e = annual_event(ys, -(s-np.polyval(c, x)), y0)
            if e is None:
                continue
            h = H.get(y0)
            if h is not None and (h not in e['P'] or 2 not in e['P']):
                continue
            out[k][y0] = {'L': e['L'], 'Ph': e['P'].get(h) if h else None, 'P2': e['P'].get(2) if h else None}
    return out


def summarise(vals, sig):
    """vals: list of (L, Ph, P2) for one event; class shares, percentiles of R(h) and R(2), share with a clear loss."""
    L = np.array([v[0] for v in vals])
    out = {'n': len(vals), 'L_p5_p50_p95': [float(np.percentile(L, q)) for q in (5, 50, 95)], 'share_clear_loss': float(np.mean(L > sig))}
    if vals and vals[0][1] is not None:
        Rh = np.array([v[1]/v[0] for v in vals])
        R2 = np.array([v[2]/v[0] for v in vals])
        c = [cls(r) if l > sig else 'loss_not_clear' for l, r in zip(L, Rh)]
        sh = {k: float(c.count(k)/len(c)) for k in ('repaid', 'partial', 'not_repaid', 'loss_not_clear')}
        top = max(sh, key=sh.get)
        out.update(Rh_p5_p50_p95=[float(np.percentile(Rh, q)) for q in (5, 50, 95)], R2_p5_p50_p95=[float(np.percentile(R2, q)) for q in (5, 50, 95)],
                   Rh_min_max=[float(Rh.min()), float(Rh.max())], class_share=sh,
                   verdict=('robust: '+top) if sh[top] >= 0.8 and top != 'loss_not_clear' else 'sensitive')
    return out
# ---------------------------------------------------------------- 1. B5.1 budget terms, annual (B1-g events)
def b51(g, aoni, sig, H, prods, luc, rng):
    yrs = list(range(1959, 2025))
    noise_comb = rng.normal(0., SIG_G, (N_COMB, len(yrs)))
    noise_iid = rng.normal(0., SIG_G, (N_ONE, len(yrs)))
    conc = rng.normal(0., SIG_G/np.sqrt(2.), (N_ONE, len(yrs)+1))           # year-end concentration errors, end of 1958 .. end of 2024
    oceans = dict([('GCB', None)]+list(prods.items()))
    lucs = dict([('GCB', None)]+[(b, luc[b]) for b in BOOKKEEPING])
    fsc = {'x0.95': .95, 'x1': None, 'x1.05': 1.05}
    R = lambda e, y0: (e[y0]['Ph']/e[y0]['L']) if y0 in e and e[y0]['Ph'] is not None else None  # noqa: E731
    one = {y0: {'baseline': {}, 'ocean': {}, 'luc': {}, 'fossil': {}} for y0 in EVENTS}
    base = series_events(*residual(g), aoni, sig, H)
    for y0 in EVENTS:
        for k in KINDS:
            if y0 in base[k]:
                one[y0]['baseline'][k] = {'L': base[k][y0]['L'], 'R': R(base[k], y0)}
    for grp, items in (('ocean', [(n, {'ocean': o}) for n, o in prods.items()]), ('luc', [(b, {'luc': luc[b]}) for b in BOOKKEEPING]),
                       ('fossil', [('x0.95', {'fscale': .95}), ('x1.05', {'fscale': 1.05})])):
        for name, kw in items:
            e = series_events(*residual(g, **kw), aoni, sig, H, kinds=('Bm',))['Bm']
            for y0 in EVENTS:
                if y0 in e:
                    one[y0][grp][name] = {'L': e[y0]['L'], 'R': R(e, y0)}
    for tag, draws in (('growth_iid', [dict(zip(yrs, noise_iid[i])) for i in range(N_ONE)]),
                       ('growth_concentration', [{y: conc[i, j+1]-conc[i, j] for j, y in enumerate(yrs)} for i in range(N_ONE)])):
        acc = {y0: [] for y0 in EVENTS}
        for d in draws:
            e = series_events(*residual(g, gnoise=d), aoni, sig, H, kinds=('Bm',))['Bm']
            for y0 in EVENTS:
                if y0 in e:
                    acc[y0].append((e[y0]['L'], e[y0]['Ph'], e[y0]['P2']))
        for y0 in EVENTS:
            one[y0][tag] = summarise(acc[y0], sig)
    comb, pooled, n_series, n_skipped = {y0: [] for y0 in EVENTS}, [], 0, 0
    for o in oceans.values():
        for lu in lucs.values():
            for f in fsc.values():
                for i in range(N_COMB):
                    e = series_events(*residual(g, ocean=o, luc=lu, fscale=f, gnoise=dict(zip(yrs, noise_comb[i]))), aoni, sig, H)
                    if e is None:
                        n_skipped += 1
                        continue
                    n_series += 1
                    for k in KINDS:
                        for y0 in EVENTS:
                            if y0 in e[k]:
                                comb[y0].append((e[k][y0]['L'], e[k][y0]['Ph'], e[k][y0]['P2']))
                        if all(y0 in e[k] for y0 in CLEAR):
                            pooled.append(float(np.mean([e[k][y0]['P2']/e[k][y0]['L'] for y0 in CLEAR])))
    out = {'one_at_a_time': {}, 'combined': {}, 'n_structural': len(oceans)*len(lucs)*len(fsc)*len(KINDS), 'n_growth_draws': N_COMB,
           'n_series': n_series, 'n_series_skipped_fewer_than_10_fit_years': n_skipped,
           'pooled_R2': {'n': len(pooled), 'p5_p50_p95': [float(np.percentile(pooled, q)) for q in (5, 50, 95)]}}
    for y0 in EVENTS:
        o = one[y0]
        rng_ = lambda d: [min(v['R'] for v in d.values()), max(v['R'] for v in d.values())] if d and all(v['R'] is not None for v in d.values()) else None  # noqa: E731
        o['R_range'] = {grp: rng_(o[grp]) for grp in ('baseline', 'ocean', 'luc', 'fossil')}
        for tag in ('growth_iid', 'growth_concentration'):
            if 'Rh_p5_p50_p95' in o[tag]:
                o['R_range'][tag] = [o[tag]['Rh_p5_p50_p95'][0], o[tag]['Rh_p5_p50_p95'][2]]
        out['one_at_a_time'][str(y0)] = o
        out['combined'][str(y0)] = summarise(comb[y0], sig)
    return out


# ---------------------------------------------------------------- 2. B5.2 monthly budget 2023-26 (B4)
def b52(g, aoni, sig, F, prods, luc, rng):
    tr, (cm, days) = noaa_trend(), carbon_monitor()
    months = [(2023, m) for m in range(7, 13)]+[(2024, m) for m in range(1, 13)]+[(2025, m) for m in range(1, 13)]+[(2026, m) for m in range(1, 7)]
    assert ['%d-%02d' % k for k in months] == F['B4_global_monthly']['months']
    for k in months:
        assert days[k] == calendar.monthrange(*k)[1], k
    yv = lambda d, y: d[min(y, 2024)]  # noqa: E731
    xl = np.arange(1959, 2025, dtype=float)
    lv = np.array([g['land-use change emissions'][int(y)] for y in xl])
    sig_luc = float(np.std(lv-np.polyval(np.polyfit(xl, lv, 1), xl), ddof=1))

    def monthly(ocean=None, lucd=None, fscale=None, offset=0., kind='Bm'):
        ys, s = residual(g, ocean=ocean, luc=lucd, fscale=fscale)
        coef, _ = annual_coef(ys, s, annual_fit_mask(ys, aoni), kind, 2023)
        fos = g['fossil emissions excluding carbonation'] if fscale is None else {y: v*fscale for y, v in g['fossil emissions excluding carbonation'].items()}
        ratio = float(np.mean([fos[y]/sum(cm[(y, m)] for m in range(1, 13)) for y in range(2019, 2025)]))
        O = g['ocean sink'] if ocean is None else ocean
        LU = g['land-use change emissions'] if lucd is None else lucd
        oc = np.polyfit(list(range(2015, 2025)), [O[y] for y in range(2015, 2025)], 1)
        a = []
        for (y, m) in months:
            prev = (y-(m == 1), (m-2) % 12+1)
            r = ratio*cm[(y, m)]+(yv(LU, y)-yv(g['cement carbonation sink'], y))/12.-(tr[(y, m)]-tr[prev])*PGC_PER_PPM \
                - (O[y] if y <= 2024 else np.polyval(oc, y+(m-.5)/12-.5))/12.
            if y >= 2025:
                r = r+offset/12.
            a.append(-(r-np.polyval(coef, y+(m-.5)/12-.5)/12.))
        return np.array(a)

    for k in ('Bm', 'B2'):
        for v, w in zip(monthly(kind=k), F['B4_global_monthly']['anom_'+k]):
            close(v, w, what=('B4 monthly', k))
    stats = lambda a: {'L': float(a[:18].sum()), 'P': float(-a[18:].sum()), 'R': float(-a[18:].sum()/a[:18].sum()) if a[:18].sum() > sig else None,  # noqa: E731
                       'D': float(a[:18].sum()+a[18:].sum())}
    b4o = {n: o for n, o in prods.items() if all(y in o for y in range(2015, 2025))}
    one = {'baseline': {k: stats(monthly(kind=k)) for k in ('Bm', 'B2')}, 'ocean': {n: stats(monthly(ocean=o)) for n, o in b4o.items()},
           'luc': {b: stats(monthly(lucd=luc[b])) for b in BOOKKEEPING}, 'fossil': {t: stats(monthly(fscale=f)) for t, f in (('x0.95', .95), ('x1.05', 1.05))},
           'luc_extrapolation': {t: stats(monthly(offset=f*sig_luc)) for t, f in (('minus', -1.), ('plus', 1.))}}
    anc = rng.normal(0., SIG_G/np.sqrt(2.), (N_ONE, 3))                     # concentration errors: end of June 2023, December 2024, June 2026
    kk = np.arange(36)
    frac = np.where(kk < 18, (kk+1)/18., (kk+1-18)/18.)
    e_k = np.where(kk[None, :] < 18, anc[:, :1]+(anc[:, 1:2]-anc[:, :1])*frac, anc[:, 1:2]+(anc[:, 2:3]-anc[:, 1:2])*frac)
    cum_err = e_k-anc[:, :1]                                                 # error of the cumulative anomaly after month k
    prim = np.cumsum(monthly())
    dL, dP = anc[:, 1]-anc[:, 0], -(anc[:, 2]-anc[:, 1])
    Lp, Pp = prim[17], -(prim[35]-prim[17])
    one['growth'] = {'L_p5_p95': [float(np.percentile(Lp+dL, q)) for q in (5, 95)], 'P_p5_p95': [float(np.percentile(Pp+dP, q)) for q in (5, 95)],
                     'R_p5_p95': [float(np.percentile((Pp+dP)/(Lp+dL), q)) for q in (5, 95)]}
    curves, LP = [], []
    oceans = dict([('GCB', None)]+list(b4o.items()))
    for o in oceans.values():
        for lu in [None]+[luc[b] for b in BOOKKEEPING]:
            for f in (.95, None, 1.05):
                for off in (-sig_luc, 0., sig_luc):
                    for k in ('Bm', 'B2'):
                        a = monthly(ocean=o, lucd=lu, fscale=f, offset=off, kind=k)
                        curves.append(np.cumsum(a))
                        LP.append((a[:18].sum(), -a[18:].sum()))
    curves, LP = np.array(curves), np.array(LP)
    L = (LP[:, :1]+dL[None, :]).ravel()
    P = (LP[:, 1:]+dP[None, :]).ravel()
    Rv = P/L
    c = np.where(L > sig, np.where(Rv >= .8, 'repaid', np.where(Rv <= .2, 'not_repaid', 'partial')), 'loss_not_clear')
    comb_curves = (curves[:, None, :]+cum_err[None, :100, :]).reshape(-1, 36)
    pct = lambda v: [float(np.percentile(v, q)) for q in (5, 50, 95)]  # noqa: E731
    return {'sigma_luc_detrended_PgC_yr': sig_luc, 'ocean_products_used': sorted(b4o), 'one_at_a_time': one,
            'combined': {'n_structural': len(LP), 'n_growth_draws': N_ONE, 'L_p5_p50_p95': pct(L), 'P_p5_p50_p95': pct(P), 'R_p5_p50_p95': pct(Rv),
                         'D_p5_p50_p95': pct(L-P), 'class_share': {k: float(np.mean(c == k)) for k in ('repaid', 'partial', 'not_repaid', 'loss_not_clear')}},
            'envelope': {'months': F['B4_global_monthly']['months'], 'primary_Bm': prim.tolist(),
                         'structural_min': curves.min(axis=0).tolist(), 'structural_max': curves.max(axis=0).tolist(),
                         'growth_p5': (prim+np.percentile(cum_err, 5, axis=0)).tolist(), 'growth_p95': (prim+np.percentile(cum_err, 95, axis=0)).tolist(),
                         'combined_p5': np.percentile(comb_curves, 5, axis=0).tolist(), 'combined_p95': np.percentile(comb_curves, 95, axis=0).tolist()}}
# ---------------------------------------------------------------- 3. B5.3 asymmetry; 4. B5.4 volcanic events
def window_mean(idx, y, end):
    """Mean of a monthly index over the 12 months ending in month `end` of year y (end 7 = Aug y-1 .. Jul y)."""
    v = []
    for j in range(12):
        mm = end-11+j
        v.append(idx[(y+(mm-1)//12, (mm-1) % 12+1)])
    return float(np.mean(v))


def b53(F, G, SL):
    A = F['annual']
    ys, aBm, aB2, N, volc = A['years'], np.array(A['anom_Bm']), np.array(A['anom_B2']), np.array(A['N']), np.array(A['volcanic'])
    nino, o = nino34(), oni()
    for y, v in zip(ys, N):
        close(window_mean(nino, y, 7), v, 1e-12, what=('N', y))
    sel = ~volc
    prim = asym_boot(aBm[sel], N[sel])
    b2 = G['B2_annual_GCB']
    for k in ('c_plus', 'c_minus', 'rho', 'mean_anomaly_PgC_yr'):
        close(prim[k], b2[k], 1e-12, what=k)
    for k in ('rho_90', 'mean_anomaly_90'):
        for u, w in zip(prim[k], b2[k]):
            close(u, w, 1e-12, what=k)
    for k in ('c_plus_90', 'c_minus_90'):
        for u, w in zip(prim[k], SL[k]):
            close(u, w, 1e-12, what=k)
    yarr = np.array(ys)
    var = {'primary (Nino-3.4 Aug-Jul, Bm, non-volcanic)': prim,
           'index: ONI Aug-Jul': asym_boot(aBm[sel], np.array([window_mean(o, y, 7) for y in ys])[sel])}
    for end in (12, 10, 8, 6, 4):
        var['lead %d months (window ends in month %d)' % (12-end, end)] = asym_boot(aBm[sel], np.array([window_mean(nino, y, end) for y in ys])[sel])
    var['volcanic years included'] = asym_boot(aBm, N)
    for y0 in EVENTS:
        s2 = sel & ~np.isin(yarr, [y0, y0+1])
        var['without %d-%02d' % (y0, (y0+1) % 100)] = asym_boot(aBm[s2], N[s2])
    var['quadratic baseline B2'] = asym_boot(aB2[sel], N[sel])
    return {'variants': var, 'n_variants': len(var), 'n_rho90_upper_below_1': int(sum(v['rho_90'][1] < 1 for v in var.values()))}


def b54(F, sig):
    A = F['annual']
    ys = A['years']
    out = {}
    for y0 in (1982, 1991):
        out[str(y0)] = {}
        for k in ('Bm', 'B2'):
            e = annual_event(ys, np.array(A['anom_'+k]), y0, volcanic_stop=False)
            out[str(y0)][k] = {'L': e['L'], 'L_above_sigma2': e['L'] > sig, 'recovery_years': e['recovery_years'],
                               'P': {str(h): p for h, p in e['P'].items()}, 'R': {str(h): (p/e['L'] if e['L'] > 0 else None) for h, p in e['P'].items()},
                               'D': {str(h): e['L']-p for h, p in e['P'].items()}}
    return out


def main():
    assert not OUT.exists(), OUT
    check_inputs()
    G, F, SL = J('repay_global.json'), J('repay_figdata.json'), J('repay_slope_ci.json')
    g, o = gcb_global(), oni()
    aoni = annual_oni(o)
    ys, s, fit, sig, ev = reproduce(g, aoni, G, F)
    H = h_of(G)
    assert H == {1987: 2, 1997: 3, 2015: 3}, H
    luc, luc_check = luc_models()
    assert luc_check['max_abs_GCB_minus_mean_bookkeeping'] < 1e-6 and luc_check['max_abs_net_minus_components_minus_GCB_peat'] < 1e-3, luc_check
    for y, v in g['land-use change emissions'].items():
        close(v, luc['GCB'][y], 1e-12, what=('LUC sheet vs budget sheet', y))
    prods = ocean_products(g, aoni, sig, G, H)
    assert len(prods) == 12, sorted(prods)
    rng = np.random.default_rng(SEED)
    res = {'label': 'post hoc, not pre-specified (addendum B5 with 5a); does not change B1-g, B1-p, B2 or B4',
           'docs_sha256': DOCS, 'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
           'reproduced': {'residual_sink': True, 'B1_global_events': True, 'ocean_products_R': True, 'pooled_R2': True, 'B4_monthly': True,
                          'B2_asymmetry': True, 'luc_checks': luc_check},
           'sigma2_PgC': sig, 'h': {str(k): v for k, v in H.items()}, 'ocean_products': sorted(prods),
           'B5_1_annual': b51(g, aoni, sig, H, prods, luc, rng), 'B5_2_monthly_2023_2026': b52(g, aoni, sig, F, prods, luc, rng),
           'B5_3_asymmetry': b53(F, G, SL), 'B5_4_volcanic_events': b54(F, sig),
           'onset_2026_oni_ge_0p5': {'%d-%02d' % k: v for k, v in sorted(o.items()) if k >= (2026, 1) and v >= 0.5}}
    res['inputs_sha256'] = USED
    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text(json.dumps(res, indent=1))
    OUT.chmod(0o444)
    print('OUTPUT', OUT, hashlib.sha256(OUT.read_bytes()).hexdigest())


if __name__ == '__main__':
    main()
