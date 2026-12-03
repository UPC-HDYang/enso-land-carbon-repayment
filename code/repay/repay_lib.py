#!/usr/bin/env python3
"""Direction B shared code (docs/RESEARCH_DESIGN_B_REPAY_20261110.md; docs/ADDENDUM_B1_REPAY_IMPLEMENTATION_20261110.md).

Events, windows, volcanic periods, ENSO-neutral selection, annual and monthly anomalies (B mode and R1 mode), loss and repayment sums,
classification rules, block bootstrap, and readers (GCB2025 sheets, CarbonTracker CT2026 TransCom-23 region fluxes, Carbon Monitor,
CAMS ocean). Sign: anomaly a > 0 = land releases more than the baseline. Read-only on the data; Python 3.9 + numpy only.
"""
import datetime as dt
import os
import shutil
import sys
import tempfile
import zipfile
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import enso_io as io  # noqa: E402
import r1_regional_products as rp  # noqa: E402  (also puts ncreader on sys.path)
from ncreader import NC  # noqa: E402

DESIGN_SHA = '0a91122539c33c49cdee26c00acfa94d2e5f4f914b17dffc6df43a0df8ddf157'
ADD_B1_SHA = '1505d697170035f863d23a1ffe6c829700080662ab0a31b16bdf744e20d60f83'
CHECK_JSON = io.ROOT/'analysis/repay_check.json'
CACHE = io.ROOT/'processed/repay/products_regional.npz'
EVENTS = [1972, 1987, 1997, 2009, 2015, 2023]
VOLC_YEARS = {1963, 1964, 1965, 1982, 1983, 1984, 1991, 1992, 1993}
VOLC = [((1963, 3), (1965, 12)), ((1982, 4), (1984, 12)), ((1991, 6), (1993, 12))]
TROP, EXTRA = list(rp.TROP), [i for i in range(11) if i not in rp.TROP]
SERIES = {'global_land': list(range(11)), 'tropical_land': TROP, 'extratropical_land': EXTRA}
SERIES.update({rp.REGIONS[i]: [i] for i in TROP})
LAG, SEED, NBOOT = 5, 20261110, 10000
OCEAN_AGG = {'GCB', 'GCB unadjusted', 'Multi-model mean', 'Model Spread (sd)', 'Average fCO2-products', 'sd fCO2-product'}
LAND_AGG = {'GCB', 'GCB unadjusted', 'Multi-model mean', 'Model Spread (sd)'}
CT_NAMES = ['North American Boreal', 'North American Temperate', 'South American Tropical', 'South American Temperate', 'Northern Africa',
            'Southern Africa', 'Eurasia Boreal', 'Eurasia Temperate', 'Tropical Asia', 'Australia', 'Europe']
# product: (reader, B-mode base years = full record, R1 base years)
PRODUCTS = {'CAMS_surface': (lambda: rp.cams('surface', 1979, 2025), (1980, 2025), (2001, 2024)),
            'Jena_r57_v2025': (rp.jena, (1980, 2024), (2001, 2024)),
            'CT2026': (lambda: ct2026(), (2001, 2025), (2001, 2024)),
            'CAMS_satellite': (lambda: rp.cams('satellite', 2015, 2025), (2015, 2025), (2015, 2024)),
            'MIP_LNLGOGIS_EnsMean': (lambda: rp.mip('EnsMean'), (2015, 2020), (2015, 2020))}


def check_docs():
    assert io.sha(io.DOCS/'RESEARCH_DESIGN_B_REPAY_20261110.md') == DESIGN_SHA
    assert io.sha(io.DOCS/'ADDENDUM_B1_REPAY_IMPLEMENTATION_20261110.md') == ADD_B1_SHA


def mk(y, m):
    return y*12+m-1


def volcanic(y, m):
    return any(mk(*a) <= mk(y, m) <= mk(*b) for a, b in VOLC)


def in_window(y, m):
    """Inside any event's loss or recovery window, Jul y0 .. Dec y0+4 (kept out of the baseline fits, design 4.2)."""
    return any(mk(e, 7) <= mk(y, m) <= mk(e+4, 12) for e in EVENTS)


def annual_oni():
    acc = {}
    for (y, m), v in io.oni().items():
        acc.setdefault(y, []).append(v)
    return {y: float(np.mean(v)) for y, v in acc.items() if len(v) == 12}


def next_event(y0):
    return min([e for e in EVENTS if e > y0]+[9999])


def recovery_years(y0, last):
    """Annual recovery years y0+2 .. y0+4, stopped at a volcanic year, the next event's y0 or the end of the data (design 4.1)."""
    out = []
    for y in range(y0+2, y0+5):
        if y > last or y in VOLC_YEARS or y >= next_event(y0):
            break
        out.append(y)
    return out


def recovery_months(y0, last):
    """Monthly recovery window from Jan y0+2 (up to 36 months), stopped at a volcanic month, Jul of the next event or the data end."""
    out = []
    for y in range(y0+2, y0+5):
        for m in range(1, 13):
            if mk(y, m) > mk(*last) or volcanic(y, m) or mk(y, m) >= mk(next_event(y0), 7):
                return out
            out.append((y, m))
    return out


def annual_fit_mask(years, aoni, r1=False):
    """Bm fit years (addendum item 3): neutral, not volcanic, outside every y0 .. y0+4. r1=True: every neutral year (R1/R3 setting)."""
    out = []
    for y in years:
        neutral = abs(aoni.get(y, 9.)) < 0.5
        out.append(neutral if r1 else (neutral and y not in VOLC_YEARS and not any(e <= y <= e+4 for e in EVENTS)))
    return np.array(out)


def annual_coef(years, s, fit, kind, y0=None):
    """Polynomial coefficients of baseline kind 'Bm' (linear), 'B2' (quadratic) or 'B3' (local linear, fit years y0-10..y0+12;
    None if fewer than 5 years, addendum item 4). Returns (coef or None, number of fit years)."""
    x = np.array(years, float)
    sel = fit.copy()
    if kind == 'B3':
        sel &= (x >= y0-10) & (x <= y0+12)
        if sel.sum() < 5:
            return None, int(sel.sum())
    return np.polyfit(x[sel], s[sel], 2 if kind == 'B2' else 1), int(sel.sum())


def annual_event(years, a, y0):
    """Loss L = a(y0) + a(y0+1); payback P(h) = -sum of a over the first h recovery years."""
    idx = {y: i for i, y in enumerate(years)}
    if y0 not in idx or y0+1 not in idx:
        return None
    rec = recovery_years(y0, years[-1])
    return {'L': float(a[idx[y0]]+a[idx[y0+1]]), 'P': {h: -float(sum(a[idx[y]] for y in rec[:h])) for h in range(1, len(rec)+1)},
            'recovery_years': rec}


def sigma2(years, a):
    """SD of two-year sums over consecutive non-volcanic pairs (addendum item 8)."""
    v = [a[i]+a[i+1] for i in range(len(years)-1)
         if years[i+1] == years[i]+1 and years[i] not in VOLC_YEARS and years[i+1] not in VOLC_YEARS]
    return float(np.std(v, ddof=1))


def monthly_anom(months, reg, base, mode='B', deg=1, local=None, min_fit=0):
    """Monthly anomalies (n, k). mode 'R1': exactly as r1_regional_products.anomalies (climatology over base months, linear trend on
    neutral base months). mode 'B': climatology over non-volcanic base months; trend (degree deg) on neutral, non-volcanic base months
    outside all event windows, optionally only years local[0]..local[1]. Returns (anomalies or None if fewer than min_fit, n_fit)."""
    oni = io.oni()
    mon = np.array([m for y, m in months])
    inb = np.array([base[0] <= y <= base[1] for y, m in months])
    neu = np.array([abs(oni.get(k, 9.)) < 0.5 for k in months])
    if mode == 'R1':
        cm, fit = inb, inb & neu
    else:
        cm = inb & ~np.array([volcanic(y, m) for y, m in months])
        fit = cm & neu & ~np.array([in_window(y, m) for y, m in months])
        if local is not None:
            fit &= np.array([local[0] <= y <= local[1] for y, m in months])
    nfit = int(fit.sum())
    if nfit < max(min_fit, deg+2):
        return None, nfit
    clim = np.array([reg[cm & (mon == mm)].mean(axis=0) for mm in range(1, 13)])
    a = reg-clim[mon-1]
    tt = np.arange(len(months), dtype=float)
    tr = np.array([np.polyval(np.polyfit(tt[fit], a[fit, r], deg), tt) for r in range(a.shape[1])]).T
    return a-tr, nfit


def monthly_event(months, a, y0, cols):
    """Loss = sum over Jul y0 .. Dec y0+1 (18 months); payback P(h) = -sum over the first 12h recovery months (design 4.1, 4.3)."""
    k = {mm: i for i, mm in enumerate(months)}
    loss = [(y0, m) for m in range(7, 13)]+[(y0+1, m) for m in range(1, 13)]
    if any(x not in k for x in loss):
        return None
    rec = [x for x in recovery_months(y0, months[-1]) if x in k]
    return {'L': float(sum(a[k[x], cols].sum() for x in loss)),
            'P': {h: -float(sum(a[k[x], cols].sum() for x in rec[:12*h])) for h in range(1, len(rec)//12+1)},
            'n_recovery_months': len(rec)}


def window_sum(months, a, cols, win):
    k = {mm: i for i, mm in enumerate(months)}
    assert all(x in k for x in win), (win[0], win[-1])
    return float(sum(a[k[x], cols].sum() for x in win))


def sigma18(months, a, cols, base):
    """SD of 18-month running sums over runs of non-volcanic base months (addendum item 8)."""
    s = a[:, cols].sum(axis=1)
    ok = np.array([base[0] <= y <= base[1] and not volcanic(y, m) for y, m in months])
    v = [s[i:i+18].sum() for i in range(len(months)-17) if ok[i:i+18].all() and mk(*months[i+17])-mk(*months[i]) == 17]
    return float(np.std(v, ddof=1))


def cls(R):
    return 'repaid' if R >= 0.8 else ('not_repaid' if R <= 0.2 else 'partial')


def classify_global(Rs):
    """B1-g: one class under every available baseline (B3 may be unavailable, addendum item 4), else undetermined."""
    avail = {k: v for k, v in Rs.items() if v is not None}
    c = {cls(v) for v in avail.values()}
    return (c.pop() if len(c) == 1 else 'undetermined'), sorted(k for k, v in Rs.items() if v is None)


def classify_products(Rs):
    """B1-p: >= 80 % of >= 3 products in one class; with 2 products both must agree (flagged); else undetermined."""
    cs = [cls(v) for v in Rs.values()]
    n = len(cs)
    if n >= 3:
        for c in ('repaid', 'not_repaid', 'partial'):
            if cs.count(c) >= 0.8*n:
                return c
        return 'undetermined'
    if n == 2:
        return cs[0]+'_two_products' if cs[0] == cs[1] else 'undetermined'
    return 'too_few_products'


def asym(a, N):
    X = np.column_stack([np.maximum(N, 0.), np.minimum(N, 0.)])
    return np.linalg.lstsq(X, a, rcond=None)[0]


def asym_boot(a, N, block):
    """B2: a = c+ N+ + c- N- (no intercept); rho = c-/c+; mean anomaly; moving-block bootstrap 90 % intervals (addendum item 10)."""
    c = asym(a, N)
    rng = np.random.default_rng(SEED)
    rho, mean = [], []
    for _ in range(NBOOT):
        i = np.concatenate([np.arange(s, s+block) for s in rng.integers(0, len(a)-block+1, int(np.ceil(len(a)/block)))])[:len(a)]
        cb = asym(a[i], N[i])
        rho.append(cb[1]/cb[0])
        mean.append(a[i].mean())
    q = lambda v: [float(np.percentile(v, 5)), float(np.percentile(v, 95))]  # noqa: E731
    return {'c_plus': float(c[0]), 'c_minus': float(c[1]), 'rho': float(c[1]/c[0]), 'rho_90': q(rho),
            'mean_anomaly_PgC_yr': float(a.mean()), 'mean_anomaly_90': q(mean), 'n': int(len(a))}


def judge_three(vals, key):
    """B2 rule: the 90 % interval of key is below (above) the reference in all three datasets."""
    ref = 1. if key == 'rho_90' else 0.
    lo = all(v[key][1] < ref for v in vals)
    hi = all(v[key][0] > ref for v in vals)
    return 'below' if lo else ('above' if hi else 'not_detected')


def gcb_sheet(name):
    """GCB2025 sheet with a 'year' header row: dict column -> {year: value} (GtC/yr = PgC/yr)."""
    rows = io.xlsx_sheet(io.path('gcb2025', 'Global_Carbon_Budget_2025_v1.0.xlsx'), name)
    hi = next(i for i, r in enumerate(rows) if r and isinstance(r[0], str) and r[0].strip().lower() == 'year')
    out = {}
    for r in rows[hi+1:]:
        if r and isinstance(r[0], float) and 1958 < r[0] < 2030:
            for j, h in enumerate(rows[hi]):
                if j and isinstance(h, str) and h.strip() and j < len(r) and isinstance(r[j], float):
                    out.setdefault(h.strip(), {})[int(r[0])] = r[j]
    return out


def residual_land(g, ocean=None):
    """R3 definition (r3_buffer.py): fossil excl. carbonation - carbonation + LUC - growth - ocean, years where all terms exist."""
    oc = g['ocean sink'] if ocean is None else ocean
    terms = (g['fossil emissions excluding carbonation'], g['cement carbonation sink'], g['land-use change emissions'], g['atmospheric growth'], oc)
    ys = sorted(y for y in g['atmospheric growth'] if all(y in d for d in terms))
    return ys, np.array([terms[0][y]-terms[1][y]+terms[2][y]-terms[3][y]-terms[4][y] for y in ys])


def ct2026():
    """CT2026 TransCom-23 monthly land net (bio_flux_opt + fire_flux_imp) of the 11 land regions, PgC per month (as r1_regional_ct.py)."""
    import r1_regional_ct as rc
    with NC(io.path('carbontracker', 'CT2026.regionfluxes_monthly_tc23.nc')) as f:
        names = rc.read_text(f, 'region_name', f.shape('region_name'))
        t, sec = np.asarray(f.read('time'), float), np.asarray(f.read('seconds_in_month'), float)
        bio, fire = np.asarray(f.read('bio_flux_opt_tc23'), float), np.asarray(f.read('fire_flux_imp_tc23'), float)
    assert names[:11] == CT_NAMES, names[:11]
    conv = sec[:, None]*12.011e-15
    months = [(d.year, d.month) for d in (dt.datetime(1970, 1, 1)+dt.timedelta(seconds=s) for s in t)]
    return months, (bio*conv+fire*conv)[:, :11], {}


def carbon_monitor_monthly():
    """Carbon Monitor WORLD, sum of the six sectors per month, PgC (addendum item 12); also the number of days per month."""
    acc, days = {}, {}
    for line in open(io.path('carbon_monitor', 'carbonmonitor_global_20261105.csv')):
        f = line.strip().split(',')
        if len(f) >= 4 and f[0] == '"WORLD"':
            d, m, y = (int(x) for x in f[1].strip('"').split('/'))
            acc[(y, m)] = acc.get((y, m), 0.)+float(f[3].strip('"'))
            days.setdefault((y, m), set()).add(d)
    return {k: v*12.011/44.009/1000. for k, v in acc.items()}, {k: len(v) for k, v in days.items()}


def cams_ocean_monthly(obs, y0, y1):
    """CAMS global ocean flux, PgC per month, positive upward (flux_apos_ocean x area, as r1_ocean_sources.py)."""
    months, vals = [], []
    tmp = tempfile.mkdtemp(prefix='repay_camso_', dir='/tmp')
    try:
        for y in range(y0, y1+1):
            with zipfile.ZipFile(io.path('cams_inversion', 'cams_co2_surface_flux_monthly_%s_latest_%d.zip' % (obs, y))) as zf:
                for n in sorted(x for x in zf.namelist() if x.endswith('.nc')):
                    q = zf.extract(n, tmp)
                    with NC(q) as f:
                        vals.append(float(np.nansum(f.read('flux_apos_ocean')*f.read('area'))*1e-12))
                    os.remove(q)
                    months.append((y, int(n[-5:-3])))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return months, np.array(vals)
