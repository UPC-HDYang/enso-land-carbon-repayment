"""Direction C library (docs/RESEARCH_DESIGN_C_ASYM_20261117.md, sha256 c0d4abc0…a899).

Reuses direction B's frozen code: code/repay/repay_lib.py (asym, annual_fit_mask, annual_coef, sigma2, annual_event, residual_land,
gcb_sheet; seed, number of bootstrap samples) and repay_global.nino_annual (N = Aug y-1 .. Jul y mean of ERSSTv5 Nino-3.4).
"""
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'repay'))
import repay_lib as rl  # noqa: E402
import repay_global as rg  # noqa: E402  (definitions only; its main() is not run)

io = rl.io
DESIGN_C = io.DOCS/'RESEARCH_DESIGN_C_ASYM_20261117.md'
DESIGN_C_SHA = 'c0d4abc099ac68889eca941d406110e2dc2d39dfd46b37deda5a27c60d3fa899'
REPAY_LIB_SHA = '939e62bde4416bc2'          # prefix recorded in the design (4.1); full value checked against repay_*.json
PROC = io.ROOT/'processed/cmip6_asym'
BLOCK = 4


def check():
    """Frozen documents and the reused library are unchanged."""
    rl.check_docs()
    assert io.sha(DESIGN_C) == DESIGN_C_SHA, 'design C changed'
    assert io.sha(Path(rl.__file__).resolve()).startswith(REPAY_LIB_SHA), 'repay_lib.py changed'


def gcb_obs(last=2024, ocean=None):
    """GCB2025 residual land anomaly a = -(sink - Bm baseline) and N, non-volcanic years 1959..last. The Bm baseline is fitted on the
    fit years within 1959..last (direction B rule), so last=2014 is the record that ends with the historical runs."""
    g, aoni = io.gcb2025_global(), rl.annual_oni()
    ys, s = rl.residual_land(g) if ocean is None else rl.residual_land(g, ocean=ocean)
    keep = [i for i, y in enumerate(ys) if y <= last]
    ys, s = [ys[i] for i in keep], np.asarray(s)[keep]
    x, fit = np.array(ys, float), rl.annual_fit_mask(ys, aoni)
    coef, _ = rl.annual_coef(ys, s, fit, 'Bm')
    a = -(s-np.polyval(coef, x))
    nino = io.nino34_ersst()
    sel = [i for i, y in enumerate(ys) if y not in rl.VOLC_YEARS]
    return np.array([ys[i] for i in sel]), a[sel], np.array([rg.nino_annual(nino, ys[i]) for i in sel])


def dgvm_anomalies():
    """Per GCB2025 DGVM (as B6): years, a = -(S_LAND - Bm baseline) on all years, Bm fit mask."""
    aoni = rl.annual_oni()
    out = {}
    for name, d in rl.gcb_sheet('Terrestrial Sink').items():
        if name in rl.LAND_AGG and name != 'Multi-model mean':
            continue
        ys = sorted(d)
        s = np.array([d[y] for y in ys])
        fit = rl.annual_fit_mask(ys, aoni)
        coef, _ = rl.annual_coef(ys, s, fit, 'Bm')
        out[name] = (ys, -(s-np.polyval(coef, np.array(ys, float))), fit)
    return out


def draws(n, nboot=None, seed=None, block=BLOCK):
    """The moving-block index draws of repay_lib.asym_boot (same generator, same order), so that several series can share them."""
    rng = np.random.default_rng(rl.SEED if seed is None else seed)
    for _ in range(rl.NBOOT if nboot is None else nboot):
        yield np.concatenate([np.arange(s, s+block) for s in rng.integers(0, n-block+1, int(np.ceil(n/block)))])[:n]


def q90(v):
    v = np.asarray(v, float)
    return [float(np.percentile(v, 5)), float(np.percentile(v, 95))]


def asym_point(a, N):
    c = rl.asym(np.asarray(a, float), np.asarray(N, float))
    return {'c_plus': float(c[0]), 'c_minus': float(c[1]), 'rho': float(c[1]/c[0]), 'mean_anomaly': float(np.mean(a))}


def synthetic_draws(n, length, nboot=None, seed=None, block=BLOCK):
    """Moving-block index draws of a record of `length` years from a series of n years (C2 synthetic records)."""
    rng = np.random.default_rng(rl.SEED if seed is None else seed)
    for _ in range(rl.NBOOT if nboot is None else nboot):
        yield np.concatenate([np.arange(s, s+block) for s in rng.integers(0, n-block+1, int(np.ceil(length/block)))])[:length]


def paired_boot(series, N, nboot=None, seed=None):
    """Moving-block bootstrap shared by several anomaly series on the same years (dict name -> a); returns per-sample c+, c-, rho, mean."""
    N = np.asarray(N, float)
    out = {k: {'c_plus': [], 'c_minus': [], 'rho': [], 'mean': []} for k in series}
    for i in draws(len(N), nboot, seed):
        for k, a in series.items():
            a = np.asarray(a, float)
            c = rl.asym(a[i], N[i])
            o = out[k]
            o['c_plus'].append(c[0])
            o['c_minus'].append(c[1])
            o['rho'].append(c[1]/c[0])
            o['mean'].append(a[i].mean())
    return {k: {m: np.array(v) for m, v in o.items()} for k, o in out.items()}


# ---------------------------------------------------------------- CMIP6 series (processed/cmip6_asym, made on the Mac by fetch/cmip6_prep.py)
def sums_ok():
    """Every file listed in processed/cmip6_asym/SHA256SUMS matches its checksum; returns {relative path: sha256}."""
    sums = {}
    for line in (PROC/'SHA256SUMS').read_text().splitlines():
        if line.strip():
            h, rel = line.split(None, 1)
            sums[rel.strip()] = h
    for rel, h in sums.items():
        assert io.sha(PROC/rel) == h, rel
    return sums


def cmip6(model, exp, table, var, member):
    """Monthly series of one dataset: (month index = year*12 + month - 1, {name: array}, meta)."""
    import json
    p = PROC/model/('_'.join((model, exp, table, var, member))+'.npz')
    io.USED[str(p)] = io.sha(p)
    z = np.load(p)
    meta = json.loads(str(z['meta']))
    assert meta['gaps'] == 0, p
    return np.asarray(z['months']), {k: np.asarray(z[k]) for k in z.files if k not in ('months', 'meta')}, meta


def annual(months, x, how='sum'):
    """Calendar-year sums (or means) of complete years: {year: value}."""
    yrs = np.asarray(months)//12
    out = {}
    for y in np.unique(yrs):
        sel = yrs == y
        if sel.sum() == 12 and np.all(np.isfinite(x[sel])):
            out[int(y)] = float(x[sel].sum() if how == 'sum' else x[sel].mean())
    return out


def month_anom(months, x, half=15, fixed=None):
    """Monthly anomalies: minus the mean of the same calendar month over the centred 31-year window (shifted inward near the ends
    of the record), or over the fixed years (y_lo, y_hi)."""
    yrs, mon = np.asarray(months)//12, np.asarray(months) % 12
    an = np.full(len(x), np.nan)
    for m in range(12):
        sel = np.where(mon == m)[0]
        ym, xm = yrs[sel], np.asarray(x, float)[sel]
        if fixed:
            w = (ym >= fixed[0]) & (ym <= fixed[1])
            assert w.sum() == fixed[1]-fixed[0]+1
            an[sel] = xm-xm[w].mean()
            continue
        c = np.cumsum(np.concatenate([[0.], xm]))
        for k, y in enumerate(ym):
            lo, hi = y-half, y+half
            if lo < ym[0]:
                lo, hi = ym[0], ym[0]+2*half
            if hi > ym[-1]:
                lo, hi = ym[-1]-2*half, ym[-1]
            i0, i1 = np.searchsorted(ym, lo), np.searchsorted(ym, hi, side='right')
            an[sel[k]] = xm[k]-(c[i1]-c[i0])/(i1-i0)
    return an


def oni_of(anom):
    """Centred 3-month running mean (the ONI value of the centre month)."""
    o = np.full(len(anom), np.nan)
    o[1:-1] = (anom[:-2]+anom[1:-1]+anom[2:])/3.
    return o


def aug_jul(months, anom):
    """N_y = mean of the monthly anomalies Aug y-1 .. Jul y (years with all 12 months)."""
    d = dict(zip((int(m) for m in months), anom))
    out = {}
    for y in sorted({int(m)//12 for m in months}):
        v = [d.get((y-1)*12+7+k, np.nan) for k in range(12)]
        if np.all(np.isfinite(v)):
            out[y] = float(np.mean(v))
    return out


def warm_episodes(months, oni):
    """(peak month index, peak ONI) of every run of consecutive months with ONI >= 0.5."""
    eps, cur = [], []
    for m, v in zip(months, oni):
        if np.isfinite(v) and v >= .5:
            cur.append((int(m), float(v)))
        elif cur:
            eps.append(max(cur, key=lambda t: t[1]))
            cur = []
    if cur:
        eps.append(max(cur, key=lambda t: t[1]))
    return eps


def y0_of(peak):
    """Onset year: the year of the July preceding the peak (direction B: 1997 for the 1997/98 peak)."""
    y, m = peak//12, peak % 12+1
    return y if m >= 7 else y-1


def strong_threshold(eps, n_years, freq=9/66.):
    """q_m: the k-th highest episode peak, k = round(n_years x 9/66) (direction B event frequency 1959-2024)."""
    peaks = sorted((v for _, v in eps), reverse=True)
    return peaks[int(round(n_years*freq))-1]


def strong_events(eps, q, years):
    """Onset years of episodes with peak >= q whose y0 and y0+1 are in `years`; of two onsets one year apart the higher peak is kept."""
    ev = sorted((y0_of(p), v) for p, v in eps if v >= q and y0_of(p) in years and y0_of(p)+1 in years)
    keep = []
    for y0, v in ev:
        if keep and y0-keep[-1][0] <= 1:
            if v > keep[-1][1]:
                keep[-1] = (y0, v)
        else:
            keep.append((y0, v))
    return [y for y, _ in keep]


def fit_years(years, aoni, scale, events, volc=()):
    """Direction B fit-year rule with the neutral threshold scaled by sigma_m/sigma_obs."""
    ev = {y for e in events for y in range(e, e+5)}
    return [y for y in years if y in aoni and abs(aoni[y]) < .5*scale and y not in volc and y not in ev]


def running_baseline(years, x, fit, half=15, min_fit=5):
    """Mean of x over the fit years within the centred 31-year window (piControl baseline, design 4.3). If the window holds fewer
    than 5 fit years it is widened by one year on each side until it does (addendum C1), so no year is dropped."""
    fs = sorted(k for k in fit if k in x)
    fa = np.array(fs)
    out = {}
    for y in years:
        h = half
        while True:
            w = fa[(fa >= y-h) & (fa <= y+h)]
            if len(w) >= min_fit or h > 500:
                break
            h += 1
        out[y] = float(np.mean([x[k] for k in w]))
    return out


def sigma_obs_oni():
    """Standard deviation of the observed annual-mean ONI, 1959-2024 (scales the neutral threshold of the models)."""
    a = rl.annual_oni()
    return float(np.std([a[y] for y in range(1959, 2025)], ddof=1))


def sigma2_plain(years, a):
    """SD of two-year sums over consecutive years (direction B sigma2 without the observed volcanic years; for model runs)."""
    d = dict(zip(years, a))
    v = [d[y]+d[y+1] for y in years if y+1 in d]
    return float(np.std(v, ddof=1))


def picontrol(model, member, baseline='running'):
    """C2/C4 piControl series of one ESM (design 4.3): trimmed years (15 at each end dropped), land anomaly a > 0 = release for
    global and tropical land, N (Aug-Jul), annual ONI, sigma_m, scale = sigma_m/sigma_obs, strong-event threshold q_m and onsets.
    baseline: 'running' (fit-year mean in the centred 31-year window) or 'cubic' (S4: cubic in time fitted to all fit years)."""
    mo, sn, _ = cmip6(model, 'piControl', 'Lmon', 'nbp', member)
    mt, st, _ = cmip6(model, 'piControl', 'Amon', 'ts', member)
    an = month_anom(mt, st['nino34_K'])
    oni = oni_of(an)
    aoni, N = annual(mt, oni, 'mean'), aug_jul(mt, an)
    nbp = {k: annual(mo, sn[k]) for k in ('global_land_PgC', 'tropical_land_PgC')}
    y_all = sorted(set(nbp['global_land_PgC']) & set(aoni) & set(N))
    assert y_all == list(range(y_all[0], y_all[-1]+1)), 'piControl years not contiguous'
    years = [y for y in y_all if y_all[0]+15 <= y <= y_all[-1]-15]
    ys = set(years)
    sig_m = float(np.std([aoni[y] for y in years], ddof=1))
    scale = sig_m/sigma_obs_oni()
    eps = warm_episodes(mt, oni)
    q = strong_threshold([e for e in eps if y0_of(e[0]) in ys], len(years))
    ev_all = strong_events(eps, q, set(y_all))
    fit = fit_years(y_all, aoni, scale, ev_all)
    a = {}
    for k, x in nbp.items():
        if baseline == 'running':
            base = running_baseline(years, x, fit)
        else:
            t0 = np.mean(fit)
            c = np.polyfit((np.array(fit, float)-t0)/100., [x[y] for y in fit], 3)
            base = {y: float(np.polyval(c, (y-t0)/100.)) for y in years}
        a[k] = {y: -(x[y]-base[y]) for y in years if y in base}
    yr = [y for y in years if y in a['global_land_PgC']]
    return {'years': yr, 'a': {k: np.array([v[y] for y in yr]) for k, v in a.items()}, 'N': np.array([N[y] for y in yr]),
            'Nd': {y: N[y] for y in yr}, 'aoni': aoni, 'sigma_m': sig_m, 'scale': scale, 'q_m': q,
            'events': [y for y in ev_all if y in ys and y+1 in ys], 'n_fit': len(fit), 'n_years_trimmed': len(years),
            'first_last_year': [y_all[0], y_all[-1]], 'months_ts': mt, 'anom_ts': an, 'eps': eps, 'y_all': y_all}


def historical(model, member, q, scale, nino=('Amon', 'ts', 'nino34_K'), period=(1959, 2014)):
    """C2 secondary / C3: one historical member by direction B's method. N from Nino-3.4 anomalies relative to the member's 1985-2014
    calendar-month climatology; neutral years and strong events from the ONI of anomalies relative to the centred 31-year mean
    (as CPC's sliding base periods), with the piControl q_m and scale; Bm baseline fitted to the fit years within the period."""
    mo, sn, _ = cmip6(model, 'historical', 'Lmon', 'nbp', member)
    mt, st, _ = cmip6(model, 'historical', nino[0], nino[1], member)
    x = st[nino[2]]
    N = aug_jul(mt, month_anom(mt, x, fixed=(1985, 2014)))
    oni = oni_of(month_anom(mt, x))
    aoni = annual(mt, oni, 'mean')
    events = strong_events(warm_episodes(mt, oni), q, set(range(int(mt[0])//12, int(mt[-1])//12+1)))
    years = list(range(period[0], period[1]+1))
    fit = fit_years(years, aoni, scale, events, volc=rl.VOLC_YEARS)
    sel = [y for y in years if y not in rl.VOLC_YEARS]
    out = {}
    for k in ('global_land_PgC', 'tropical_land_PgC'):
        nb = annual(mo, sn[k])
        c = np.polyfit(np.array(fit, float), [nb[y] for y in fit], 1)
        out[k] = np.array([-(nb[y]-np.polyval(c, y)) for y in sel])
    return {'years': sel, 'a': out, 'N': np.array([N[y] for y in sel]), 'fit': fit, 'events': events, 'aoni': aoni}


def model_events(years, a, events, Nd, sig_N):
    """C4: per strong onset y0, L = a(y0) + a(y0+1), recovery years from y0+2 (at most 3, before the next onset), P(h), R(h) if
    L > sigma2, and z(h) = mean N over the first h recovery years / sigma_N."""
    d = dict(zip(years, a))
    s2 = sigma2_plain(years, a)
    ev = sorted(events)
    out = []
    for k, y0 in enumerate(ev):
        if y0 not in d or y0+1 not in d:
            continue
        nxt = ev[k+1] if k+1 < len(ev) else None
        rec = []
        for y in range(y0+2, y0+5):
            if (nxt is not None and y >= nxt) or y not in d:
                break
            rec.append(y)
        L = d[y0]+d[y0+1]
        e = {'y0': int(y0), 'L': float(L), 'clear': bool(L > s2), 'h': len(rec)}
        for h in range(1, len(rec)+1):
            P = -sum(d[y] for y in rec[:h])
            e['P%d' % h], e['R%d' % h] = float(P), (float(P/L) if L > s2 else None)
            e['z%d' % h] = float(np.mean([Nd[y] for y in rec[:h]])/sig_N)
        out.append(e)
    return out, s2


def conditional_R(evs, h, z_at, nboot=None, seed=None):
    """OLS of R(h) on z(h) over the clear-loss events with h recovery years; prediction at z_at with a 90 % interval from resampling
    events (10,000 times). None if fewer than 10 events."""
    pts = [(e['z%d' % h], e['R%d' % h]) for e in evs if e['clear'] and e['h'] >= h]
    if len(pts) < 10:
        return None
    z, R = np.array(pts).T
    c = np.polyfit(z, R, 1)
    rng = np.random.default_rng(rl.SEED if seed is None else seed)
    pred = []
    for _ in range(rl.NBOOT if nboot is None else nboot):
        i = rng.integers(0, len(z), len(z))
        if np.ptp(z[i]) == 0:
            continue
        pred.append(np.polyval(np.polyfit(z[i], R[i], 1), z_at))
    return {'n_events': int(len(z)), 'slope': float(c[0]), 'intercept': float(c[1]), 'pred': float(np.polyval(c, z_at)), 'pred_90': q90(pred)}


def period_N(months, x, lo, hi):
    """C5: Aug-Jul means of Nino-3.4 after removing, within lo..hi, each calendar month's linear trend (years lo+1 .. hi)."""
    m = np.asarray(months)
    yrs, mon = m//12, m % 12
    sel = (yrs >= lo) & (yrs <= hi)
    an = np.full(len(x), np.nan)
    for k in range(12):
        s = sel & (mon == k)
        assert s.sum() == hi-lo+1, (lo, hi, k)
        c = np.polyfit(yrs[s].astype(float), np.asarray(x, float)[s], 1)
        an[s] = np.asarray(x, float)[s]-np.polyval(c, yrs[s])
    N = aug_jul(m[sel], an[sel])
    return np.array([N[y] for y in range(lo+1, hi+1)])


MASK = (io.ROOT/'external/gcb2d/data/aux/land_sea_mask_0.5deg.nc')     # 0.5-degree land fraction (used by drivers_lib)


def obs_trop_land(kind):
    """C3 observed monthly tropical-land means: 'ghcn' GHCN-CAMS T (K, land-only data), 'gpcp' GPCP v2.3 P (mm/day), 'era5' ERA5
    t2m (K). Cells whose centre lies in one of the four tropical TransCom regions (4x5 weight >= 0.5, as addendum B3); weights
    cos(lat) x land fraction (GPCP: mean of the 25 0.5-degree mask cells in each 2.5-degree cell; ERA5: mean of the 4 mask cells
    touching the node; GHCN: finite cells). Returns (month index, values)."""
    import datetime as dt
    import repay_biomass as rb
    W = rb.weights()
    files = {'ghcn': ('ghcn_cams', 'air.mon.mean.nc', 'air', 'lat', 'lon', 'time'),
             'gpcp': ('gpcp_v23', 'precip.mon.mean.nc', 'precip', 'lat', 'lon', 'time'),
             'era5': ('era5_monthly', 'era5_monthly_2m_temperature_1979-2025_0.5deg.nc', 't2m', 'latitude', 'longitude', 'valid_time')}
    ds, name, var, vlat, vlon, vt = files[kind]
    p = io.path(ds, name)
    io.USED[str(p)] = io.sha(p)
    with rl.NC(p) as f:
        lat, lon, t = np.asarray(f.read(vlat), float), np.asarray(f.read(vlon), float), np.asarray(f.read(vt), float)
        ii = np.where(np.abs(lat) <= 40.)[0]
        x = np.asarray(f.read(var, start=(0, ii[0], 0), count=(len(t), len(ii), len(lon))), float)
    lat = lat[ii]
    x[~np.isfinite(x) | (np.abs(x) > 1e10)] = np.nan
    if kind == 'ghcn':
        months = [(dt.datetime(1800, 1, 1)+dt.timedelta(hours=h)) for h in t]
        land = np.ones((len(lat), len(lon)))
    else:
        with rl.NC(MASK) as f:
            lf, mlat, mlon = np.asarray(f.read('land_fraction'), float), np.asarray(f.read('lat'), float), np.asarray(f.read('lon'), float)
        io.USED[str(MASK)] = io.sha(MASK)
        assert mlat[0] < mlat[-1] and mlon[0] < 0
        if kind == 'gpcp':
            months = [(dt.datetime(1800, 1, 1)+dt.timedelta(days=d)) for d in t]
            blocks = lf.reshape(72, 5, 144, 5).mean(axis=(1, 3))                  # 2.5-degree cells, south to north, lon -180..180
            jj = np.round((lat+90.-1.25)/2.5).astype(int)
            kk = (np.round((lon-1.25)/2.5).astype(int)+72) % 144
            land = blocks[np.ix_(jj, kk)]
        else:
            months = [(dt.datetime(1970, 1, 1)+dt.timedelta(seconds=s)) for s in t]
            land = np.zeros((len(lat), len(lon)))
            cols = [int(np.argmin(abs(mlon-(((lo+d+180.) % 360.)-180.)))) for lo in lon for d in (-.25, .25)]
            for i, la in enumerate(lat):
                rows = [int(np.argmin(abs(mlat-(la+d)))) for d in (-.25, .25)]
                land[i] = lf[np.ix_(rows, cols)].reshape(2, len(lon), 2).mean(axis=(0, 2))
    LA, LO = np.meshgrid(lat, lon, indexing='ij')
    w = np.cos(np.radians(LA))*land*np.isin(rb.region_of(LA, LO, W), TROP_IDX)
    idx = np.array([d.year*12+d.month-1 for d in months])
    fin = np.isfinite(x)
    val = np.nansum(np.where(fin, x, 0.)*w, axis=(1, 2))/np.sum(fin*w, axis=(1, 2))
    return idx, val


TROP_IDX = [2, 4, 5, 8]


ADD_C1 = 'ADDENDUM_C1_ASYM_IMPLEMENTATION_20261117.md'
ADD_C1_SHA = '662ccabd84568a68215cfb14b1ab3d74f3d0ec8a1ade1545b0378500adf6a6b7'   # frozen 2026-11-17


def require_checks():
    """Design section 8 and addendum C1: K1-K3 passed and the implementation addendum is frozen before any C1-C5 result."""
    import json
    assert ADD_C1_SHA and io.sha(io.DOCS/ADD_C1) == ADD_C1_SHA, 'implementation addendum C1 not frozen'
    for n in ('asym_check_k12.json', 'asym_check_k3.json'):
        p = io.ROOT/'analysis'/n
        assert json.loads(p.read_text())['pass'] is True, n
        io.USED[str(p)] = io.sha(p)


def plan():
    """The download selection (fetch/cmip6_prep.py plan, copied to processed/cmip6_asym/plan.json) and the excluded datasets."""
    import json
    P = json.loads((PROC/'plan.json').read_text())
    io.USED[str(PROC/'plan.json')] = io.sha(PROC/'plan.json')
    ex = {}                                          # dataset key -> reason; a model without fixed fields excludes all its datasets
    if (PROC/'EXCLUSIONS.tsv').exists():
        for line in (PROC/'EXCLUSIONS.tsv').read_text().splitlines():
            f = line.split('\t')
            if len(f) >= 3:
                if f[2].startswith('RETRIED'):            # a later retry line lifts the exclusion above it
                    ex.pop(f[1], None)
                    continue
                if f[1] == 'fixed fields':
                    for exp, table, var, mem in P['models'].get(f[0], {}).get('datasets', [])+P['models'].get(f[0], {}).get('datasets_ocean_grid', []):
                        ex['_'.join((f[0], exp, table, var, mem))] = 'fixed fields: '+f[2]
                else:
                    ex[f[1]] = f[2]
    return P, ex


def have(model, exp, table, var, member):
    return (PROC/model/('_'.join((model, exp, table, var, member))+'.npz')).exists()
