#!/usr/bin/env python3
"""Direction B addendum 6, part 2 (docs/ADDENDUM_B6_REPAY_FIRE4_CLIMATE_20261121.md): asymmetry of the land response to ENSO after
controlling for tropical land temperature and precipitation (post hoc, descriptive). Carbon anomaly and Nino-3.4 from
analysis/repay_figdata.json (non-volcanic years); tropical land T (GHCN-CAMS, ERA5) and P (GPCP v2.3) as calendar-year means with the
C3 reader (asym_lib.obs_trop_land), minus a linear trend fitted to the Bm fit years inside the sample. Models without intercept:
M0 a = c+N+ + c-N-; M_T + bT*T; M_TP + bT*T + bP*P; M_Tasym a = d+T+ + d-T- (+ bP*P). 90 % intervals from 10,000 moving-block
bootstrap samples (4-year blocks, seed of B2), the same draws for every model of a sample. Output analysis/repay_posthoc_b6_climate.json.
Usage (analysis workstation): python3 -B repay_posthoc_b6_climate.py
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'asym'))
import repay_lib as rl  # noqa: E402
import asym_lib as al  # noqa: E402
io = rl.io
OUT = io.ROOT/'analysis/repay_posthoc_b6_climate.json'
ADD6 = ('ADDENDUM_B6_REPAY_FIRE4_CLIMATE_20261121.md', '4107c5eec254e5e2315247fa055c9a9c708ae06da0d509753e70b0fc0178ac43')
BLOCK = 4


def load(p):
    io.USED[str(p)] = io.sha(p)
    return json.loads(Path(p).read_text())


def detrended(series, years, fit):
    """series: {year: value}; anomaly = value minus a linear trend fitted to the fit years (all inside `years`)."""
    fy = [y for y in fit if y in series]
    c = np.polyfit(np.array(fy, float), np.array([series[y] for y in fy]), 1)
    return {y: series[y]-np.polyval(c, y) for y in years}


def draws(n, nboot=rl.NBOOT):
    rng = np.random.default_rng(rl.SEED)
    return [np.concatenate([np.arange(s, s+BLOCK) for s in rng.integers(0, n-BLOCK+1, int(np.ceil(n/BLOCK)))])[:n] for _ in range(nboot)]


def fit(X, a):
    return np.linalg.lstsq(X, a, rcond=None)[0]


def q(v):
    return [float(np.percentile(v, 5)), float(np.percentile(v, 95))]


def model(name, X, a, idx, kind):
    """kind 'N': ratio of columns 1/0 (c-/c+); 'T': ratio of columns 1/0 (d-/d+)."""
    c = fit(X, a)
    bs = np.array([fit(X[i], a[i]) for i in idx])
    out = {'coef': c.tolist(), 'coef_90': [q(bs[:, k]) for k in range(X.shape[1])], 'ratio': float(c[1]/c[0]), 'ratio_90': q(bs[:, 1]/bs[:, 0]),
           'n': int(len(a)), 'columns': name}
    res = a-X @ c
    out['r2_uncentred'] = float(1-(res**2).sum()/(a**2).sum())
    return out


def main():
    rl.check_docs()
    assert io.sha(io.DOCS/ADD6[0]) == ADD6[1]
    assert not OUT.exists(), OUT
    F = load(io.ROOT/'analysis/repay_figdata.json')['annual']
    G = load(io.ROOT/'analysis/repay_global.json')
    years_all, aBm, N, volc = F['years'], F['anom_Bm'], F['N'], F['volcanic']
    A = {y: v for y, v, vo in zip(years_all, aBm, volc) if not vo}
    Nd = {y: v for y, v, vo in zip(years_all, N, volc) if not vo}
    fit_years = G['setup']['fit_years_Bm']
    clim = {}
    for kind in ('ghcn', 'era5', 'gpcp'):
        idx, val = al.obs_trop_land(kind)
        clim[kind] = al.annual(idx, val, 'mean')
    res = {'label': 'post hoc, not pre-specified (addendum B6, part 2); does not change B2', 'addendum_b6_sha256': ADD6[1],
           'design_sha256': rl.DESIGN_SHA, 'script_sha256': io.sha(Path(__file__).resolve()), 'lib_sha256': io.sha(Path(rl.__file__).resolve()),
           'asym_lib_sha256': io.sha(Path(al.__file__).resolve()), 'samples': {}}
    for sname, (lo, hi), tkind, pkind in (('S1_1959_2024_GHCN', (1959, 2024), 'ghcn', None), ('S2_1979_2024_GHCN_GPCP', (1979, 2024), 'ghcn', 'gpcp'),
                                          ('S3_1979_2024_ERA5_GPCP', (1979, 2024), 'era5', 'gpcp')):
        yrs = [y for y in sorted(A) if lo <= y <= hi and y in clim[tkind] and (pkind is None or y in clim[pkind])]
        fy = [y for y in fit_years if lo <= y <= hi]
        T = detrended(clim[tkind], yrs, fy)
        P = detrended(clim[pkind], yrs, fy) if pkind else None
        a = np.array([A[y] for y in yrs])
        n = np.array([Nd[y] for y in yrs])
        t = np.array([T[y] for y in yrs])
        Np, Nm = np.maximum(n, 0.), np.minimum(n, 0.)
        idx = draws(len(yrs))
        s = {'years': yrs, 'n_fit_years_for_climate_trend': len(fy), 'corr_N_T': float(np.corrcoef(n, t)[0, 1]), 'models': {}}
        s['models']['M0'] = model('N+, N-', np.column_stack([Np, Nm]), a, idx, 'N')
        s['models']['M_T'] = model('N+, N-, T', np.column_stack([Np, Nm, t]), a, idx, 'N')
        s['models']['M_Tasym'] = model('T+, T-', np.column_stack([np.maximum(t, 0.), np.minimum(t, 0.)]), a, idx, 'T')
        if pkind:
            p = np.array([P[y] for y in yrs])
            s['corr_N_P'], s['corr_T_P'] = float(np.corrcoef(n, p)[0, 1]), float(np.corrcoef(t, p)[0, 1])
            s['models']['M_TP'] = model('N+, N-, T, P', np.column_stack([Np, Nm, t, p]), a, idx, 'N')
            s['models']['M_Tasym_P'] = model('T+, T-, P', np.column_stack([np.maximum(t, 0.), np.minimum(t, 0.), p]), a, idx, 'T')
        if sname.startswith('S1'):                                          # same sample as B2: the reference must reproduce it
            b2 = G['B2_annual_GCB']
            m0 = s['models']['M0']
            assert len(yrs) == b2['n'] and abs(m0['coef'][0]-b2['c_plus']) < 1e-12 and abs(m0['coef'][1]-b2['c_minus']) < 1e-12
            assert max(abs(x-y) for x, y in zip(m0['ratio_90'], b2['rho_90'])) < 1e-12, (m0['ratio_90'], b2['rho_90'])
            s['reproduces_B2'] = True
        res['samples'][sname] = s
    tp = res['samples']['S2_1979_2024_GHCN_GPCP']['models']['M_TP']
    res['verdict_S2_M_TP'] = 'asymmetry persists after climate control' if tp['ratio_90'][1] < 1 else 'not distinguishable from symmetric after climate control'
    res['inputs_sha256'] = io.USED
    OUT.write_text(json.dumps(res, indent=1))
    OUT.chmod(0o444)
    for sname, s in res['samples'].items():
        print(sname, 'n', len(s['years']), 'corr N,T %.2f' % s['corr_N_T'],
              {k: (round(m['ratio'], 2), [round(x, 2) for x in m['ratio_90']]) for k, m in s['models'].items()})
    print(res['verdict_S2_M_TP'])
    print('OUTPUT sha256', io.sha(OUT))


if __name__ == '__main__':
    main()
