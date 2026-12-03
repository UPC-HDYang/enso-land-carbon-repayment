#!/usr/bin/env python3
"""Direction C, C5 with S7 (docs/RESEARCH_DESIGN_C_ASYM_20261117.md 5, 7; addendum C1), estimate only, no judgement.

Delta M_m = (c+_obs - c-_obs) x Delta E_m with Delta E_m = (E_m,2071-2100[N+] / E_m,1985-2014[N+] - 1) x E_obs,1985-2014[N+]; N = Aug-Jul
means of Nino-3.4 after removing each calendar month's linear trend within the 30-year period; c+_obs, c-_obs from the bootstrap
samples of addendum B4 (same draws); models equally weighted. Model-own: (c+_m - c-_m) x (E_fut - E_hist) with the piControl
coefficients of analysis/asym_esm.json. Cumulative 2015-2100 with Delta M rising linearly from 0 in 1999.5 to Delta M in 2085.5.
S7: standard-deviation ratio instead of the E[N+] ratio. Output analysis/asym_future.json (read-only). Usage: python3 -B asym_future.py
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import asym_lib as al  # noqa: E402
rl, io = al.rl, al.io
OUT = io.ROOT/'analysis/asym_future.json'
GTCO2 = 3.664
RAMP = float(sum((y-1999.5)/86. for y in range(2015, 2101)))       # sum over 2015-2100 of the linear ramp (fraction of Delta M)


def epos(N):
    return float(np.mean(np.maximum(N, 0.)))


def obs_N(lo, hi):
    nino = io.nino34_ersst()
    keys = sorted(nino)
    return al.period_N(np.array([y*12+m-1 for y, m in keys]), np.array([nino[k] for k in keys]), lo, hi)


def model_N(m, exp, member, lo, hi):
    mt, st, _ = al.cmip6(m, exp, 'Amon', 'ts', member)
    return al.period_N(mt, st['nino34_K'], lo, hi)


def summary(v):
    v = np.asarray(v, float)
    return {'median': float(np.median(v)), 'p10': float(np.percentile(v, 10)), 'p90': float(np.percentile(v, 90))}


def main():
    al.check()
    al.require_checks()
    assert not OUT.exists(), OUT
    P, ex = al.plan()
    E = json.loads((io.ROOT/'analysis/asym_esm.json').read_text())
    io.USED[str(io.ROOT/'analysis/asym_esm.json')] = io.sha(io.ROOT/'analysis/asym_esm.json')
    ys, a, N = al.gcb_obs()
    b = al.paired_boot({'gcb': a}, N)['gcb']
    dc = b['c_plus']-b['c_minus']
    pt = al.asym_point(a, N)
    dc0 = pt['c_plus']-pt['c_minus']
    No = obs_N(1985, 2014)
    Eo, so = epos(No), float(np.std(No, ddof=1))
    res = {'design_c_sha256': al.DESIGN_C_SHA, 'addendum_c1_sha256': al.ADD_C1_SHA, 'script_sha256': io.sha(Path(__file__).resolve()),
           'lib_sha256': io.sha(Path(al.__file__).resolve()), 'label': 'estimate, not a judgement; assumes the observed asymmetric response per degC holds in the future',
           'obs': {'c_plus_minus_c_minus': dc0, 'c_plus_minus_c_minus_90': al.q90(dc), 'E_pos_1985_2014': Eo, 'sd_1985_2014': so,
                   'consistency': {'implied_mean_anomaly_1959_2024': dc0*epos(N), 'mean_anomaly_B': pt['mean_anomaly']}},
           'ramp_factor_2015_2100': RAMP, 'models': {}}
    pooled = {s: {'dM': [], 'dM_S7': []} for s in ('ssp245', 'ssp585')}
    for m, d in P['models'].items():
        sm = d['ssp_member']
        if sm is None:
            res['models'][m] = {'status': 'no SSP ts'}
            continue
        if not (al.have(m, 'historical', 'Amon', 'ts', sm) and all(al.have(m, s, 'Amon', 'ts', sm) for s in pooled)):
            res['models'][m] = {'status': 'historical or SSP ts of member %s missing' % sm}
            continue
        Nh = model_N(m, 'historical', sm, 1985, 2014)
        r = {'member': sm, 'E_pos_hist': epos(Nh), 'sd_hist': float(np.std(Nh, ddof=1))}
        own = E['models'].get(m, {}).get('C2_global')
        for s in pooled:
            Nf = model_N(m, s, sm, 2071, 2100)
            dE = (epos(Nf)/r['E_pos_hist']-1.)*Eo
            dE7 = (float(np.std(Nf, ddof=1))/r['sd_hist']-1.)*Eo
            dM, dM7 = dc*dE, dc*dE7
            pooled[s]['dM'].append(dM)
            pooled[s]['dM_S7'].append(dM7)
            r[s] = {'E_pos_fut': epos(Nf), 'sd_fut': float(np.std(Nf, ddof=1)), 'delta_E_obs_scaled': dE, 'delta_E_S7': dE7,
                    'dM_PgC_yr': summary(dM), 'dM_point_PgC_yr': dc0*dE,
                    'dM_own_PgC_yr': ((own['c_plus']-own['c_minus'])*(epos(Nf)-r['E_pos_hist']) if own else None)}
        res['models'][m] = r
    for s, v in pooled.items():
        allv, all7 = np.concatenate(v['dM']), np.concatenate(v['dM_S7'])
        own = [res['models'][m][s]['dM_own_PgC_yr'] for m in res['models'] if s in res['models'][m] and res['models'][m][s]['dM_own_PgC_yr'] is not None]
        res[s] = {'n_models': len(v['dM']), 'dM_2071_2100_PgC_yr': summary(allv),
                  'cumulative_2015_2100_PgC': summary(allv*RAMP), 'cumulative_2015_2100_GtCO2': summary(allv*RAMP*GTCO2),
                  'S7_dM_2071_2100_PgC_yr': summary(all7), 'S7_cumulative_2015_2100_PgC': summary(all7*RAMP),
                  'model_own_dM_2071_2100_PgC_yr': summary(own) if own else None}
    res['inputs_sha256'] = io.USED
    OUT.write_text(json.dumps(res, indent=1))
    OUT.chmod(0o444)
    print(json.dumps({s: res[s] for s in pooled}, indent=1))
    print('OUTPUT sha256', io.sha(OUT))


if __name__ == '__main__':
    main()
