#!/usr/bin/env python3
"""Direction C checks before any result (docs/RESEARCH_DESIGN_C_ASYM_20261117.md section 8).

k12: K1 - the new code recomputes direction B's GCB c+, c-, rho, mean anomaly and their 90 % intervals (analysis/repay_global.json
     B2_annual_GCB, analysis/repay_slope_ci.json), difference < 1e-12; the shared-draw bootstrap alone must give the same intervals.
     K2 - the new code recomputes B6's L, P, R of every GCB2025 DGVM for 1987 and 2015 (analysis/repay_global.json), difference < 1e-12.
     Output analysis/asym_check_k12.json (read-only).
k3:  K3 on the CMIP6 series (written when the series are complete).
Usage: python3 -B asym_check.py k12 | k3
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import asym_lib as al  # noqa: E402
rl, io = al.rl, al.io
TOL = 1e-12


def load(n):
    p = io.ROOT/'analysis'/n
    io.USED[str(p)] = io.sha(p)
    return json.loads(p.read_text())


def k12():
    out_p = io.ROOT/'analysis/asym_check_k12.json'
    assert not out_p.exists(), out_p
    G, SL = load('repay_global.json'), load('repay_slope_ci.json')
    assert G['lib_sha256'] == io.sha(Path(rl.__file__).resolve())
    res = {'design_c_sha256': al.DESIGN_C_SHA, 'script_sha256': io.sha(Path(__file__).resolve()),
           'lib_sha256': io.sha(Path(al.__file__).resolve()), 'repay_lib_sha256': G['lib_sha256']}
    ys, a, N = al.gcb_obs()
    b2 = G['B2_annual_GCB']
    assert list(ys) == b2['years'], 'years differ'
    pt = al.asym_point(a, N)
    bt = al.paired_boot({'gcb': a}, N)['gcb']
    ref = rl.asym_boot(a, N, al.BLOCK)
    k1 = {'n': int(len(a)),
          'c_plus': abs(pt['c_plus']-b2['c_plus']), 'c_minus': abs(pt['c_minus']-b2['c_minus']), 'rho': abs(pt['rho']-b2['rho']),
          'mean_anomaly': abs(pt['mean_anomaly']-b2['mean_anomaly_PgC_yr']),
          'rho_90': max(abs(x-y) for x, y in zip(al.q90(bt['rho']), b2['rho_90'])),
          'mean_90': max(abs(x-y) for x, y in zip(al.q90(bt['mean']), b2['mean_anomaly_90'])),
          'c_plus_90': max(abs(x-y) for x, y in zip(al.q90(bt['c_plus']), SL['c_plus_90'])),
          'c_minus_90': max(abs(x-y) for x, y in zip(al.q90(bt['c_minus']), SL['c_minus_90'])),
          'asym_boot_rho_90': max(abs(x-y) for x, y in zip(ref['rho_90'], b2['rho_90']))}
    k1['pass'] = all(v < TOL for k, v in k1.items() if k != 'n')
    res['K1'] = k1
    an = al.dgvm_anomalies()
    sig = {n: rl.sigma2(ys_, a_) for n, (ys_, a_, _) in an.items()}
    pm, b1 = G['B6_dgvm']['per_model'], G['B1_global']['judgement']
    diffs, n_cmp = [], 0
    for name, (ys_, a_, _) in an.items():
        for y0 in ('1987', '2015'):
            st = pm.get(name, {}).get(y0)
            if st is None:
                continue
            h = b1[y0]['h']
            e = rl.annual_event(ys_, a_, int(y0))
            R = e['P'][h]/e['L'] if e['L'] > 0 else None
            d = [abs(e['L']-st['L']), abs(e['P'][h]-st['P'])]
            if st['R'] is not None or R is not None:
                d.append(abs(R-st['R']))
            assert (e['L'] > sig[name]) == st['clear_loss'], (name, y0)
            diffs.append(max(d))
            n_cmp += 1
    res['K2'] = {'models': sorted(an), 'n_compared': n_cmp, 'max_abs_diff': max(diffs), 'pass': max(diffs) < TOL and n_cmp > 0}
    res['pass'] = res['K1']['pass'] and res['K2']['pass']
    res['inputs_sha256'] = io.USED
    out_p.write_text(json.dumps(res, indent=1))
    out_p.chmod(0o444)
    print(json.dumps({'K1': res['K1'], 'K2': {k: v for k, v in res['K2'].items() if k != 'models'}, 'pass': res['pass']}, indent=1))
    print('OUTPUT sha256', io.sha(out_p))


ACCEPT_K3A = {'MIROC-ES2L': 'addendum C1 item 1 (user decision 2026-11-17): excess land from the model\'s own coarse land-sea mask'}
DUNKL_SD = {'INM-CM5-0': 0.35, 'CMCC-ESM2': 1.39}           # Dunkl et al. 2025, piControl Nino-3.4 SD of July-June annual means


def k3():
    """K3 (design 8, addendum C1): (a) land area of areacella x sftlf within 3 % of 1.49e14 m2 (accepted exceptions listed),
    areacella total within 1 % of 5.10e14 m2, TransCom region index on the model grid identical to repay_biomass.region_of;
    (b) INM-CM5-0 and CMCC-ESM2 piControl Nino-3.4 SD within 15 % of Dunkl et al. 2025; (c) every raw file's checksum equals the
    ESGF record; plus: every planned dataset present or on the exclusion list, no gaps, required periods covered."""
    import repay_biomass as rb
    out_p = io.ROOT/'analysis/asym_check_k3.json'
    assert not out_p.exists(), out_p
    sums = al.sums_ok()
    P, ex = al.plan()
    W = rb.weights()
    res = {'design_c_sha256': al.DESIGN_C_SHA, 'addendum_c1_sha256': al.ADD_C1_SHA, 'script_sha256': io.sha(Path(__file__).resolve()),
           'lib_sha256': io.sha(Path(al.__file__).resolve()), 'n_files_in_sums': len(sums), 'a': {}, 'b': {}, 'coverage': {}}
    ok_a = True
    for m, d in P['models'].items():
        fx = al.PROC/m/('fx_%s_atm_%s.npz' % (m, d['grid']))
        if not fx.exists():
            res['a'][m] = {'status': 'no fixed fields', 'excluded': any(k.startswith(m+'_') for k in ex)}
            continue
        z = np.load(fx)
        meta = json.loads(str(z['meta']))
        land, tot = meta['land_area_m2'], float(np.nansum(z['area']))
        reg = rb.region_of(z['lat'], z['lon'], W)
        e = {'land_area_rel': land/1.49e14-1., 'area_total_rel': tot/5.10e14-1., 'region_identical': bool(np.array_equal(reg, z['region']))}
        e['pass'] = bool((abs(e['land_area_rel']) < .03 or m in ACCEPT_K3A) and abs(e['area_total_rel']) < .01 and e['region_identical'])
        if m in ACCEPT_K3A and abs(e['land_area_rel']) >= .03:
            e['accepted'] = ACCEPT_K3A[m]
        res['a'][m] = e
        ok_a &= e['pass']
    ok_b = True
    for m, ref in DUNKL_SD.items():
        pcm = P['models'][m]['piControl_member']
        mt, st, _ = al.cmip6(m, 'piControl', 'Amon', 'ts', pcm)
        an = dict(zip(mt, al.month_anom(mt, st['nino34_K'])))
        y0, y1 = int(mt[0])//12+15, int(mt[-1])//12-15
        jj = [np.mean([an[y*12+6+k] for k in range(12)]) for y in range(y0, y1)]
        sd = float(np.std(jj, ddof=1))
        res['b'][m] = {'sd_jul_jun': sd, 'dunkl': ref, 'rel': sd/ref-1., 'pass': abs(sd/ref-1.) < .15}
        ok_b &= res['b'][m]['pass']
    rows = [l.split('\t') for l in (al.PROC/'MANIFEST_raw.tsv').read_text().splitlines() if l.strip()]
    sha_rows = [r for r in rows if r[7].upper() == 'SHA256']
    bad = [r[5] for r in sha_rows if r[8].lower() != r[9].lower()]
    res['c'] = {'n_files': len(rows), 'n_sha256_checked': len(sha_rows), 'n_md5_verified_at_download': len(rows)-len(sha_rows),
                'mismatches': bad, 'pass': not bad and len(rows) > 0}
    need = {'piControl': None, 'historical': (1958, 2014), 'ssp245': (2071, 2100), 'ssp585': (2071, 2100)}
    missing, short = [], []
    for m, d in P['models'].items():
        for exp, table, var, mem in d['datasets']+d['datasets_ocean_grid']:
            key = '_'.join((m, exp, table, var, mem))
            if not al.have(m, exp, table, var, mem):
                if key not in ex:
                    missing.append(key)
                continue
            z = np.load(al.PROC/m/(key+'.npz'))
            meta = json.loads(str(z['meta']))
            y_lo, y_hi = int(z['months'][0])//12, int(z['months'][-1])//12
            if meta['gaps'] or (need[exp] and not (y_lo <= need[exp][0] and y_hi >= need[exp][1])) or (exp == 'piControl' and y_hi-y_lo+1 < 150):
                short.append(key)
    res['coverage'] = {'missing_not_excluded': missing, 'short_or_gaps': short, 'pass': not missing and not short}
    res['pass'] = bool(ok_a and ok_b and res['c']['pass'] and res['coverage']['pass'])
    res['inputs_sha256'] = io.USED
    out_p.write_text(json.dumps(res, indent=1))
    out_p.chmod(0o444)
    print(json.dumps({'a_fail': [m for m, v in res['a'].items() if not v.get('pass', False)], 'b': res['b'], 'c': {k: v for k, v in res['c'].items() if k != 'mismatches'},
                      'coverage': res['coverage'], 'pass': res['pass']}, indent=1))
    print('OUTPUT sha256', io.sha(out_p))


if __name__ == '__main__':
    al.check()
    {'k12': k12, 'k3': k3}[sys.argv[1]]()
