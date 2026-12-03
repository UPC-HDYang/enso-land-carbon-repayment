#!/usr/bin/env python3
"""Direction C, C1 (docs/RESEARCH_DESIGN_C_ASYM_20261117.md 5, 6; addendum C1): asymmetry of the GCB2025 DGVMs against the GCB
residual land sink, 1959-2024, 57 non-volcanic years; paired moving-block bootstrap (direction B draws); S2 (ocean products on the
observation side) and S3 (without 1997, 1998). Requires analysis/asym_check_k12.json and asym_check_k3.json with pass = true.
Output analysis/asym_c1_trendy.json (read-only). Usage: python3 -B asym_trendy.py
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import asym_lib as al  # noqa: E402
rl, io = al.rl, al.io
OUT = io.ROOT/'analysis/asym_c1_trendy.json'


def classify(boot, name, ref='gcb'):
    b, o = boot[name], boot[ref]
    d = al.q90(b['rho']-o['rho'])
    if not al.q90(b['c_plus'])[0] > 0:
        return 'no_clear_el_nino_response', d
    return ('more_symmetric' if d[0] > 0 else 'more_asymmetric' if d[1] < 0 else 'consistent'), d


def run(ys, a_obs, N, models, drop=()):
    keep = [i for i, y in enumerate(ys) if y not in drop]
    series = {'gcb': a_obs[keep]}
    series.update({n: v[keep] for n, v in models.items()})
    boot = al.paired_boot(series, N[keep])
    out = {}
    for n in series:
        pt = al.asym_point(series[n], N[keep])
        pt.update({k+'_90': al.q90(boot[n][k]) for k in ('c_plus', 'c_minus', 'rho')}, mean_anomaly_90=al.q90(boot[n]['mean']))
        if n != 'gcb':
            pt['class'], pt['delta_rho_90'] = classify(boot, n)
        out[n] = pt
    return out


def verdict(per):
    cls = [v['class'] for n, v in per.items() if n not in ('gcb', 'Multi-model mean')]
    usable = [c for c in cls if c != 'no_clear_el_nino_response']
    n = len(usable)
    v = ('land_models_symmetric' if usable.count('more_symmetric') > n/2 else
         'land_models_reproduce' if usable.count('consistent') > n/2 else 'undetermined')
    return {'verdict': v, 'n_models': len(cls), 'n_usable': n, 'counts': {c: cls.count(c) for c in sorted(set(cls))}}


def main():
    al.check()
    al.require_checks()
    assert not OUT.exists(), OUT
    ys, a_obs, N = al.gcb_obs()
    an = al.dgvm_anomalies()
    models = {}
    for name, (y_m, a_m, _) in an.items():
        d = dict(zip(y_m, a_m))
        assert all(y in d for y in ys), name
        models[name] = np.array([d[y] for y in ys])
    res = {'design_c_sha256': al.DESIGN_C_SHA, 'addendum_c1_sha256': al.ADD_C1_SHA, 'script_sha256': io.sha(Path(__file__).resolve()),
           'lib_sha256': io.sha(Path(al.__file__).resolve()), 'years': [int(y) for y in ys], 'n_years': int(len(ys))}
    res['C1'] = run(ys, a_obs, N, models)
    res['C1_verdict'] = verdict(res['C1'])
    # S2: observation side with each GCB2025 ocean product (as B1: products with >= 10 fit years)
    s2 = {}
    for oname, oc in rl.gcb_sheet('Ocean Sink').items():
        if oname in rl.OCEAN_AGG:
            continue
        try:
            yk, ak, Nk = al.gcb_obs(ocean=oc)
        except Exception as e:                                  # products with too short a record
            s2[oname] = {'excluded': repr(e)[:120]}
            continue
        if rl.annual_fit_mask([int(y) for y in yk], rl.annual_oni()).sum() < 10:
            s2[oname] = {'excluded': 'fewer than 10 fit years'}
            continue
        pt = al.asym_point(ak, Nk)
        dm = {}
        for name, (y_m, a_m, _) in an.items():
            d = dict(zip(y_m, a_m))
            sel = [i for i, y in enumerate(yk) if y in d]
            dm[name] = al.asym_point(np.array([d[yk[i]] for i in sel]), Nk[sel])['rho']-al.asym_point(ak[sel], Nk[sel])['rho']
        s2[oname] = {'n_years': int(len(yk)), 'rho_obs': pt['rho'], 'delta_rho_point': dm}
    ok = [v for v in s2.values() if 'rho_obs' in v]
    res['S2'] = {'per_product': s2, 'rho_obs_range': [min(v['rho_obs'] for v in ok), max(v['rho_obs'] for v in ok)], 'n_products': len(ok)}
    res['S3'] = run(ys, a_obs, N, models, drop=(1997, 1998))
    res['S3_verdict'] = verdict(res['S3'])
    res['inputs_sha256'] = io.USED
    OUT.write_text(json.dumps(res, indent=1))
    OUT.chmod(0o444)
    print(json.dumps({'C1_verdict': res['C1_verdict'], 'S3_verdict': res['S3_verdict'], 'S2_rho_obs_range': res['S2']['rho_obs_range']}))
    print('OUTPUT sha256', io.sha(OUT))


if __name__ == '__main__':
    main()
