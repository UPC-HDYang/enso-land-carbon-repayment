#!/usr/bin/env python3
"""Direction B addendum 4: 90 % bootstrap intervals of the slopes c+ and c- shown in Fig. 2a (docs/ADDENDUM_B4_REPAY_SLOPE_CI_20261111.md),
descriptive, not pre-specified; does not change the B2 judgement. Same moving-block bootstrap as repay_lib.asym_boot (seed, number of
samples, block length and order of draws), with c+ and c- recorded in every sample. Checks first that the point estimates and the stored
90 % intervals of rho and of the mean anomaly are reproduced (difference < 1e-12); stops otherwise.
Output analysis/repay_slope_ci.json. Usage: python3 -B repay_slope_ci.py
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import repay_lib as rl  # noqa: E402
io = rl.io
OUT = io.ROOT/'analysis/repay_slope_ci.json'
ADD_B4 = 'ADDENDUM_B4_REPAY_SLOPE_CI_20261111.md'
ADD_B4_SHA = '669e68dec785c077182bdd5d0c2da56d8f234054ae40dd335cc982440fbf9ec5'


def load(p):
    io.USED[str(p)] = io.sha(p)
    return json.loads(Path(p).read_text())


def boot(a, N, block):
    """repay_lib.asym_boot, with c+ and c- kept for every bootstrap sample."""
    rng = np.random.default_rng(rl.SEED)
    cp, cm, rho, mean = [], [], [], []
    for _ in range(rl.NBOOT):
        i = np.concatenate([np.arange(s, s+block) for s in rng.integers(0, len(a)-block+1, int(np.ceil(len(a)/block)))])[:len(a)]
        cb = rl.asym(a[i], N[i])
        cp.append(cb[0])
        cm.append(cb[1])
        rho.append(cb[1]/cb[0])
        mean.append(a[i].mean())
    q = lambda v: [float(np.percentile(v, 5)), float(np.percentile(v, 95))]  # noqa: E731
    return {'c_plus_90': q(cp), 'c_minus_90': q(cm), 'rho_90': q(rho), 'mean_anomaly_90': q(mean)}


def main():
    rl.check_docs()
    assert ADD_B4_SHA and io.sha(io.DOCS/ADD_B4) == ADD_B4_SHA
    assert not OUT.exists(), OUT
    F = load(io.ROOT/'analysis/repay_figdata.json')['annual']
    G = load(io.ROOT/'analysis/repay_global.json')['B2_annual_GCB']
    sel = [k for k, v in enumerate(F['volcanic']) if not v]
    a, N = np.array(F['anom_Bm'])[sel], np.array(F['N'])[sel]
    assert len(a) == G['n']
    c = rl.asym(a, N)
    point = {'c_plus': float(c[0]), 'c_minus': float(c[1]), 'rho': float(c[1]/c[0]), 'mean_anomaly_PgC_yr': float(a.mean())}
    for k, v in point.items():
        assert abs(v-G[k]) < 1e-12, (k, v, G[k])
    b = boot(a, N, 4)
    for k in ('rho_90', 'mean_anomaly_90'):
        assert max(abs(x-y) for x, y in zip(b[k], G[k])) < 1e-12, (k, b[k], G[k])
    res = {'design_sha256': rl.DESIGN_SHA, 'addendum_b4_sha256': ADD_B4_SHA, 'script_sha256': io.sha(Path(__file__).resolve()),
           'lib_sha256': io.sha(Path(rl.__file__).resolve()), 'label': 'descriptive, not pre-specified (figure only)',
           'seed': rl.SEED, 'n_boot': rl.NBOOT, 'block_years': 4, 'n_years': len(a), 'point': point,
           'c_plus_90': b['c_plus_90'], 'c_minus_90': b['c_minus_90'],
           'check': {'point_estimates_reproduced': True, 'rho_90_reproduced': b['rho_90'], 'mean_anomaly_90_reproduced': b['mean_anomaly_90']},
           'inputs_sha256': io.USED}
    OUT.write_text(json.dumps(res, indent=1))
    OUT.chmod(0o444)
    print('c+ %.3f [%.3f, %.3f]; c- %.3f [%.3f, %.3f]' % (point['c_plus'], *b['c_plus_90'], point['c_minus'], *b['c_minus_90']))
    print('OUTPUT sha256', io.sha(OUT))


if __name__ == '__main__':
    main()
