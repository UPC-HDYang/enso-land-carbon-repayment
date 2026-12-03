#!/usr/bin/env python3
"""Direction B judgements in one file (docs/RESEARCH_DESIGN_B_REPAY_20261110.md 6), read-only on analysis/repay_global.json,
repay_products.json and repay_fire.json. B2 combines GCB (annual), CAMS surface and Jena (global land, monthly): rho and the mean
anomaly are judged only if their 90 % intervals are on the same side of 1 (rho) or 0 (mean) in all three.
Output analysis/repay_summary.json. Usage: python3 -B repay_summary.py
"""
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import repay_lib as rl  # noqa: E402
io = rl.io
OUT = io.ROOT/'analysis/repay_summary.json'


def main():
    rl.check_docs()
    assert not OUT.exists(), OUT
    d = {}
    for n in ('global', 'products', 'fire'):
        p = io.ROOT/('analysis/repay_%s.json' % n)
        d[n] = json.loads(p.read_text())
        io.USED[str(p)] = io.sha(p)
    G, P, F = d['global'], d['products'], d['fire']
    three = [G['B2_annual_GCB'], P['B2_monthly']['CAMS_surface']['global_land'], P['B2_monthly']['Jena_r57_v2025']['global_land']]
    res = {'design_sha256': rl.DESIGN_SHA, 'addendum_b1_sha256': rl.ADD_B1_SHA, 'script_sha256': io.sha(Path(__file__).resolve()),
           'B1_g': {y: {k: j.get(k) for k in ('class', 'h', 'L_Bm', 'R', 'R_corr_Bm', 'D_Bm', 'unavailable_baselines', 'mean_ONI_recovery')}
                    for y, j in G['B1_global']['judgement'].items()},
           'B1_g_ocean_R_range': G['B1_global']['ocean_products']['R_range'],
           'B1_g_pooled_R2': G['B1_global']['pooled_R2'],
           'B1_p': {y: {s: {'class': v['class'], 'R_by_product': v['R_by_product'], 'h': v['h']} for s, v in e.items()}
                    for y, e in P['B1_products'].items()},
           'B2': {'rho': rl.judge_three(three, 'rho_90'), 'mean_anomaly': rl.judge_three(three, 'mean_anomaly_90'),
                  'values': {n: {k: v[k] for k in ('rho', 'rho_90', 'mean_anomaly_PgC_yr', 'mean_anomaly_90', 'n')}
                             for n, v in zip(('GCB_annual', 'CAMS_surface_monthly', 'Jena_monthly'), three)},
                  'tropical_land_monthly': {n: {k: P['B2_monthly'][n]['tropical_land'][k] for k in ('rho', 'rho_90', 'mean_anomaly_PgC_yr',
                                                                                                    'mean_anomaly_90')}
                                            for n in ('CAMS_surface', 'Jena_r57_v2025')},
                  'GCB_mean_anomaly_share_of_2015_2024_sink': G['B2_annual_GCB']['share_of_2015_2024_sink']},
           'B3': {y: v['class'] for y, v in P['B3'].items()},
           'B4': {'global': {k: G['B4_global'][k] for k in ('class', 'unavailable')}, 'global_Bm': G['B4_global']['baselines']['Bm'],
                  'products_class': P['B4_products']['class'],
                  'products': {n: {s: v[s]['R'] for s in ('global_land', 'tropical_land')} for n, v in P['B4_products']['per_product'].items()}},
           'B5': {y: {k: e.get(k) for k in ('fire_anomaly_PgC', 'total_PgC', 'L_median', 'share_of_L')} for y, e in F['events'].items()},
           'B6': G['B6_dgvm']['summary'],
           'inputs_sha256': io.USED}
    OUT.write_text(json.dumps(res, indent=1))
    print(json.dumps({k: res[k] for k in ('B1_g', 'B1_g_pooled_R2', 'B2', 'B3', 'B4', 'B6')}, indent=1, default=str)[:6000])


if __name__ == '__main__':
    main()
