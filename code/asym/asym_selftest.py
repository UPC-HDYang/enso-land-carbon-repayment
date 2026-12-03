#!/usr/bin/env python3
"""Software test of the direction C code on synthetic series with known answers (no CMIP6 or carbon observations are analysed).

A synthetic model SYNTH: monthly Nino-3.4 = AR(1) anomalies + seasonal cycle (+ trend in historical/SSP); annual NBP = drift
- (c+ N+ + c- N-) - noise with c+ = 1.5, c- = 0.5 (rho = 1/3), spread over the months with a zero-sum seasonal cycle. Written in the
cmip6_prep npz format to a scratch directory; the library must recover rho, the event frequency and a hand-made repaid fraction.
Observed climate readers are only checked for plausible ranges. Output code/asym/logs/selftest.json. Usage: python3 -B asym_selftest.py
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import asym_lib as al  # noqa: E402
SCR = al.io.ROOT/'processed/cmip6_asym_selftest'
CP, CM = 1.5, .5


def write(model, exp, table, var, member, months, series):
    p = SCR/model/('_'.join((model, exp, table, var, member))+'.npz')
    p.parent.mkdir(parents=True, exist_ok=True)
    np.savez(p, months=months, meta=json.dumps({'gaps': 0, 'synthetic': True}), **series)


def synth(y0, y1, rng, trend=0., cp=CP, cm=CM):
    months = np.arange(y0*12, (y1+1)*12)
    n = len(months)
    e = np.zeros(n)
    for i in range(1, n):
        e[i] = .93*e[i-1]+rng.normal(0, .33)
    ts = 300.+e+.8*np.sin(2*np.pi*(months % 12)/12.)+trend*(months-months[0])/1200.
    N = al.aug_jul(months, e)
    ys = np.arange(y0, y1+1)
    nb = {}
    for y in ys:
        x = N.get(int(y), 0.)
        nb[int(y)] = 2.+.3*np.sin(2*np.pi*(y-y0)/300.)-(cp*max(x, 0.)+cm*min(x, 0.))-rng.normal(0, .3)
    seas = np.sin(2*np.pi*(np.arange(12))/12.)
    g = np.array([nb[int(m)//12]/12.+seas[m % 12] for m in months])
    return months, ts, g, e


def main():
    if SCR.exists():
        shutil.rmtree(SCR)
    rng = np.random.default_rng(1)
    out = {}
    m, ts, g, e = synth(1, 600, rng)
    write('SYNTH', 'piControl', 'Lmon', 'nbp', 'r1', m, {'global_land_PgC': g, 'tropical_land_PgC': .6*g})
    write('SYNTH', 'piControl', 'Amon', 'ts', 'r1', m, {'nino34_K': ts})
    mh, tsh, gh, _ = synth(1850, 2014, rng, trend=.8)
    write('SYNTH', 'historical', 'Lmon', 'nbp', 'r1', mh, {'global_land_PgC': gh, 'tropical_land_PgC': .6*gh})
    write('SYNTH', 'historical', 'Amon', 'ts', 'r1', mh, {'nino34_K': tsh})
    ms, tss, _, es = synth(2015, 2100, rng, trend=2.)
    write('SYNTH', 'ssp585', 'Amon', 'ts', 'r1', ms, {'nino34_K': tss})
    al.PROC = SCR
    pc = al.picontrol('SYNTH', 'r1')
    pt = al.asym_point(pc['a']['global_land_PgC'], pc['N'])
    out['piControl'] = {'rho': pt['rho'], 'c_plus': pt['c_plus'], 'c_minus': pt['c_minus'], 'n_years': len(pc['years']),
                        'n_events': len(pc['events']), 'expected_events': round(pc['n_years_trimmed']*9/66.), 'q_m': pc['q_m'],
                        'scale': pc['scale'], 'n_fit': pc['n_fit']}
    assert abs(pt['rho']-1/3.) < .15 and abs(pt['c_plus']-CP) < .3, pt       # the neutral-year baseline (as for the observations) moves rho slightly toward 1
    assert len(pc['years']) == pc['n_years_trimmed'] and abs(len(pc['events'])-round(pc['n_years_trimmed']*9/66.)) <= 6
    pc3 = al.picontrol('SYNTH', 'r1', baseline='cubic')
    out['piControl_cubic_rho'] = al.asym_point(pc3['a']['global_land_PgC'], pc3['N'])['rho']
    rhos = [al.rl.asym(pc['a']['global_land_PgC'][i], pc['N'][i]) for i in al.synthetic_draws(len(pc['N']), 57, nboot=500)]
    rr = np.array([c[1]/c[0] for c in rhos if c[0] > 0])
    out['synthetic_57yr'] = {'median_rho': float(np.median(rr)), 'f_le_full_series': float((rr <= pt['rho']).mean()), 'f_le_1': float((rr <= 1.).mean())}
    assert .3 < out['synthetic_57yr']['f_le_full_series'] < .7 and out['synthetic_57yr']['f_le_1'] > .9
    ms_, tss_, gs_, _ = synth(1, 600, np.random.default_rng(2), cp=1., cm=1.)        # symmetric response: the method must not create asymmetry
    write('SYMM', 'piControl', 'Lmon', 'nbp', 'r1', ms_, {'global_land_PgC': gs_, 'tropical_land_PgC': .6*gs_})
    write('SYMM', 'piControl', 'Amon', 'ts', 'r1', ms_, {'nino34_K': tss_})
    ps = al.picontrol('SYMM', 'r1')
    out['symmetric_case_rho'] = al.asym_point(ps['a']['global_land_PgC'], ps['N'])['rho']
    assert abs(out['symmetric_case_rho']-1.) < .15, out['symmetric_case_rho']
    hh = al.historical('SYNTH', 'r1', pc['q_m'], pc['scale'])
    ph = al.asym_point(hh['a']['global_land_PgC'], hh['N'])
    out['historical'] = {'rho': ph['rho'], 'n_years': len(hh['years']), 'n_fit': len(hh['fit'])}
    assert len(hh['years']) == 47 and np.isfinite(ph['rho'])
    yrs = list(range(0, 200))
    a = np.zeros(200)
    ev = list(range(10, 190, 15))
    Nd = {y: 0. for y in yrs}
    for k, y0 in enumerate(ev):
        a[y0] = a[y0+1] = 1.
        a[y0+2:y0+5] = -.2
        for y in range(y0+2, y0+5):
            Nd[y] = (-1)**k*.3*(k % 4)
    evs, s2 = al.model_events(yrs, a, ev, Nd, 1.)
    c2 = al.conditional_R(evs, 2, .1, nboot=500)
    c3 = al.conditional_R(evs, 3, -.1, nboot=500)
    out['events_handmade'] = {'n': len(evs), 'R2_pred': c2['pred'], 'R3_pred': c3['pred'], 'sigma2': s2}
    assert abs(c2['pred']-.2) < 1e-9 and abs(c3['pred']-.3) < 1e-9
    Nf = al.period_N(ms, tss, 2071, 2100)
    out['period_N'] = {'n': len(Nf), 'E_pos': float(np.mean(np.maximum(Nf, 0))), 'mean': float(np.mean(Nf))}
    assert len(Nf) == 29 and abs(np.mean(Nf)) < .3
    for kind, lo, hi in (('ghcn', 285., 310.), ('gpcp', 1., 8.), ('era5', 285., 310.)):
        idx, val = al.obs_trop_land(kind)
        out['obs_'+kind] = {'first_month': int(idx[0]), 'last_month': int(idx[-1]), 'min': float(np.nanmin(val)), 'max': float(np.nanmax(val))}
        assert lo < np.nanmin(val) and np.nanmax(val) < hi, (kind, out['obs_'+kind])
    shutil.rmtree(SCR)
    p = Path(__file__).resolve().parent/'logs/selftest.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
    print('SELFTEST PASS')


if __name__ == '__main__':
    main()
