#!/usr/bin/env python3
"""Direction C, C2-C4 with S1, S4, S5, S6 (docs/RESEARCH_DESIGN_C_ASYM_20261117.md 5-7; addendum C1), CMIP6 ESMs.

C2: piControl rho of global land (full series, 90 % interval) and f_m = P(rho <= rho_obs) over 10,000 synthetic 57-year records;
    historical members 1959-2014 against the 1959-2014 GCB rho (descriptive). C3: asymmetry of tropical-land T and P in the first
    historical member against GHCN-CAMS (T, 1959-2014), GPCP (P, 1979-2014), ERA5 (T, 1979-2014, sensitivity), and the attribution
    table with the C1 verdict. C4: repaid fraction after the piControl strong events, conditional on the observed post-event ENSO.
Requires K1-K3 passed, addendum C1 frozen and analysis/asym_c1_trendy.json. Output analysis/asym_esm.json (read-only).
Usage: python3 -B asym_esm.py
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import asym_lib as al  # noqa: E402
rl, io, rg = al.rl, al.io, al.rg
OUT = io.ROOT/'analysis/asym_esm.json'
REC = 57                                   # observed non-volcanic years 1959-2024
EVENTS_OBS = {'1987': 2, '1997': 3, '2015': 3}


def load(n):
    p = io.ROOT/'analysis'/n
    io.USED[str(p)] = io.sha(p)
    return json.loads(p.read_text())


def references():
    S, G = load('repay_summary.json'), load('repay_global.json')
    v, t = S['B2']['values'], S['B2']['tropical_land_monthly']
    glob = {'GCB': v['GCB_annual']['rho'], 'CAMS': v['CAMS_surface_monthly']['rho'], 'Jena': v['Jena_monthly']['rho']}
    trop = {'CAMS': t['CAMS_surface']['rho'], 'Jena': t['Jena_r57_v2025']['rho']}
    assert abs(glob['GCB']-G['B2_annual_GCB']['rho']) < 1e-12
    aoni, s_obs = rl.annual_oni(), al.sigma_obs_oni()
    ev = {}
    for y0, h in EVENTS_OBS.items():
        j = G['B1_global']['judgement'][y0]
        assert j['h'] == h, y0
        rec = rl.recovery_years(int(y0), 2024)[:h]
        ev[y0] = {'h': h, 'recovery_years': rec, 'z_obs': float(np.mean([aoni[y] for y in rec])/s_obs),
                  'R_obs_upper': max(r for r in j['R'].values() if r is not None)}
    return glob, trop, ev


def synthetic(a, N, refs):
    rho, ok = [], []
    for i in al.synthetic_draws(len(a), REC):
        c = rl.asym(a[i], N[i])
        ok.append(c[0] > 0)
        rho.append(c[1]/c[0] if c[0] != 0 else np.nan)
    rho, ok = np.array(rho), np.array(ok)
    return {'f': {k: float((rho[ok] <= r).mean()) for k, r in refs.items()}, 'invalid_share': float(1-ok.mean()),
            'synthetic_rho_90': al.q90(rho[ok])}


def c2_class(syn, ref='GCB'):
    if syn['invalid_share'] > 0.10:
        return 'no_clear_el_nino_response'
    f = syn['f'][ref]
    return 'more_symmetric' if f < 0.05 else 'more_asymmetric' if f > 0.95 else 'consistent'


def verdict(classes, yes, yes_name, ok_name):
    use = [c for c in classes if c not in ('no_clear_el_nino_response', 'not_judged')]
    n = len(use)
    v = yes_name if use.count(yes) > n/2 else ok_name if use.count('consistent') > n/2 else 'undetermined'
    return {'verdict': v, 'n_models': len(classes), 'n_usable': n, 'counts': {c: classes.count(c) for c in sorted(set(classes))}}


def full_series(a, N):
    pt = al.asym_point(a, N)
    b = al.paired_boot({'m': a}, N)['m']
    pt.update({k+'_90': al.q90(b[k]) for k in ('c_plus', 'c_minus', 'rho')}, mean_anomaly_90=al.q90(b['mean']))
    return pt


def c4(pc, ev_obs, events=None):
    yrs, a = pc['years'], pc['a']['global_land_PgC']
    sig_N = float(np.std(pc['N'], ddof=1))
    evs, s2 = al.model_events(yrs, a, pc['events'] if events is None else events, pc['Nd'], sig_N)
    out = {'n_events': len(evs), 'n_clear': sum(e['clear'] for e in evs), 'sigma2': s2, 'per_event_obs': {}}
    faster, judged = 0, True
    for y0, e in ev_obs.items():
        r = al.conditional_R(evs, e['h'], e['z_obs'])
        out['per_event_obs'][y0] = r
        if r is None:
            judged = False
            continue
        faster += r['pred_90'][0] > e['R_obs_upper']
    out['class'] = 'not_judged' if not judged else ('faster' if faster >= 2 else 'not_faster')
    out['n_events_faster'] = int(faster)
    return out


def climate_ratio(years, x, N, fit, sel, boot=False):
    """Anomaly of an annual climate series relative to the linear fit-year baseline, regressed on N+ and N- (no intercept)."""
    c = np.polyfit(np.array(fit, float), [x[y] for y in fit], 1)
    an = np.array([x[y]-np.polyval(c, y) for y in sel])
    Nv = np.array([N[y] for y in sel])
    pt = al.asym_point(an, Nv)
    if boot:
        b = al.paired_boot({'x': an}, Nv)['x']
        pt.update(rho_90=al.q90(b['rho']), c_plus_90=al.q90(b['c_plus']), c_minus_90=al.q90(b['c_minus']))
    pt['n'] = len(sel)
    return pt


def obs_climate():
    aoni, nino = rl.annual_oni(), io.nino34_ersst()
    out = {}
    for kind, (lo, hi) in (('ghcn', (1959, 2014)), ('gpcp', (1979, 2014)), ('era5', (1979, 2014))):
        idx, val = al.obs_trop_land(kind)
        x = al.annual(idx, val, 'mean')
        years = list(range(lo, hi+1))
        fit = [y for y, k in zip(years, rl.annual_fit_mask(years, aoni)) if k]
        sel = [y for y in years if y not in rl.VOLC_YEARS]
        out[kind] = climate_ratio(years, x, {y: rg.nino_annual(nino, y) for y in sel}, fit, sel, boot=True)
        out[kind]['period'] = [lo, hi]
    return out


def position(rho, ci):
    return 'within' if ci[0] <= rho <= ci[1] else ('above' if rho > ci[1] else 'below')


def c3_model(m, h0, pc, clim):
    out = {}
    for name, var, key, (lo, hi), kind, conv in (('T', 'tas', 'trop_land_tas', (1959, 2014), 'ghcn', 1.),
                                                 ('P', 'pr', 'trop_land_pr', (1979, 2014), 'gpcp', 86400.),
                                                 ('T_1979', 'tas', 'trop_land_tas', (1979, 2014), 'era5', 1.)):
        hh = al.historical(m, h0, pc['q_m'], pc['scale'], period=(lo, hi))
        mo, s, _ = al.cmip6(m, 'historical', 'Amon', var, h0)
        x = {y: v*conv for y, v in al.annual(mo, s[key], 'mean').items()}
        pt = climate_ratio(list(range(lo, hi+1)), x, dict(zip(hh['years'], hh['N'])), hh['fit'], hh['years'])
        pt['vs_obs'] = position(pt['rho'], clim[kind]['rho_90'])
        out[name] = pt
    pos = [out['T']['vs_obs'], out['P']['vs_obs']]
    out['class'] = ('climate_asymmetry_reproduced' if pos == ['within', 'within'] else
                    'climate_more_symmetric' if 'above' in pos else 'climate_more_asymmetric')
    return out


def s5(m, h0, pc):
    mt, st, _ = al.cmip6(m, 'historical', 'Amon', 'ts', h0)
    mo, so, _ = al.cmip6(m, 'historical', 'Omon', 'tos', h0)
    a1 = dict(zip(mt, al.month_anom(mt, st['nino34_K'], fixed=(1985, 2014))))
    a2 = dict(zip(mo, al.month_anom(mo, so['nino34_tos_degC'], fixed=(1985, 2014))))
    com = [k for k in range(1959*12, 2015*12) if k in a1 and k in a2]
    x1, x2 = np.array([a1[k] for k in com]), np.array([a2[k] for k in com])
    r = {}
    for tag, nino in (('ts', ('Amon', 'ts', 'nino34_K')), ('tos', ('Omon', 'tos', 'nino34_tos_degC'))):
        hh = al.historical(m, h0, pc['q_m'], pc['scale'], nino=nino)
        r[tag] = al.asym_point(hh['a']['global_land_PgC'], hh['N'])['rho']
    return {'member': h0, 'monthly_corr': float(np.corrcoef(x1, x2)[0, 1]), 'sd_ratio_tos_ts': float(x2.std()/x1.std()),
            'rho_historical_ts': r['ts'], 'rho_historical_tos': r['tos']}


def main():
    al.check()
    al.require_checks()
    assert not OUT.exists(), OUT
    P, ex = al.plan()
    glob_refs, trop_refs, ev_obs = references()
    y14, a14, N14 = al.gcb_obs(last=2014)
    rho14 = al.asym_point(a14, N14)['rho']
    C1 = load('asym_c1_trendy.json')['C1_verdict']['verdict']
    clim = obs_climate()
    res = {'design_c_sha256': al.DESIGN_C_SHA, 'addendum_c1_sha256': al.ADD_C1_SHA, 'script_sha256': io.sha(Path(__file__).resolve()),
           'lib_sha256': io.sha(Path(al.__file__).resolve()), 'references': {'global': glob_refs, 'tropical': trop_refs,
           'events_obs': ev_obs, 'rho_obs_1959_2014': rho14, 'C1_verdict': C1}, 'obs_climate': clim, 'models': {}, 'exclusions': ex}
    for m, d in P['models'].items():
        pcm, hm = d['piControl_member'], d['historical_members']
        if not (al.have(m, 'piControl', 'Lmon', 'nbp', pcm) and al.have(m, 'piControl', 'Amon', 'ts', pcm)):
            res['models'][m] = {'status': 'no piControl series'}
            continue
        pc = al.picontrol(m, pcm)
        r = {'piControl_member': pcm, 'first_last_year': pc['first_last_year'], 'n_years_trimmed': pc['n_years_trimmed'],
             'sigma_m': pc['sigma_m'], 'scale': pc['scale'], 'q_m': pc['q_m'], 'n_strong_events': len(pc['events']), 'n_fit': pc['n_fit']}
        g = full_series(pc['a']['global_land_PgC'], pc['N'])
        g.update(synthetic(pc['a']['global_land_PgC'], pc['N'], glob_refs))
        t = full_series(pc['a']['tropical_land_PgC'], pc['N'])
        t.update(synthetic(pc['a']['tropical_land_PgC'], pc['N'], trop_refs))
        r.update(C2_global=g, C2_class=c2_class(g), S1_classes={k: c2_class(g, k) for k in ('CAMS', 'Jena')},
                 C2_tropical=t, S1_tropical_classes={k: c2_class(t, k) for k in trop_refs})
        r['C4'] = c4(pc, ev_obs)
        ys = set(pc['years'])
        r['S6_C4'] = c4(pc, ev_obs, events=[y for y in al.strong_events(pc['eps'], 1.5, set(pc['y_all'])) if y in ys and y+1 in ys])
        pc3 = al.picontrol(m, pcm, baseline='cubic')
        syn3 = synthetic(pc3['a']['global_land_PgC'], pc3['N'], {'GCB': glob_refs['GCB']})
        r['S4'] = {'f_GCB': syn3['f']['GCB'], 'invalid_share': syn3['invalid_share'], 'C2_class': c2_class(syn3), 'C4': c4(pc3, ev_obs)}
        hist = []
        for h in hm:
            if al.have(m, 'historical', 'Lmon', 'nbp', h) and al.have(m, 'historical', 'Amon', 'ts', h):
                hh = al.historical(m, h, pc['q_m'], pc['scale'])
                pt = al.asym_point(hh['a']['global_land_PgC'], hh['N'])
                hist.append({'member': h, 'c_plus': pt['c_plus'], 'rho': pt['rho'] if pt['c_plus'] > 0 else None})
        val = [x['rho'] for x in hist if x['rho'] is not None]
        r['C2_historical'] = {'members': hist, 'share_le_obs_1959_2014': float(np.mean([v <= rho14 for v in val])) if val else None}
        h0 = hm[0] if hm else None
        if h0 and al.have(m, 'historical', 'Lmon', 'nbp', h0) and all(al.have(m, 'historical', 'Amon', v, h0) for v in ('tas', 'pr', 'ts')):
            r['C3'] = c3_model(m, h0, pc, clim)
        if h0 and al.have(m, 'historical', 'Omon', 'tos', h0) and al.have(m, 'historical', 'Amon', 'ts', h0):
            r['S5'] = s5(m, h0, pc)
        res['models'][m] = r
        print(m, r['C2_class'], r['C4']['class'], r.get('C3', {}).get('class'), flush=True)
    ms = [v for v in res['models'].values() if 'C2_class' in v]
    res['C2_verdict'] = verdict([v['C2_class'] for v in ms], 'more_symmetric', 'ESM_symmetric', 'ESM_reproduce')
    res['S1_verdicts'] = {k: verdict([v['S1_classes'][k] for v in ms], 'more_symmetric', 'ESM_symmetric', 'ESM_reproduce') for k in ('CAMS', 'Jena')}
    res['S4_C2_verdict'] = verdict([v['S4']['C2_class'] for v in ms], 'more_symmetric', 'ESM_symmetric', 'ESM_reproduce')
    for tag, key in (('C4_verdict', lambda v: v['C4']['class']), ('S6_C4_verdict', lambda v: v['S6_C4']['class']),
                     ('S4_C4_verdict', lambda v: v['S4']['C4']['class'])):
        cl = [key(v) for v in ms]
        use = [c for c in cl if c != 'not_judged']
        res[tag] = {'verdict': 'ESM_repay_too_fast' if use and use.count('faster') > len(use)/2 else 'not_detected',
                    'n_judged': len(use), 'counts': {c: cl.count(c) for c in sorted(set(cl))}}
    c3 = [v['C3']['class'] for v in ms if 'C3' in v]
    maj = lambda c: c3.count(c) > len(c3)/2  # noqa: E731
    attr = ('land_processes' if C1 == 'land_models_symmetric' and maj('climate_asymmetry_reproduced') else
            'esm_climate' if C1 == 'land_models_reproduce' and maj('climate_more_symmetric') else
            'both' if C1 == 'land_models_symmetric' and maj('climate_more_symmetric') else 'undetermined')
    res['C3_attribution'] = {'attribution': attr, 'C1_verdict': C1, 'n_esm': len(c3), 'counts': {c: c3.count(c) for c in sorted(set(c3))}}
    res['inputs_sha256'] = io.USED
    OUT.write_text(json.dumps(res, indent=1, default=float))
    OUT.chmod(0o444)
    print(json.dumps({k: res[k] for k in ('C2_verdict', 'C4_verdict', 'C3_attribution')}))
    print('OUTPUT sha256', io.sha(OUT))


if __name__ == '__main__':
    main()
