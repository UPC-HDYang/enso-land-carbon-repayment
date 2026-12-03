"""Numbers of the asymmetry letter (direction C), read from manuscript_asym/source_data (sha256 checked against SHA256SUMS) and the
frozen design files. Every value is a string for the text; asserts stop the build if a stated verdict does not hold."""
import hashlib
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
SD, EC = ROOT.parent/'analysis', ROOT.parent
GTCO2 = 3.664
DESIGN_C = ('RESEARCH_DESIGN_C_ASYM_20261117.md', 'c0d4abc0')
ADD_C1 = ('ADDENDUM_C1_ASYM_IMPLEMENTATION_20261117.md', '662ccabd')


import sys
sys.path.insert(0, str(EC/'code'))
from design_provenance import frozen_hash


def sha(p):
    if Path(p).parent == EC/'docs' and Path(p).suffix == '.md':
        return frozen_hash(p)
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def J(n):
    return json.loads((SD/n).read_text())


def f(x, d=2):
    s = ('%.'+str(d)+'f') % x
    if s.startswith('-') and float(s) == 0:
        s = s[1:]
    return '−'+s[1:] if s.startswith('-') else s


def lab(s):
    """Display label of a class name."""
    return 'no clear El Niño response' if s == 'no_clear_el_nino_response' else s.replace('_', ' ')


def rng(a, b, d=2):
    return '%s–%s' % (f(a, d), f(b, d)) if a >= 0 else '%s to %s' % (f(a, d), f(b, d))


def ci(v, d=2):
    return rng(v[0], v[1], d)


def check_sums():
    for line in (SD/'SHA256SUMS').read_text().splitlines():
        if line.strip():
            h, n = line.split()
            assert sha(SD/n) == h, n


def as_values():
    check_sums()
    V = {}
    for key, (fn, pre) in (('sha_design', DESIGN_C), ('sha_add', ADD_C1)):
        V[key] = sha(EC/fn if (EC/fn).exists() else EC/'docs'/fn)      # project layout, or docs/ in the data-and-code bundle
        assert V[key].startswith(pre), fn
    K12, K3, C, E, F = J('asym_check_k12.json'), J('asym_check_k3.json'), J('asym_c1_trendy.json'), J('asym_esm.json'), J('asym_future.json')
    S, SL = J('repay_summary.json'), J('repay_slope_ci.json')
    assert K12['pass'] and K3['pass']
    for d in (C, E, F):
        assert d['design_c_sha256'] == V['sha_design'] and d['addendum_c1_sha256'] == V['sha_add']
    # observations (direction B)
    v = S['B2']['values']
    V['rho_g'], V['rho90_g'] = f(v['GCB_annual']['rho']), ci(v['GCB_annual']['rho_90'])
    V['rho_c'], V['rho_j'] = f(v['CAMS_surface_monthly']['rho']), f(v['Jena_monthly']['rho'])
    V['rhopct'] = '%s%%–%s%%' % (f(100*min(x['rho'] for x in v.values()), 0), f(100*max(x['rho'] for x in v.values()), 0))
    V['cp_obs'], V['cp90_obs'] = f(SL['point']['c_plus']), ci(SL['c_plus_90'])
    V['cm_obs'], V['cm90_obs'] = f(SL['point']['c_minus']), ci(SL['c_minus_90'])
    V['n_yr'] = str(C['n_years'])
    # C1
    c1 = C['C1']
    dg = {k: x for k, x in c1.items() if k not in ('gcb', 'Multi-model mean')}
    vd = C['C1_verdict']
    assert vd['verdict'] == 'land_models_symmetric' and C['S3_verdict']['verdict'] == 'land_models_symmetric'
    V['n_dgvm'], V['n_dgvm_use'] = str(vd['n_models']), str(vd['n_usable'])
    V['n_dgvm_sym'], V['n_dgvm_con'] = str(vd['counts']['more_symmetric']), str(vd['counts']['consistent'])
    V['n_dgvm_noresp'] = str(vd['counts']['no_clear_el_nino_response'])
    assert vd['counts'].get('more_asymmetric', 0) == 0
    cp = np.array([x['c_plus'] for x in dg.values()])
    cm = np.array([x['c_minus'] for x in dg.values()])
    V['cp_dgvm_med'], V['cp_dgvm_rng'] = f(np.median(cp)), rng(cp.min(), cp.max())
    V['cm_dgvm_med'], V['cm_dgvm_rng'] = f(np.median(cm)), rng(cm.min(), cm.max())
    lo = SL['c_plus_90'][0]
    V['n_dgvm_cp_below'] = str(sum(x['c_plus_90'][1] < lo for x in dg.values()))
    V['n_dgvm_cm_within'] = str(sum(SL['c_minus_90'][0] <= x['c_minus'] <= SL['c_minus_90'][1] for x in dg.values()))
    V['n_dgvm_cm_above'] = str(sum(x['c_minus'] > SL['c_minus_90'][1] for x in dg.values()))
    V['cp_frac'] = f(np.median(cp)/SL['point']['c_plus'])
    mm = c1['Multi-model mean']
    V['rho_mmm'], V['rho90_mmm'] = f(mm['rho']), ci(mm['rho_90'])
    V['cp_mmm'], V['cm_mmm'] = f(mm['c_plus']), f(mm['c_minus'])
    V['ma_dgvm_med'], V['ma_gcb'] = f(np.median([x['mean_anomaly'] for x in dg.values()])), f(c1['gcb']['mean_anomaly'])
    s3 = C['S3_verdict']
    V['s3_sym'], V['s3_use'] = str(s3['counts']['more_symmetric']), str(s3['n_usable'])
    V['s2_rng'], V['n_ocean'] = ci(C['S2']['rho_obs_range']), str(C['S2']['n_products'])
    # C2
    es = {k: m for k, m in E['models'].items() if 'C2_global' in m}
    v2 = E['C2_verdict']
    assert v2['verdict'] == 'undetermined'
    V['n_esm'], V['n_esm_use'] = str(len(es)), str(v2['n_usable'])
    V['n_esm_sym'], V['n_esm_con'] = str(v2['counts']['more_symmetric']), str(v2['counts']['consistent'])
    assert v2['counts'].get('more_asymmetric', 0) == 0
    rho_e = np.array([m['C2_global']['rho'] for m in es.values() if m['C2_class'] != 'no_clear_el_nino_response'])
    V['rho_esm_rng'], V['rho_esm_med'] = rng(rho_e.min(), rho_e.max()), f(np.median(rho_e))
    V['n_esm_above'] = str(sum(m['C2_global']['rho_90'][0] > E['references']['global']['GCB'] for m in es.values()))
    fm = [m['C2_global']['f']['GCB'] for m in es.values() if m['C2_class'] == 'consistent']
    V['f_con_rng'] = rng(min(fm), max(fm))
    cpe = np.array([m['C2_global']['c_plus'] for m in es.values() if m['C2_class'] != 'no_clear_el_nino_response'])
    V['cp_esm_med'], V['cp_esm_rng'] = f(np.median(cpe)), rng(cpe.min(), cpe.max())
    V['n_esm_cp_below'] = str(sum(m['C2_global']['c_plus_90'][1] < lo for m in es.values()))
    s1 = E['S1_verdicts']
    V['s1c_sym'], V['s1c_use'], V['s1c_v'] = str(s1['CAMS']['counts']['more_symmetric']), str(s1['CAMS']['n_usable']), s1['CAMS']['verdict']
    assert s1['CAMS']['verdict'] == 'ESM_symmetric' and s1['Jena']['verdict'] == 'undetermined'
    s4 = E['S4_C2_verdict']
    assert s4['verdict'] == 'ESM_symmetric'
    V['s4_sym'], V['s4_use'] = str(s4['counts']['more_symmetric']), str(s4['n_usable'])
    nofx = [k for k, m in E['models'].items() if 'C2_global' not in m]
    V['n_esm_nopc'] = str(len(nofx))
    # C3
    oc = E['obs_climate']
    V['rhoT_obs'], V['rhoT90_obs'] = f(oc['ghcn']['rho']), ci(oc['ghcn']['rho_90'])
    V['rhoT_era5'], V['rhoT90_era5'] = f(oc['era5']['rho']), ci(oc['era5']['rho_90'])
    V['rhoP90_obs'] = ci(oc['gpcp']['rho_90'], 1)
    a3 = E['C3_attribution']
    assert a3['attribution'] == 'undetermined' and a3['C1_verdict'] == 'land_models_symmetric'
    V['n_c3'] = str(a3['n_esm'])
    V['n_c3_rep'] = str(a3['counts']['climate_asymmetry_reproduced'])
    V['n_c3_sym'] = str(a3['counts']['climate_more_symmetric'])
    V['n_c3_asym'] = str(a3['counts']['climate_more_asymmetric'])
    # C4
    v4 = E['C4_verdict']
    assert v4['verdict'] == 'not_detected'
    V['n_c4'], V['n_c4_fast'] = str(v4['n_judged']), str(v4['counts']['faster'])
    fast = sorted(k for k, m in es.items() if m['C4']['class'] == 'faster')
    V['c4_fast_models'] = ' and '.join(fast)
    ev = E['references']['events_obs']
    V['z1987'], V['z1997'], V['z2015'] = (f(ev[y]['z_obs']) for y in ('1987', '1997', '2015'))
    V['s6_fast'], V['s6_n'] = str(E['S6_C4_verdict']['counts'].get('faster', 0)), str(E['S6_C4_verdict']['n_judged'])
    # C5
    o = F['obs']
    V['dc_obs'], V['dc90_obs'] = f(o['c_plus_minus_c_minus']), ci(o['c_plus_minus_c_minus_90'])
    V['Epos_obs'] = f(o['E_pos_1985_2014'])
    rat = {s: [F['models'][m][s]['E_pos_fut']/F['models'][m]['E_pos_hist']-1 for m in F['models'] if s in F['models'][m]] for s in ('ssp245', 'ssp585')}
    V['n_c5'] = str(F['ssp585']['n_models'])
    for s, t in (('ssp245', '245'), ('ssp585', '585')):
        V['dE_rng_'+t] = '%s%% to +%s%%' % (f(100*min(rat[s]), 0), f(100*max(rat[s]), 0))
        d = F[s]['dM_2071_2100_PgC_yr']
        V['dM_med_'+t], V['dM_rng_'+t] = f(d['median'], 2), rng(d['p10'], d['p90'])
        cu = F[s]['cumulative_2015_2100_PgC']
        V['cum_med_'+t], V['cum_rng_'+t] = f(cu['median'], 1), rng(cu['p10'], cu['p90'], 1)
        V['cumgt_med_'+t] = f(cu['median']*GTCO2, 0)
        own = F[s]['model_own_dM_2071_2100_PgC_yr']
        V['own_rng_'+t] = rng(own['p10'], own['p90'])
    V['impl_ma'], V['obs_ma'] = f(o['consistency']['implied_mean_anomaly_1959_2024']), f(o['consistency']['mean_anomaly_B'])
    # tables for the Supporting Information
    V['_t_dgvm'] = [[k, f(x['c_plus']), ci(x['c_plus_90']), f(x['c_minus']), ci(x['c_minus_90']), f(x['rho']), ci(x['rho_90']),
                     lab(x.get('class', ''))] for k, x in sorted(c1.items(), key=lambda kv: (kv[0] == 'gcb', kv[0] == 'Multi-model mean', kv[0].lower()))]
    rows = []
    for k, m in sorted(E['models'].items(), key=lambda kv: kv[0].lower()):
        if 'C2_global' not in m:
            if 'ssp585' in F['models'].get(k, {}):
                rows.append([k]+['–']*6+['future analysis only', '–'])
            continue
        g = m['C2_global']
        rows.append([k, m['piControl_member'], '%d–%d' % tuple(m['first_last_year']), f(g['c_plus']), f(g['c_minus']), '%s (%s)' % (f(g['rho']), ci(g['rho_90'])),
                     f(g['f']['GCB'], 3), lab(m['C2_class']), lab(m['C4']['class'])])
    V['_t_esm'] = rows
    import csv
    with (SD/'cmip6_datasets.csv').open(encoding='utf-8') as fh:
        ds = list(csv.DictReader(fh))
    V['n_ds_proc'] = str(sum(r['table_id'] not in ('fx', 'Ofx') for r in ds))
    V['n_ds_fx'] = str(sum(r['table_id'] in ('fx', 'Ofx') for r in ds))
    V['n_ds_models'] = str(len({r['source_id'] for r in ds}))
    cit = J('cmip6_citations.json')
    short = {'Creative Commons Attribution 4.0 International License (CC BY 4.0)': 'CC BY 4.0', 'CC0 1.0 Universal (CC0 1.0) Public Domain Dedication': 'CC0 1.0'}
    bylic = {}
    for e in cit['experiment_level'].values():
        for x in e['licence']:
            bylic.setdefault(short[x], set()).add(e['source'])
    main = max(bylic, key=lambda k: len(bylic[k]))
    V['cmip6_lic'] = main+''.join(' or, for %s, %s' % (' and '.join(sorted(bylic[o])), o) for o in sorted(bylic) if o != main)
    V['n_cmip6_cit'] = str(len(cit['model_mip']))
    assert {m['source'] for m in cit['model_mip'].values()} == {r['source_id'] for r in ds}
    V['n_esm_fut_only'] = str(sum(r[7] == 'future analysis only' for r in rows))
    V['esm_fut_only'] = ' and '.join(r[0] for r in rows if r[7] == 'future analysis only')
    return V, (C, E, F)


if __name__ == '__main__':
    V, _ = as_values()
    for k in sorted(V):
        if not k.startswith('_'):
            print(k, '=', V[k])
