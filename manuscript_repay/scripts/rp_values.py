"""Numbers of the repayment manuscript (direction B), read from manuscript_repay/source_data (sha256 checked) and the frozen design files.
Every value is a string for the text; asserts stop the build if a stated fact does not hold."""
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SD, EC = ROOT.parent/'analysis', ROOT.parent
GTCO2 = 3.664


import sys
sys.path.insert(0, str(EC/'code'))
from design_provenance import frozen_hash


def sha(p):
    if Path(p).parent == EC/'docs' and Path(p).suffix == '.md':
        return frozen_hash(p)
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def doc(fn):
    """A frozen document: project layout, or docs/ in the data-and-code bundle."""
    return EC/fn if (EC/fn).exists() else EC/'docs'/fn


def J(n):
    return json.loads((SD/n).read_text())


def f(x, d=2):
    s = ('%.'+str(d)+'f') % x
    if s.startswith('-') and float(s) == 0:
        s = s[1:]
    return '−'+s[1:] if s.startswith('-') else s


def rng(a, b, d=2):
    return '%s–%s' % (f(a, d), f(b, d)) if a >= 0 else '%s to %s' % (f(a, d), f(b, d))


def pct(x, d=0):
    return f(100*x, d)+'%'


def rp_values():
    for line in (SD/'SHA256SUMS').read_text().split('\n'):
        if line.strip():
            h, n = line.split()
            assert sha(SD/n) == h, n
    G, P, Fi, S, C = J('repay_global.json'), J('repay_products.json'), J('repay_fire.json'), J('repay_summary.json'), J('repay_check.json')
    assert C['all_pass']
    V = {}
    st = G['setup']
    V['sig2'], V['f_reup'], V['n_fit'] = f(st['sigma2_PgC']), pct(st['reuptake_f_per_yr'], 1), str(len(st['fit_years_Bm']))
    an = J('repay_figdata.json')['annual']                      # descriptive: variability of the fit-year anomalies (Fig. 1b)
    fa = [x for x, ok in zip(an['anom_Bm'], an['fit_year']) if ok]
    assert len(fa) == len(st['fit_years_Bm'])
    m_ = sum(fa)/len(fa)
    V['sd_fit'] = f((sum((x-m_)**2 for x in fa)/(len(fa)-1))**.5)
    V['sink1524'] = f(st['mean_residual_sink_2015_2024'])
    j, ev, orng = G['B1_global']['judgement'], G['B1_global']['events'], G['B1_global']['ocean_products']['R_range']
    assert j['1987']['class'] == 'not_repaid' and j['1997']['class'] == 'partial' and j['2015']['class'] == 'not_repaid'
    assert j['1972']['class'] == 'loss_not_clear' and j['2009']['class'] == 'loss_not_clear'
    for y in ('1987', '1997', '2015'):
        R = [v for v in j[y]['R'].values() if v is not None]
        V['R%s' % y] = rng(min(R), max(R))
        V['Rpct%s' % y] = ('%s–%s%%' % (f(100*min(R), 0), f(100*max(R), 0))) if min(R) >= 0 else '%s to %s' % (pct(min(R)), pct(max(R)))
        V['L%s' % y], V['D%s' % y], V['h%s' % y] = f(j[y]['L_Bm']), f(j[y]['D_Bm']), str(j[y]['h'])
        V['Dgt%s' % y] = f(j[y]['D_Bm']*GTCO2, 1)
        V['oni%s' % y] = f(j[y]['mean_ONI_recovery'])
        V['oc%s' % y] = rng(orng[y]['min'], orng[y]['max'])
        V['Rc%s' % y] = f(j[y]['R_corr_Bm'])
    V['noc'] = str(orng['2015']['n'])
    V['oc2015max'] = f(orng['2015']['max'])
    V['L1972'], V['L2009'] = f(j['1972']['L_Bm']), f(j['2009']['L_Bm'])
    p = G['B1_global']['pooled_R2']
    V['pool'], V['pool80'], V['poolpct'] = f(p['mean']), rng(*p['p10_p90']), pct(p['mean'])
    V['pool80pct'] = '%s–%s%%' % (f(100*p['p10_p90'][0], 0), f(100*p['p10_p90'][1], 0))
    V['unrepaid_pct'] = pct(1-p['mean'])
    b2 = G['B2_annual_GCB']
    V['cplus'], V['cminus'] = f(b2['c_plus']), f(b2['c_minus'])
    three = S['B2']['values']
    rho = [v['rho'] for v in three.values()]
    V['rho_lo'], V['rho_hi'] = f(min(rho)), f(max(rho))
    V['rhopct'] = '%s–%s%%' % (f(100*min(rho), 0), f(100*max(rho), 0))
    for k, t in (('GCB_annual', 'g'), ('CAMS_surface_monthly', 'c'), ('Jena_monthly', 'j')):
        v = three[k]
        V['rho_'+t], V['rho90_'+t] = f(v['rho']), rng(*v['rho_90'])
        V['ma_'+t], V['ma90_'+t] = f(v['mean_anomaly_PgC_yr']), rng(*v['mean_anomaly_90'])
        assert v['rho_90'][1] < 1
    assert S['B2']['rho'] == 'below' and S['B2']['mean_anomaly'] == 'not_detected'
    tr = S['B2']['tropical_land_monthly']
    V['rhot_c'], V['rhot90_c'] = f(tr['CAMS_surface']['rho']), rng(*tr['CAMS_surface']['rho_90'])
    V['rhot_j'], V['rhot90_j'] = f(tr['Jena_r57_v2025']['rho']), rng(*tr['Jena_r57_v2025']['rho_90'])
    V['ma_share'] = pct(S['B2']['GCB_mean_anomaly_share_of_2015_2024_sink'])
    V['n_yr'] = str(three['GCB_annual']['n'])
    b4 = G['B4_global']['baselines']
    assert G['B4_global']['class'] == 'partial'
    V['b4L_m'], V['b4L_2'] = f(b4['Bm']['L']), f(b4['B2']['L'])
    V['b4P_m'], V['b4P_2'] = f(b4['Bm']['P_18mo']), f(b4['B2']['P_18mo'])
    V['b4R_m'], V['b4R_2'] = f(b4['Bm']['R_18mo']), f(b4['B2']['R_18mo'])
    V['b4D_m'], V['b4D_2'] = f(b4['Bm']['D_18mo']), f(b4['B2']['D_18mo'])
    V['b4Rpct'] = '%s–%s%%' % (f(100*b4['B2']['R_18mo'], 0), f(100*b4['Bm']['R_18mo'], 0))
    V['b4D_abs'] = '%s–%s' % (f(b4['Bm']['D_18mo'], 1), f(b4['B2']['D_18mo'], 1))
    V['b4Dgt'] = '%s–%s' % (f(b4['Bm']['D_18mo']*GTCO2, 1), f(b4['B2']['D_18mo']*GTCO2, 1))
    V['b4Dbud'] = '%s–%s%%' % (f(100*b4['Bm']['D_18mo']*GTCO2/170, 0), f(100*b4['B2']['D_18mo']*GTCO2/130, 0))
    V['b4Rcams'] = f(b4['Bm']['R_18mo_cams_ocean'])
    V['cm_ratio'] = f(G['B4_global']['carbon_monitor_scale_GCB_over_CM_2019_2024'], 3)
    V['b4cal'], V['b4ann'] = f(G['B4_global']['diag_calendar_2023_2024_monthly_vs_annual_Bm']), f(G['B4_global']['annual_two_year_2023_2024_Bm'])
    pp = P['B4_products']['per_product']
    V['b4pc_g'], V['b4pt_g'] = f(pp['CAMS_surface']['global_land']['R']), f(pp['CT2026']['global_land']['R'])
    V['b4pc_t'], V['b4pt_t'] = f(pp['CAMS_surface']['tropical_land']['R']), f(pp['CT2026']['tropical_land']['R'])
    V['b4pc_L'], V['b4pt_L'] = f(pp['CAMS_surface']['global_land']['L']), f(pp['CT2026']['global_land']['L'])
    b1p = P['B1_products']
    gl, tl = b1p['2015']['global_land'], b1p['2015']['tropical_land']
    assert gl['class'] == 'not_repaid' and tl['class'] == 'undetermined' and P['B3']['2015']['class'] == 'mainly_tropical'
    V['p15g'] = rng(min(gl['R_by_product'].values()), max(gl['R_by_product'].values()))
    V['p15t'] = rng(min(tl['R_by_product'].values()), max(tl['R_by_product'].values()))
    saf = b1p['2015']['S_Africa']['R_by_product']
    assert b1p['2015']['S_Africa']['class'] == 'not_repaid'
    V['p15saf'] = rng(min(saf.values()), max(saf.values()))
    g97, t97 = b1p['1997']['global_land']['R_by_product'], b1p['1997']['tropical_land']['R_by_product']
    V['p97g_c'], V['p97g_j'] = f(g97['CAMS_surface']), f(g97['Jena_r57_v2025'])
    V['p97t_c'], V['p97t_j'] = f(t97['CAMS_surface']), f(t97['Jena_r57_v2025'])
    e97 = P['products']['CAMS_surface']['events']['1997']['global_land']
    V['p97g_c_q'], V['p97g_c_l'] = f(e97['R_quadratic']['3']), f(e97['R_local']['3'])
    short = [n for n, d in P['products'].items() if d['short_record_descriptive']]
    assert sorted(short) == ['CAMS_satellite', 'MIP_LNLGOGIS_EnsMean'], short
    for y in ('2015', '2023'):
        e = Fi['events'][y]
        V['fs%s' % y], V['ff%s' % y] = f(e['fire_anomaly_PgC']['slow']), f(e['fire_anomaly_PgC']['fast'])
        V['fsp%s' % y], V['ffp%s' % y] = pct(e['share_of_L']['slow']), pct(e['share_of_L']['fast'])
        V['fL%s' % y] = f(e['L_median'])
    V['fire97'] = f(Fi['events']['1997']['total_PgC'])
    dg = G['B6_dgvm']['summary']
    for y in ('1972', '1987', '1997', '2015'):
        V['dg%s' % y], V['dgn%s' % y] = f(dg[y]['median_R']), str(dg[y]['n_models_clear_loss'])
        V['dgq%s' % y] = rng(*dg[y]['q25_q75'])
    V['n_dgvm'] = str(sum(1 for n in G['B6_dgvm']['per_model'] if n != 'Multi-model mean'))
    V['chk1'] = '%.0e' % max(v['rel_diff'] for v in C['check1'].values())
    V['chk2'] = '%.0e' % max(v['rel_diff'] for v in C['check2'].values())
    V['sha_design'], V['sha_add'] = sha(doc('RESEARCH_DESIGN_B_REPAY_20261110.md')), sha(doc('ADDENDUM_B1_REPAY_IMPLEMENTATION_20261110.md'))
    assert V['sha_design'].startswith('0a911225') and V['sha_add'].startswith('1505d697')
    rows = []
    for y in ('1972', '1987', '1997', '2009', '2015'):
        jj, e = j[y], ev[y]['Bm']
        rec = e.get('recovery_years') or []
        R = jj.get('R') or {}
        cell = lambda k: '–' if R.get(k) is None else f(R[k])  # noqa: E731
        cls = {'not_repaid': 'not repaid', 'partial': 'partly repaid', 'loss_not_clear': 'loss not clear', 'repaid': 'repaid',
               'undetermined': 'undetermined'}[jj['class']]
        rows.append(['%s–%s' % (y, str(int(y)+1)[2:]), f(jj['L_Bm']), '%d–%d (%s%s)' % (rec[0], rec[-1], '+' if jj['mean_ONI_recovery'] > 0 else '', f(jj['mean_ONI_recovery'])),
                     cell('Bm'), cell('B2'), cell('B3'), V.get('oc'+y, '–') if jj['class'] != 'loss_not_clear' else '–',
                     f(jj['D_Bm']) if jj.get('D_Bm') is not None else '–', cls])
    rows.append(['2023–24*', f(b4['Bm']['L']), 'Jan 2025–Jun 2026', f(b4['Bm']['R_18mo']), f(b4['B2']['R_18mo']), '–', '–',
                 f(b4['Bm']['D_18mo']), 'partly repaid (truncated)'])
    V['_table1'] = rows
    post_hoc(V, b4, pp)
    slope_ci(V, b2)
    return V, (G, P, Fi, S)


def slope_ci(V, b2):
    """Addendum B4: 90 % intervals of c+ and c- for Fig. 2a only, from the same bootstrap samples as rho (descriptive)."""
    SL = J('repay_slope_ci.json')
    V['sha_b4'] = sha(doc('ADDENDUM_B4_REPAY_SLOPE_CI_20261111.md'))
    assert SL['addendum_b4_sha256'] == V['sha_b4'] and SL['design_sha256'] == V['sha_design']
    assert abs(SL['point']['c_plus']-b2['c_plus']) < 1e-12 and abs(SL['point']['c_minus']-b2['c_minus']) < 1e-12
    assert SL['check']['rho_90_reproduced'] == b2['rho_90'] and SL['check']['mean_anomaly_90_reproduced'] == b2['mean_anomaly_90']
    V['cp90'], V['cm90'] = rng(*SL['c_plus_90']), rng(*SL['c_minus_90'])


REG = {'global_land': 'Global land', 'tropical_land': 'Tropical land', 'SA_tropical': 'South American Tropical', 'N_Africa': 'Northern Africa',
       'S_Africa': 'Southern Africa', 'Trop_Asia': 'Tropical Asia', 'tropical_high_biomass_agb2015_ge150': 'Tropical, AGB ≥ 150 Mg ha<sup>−1</sup>',
       'tropical_other': 'Tropical, AGB under 150 Mg ha<sup>−1</sup>'}
VCLS = {'recovered': 'recovered', 'not_recovered': 'not recovered', 'partial': 'partly recovered', None: 'deficit not clear'}


def post_hoc(V, b4, pp):
    """Addenda B2 (own inversion for 2023-2025) and B3 (vegetation optical depth and biomass): written after the main results were
    known, before these quantities were computed; descriptive only."""
    O, B = J('repay_own2025.json'), J('repay_biomass.json')
    V['sha_b2'], V['sha_b3'] = sha(doc('ADDENDUM_B2_REPAY_OWN2025_20261110.md')), sha(doc('ADDENDUM_B3_REPAY_BIOMASS_20261110.md'))
    assert O['addendum_b2_sha256'] == V['sha_b2'] and B['addendum_b3_sha256'] == V['sha_b3']
    assert O['design_sha256'] == B['design_sha256'] == V['sha_design']
    oa, on = O['configs']['all'], O['configs']['noOGind']
    for k, t in (('global_land', 'g'), ('tropical_land', 't')):
        V['o_L'+t], V['o_P'+t], V['o_R'+t], V['o_D'+t], V['o_Rn'+t] = f(oa[k]['L']), f(oa[k]['P']), f(oa[k]['R']), f(oa[k]['D']), f(on[k]['R'])
        assert abs(oa[k]['R']-on[k]['R']) < 0.03
    assert oa['tropical_land']['P'] > 0.9*oa['global_land']['P']                       # the 2025 payback is almost all tropical
    assert b4['Bm']['L'] <= oa['global_land']['L'] <= b4['B2']['L']                      # loss inside the range of the monthly budget
    assert pp['CT2026']['global_land']['R'] < oa['global_land']['R'] < b4['B2']['R_18mo']  # R inside the range of the other estimates
    V['o_Rsa'], V['o_Rsaf'], V['o_Pta'] = f(oa['SA_tropical']['R']), f(oa['S_Africa']['R']), f(-oa['Trop_Asia']['P'])
    V['o_Rpct'] = pct(oa['global_land']['R'])
    assert oa['SA_tropical']['R'] > 0.5 and oa['S_Africa']['R'] < 0.1
    assert all(c['Trop_Asia']['P'] < 0 and c['N_Africa']['L'] < 0 for c in (oa, on))
    V['_table2'] = [[REG[k], f(oa[k]['a2023']), f(oa[k]['a2024']), f(oa[k]['L']), f(oa[k]['P']), '–' if oa[k]['R'] is None else f(oa[k]['R']),
                   f(oa[k]['D']), '–' if on[k]['R'] is None else f(on[k]['R'])]
                  for k in ('global_land', 'tropical_land', 'SA_tropical', 'N_Africa', 'S_Africa', 'Trop_Asia')]
    lv, n = B['lvod'], B['n_cells']
    tl, hb, sa = lv['tropical_land'], lv['tropical_high_biomass_agb2015_ge150'], lv['SA_tropical']
    m = tl['main_base_2013_2014']
    assert m['clear_deficit'] and m['class_R3'] == 'not_recovered' and not tl['sens_base_2014']['clear_deficit']
    assert not any(x[b]['clear_deficit'] for x in (hb, sa) for b in ('main_base_2013_2014', 'sens_base_2014'))
    V['bv_n'], V['bv_nhb'], V['bv_nta'] = '{:,}'.format(n['tropical_land']), '{:,}'.format(n['tropical_high_biomass_agb2015_ge150']), str(n['Trop_Asia'])
    V['bv_nlo'] = '{:,}'.format(n['tropical_other'])
    assert n['tropical_other']+n['tropical_high_biomass_agb2015_ge150'] == n['tropical_land']
    V['bv_dpct'], V['bv_dsig'] = pct(-m['deficit_2016']/m['baseline'], 1), f(-m['deficit_2016']/tl['sigma_2011_2014'])
    V['bv_R1'], V['bv_R2'], V['bv_R3'] = (f(m['R'][h]) for h in ('1', '2', '3'))
    for k, t in (('SA_tropical', 'sa'), ('tropical_high_biomass_agb2015_ge150', 'hb')):
        s = [lv[k]['series'][str(y)] for y in range(2011, 2025)]
        assert sum(b < a for a, b in zip(s, s[1:])) >= 11                                    # falls in at least 11 of 13 steps
        V['bv_decl_'+t] = pct(1-s[-1]/s[0], 1)
    s = tl['series']
    trend = (s['2013']-s['2024'])/11*5.5/(-m['deficit_2016'])                             # 2013-2024 mean decline carried over 2013.5-2019
    assert 0.8 < trend < 1.3, trend
    V['bv_trend'] = f(trend, 1)
    V['bv_r24'] = f(tl['event_2023']['ratio_to_2015_16_deficit'])
    lo = lv['tropical_other']
    assert all(lo[b]['class_R3'] == 'partial' for b in ('main_base_2013_2014', 'sens_base_2014'))
    V['bv_lo_sig'] = f(-lo['main_base_2013_2014']['deficit_2016']/lo['sigma_2011_2014'], 1)
    V['bv_lo_R1'], V['bv_lo_R3'] = f(lo['main_base_2013_2014']['R']['1']), f(lo['main_base_2013_2014']['R']['3'])
    assert lo['main_base_2013_2014']['R']['1'] > 1
    cmax = max(abs(c[k])/c['series_Mg_ha']['2015'] for c in B['cci_agb'].values() for k in ('change_2015_2016', 'change_2016_2019', 'change_2022_2024'))
    assert cmax < 0.01
    V['cci_max'] = pct(cmax, 1)
    rows = []
    for k in ('tropical_land', 'tropical_high_biomass_agb2015_ge150', 'tropical_other', 'SA_tropical', 'N_Africa', 'S_Africa', 'Trop_Asia'):
        x, mm, ss = lv[k], lv[k]['main_base_2013_2014'], lv[k]['sens_base_2014']
        R = mm['R'] if mm['clear_deficit'] else {}
        rows.append([REG[k], '{:,}'.format(n[k]), f(mm['deficit_2016'], 4), f(-mm['deficit_2016']/x['sigma_2011_2014']),
                     *('–' if R.get(h) is None else f(R[h]) for h in ('1', '2', '3')), VCLS[mm['class_R3']], VCLS[ss['class_R3']],
                     f(x['event_2023']['deficit_2024'], 4), f(x['event_2023']['ratio_to_2015_16_deficit'])])
    V['_stable1'] = rows
