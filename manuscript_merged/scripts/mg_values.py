"""Numbers of the merged manuscript (direction B, repayment, and direction C, model asymmetry). B values come from rp_values() of
manuscript_repay (keys unchanged) and C values from as_values() of manuscript_asym (keys prefixed 'C_'). Both check their source data
against SHA256SUMS and assert the frozen verdicts; the observational numbers that both report must agree. Usage: python3 -I mg_values.py
"""
import math
import sys
from pathlib import Path

EC = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(EC/'manuscript_repay'/'scripts'))
sys.path.insert(0, str(EC/'manuscript_asym'/'scripts'))
from as_values import as_values  # noqa: E402
import rp_values as rv  # noqa: E402
from rp_values import rp_values  # noqa: E402

SAME = (('rho_g', 'rho_g'), ('rho90_g', 'rho90_g'), ('rho_c', 'rho_c'), ('rho_j', 'rho_j'), ('rhopct', 'rhopct'), ('n_yr', 'n_yr'),
        ('n_dgvm', 'n_dgvm'), ('cplus', 'cp_obs'), ('cminus', 'cm_obs'))


def mg_values():
    VB, _ = rp_values()
    VC, _ = as_values()
    for b, c in SAME:
        assert VB[b].replace('%', '') == VC[c].replace('%', ''), (b, VB[b], c, VC[c])     # same numbers (styles differ: 23–37% / 23%–37%)
    V = dict(VB)
    V.update({'C_'+k: v for k, v in VC.items()})
    V.update(regional())
    V.update(posthoc(V))
    V.update(posthoc6(V))
    return V


CLS = {'not_repaid': 'not repaid', 'partial': 'partly repaid', 'repaid': 'repaid', 'loss_not_clear': 'loss not clear', 'undetermined': 'undetermined'}
DOC_B5 = (('ADDENDUM_B5_REPAY_REVISION_POSTHOC_20261121.md', '45dc73df'), ('ADDENDUM_B5a_LUC_CHECK_CORRECTION_20261121.md', 'b69e936b'))


DOC_B6 = (('ADDENDUM_B6_REPAY_FIRE4_CLIMATE_20261121.md', '4107c5ee'), ('ADDENDUM_B6a_14a_FIRE4_LOCAL_20261121.md', '59c4ac5d'),
          ('ADDENDUM_B6b_14b_GFED41S_BETA_CLASSES_20261121.md', '4ef198ab'))


def pow10_above(x):
    """The smallest power of ten strictly above x > 0, as HTML (1.3e-09 -> 10<sup>−8</sup>)."""
    e = math.floor(math.log10(x))+1
    return '10<sup>%s</sup>' % str(e).replace('-', '−')


def sd_json(n):
    """A result file of the post hoc addenda in manuscript_merged/source_data, checked against its SHA256SUMS."""
    sd = EC/'analysis'
    sums = dict(line.split()[::-1] for line in (sd/'SHA256SUMS').read_text().splitlines() if line.strip())
    assert rv.sha(sd/n) == sums[n], n
    return rv.json.loads((sd/n).read_text())


def b5():
    return sd_json('repay_posthoc_b5.json')


def posthoc(V):
    """Values of addendum B5 (post hoc, 2026-11-21): budget-term uncertainty (annual and 2023-26), sensitivity of the asymmetry ratio,
    volcanic events, onset of the 2026-27 event; Table 1 of the revision and Supplementary Tables 1-2."""
    B, G, P = b5(), rv.J('repay_global.json'), rv.J('repay_products.json')
    f, rng, pct = rv.f, rv.rng, rv.pct
    out = {}
    for n, pre in DOC_B5:
        out['sha_b5' if n.startswith('ADDENDUM_B5_') else 'sha_b5a'] = h = rv.sha(rv.doc(n))
        assert h.startswith(pre), n
    assert B['docs_sha256'][DOC_B5[0][0]] == out['sha_b5'] and B['docs_sha256'][DOC_B5[1][0]] == out['sha_b5a']
    one, comb = B['B5_1_annual']['one_at_a_time'], B['B5_1_annual']['combined']
    span = lambda v: rng(min(v), max(v))  # noqa: E731
    for y0 in ('1987', '1997', '2015'):
        o, c = one[y0], comb[y0]
        out['lu'+y0] = rng(*o['R_range']['luc'])
        out['gr'+y0] = rng(*o['R_range']['growth_iid'])
        out['gc'+y0] = rng(*o['R_range']['growth_concentration'])
        out['cR'+y0] = rng(c['Rh_p5_p50_p95'][0], c['Rh_p5_p50_p95'][2])
        out['max'+y0] = f(c['Rh_min_max'][1])
        for k, v in c['class_share'].items():
            out['csh%s_%s' % (y0, k)] = pct(v)
        prim = G['B1_global']['judgement'][y0]['R']['Bm']
        out['dfos'+y0] = max(abs(v['R']-prim) for v in o['fossil'].values())
    out['dfos_max'] = f(max(out.pop('dfos'+y) for y in ('1987', '1997', '2015')))
    out['c1972'] = pct(comb['1972']['share_clear_loss'])
    assert comb['2009']['share_clear_loss'] == 0 and comb['2009']['L_p5_p50_p95'][2] < 0
    out['cpool'] = rng(B['B5_1_annual']['pooled_R2']['p5_p50_p95'][0], B['B5_1_annual']['pooled_R2']['p5_p50_p95'][2])
    out['n_var'] = format(B['B5_1_annual']['n_structural']*B['B5_1_annual']['n_growth_draws'], ',')
    m = B['B5_2_monthly_2023_2026']
    mo, mc = m['one_at_a_time'], m['combined']
    out['b5R'] = rng(mc['R_p5_p50_p95'][0], mc['R_p5_p50_p95'][2])
    out['b5D'] = rng(mc['D_p5_p50_p95'][0], mc['D_p5_p50_p95'][2], 1)
    out['b5part'], out['b5not'] = pct(mc['class_share']['partial']), pct(mc['class_share']['not_repaid'])
    out['b5oc'] = span([v['R'] for v in mo['ocean'].values()])
    out['b5lu'] = span([v['R'] for v in mo['luc'].values()])
    out['b5ex'] = span([v['R'] for v in mo['luc_extrapolation'].values()])
    out['b5gr'] = rng(*mo['growth']['R_p5_p95'])
    out['noc4'] = str(len(m['ocean_products_used']))
    out['sig_luc'] = f(m['sigma_luc_detrended_PgC_yr'])
    out['n_var4'] = format(mc['n_structural']*mc['n_growth_draws'], ',')
    bp = P['B4_products']['per_product']
    out['invL'] = rng(min(bp[k]['global_land']['L'] for k in ('CAMS_surface', 'CT2026')), max(bp[k]['global_land']['L'] for k in ('CAMS_surface', 'CT2026')), 1)
    out['invD'] = rng(min(bp[k]['global_land']['L']-bp[k]['global_land']['P'] for k in ('CAMS_surface', 'CT2026')),
                      max(bp[k]['global_land']['L']-bp[k]['global_land']['P'] for k in ('CAMS_surface', 'CT2026')), 1)
    a = B['B5_3_asymmetry']['variants']
    ks = list(a)
    out['n_asym'], out['n_asym_below'] = str(len(ks)), str(B['B5_3_asymmetry']['n_rho90_upper_below_1'])
    assert all(v['rho'] < 1 for v in a.values())
    out['rho_oni'] = '%s (90%% interval %s)' % (f(a['index: ONI Aug-Jul']['rho']), rng(*a['index: ONI Aug-Jul']['rho_90']))
    lag = [v['rho'] for k, v in a.items() if k.startswith('lead')]+[a[ks[0]]['rho']]
    out['rho_lag_rng'] = span(lag)
    out['rho_loeo_rng'] = span([v['rho'] for k, v in a.items() if k.startswith('without')])
    out['rho_b2'] = f(a['quadratic baseline B2']['rho'])
    out['rho_lag0_hi'] = f(a['lead 0 months (window ends in month 12)']['rho_90'][1])
    out['rho_volc_hi'] = f(a['volcanic years included']['rho_90'][1])
    v = B['B5_4_volcanic_events']
    out['v1982L'], out['v1982R'], out['v1982L2'] = f(v['1982']['Bm']['L']), f(v['1982']['Bm']['R']['3']), f(v['1982']['B2']['L'])
    out['v1991L'] = f(-v['1991']['Bm']['L'])
    assert v['1991']['Bm']['L'] < 0 and v['1982']['Bm']['L_above_sigma2'] and not v['1982']['B2']['L_above_sigma2']
    on = sorted(B['onset_2026_oni_ge_0p5'])
    assert on[0] == '2026-05' and len(on) >= 5
    out['oni1997min'] = f(G['B1_global']['judgement']['1997']['min_ONI_recovery'])
    # Table 1 of the revision
    j, ev = G['B1_global']['judgement'], G['B1_global']['events']
    rows = []
    for y in ('1972', '1987', '1997', '2009', '2015'):
        jj, e = j[y], ev[y]['Bm']
        rec = e.get('recovery_years') or []
        R = jj.get('R') or {}
        cell = lambda k: '–' if R.get(k) is None else f(R[k])  # noqa: E731
        h = jj.get('h')
        clear = jj['class'] not in ('loss_not_clear',)
        cs = comb[y].get('class_share')
        share = ('%s (%s)' % (CLS[jj['class']], pct(cs[jj['class']]))) if clear else CLS[jj['class']]
        rows.append(['%s–%s' % (y, str(int(y)+1)[2:]), f(jj['L_Bm']), '%d–%d (%s%s)' % (rec[0], rec[-1], '+' if jj['mean_ONI_recovery'] > 0 else '', f(jj['mean_ONI_recovery'])),
                     str(h) if clear else '–', cell('Bm'), cell('B2'), cell('B3'), V.get('oc'+y, '–') if clear else '–',
                     out['cR'+y] if clear else '–', f(jj['D_Bm']) if jj.get('D_Bm') is not None else '–', share])
    b4 = G['B4_global']['baselines']
    rows.append(['2023–24*', f(b4['Bm']['L']), 'Jan 2025–Jun 2026', '1.5', f(b4['Bm']['R_18mo']), f(b4['B2']['R_18mo']), '–', out['b5oc'], out['b5R'],
                 f(b4['Bm']['D_18mo']), 'partly repaid (%s)' % out['b5part']])
    out['_table1m'] = rows
    # Supplementary Table 1: every event and baseline
    st1 = []
    for y in ('1972', '1987', '1997', '2009', '2015'):
        for k, lab in (('Bm', 'linear'), ('B2', 'quadratic'), ('B3', 'local')):
            e = ev[y][k]
            if not e.get('available'):
                st1.append(['%s–%s' % (y, str(int(y)+1)[2:]), lab]+['–']*10)
                continue
            Pv, Rv, Dv = e['P'], e['R'], e['D']
            g = lambda d, h: '–' if d.get(str(h)) is None else f(d[str(h)])  # noqa: E731
            st1.append(['%s–%s' % (y, str(int(y)+1)[2:]), lab, f(e['L']), 'yes' if e['clear_loss'] else 'no']
                       + [g(Pv, h) for h in (1, 2, 3)]+[g(Rv, h) for h in (1, 2, 3)]+[g(Dv, h) for h in (2, 3)])
    out['_stable_events'] = st1
    st2 = []
    for k, r in a.items():
        st2.append([k.replace('Nino', 'Niño'), str(r['n']), f(r['c_plus']), rng(*r['c_plus_90']), f(r['c_minus']), rng(*r['c_minus_90']), f(r['rho']), rng(*r['rho_90'])])
    out['_stable_asym'] = st2
    return out


SAMPLES = (('S1_1959_2024_GHCN', '1959–2024, GHCN-CAMS'), ('S2_1979_2024_GHCN_GPCP', '1979–2024, GHCN-CAMS and GPCP'),
           ('S3_1979_2024_ERA5_GPCP', '1979–2024, ERA5 and GPCP'))
SPEC = {'S1_1959_2024_GHCN': ('M0', 'M_T', 'M_Tasym'), 'S2_1979_2024_GHCN_GPCP': ('M0', 'M_T', 'M_TP', 'M_Tasym_P'),
        'S3_1979_2024_ERA5_GPCP': ('M_T', 'M_TP')}                       # the models listed in addendum B6, section 2
PRED = {'M0': 'N<sup>+</sup>, N<sup>−</sup>', 'M_T': 'N<sup>+</sup>, N<sup>−</sup>, T', 'M_TP': 'N<sup>+</sup>, N<sup>−</sup>, T, P',
        'M_Tasym': 'T<sup>+</sup>, T<sup>−</sup>', 'M_Tasym_P': 'T<sup>+</sup>, T<sup>−</sup>, P'}


def posthoc6(V):
    """Values of addendum B6 (post hoc, 2026-11-21, with the corrections B6a and B6b written before any GFED4.1s result): the
    slow/fast fire split with GFED4.1s (part 1) and the asymmetry regression with tropical land temperature and precipitation (part 2);
    Supplementary Tables 3 and 4 of the second revision round."""
    F4, K, F5 = sd_json('repay_posthoc_b6_fire.json'), sd_json('repay_posthoc_b6_climate.json'), rv.J('repay_fire.json')
    f, rng, pct = rv.f, rv.rng, rv.pct
    out = {}
    for n, pre in DOC_B6:
        out['sha_'+n.split('_')[1].lower()] = h = rv.sha(rv.doc(n))
        assert h.startswith(pre), n
    assert F4['docs_sha256'] == {n: out['sha_'+n.split('_')[1].lower()] for n, _ in DOC_B6}
    assert K['addendum_b6_sha256'] == out['sha_b6']
    bm = F4['beta_class_method']
    dev = max(bm['EF_max_rel_dev_between_years'].values())
    assert dev < .01                                                            # addendum B6b, item 3
    out['g4ef_dev'] = pow10_above(dev)
    out['g4chk16'] = pow10_above(bm['check_2016_DM_EF_vs_C_partition_max_rel_diff_of_tropical_class_totals'])
    for y, e in F4['events'].items():
        g, sh, L = e['fire_anomaly_PgC'], e['share_of_L'], e['L_median']
        assert abs(e['sum_classes_minus_total']) < 1e-6
        out['g4s'+y], out['g4f'+y], out['g4t'+y] = f(g['slow']), f(g['fast']), f(e['total_PgC'])
        out['g4sp'+y], out['g4fp'+y], out['g4tp'+y] = pct(sh['slow']), pct(sh['fast']), pct(e['total_PgC']/L)
        out['g4L'+y] = f(L)
        e5 = F5['events'][y]
        assert abs(e['gfed51']['total']-e5['total_PgC']) < 1e-12
        out['f5t'+y], out['f5tp'+y] = f(e5['total_PgC']), pct(e5['total_PgC']/L)
        if y == '1997':
            assert e['L_source'].startswith('median of CAMS and Jena') and 'fire_anomaly_PgC' not in e5
        else:
            assert abs(L-e5['L_median']) < 1e-12 and abs(e['gfed51']['slow']-e5['fire_anomaly_PgC']['slow']) < 1e-12
    for y in ('2015', '2023'):                                                  # slow-recovery share of L in the two products
        sh = sorted([F4['events'][y]['share_of_L']['slow'], F5['events'][y]['share_of_L']['slow']])
        out['slrng'+y] = '%s–%s%%' % (f(100*sh[0], 0), f(100*sh[1], 0))
    rows = []
    for y in ('1997', '2009', '2015', '2023'):
        e, e5 = F4['events'][y], F5['events'][y]
        L = e['L_median']
        c = lambda v: '%s (%s)' % (f(v), pct(v/L))  # noqa: E731
        g5 = e5.get('fire_anomaly_PgC')
        rows.append(['%s–%s' % (y, str(int(y)+1)[2:]), f(L), c(g5['slow']) if g5 else '–', c(g5['fast']) if g5 else '–', c(e5['total_PgC']),
                     c(e['fire_anomaly_PgC']['slow']), c(e['fire_anomaly_PgC']['fast']), c(e['total_PgC'])])
    out['_stable_fire4'] = rows
    # part 2
    S = K['samples']
    assert K['verdict_S2_M_TP'] == 'asymmetry persists after climate control' and S['S1_1959_2024_GHCN']['reproduces_B2']
    m = lambda s, k: S[s]['models'][k]  # noqa: E731
    s2 = 'S2_1979_2024_GHCN_GPCP'
    tp, m0 = m(s2, 'M_TP'), m(s2, 'M0')
    assert tp['ratio_90'][1] < 1
    out['k_n1'], out['k_n2'] = str(len(S['S1_1959_2024_GHCN']['years'])), str(len(S[s2]['years']))
    out['k_cp'], out['k_cp90'], out['k_cm'], out['k_cm90'] = f(tp['coef'][0]), rng(*tp['coef_90'][0]), f(tp['coef'][1]), rng(*tp['coef_90'][1])
    out['k_bT'], out['k_bT90'], out['k_bP'], out['k_bP90'] = f(tp['coef'][2]), rng(*tp['coef_90'][2]), f(tp['coef'][3]), rng(*tp['coef_90'][3])
    out['k_rho'], out['k_rho90'] = f(tp['ratio']), rng(*tp['ratio_90'])
    out['k_cp0'], out['k_cm0'], out['k_rho0'], out['k_rho900'] = f(m0['coef'][0]), f(m0['coef'][1]), f(m0['ratio']), rng(*m0['ratio_90'])
    ctrl = [m(s, k) for s, ks in SPEC.items() for k in ks if k in ('M_T', 'M_TP')]
    assert len(ctrl) == 5 and all(x['ratio_90'][1] < 1 for x in ctrl)
    out['k_hi_max'] = f(max(x['ratio_90'][1] for x in ctrl))
    d1, d2 = m('S1_1959_2024_GHCN', 'M_Tasym'), m(s2, 'M_Tasym_P')
    out['k_d1'], out['k_d190'], out['k_d2'], out['k_d290'] = f(d1['ratio']), rng(*d1['ratio_90']), f(d2['ratio']), rng(*d2['ratio_90'])
    r = [S[s]['corr_N_T'] for s, _ in SAMPLES]
    out['k_rNT'] = rng(min(r), max(r))
    st = []
    for s, lab in SAMPLES:
        for k, x in S[s]['models'].items():
            if s.startswith('S3') and k == 'M0':
                assert x['coef'] == m(s2, 'M0')['coef']                         # same years, carbon and Nino-3.4 as S2
                continue
            cf, ci = x['coef'], x['coef_90']
            cell = lambda i: '%s (%s)' % (f(cf[i]), rng(*ci[i]))  # noqa: E731
            asym_t = k.startswith('M_Tasym')
            bT = '–' if asym_t or k == 'M0' else cell(2)
            bP = cell(2) if k == 'M_Tasym_P' else (cell(3) if k == 'M_TP' else '–')
            st.append([lab, PRED[k]+('' if k in SPEC[s] else ' <sup>†</sup>'), str(x['n']), cell(0), cell(1), bT, bP,
                       '%s (%s)' % (f(x['ratio']), rng(*x['ratio_90'])), f(x['r2_uncentred'])])
    out['_stable_climate'] = st
    return out


PRODUCTS = ('CAMS_surface', 'Jena_r57_v2025', 'CT2026')                   # inversions with long records (Methods)
REGIONS = ('SA_tropical', 'N_Africa', 'S_Africa', 'Trop_Asia')


def span(xs):
    xs = sorted(xs)
    return rv.f(xs[0]) if len(xs) == 1 else rv.rng(xs[0], xs[-1])


def regional():
    """Repaid fractions of the tropical regions in the inversions (repay_products.json, linear baseline; only clear losses) and in our
    inversion (repay_own2025.json, all OCO-2 data): 2015-16 after three recovery years, 2023-24 after 2025."""
    P, O = rv.J('repay_products.json')['products'], rv.J('repay_own2025.json')['configs']['all']
    out = {}
    for ev, h, tag in (('2015', '3', 'rg15'), ('2023', '1', 'rg23')):
        for r in REGIONS:
            vals = [P[p]['events'][ev][r]['R'][h] for p in PRODUCTS if ev in P[p]['events'] and P[p]['events'][ev].get(r)
                    and P[p]['events'][ev][r].get('clear_loss') and P[p]['events'][ev][r]['R'].get(h) is not None]
            if tag == 'rg23' and O[r]['R'] is not None:
                vals.append(O[r]['R'])
            out['%s_%s' % (tag, r)] = span(vals) if vals else '–'
            out['%s_%s_n' % (tag, r)] = str(len(vals))
    out['rg23_own_Trop_Asia'] = rv.f(O['Trop_Asia']['R'])
    return out


if __name__ == '__main__':
    V = mg_values()
    for k in sorted(V):
        if not k.startswith(('_', 'C__')):
            print(k, '=', V[k])
