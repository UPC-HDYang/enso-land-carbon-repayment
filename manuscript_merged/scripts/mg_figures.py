"""Figures of the merged manuscript for the 2026-11-21 analysis, written to
manuscript_merged/figures (PNG 300 dpi, hires/ 1,200 dpi, vector PDF); old files are removed first.

Main text (observations only): Fig. 1 event accounting in the global carbon budget (annual anomalies, cumulative anomalies with L, P
and D, event-level forest plot of R); Fig. 2 robustness of the classification (matrix over baselines, ocean products, land-use
estimates, fossil emissions and inversions; uncertainty decomposition by budget term, addendum B5); Fig. 3 asymmetry with the
tropical temperature ratio and the regression with tropical land temperature and precipitation (addendum B6, part 2); Fig. 4 the
2023-24 loss, observed and extrapolated budget terms, and budget versus inversion R; Fig. 5 inversions (tropical and extratropical) and
the fire split of GFED5.1 and GFED4.1s (addendum B6, part 1). Supplementary Figs. 1-7: baselines, asymmetry sensitivity
(addendum B5), regions, biomass, Earth system models, tropical temperature ratio of the models, future change.
One colour per event in every panel (sci_style.EVENT). Data: manuscript_repay/source_data, manuscript_asym/source_data and
manuscript_merged/source_data (post hoc addenda B5 and B6), all checksummed. Usage: python3 -I mg_figures.py
"""
import hashlib
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

HERE = Path(__file__).resolve().parent
EC = HERE.parents[1]
sys.path.insert(0, str(EC/'manuscript_repay'/'scripts'))
sys.path.insert(0, str(EC/'manuscript_asym'/'scripts'))
import as_figures as af  # noqa: E402
import sci_style as ss  # noqa: E402  (on sys.path via as_figures)
import as_values as av  # noqa: E402
import rp_figures as rf  # noqa: E402

FIG = HERE.parent/'figures'
SDM = EC/'analysis'
MM = ss.MM
BLUE, ORANGE, GREY, BLACK, RED, SKY, TEAL, PURPLE = ss.BLUE, ss.ORANGE, ss.GREY, ss.INK, ss.RED, ss.SKY, ss.TEAL, ss.PURPLE
EVC, EVB = ss.EVENT, ss.EVENT_BG
C_NOT, C_PART, C_REP = '#F6BDB6', '#F7E3AE', '#B3D5F5'          # classes: R <= 0.2, 0.2 < R < 0.8, R >= 0.8 (cells and bands)
T_NOT, T_PART, T_REP = ss.RED_D, '#8A6100', ss.BLUE_D            # the same classes as text
CLEAR = ('1987', '1997', '2015')
HLAB = {'1987': 'R(2)', '1997': 'R(3)', '2015': 'R(3)', '2023': 'R, 18 months'}
OCEAN_SHORT = {'CESM-ETHZ': 'CESM', 'FESOM-REcoM': 'FESOM', 'PlankTOM': 'PlankT', 'Princeton': 'Princet', 'LDEO-HPD': 'LDEO',
               'Jena-MLS': 'J-MLS', 'NorESM': 'NorESM'}


def save(fig, name):
    ss.save(fig, FIG/(name+'.png'))


def evname(y0):
    return '%s–%s' % (y0, str(int(y0)+1)[2:])


def num(x, d=2):
    s = '%.*f' % (d, x)
    if s.startswith('-') and float(s) == 0:
        s = s[1:]
    return s.replace('-', '−')


def ccol(R):
    return C_NOT if R <= .2 else (C_REP if R >= .8 else C_PART)


def class_bands(ax, x0=-9, x1=9, alpha=1.):
    ax.axvspan(x0, .2, color=C_NOT, alpha=.32*alpha, lw=0, zorder=0)
    ax.axvspan(.2, .8, color=C_PART, alpha=.42*alpha, lw=0, zorder=0)
    ax.axvspan(.8, x1, color=C_REP, alpha=.32*alpha, lw=0, zorder=0)
    for xv, ls in ((0, '-'), (.2, ':'), (.8, ':'), (1, '--')):
        ax.axvline(xv, color=BLACK, lw=.5 if xv in (0, 1) else .45, ls=ls, zorder=1)


def load_sd(name):
    """A result file of the post hoc addenda (B5, B6) in manuscript_merged/source_data, checked against SHA256SUMS."""
    sums = dict(line.split()[::-1] for line in (SDM/'SHA256SUMS').read_text().splitlines() if line.strip())
    p = SDM/name
    assert hashlib.sha256(p.read_bytes()).hexdigest() == sums[name], name
    return json.loads(p.read_text())


def load_b5():
    return load_sd('repay_posthoc_b5.json')


# ------------------------------------------------------------------------------------------------ Fig. 1
def fig1(G, F, B5):
    an, ev, st = F['annual'], G['B1_global']['events'], G['setup']
    ys, a, a2 = np.array(an['years']), np.array(an['anom_Bm']), np.array(an['anom_B2'])
    volc, fit = np.array(an['volcanic']), np.array(an['fit_year'])
    sd_fit = a[fit].std(ddof=1)
    fig = plt.figure(figsize=(180*MM, 138*MM))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.5], width_ratios=[1.0, 1.0], hspace=.3, wspace=.4)
    # a: annual anomalies, one colour per event
    ax = fig.add_subplot(gs[0, :])
    role = {}
    for y0, e in ev.items():
        y = int(y0)
        ax.axvspan(y-.5, y+1.5, color=EVB[y0], lw=0, zorder=0)
        rec = e['Bm'].get('recovery_years') or []
        if rec:
            ax.axvspan(rec[0]-.5, rec[-1]+.5, color=EVB[y0], alpha=.45, lw=0, zorder=0)
        ax.text(y+.5, 3.45, evname(y0), ha='center', fontsize=5.8, fontweight='bold', color=EVC[y0] if y0 not in ('1972', '2009') else GREY)
        for yy in (y, y+1):
            role[yy] = ('loss', y0)
        for yy in rec:
            role[yy] = ('rec', y0)
    ax.axhspan(-sd_fit, sd_fit, color=GREY, alpha=.2, lw=0, zorder=1)
    for y, v, vo in zip(ys, a, volc):
        r, y0 = role.get(int(y), (None, None))
        if vo:
            ss.lollipop(ax, y, v, GREY, mfc='white', ls=(0, (1.5, 1.2)), lw=.7, ms=2.8)
        elif r == 'loss' and y0 not in ('1972', '2009'):
            ss.lollipop(ax, y, v, EVC[y0], lw=1.0, ms=3.6)
        elif r == 'rec' and y0 not in ('1972', '2009'):
            ss.lollipop(ax, y, v, EVC[y0], mfc='white', lw=.8, ms=3.2)
        else:
            ss.lollipop(ax, y, v, '#6E6E6E', lw=.7, ms=2.6)
    ax.axhline(0, color=BLACK, lw=.5, zorder=2)
    ax.set_xlim(1958, 2026)
    ax.set_ylim(-3.35, 3.95)
    ax.set_ylabel('Land anomaly (PgC yr$^{-1}$)\nrelease (+) / uptake (−)')
    ax.plot([], [], 'o', color=RED, mec=BLACK, mew=.5, ms=3.2, label='loss years (y0, y0+1)')
    ax.plot([], [], 'o', color='white', mec=RED, mew=.8, ms=3.0, label='recovery years')
    ax.plot([], [], 'o', color='#6E6E6E', mec=BLACK, mew=.5, ms=2.6, label='other years')
    ax.plot([], [], 'o', color='white', mec=GREY, mew=.6, ms=2.6, label='volcanic years (not used)')
    ax.fill_between([], [], [], color=GREY, alpha=.2, lw=0, label='±1 s.d. of the neutral fit years (%.2f PgC yr$^{-1}$)' % sd_fit)
    ss.legend(ax, loc='lower left', ncol=5, fontsize=5.5, handlelength=1.1, columnspacing=.8)
    ss.letter(ax, 'a', x=-.06)
    # b: cumulative anomalies with L, P and D written on the curves
    ax = fig.add_subplot(gs[1, 0])
    ax.axvspan(-.3, 1.3, color=ss.PALE, lw=0, zorder=0)
    ax.text(.5, 5.62, 'loss years', ha='center', fontsize=5.6, color=GREY)
    ax.text(3.0, 5.62, 'recovery years', ha='center', fontsize=5.6, color=GREY)
    for y0 in ('1972', '2009'):
        rec = ev[y0]['Bm']['recovery_years']
        idx = [list(ys).index(y) for y in list(range(int(y0), int(y0)+2))+rec]
        c = np.cumsum(a[idx])
        ax.plot(range(len(idx)), c, marker='o', ms=2.2, color=GREY, mec=GREY, lw=.6, ls=':', zorder=2)
        ax.text(len(idx)-1+.1, c[-1], evname(y0), fontsize=5.2, va='center', color=GREY)
    lab = {'1987': (1.42, 5.0), '1997': (4.1, 1.0), '2015': (4.1, 2.5)}
    for y0 in CLEAR:
        e = ev[y0]['Bm']
        rec = e['recovery_years']
        idx = [list(ys).index(y) for y in list(range(int(y0), int(y0)+2))+rec]
        c, c2 = np.cumsum(a[idx]), np.cumsum(a2[idx])
        h = max(int(k) for k in e['P'])
        ax.plot(range(len(idx)), c2, color=EVC[y0], lw=.7, ls='--', zorder=3)
        ax.plot(range(len(idx)), c, marker='o', ms=3.4, color=EVC[y0], mec=BLACK, mew=.5, lw=1.3, zorder=4)
        ax.annotate('', (len(idx)-1, c[-1]), (len(idx)-1, c[1]), arrowprops=dict(arrowstyle='-', lw=.6, color=EVC[y0], ls=(0, (2, 1.5))), zorder=2)
        tx, ty = lab[y0]
        fmt = '%s: L %s, P(%d) %s, D %s PgC\n(two recovery years, Pinatubo)' if y0 == '1987' else '%s\nL %s, P(%d) %s\nD %s PgC'
        ax.text(tx, ty, fmt % (evname(y0), num(e['L']), h, num(e['P'][str(h)]), num(e['D'][str(h)])),
                fontsize=5.4, color=EVC[y0] if y0 != '1987' else '#B07800', va='center', ha='left', linespacing=1.05, fontweight='normal')
    s2 = st['sigma2_PgC']
    ax.plot([.7, 1.3], [s2, s2], color=BLACK, lw=1.1, zorder=5)
    ax.axhline(0, color=BLACK, lw=.5)
    ax.set_xticks(range(5))
    ax.set_xticklabels(['y0', 'y0+1', 'y0+2', 'y0+3', 'y0+4'])
    ax.set_xlim(-.3, 5.95)
    ax.set_ylim(-5.75, 6.0)
    ax.set_ylabel('Cumulative land anomaly (PgC)')
    ax.plot([], [], color=BLACK, lw=1.3, marker='o', ms=3, mec=BLACK, label='linear baseline')
    ax.plot([], [], color=BLACK, lw=.7, ls='--', label='quadratic baseline')
    ax.plot([], [], color=BLACK, lw=1.1, label='σ$_2$ = %s PgC, clear-loss threshold' % num(s2))
    ax.plot([], [], color=GREY, lw=.6, ls=':', marker='o', ms=2.2, label='loss not clear')
    ss.legend(ax, loc='lower center', ncol=2, handlelength=1.6, fontsize=5.2, columnspacing=.8)
    ss.letter(ax, 'b', x=-.16)
    # c: event-level forest plot of R
    ax = fig.add_subplot(gs[1, 1])
    class_bands(ax)
    J1, op = G['B1_global']['judgement'], G['B1_global']['ocean_products']['per_product']
    cb, cm = B5['B5_1_annual']['combined'], B5['B5_2_monthly_2023_2026']
    rows = [('1987', 4.0), ('1997', 3.0), ('2015', 2.0), ('2023', 1.0)]
    rng = np.random.default_rng(3)
    for y0, y in rows:
        if y0 == '2023':
            c = cm['combined']
            p5, p50, p95 = c['R_p5_p50_p95']
            oc = [v['R'] for v in cm['one_at_a_time']['ocean'].values()]
            base = {'Bm': cm['one_at_a_time']['baseline']['Bm']['R'], 'B2': cm['one_at_a_time']['baseline']['B2']['R'], 'B3': None}
            sh = c['class_share']
        else:
            p5, p50, p95 = cb[y0]['Rh_p5_p50_p95']
            oc = [p[y0]['R'] for p in op.values() if y0 in p and p[y0]['R'] is not None]
            base = J1[y0]['R']
            sh = cb[y0]['class_share']
        ax.add_patch(Rectangle((p5, y-.2), p95-p5, .4, fc='#BDBDBD', ec='none', alpha=.75, zorder=2))
        ax.plot([p50, p50], [y-.2, y+.2], color=BLACK, lw=.9, zorder=3)
        ax.scatter(oc, y-.03+rng.uniform(-.1, .1, len(oc)), s=6, c=EVC[y0], edgecolors='white', linewidths=.3, zorder=4)
        for k, mk, dy in (('Bm', 'o', .3), ('B2', 's', .3), ('B3', '^', .3)):
            if base.get(k) is not None:
                ax.plot(base[k], y+dy, marker=mk, color=EVC[y0], mfc=EVC[y0] if k == 'Bm' else 'white', mec=BLACK if k == 'Bm' else EVC[y0],
                        mew=.6, ms=4.2 if k == 'Bm' else 3.6, ls='none', zorder=5)
        top = max(sh, key=sh.get)
        name = {'not_repaid': 'not repaid', 'partial': 'partly repaid', 'repaid': 'repaid'}[top]
        ax.text(1.27, y+.1, '%s\n%.0f%% of variants' % (name, 100*sh[top]), fontsize=5.2, va='center', ha='left',
                color={'not_repaid': T_NOT, 'partial': T_PART, 'repaid': T_REP}[top], linespacing=1.0)
    p = G['B1_global']['pooled_R2']
    q5, q50, q95 = B5['B5_1_annual']['pooled_R2']['p5_p50_p95']
    y = -.15
    ax.axhline(.42, color=BLACK, lw=.4)
    ax.add_patch(Rectangle((q5, y-.2), q95-q5, .4, fc='#BDBDBD', ec='none', alpha=.75, zorder=2))
    ax.plot(p['p10_p90'], [y+.3, y+.3], color=BLACK, lw=.8, zorder=4)
    ax.plot(p['mean'], y+.3, 'D', color=GREY, mec=BLACK, mew=.5, ms=3.8, zorder=5)
    ax.text(1.27, y+.05, 'descriptive\nn = 3 events', fontsize=5.2, va='center', ha='left', color=GREY, linespacing=1.0)
    ax.set_yticks([4, 3, 2, 1, y])
    ax.set_yticklabels(['1987–88, R(2)', '1997–98, R(3)', '2015–16, R(3)', '2023–24, R*', 'mean, R(2)'], fontsize=5.8)
    for lbl, y0 in zip(ax.get_yticklabels()[:4], ('1987', '1997', '2015', '2023')):
        lbl.set_color(EVC[y0] if y0 != '1987' else '#B07800')
    ax.set_xlim(-.62, 1.25)
    ax.set_ylim(-.62, 4.85)
    for xt, t, col in ((-.36, 'further\nloss', T_NOT), (-.03, 'not\nrepaid', T_NOT), (.5, 'partly repaid', T_PART), (1.03, 'repaid', T_REP)):
        ax.text(xt, 4.62, t, fontsize=5.2, ha='center', va='center', color=col, linespacing=.95)
    ax.set_xlabel('Repaid fraction R')
    ax.plot([], [], 'o', color=GREY, mec=BLACK, mew=.6, ms=3.8, label='linear')
    ax.plot([], [], 's', color=GREY, mfc='white', mew=.6, ms=3.4, label='quadratic')
    ax.plot([], [], '^', color=GREY, mfc='white', mew=.6, ms=3.4, label='local')
    ax.scatter([], [], s=6, c=GREY, edgecolors='white', linewidths=.3, label='12 ocean products')
    ax.add_patch(Rectangle((0, 0), 0, 0, fc='#BDBDBD', alpha=.75, label='budget-term variants, 5–95%'))
    ax.plot([], [], 'D', color=GREY, mec=BLACK, mew=.5, ms=3.4, label='mean, 80% bootstrap interval')
    ss.legend(ax, loc='upper center', bbox_to_anchor=(.5, -.13), ncol=3, fontsize=5.3, handlelength=1.0, columnspacing=.8, box='grey')
    ss.letter(ax, 'c', x=-.33)
    save(fig, 'fig1_event_accounting')
# ------------------------------------------------------------------------------------------------ Fig. 2
INV = (('CAMS_surface', 'CAMS'), ('Jena_r57_v2025', 'Jena'), ('CT2026', 'CT2026'), ('own', 'this study'))


def matrix_rows(G, P, O, B5):
    """Cells of the robustness matrix: per event a list of (group, column, value or flag); value = R, 'nc' = no clear loss, None = n/a."""
    J1, op = G['B1_global']['judgement'], G['B1_global']['ocean_products']['per_product']
    one, m = B5['B5_1_annual']['one_at_a_time'], B5['B5_2_monthly_2023_2026']['one_at_a_time']
    oc_names = sorted(B5['ocean_products'], key=str.lower)
    rows = {}
    for y0 in ('1972', '1987', '1997', '2009', '2015', '2023'):
        cells = []
        if y0 in CLEAR:
            for k, lab in (('Bm', 'linear'), ('B2', 'quadratic'), ('B3', 'local')):
                cells.append(('Baseline', lab, J1[y0]['R'].get(k)))
            cells += [('Ocean sink', OCEAN_SHORT.get(n, n), op[n][y0]['R']) for n in oc_names]
            cells += [('Land use', b, one[y0]['luc'][b]['R']) for b in ('BLUE', 'OSCAR', 'LUCE')]
            cells += [('Fossil', t, one[y0]['fossil'][k]['R']) for k, t in (('x0.95', '−5%'), ('x1.05', '+5%'))]
        elif y0 == '2023':
            cells += [('Baseline', 'linear', m['baseline']['Bm']['R']), ('Baseline', 'quadratic', m['baseline']['B2']['R']), ('Baseline', 'local', None)]
            cells += [('Ocean sink', OCEAN_SHORT.get(n, n), m['ocean'][n]['R']) for n in oc_names]
            cells += [('Land use', b, m['luc'][b]['R']) for b in ('BLUE', 'OSCAR', 'LUCE')]
            cells += [('Fossil', t, m['fossil'][k]['R']) for k, t in (('x0.95', '−5%'), ('x1.05', '+5%'))]
        else:
            cells += [('Baseline', lab, 'nc') for lab in ('linear', 'quadratic', 'local')]
            cells += [('Ocean sink', OCEAN_SHORT.get(n, n), 'nc') for n in oc_names]
            cells += [('Land use', b, 'nc') for b in ('BLUE', 'OSCAR', 'LUCE')]
            cells += [('Fossil', t, 'nc') for t in ('−5%', '+5%')]
        h = {'1987': '2', '1997': '3', '2015': '3', '2023': '1'}.get(y0)
        for prod, lab in INV:
            if prod == 'own':
                v = O['global_land']['R'] if y0 == '2023' else None
            else:
                e = P[prod]['events'].get(y0, {}).get('global_land')
                if not e or (e.get('n_recovery_months', 0) == 0 and y0 != '1972'):
                    v = None
                elif not e['clear_loss']:
                    v = 'nc'
                else:
                    v = e['R'].get(h)
            cells.append(('Inversions', lab, v))
        rows[y0] = cells
    return rows


def fig2(G, P, O, B5):
    rows = matrix_rows(G, P, O, B5)
    fig = plt.figure(figsize=(180*MM, 128*MM))
    gs = fig.add_gridspec(2, 4, height_ratios=[1.0, 1.0], hspace=.3, wspace=.12)
    ax = fig.add_subplot(gs[0, :])
    order = ('1972', '1987', '1997', '2009', '2015', '2023')
    cols = rows['1987']
    groups, xs, x = [], [], 0.
    for i, (g, lab, _) in enumerate(cols):
        if i and g != cols[i-1][0]:
            x += .3
        xs.append(x)
        x += 1.
    for i, y0 in enumerate(order):
        y = len(order)-1-i
        for xx, (g, lab, v) in zip(xs, rows[y0]):
            if v is None:
                ax.add_patch(Rectangle((xx, y), .94, .9, fc='white', ec=ss.LGREY, lw=.4))
                ax.text(xx+.47, y+.45, '–', ha='center', va='center', fontsize=5.0, color=GREY)
            elif v == 'nc':
                ax.add_patch(Rectangle((xx, y), .94, .9, fc='white', ec=ss.LGREY, lw=.4, hatch='//////', zorder=1))
            else:
                ax.add_patch(Rectangle((xx, y), .94, .9, fc=ccol(v), ec='white', lw=.4))
                ax.text(xx+.47, y+.45, num(v), ha='center', va='center', fontsize=4.3, color=BLACK)
    cb, cm = B5['B5_1_annual']['combined'], B5['B5_2_monthly_2023_2026']['combined']
    xr = xs[-1]+1.25
    for i, y0 in enumerate(order):
        y = len(order)-1-i+.45
        if y0 in ('1972', '2009'):
            c = cb[y0]
            t = ('loss clear in %.0f%% of variants' % (100*c['share_clear_loss'])) if c['share_clear_loss'] > 0 else 'no loss in any variant'
            ax.text(xr, y, t.replace(' of variants', '\nof variants'), fontsize=5.0, va='center', color=GREY, linespacing=1.0)
            continue
        sh = (cm if y0 == '2023' else cb[y0])['class_share']
        parts = [(k, v) for k, v in sorted(sh.items(), key=lambda kv: -kv[1]) if v >= .005 and k != 'loss_not_clear']
        name = {'not_repaid': 'not repaid', 'partial': 'partly repaid', 'repaid': 'repaid'}
        tcol = {'not_repaid': T_NOT, 'partial': T_PART, 'repaid': T_REP}
        k0, v0 = parts[0]
        ax.text(xr, y+.17, '%.0f%% %s' % (100*v0, name[k0]), fontsize=5.2, va='center', color=tcol[k0], fontweight='bold')
        if len(parts) > 1:
            ss.rich_text(ax, xr, y-.36, [('%.0f%% %s' % (100*v, name[k])+(', ' if j < len(parts)-2 else ''), {'color': tcol[k]})
                                         for j, (k, v) in enumerate(parts[1:])], fontsize=4.8)
    ax.text(xr, len(order)+.4, 'all budget\nvariants',
            fontsize=5.0, color=BLACK, va='center', linespacing=1.0)
    lab_ev = {'1972': '1972–73', '1987': '1987–88, R(2)', '1997': '1997–98, R(3)', '2009': '2009–10', '2015': '2015–16, R(3)', '2023': '2023–24, R*'}
    for i, y0 in enumerate(order):
        ax.text(-.4, len(order)-1-i+.45, lab_ev[y0], ha='right', va='center', fontsize=5.8,
                color=(EVC[y0] if y0 != '1987' else '#B07800') if y0 not in ('1972', '2009') else GREY)
    for xx, (g, lab, _) in zip(xs, cols):
        ax.text(xx+.47, len(order)+.08, lab, rotation=90, ha='center', va='bottom', fontsize=4.9)
    for g in dict.fromkeys(c[0] for c in cols):
        gx = [xx for xx, c in zip(xs, cols) if c[0] == g]
        ax.plot([gx[0]+.05, gx[-1]+.89], [len(order)+1.55]*2, color=BLACK, lw=.6)
        ax.text((gx[0]+gx[-1]+.94)/2, len(order)+1.7, g, ha='center', va='bottom', fontsize=5.6)
    ax.set_xlim(-4.3, xr+4.6)
    ax.set_ylim(-.35, len(order)+2.3)
    ax.axis('off')
    hs = [Rectangle((0, 0), 1, 1, fc=fc, ec=ss.LGREY, lw=.4, hatch=h) for fc, h in ((C_NOT, None), (C_PART, None), (C_REP, None), ('white', '//////'), ('white', None))]
    ss.legend(ax, hs, ['R ≤ 0.2, not repaid', '0.2 < R < 0.8, partly repaid', 'R ≥ 0.8, repaid', 'no clear loss', '–  not available'], loc='upper center',
              bbox_to_anchor=(.45, .02), ncol=5, fontsize=5.3, handlelength=1.3, columnspacing=1.4, box='none')
    ss.letter(ax, 'a', x=-.005, y=.97)
    # b: uncertainty decomposition, one small panel per event
    one, m = B5['B5_1_annual']['one_at_a_time'], B5['B5_2_monthly_2023_2026']['one_at_a_time']
    J1 = G['B1_global']['judgement']
    for j, y0 in enumerate(('1987', '1997', '2015', '2023')):
        ax = fig.add_subplot(gs[1, j])
        class_bands(ax)
        if y0 == '2023':
            prim = m['baseline']['Bm']['R']
            items = [('baseline', [m['baseline'][k]['R'] for k in ('Bm', 'B2')]), ('ocean sink', [v['R'] for v in m['ocean'].values()]),
                     ('land use', [v['R'] for v in m['luc'].values()]), ('fossil ±5%', [v['R'] for v in m['fossil'].values()]),
                     ('growth', m['growth']['R_p5_p95']), ('extrapolation', [v['R'] for v in m['luc_extrapolation'].values()]),
                     ('all variants', cm['R_p5_p50_p95'])]
        else:
            o = one[y0]
            prim = J1[y0]['R']['Bm']
            items = [('baseline', [v for v in J1[y0]['R'].values() if v is not None]), ('ocean sink', o['R_range']['ocean']),
                     ('land use', o['R_range']['luc']), ('fossil ±5%', o['R_range']['fossil']), ('growth', o['R_range']['growth_iid']),
                     ('extrapolation', None), ('all variants', cb[y0]['Rh_p5_p50_p95'])]
        n = len(items)
        for i, (nm, v) in enumerate(items):
            y = n-1-i
            if v is None:
                ax.text(.5, y, 'n/a', fontsize=5.0, color=GREY, ha='center', va='center')
                continue
            lo, hi = min(v), max(v)
            if nm == 'all variants':
                ax.add_patch(Rectangle((lo, y-.22), hi-lo, .44, fc='#BDBDBD', ec='none', alpha=.85, zorder=2))
                ax.plot([v[1]]*2, [y-.22, y+.22], color=BLACK, lw=.9, zorder=3)
            else:
                ax.plot([lo, hi], [y, y], color=EVC[y0], lw=1.6, solid_capstyle='butt', zorder=3)
                ax.plot([lo, lo], [y-.16, y+.16], color=EVC[y0], lw=.8, zorder=3)
                ax.plot([hi, hi], [y-.16, y+.16], color=EVC[y0], lw=.8, zorder=3)
            if y0 in CLEAR and nm == 'growth':
                lo2, hi2 = o['R_range']['growth_concentration']
                ax.plot([lo2, hi2], [y, y], color=BLACK, lw=.7, zorder=4)
        ax.axvline(prim, color=BLACK, lw=.6, ls=(0, (2, 1.4)), zorder=2)
        ax.set_xlim(-.62, 1.1)
        ax.set_ylim(-.7, n-.3)
        ax.set_yticks(range(n))
        ax.set_yticklabels([nm for nm, _ in items][::-1] if j == 0 else [], fontsize=5.6)
        if j:
            ax.tick_params(axis='y', length=0)
        ax.set_xlabel(HLAB[y0] if y0 != '2023' else 'R*', fontsize=6.2)
        ax.text(.03, .985, evname(y0), transform=ax.transAxes, fontsize=6.0, color=EVC[y0] if y0 != '1987' else '#B07800', fontweight='bold',
                ha='left', va='top', zorder=6, bbox=dict(fc='white', ec='none', pad=.6, alpha=.85))
        ax.set_ylim(-.7, n+.25)
        if j == 0:
            ss.letter(ax, 'b', x=-.62, y=1.06)
    save(fig, 'fig2_robustness')
# ------------------------------------------------------------------------------------------------ Fig. 3
def fig3(G, F, P, SL, OC, K):
    an, b2 = F['annual'], G['B2_annual_GCB']
    sel = [i for i, v in enumerate(an['volcanic']) if not v]
    N, a = np.array(an['N'])[sel], np.array(an['anom_Bm'])[sel]
    S = K['samples']
    km = lambda s, k: S[s]['models'][k]  # noqa: E731
    s1, s2, s3 = 'S1_1959_2024_GHCN', 'S2_1979_2024_GHCN_GPCP', 'S3_1979_2024_ERA5_GPCP'
    assert abs(km(s1, 'M0')['coef'][0]-b2['c_plus']) < 1e-12 and abs(km(s1, 'M0')['coef'][1]-b2['c_minus']) < 1e-12
    fig = plt.figure(figsize=(180*MM, 132*MM))
    outer = fig.add_gridspec(2, 1, height_ratios=[1.0, .8], hspace=.42)
    top = outer[0].subgridspec(1, 2, width_ratios=[1.15, 1.0], wspace=.8)
    bot = outer[1].subgridspec(1, 3, width_ratios=[.62, 1.05, .3], wspace=.95)
    ax = fig.add_subplot(top[0])
    xp, xm = np.linspace(0, N.max(), 20), np.linspace(N.min(), 0, 20)
    assert abs(SL['point']['c_plus']-b2['c_plus']) < 1e-12 and abs(SL['point']['c_minus']-b2['c_minus']) < 1e-12
    (pl, ph), (ml, mh) = SL['c_plus_90'], SL['c_minus_90']
    ax.fill_between(xp, pl*xp, ph*xp, color=ss.RED_L, alpha=.5, lw=0, zorder=1)
    ax.fill_between(xm, ml*xm, mh*xm, color=ss.BLUE_L, alpha=.5, lw=0, zorder=1)
    ax.plot(xp, b2['c_plus']*xp, color=RED, lw=1.4, zorder=2)
    ax.plot(xm, b2['c_minus']*xm, color=BLUE, lw=1.4, zorder=2)
    ax.plot(xm, b2['c_plus']*xm, color=BLUE, lw=.8, ls=':', zorder=2)
    ax.scatter(N[N > 0], a[N > 0], s=15, c=RED, marker='o', edgecolors=BLACK, linewidths=.4, zorder=3)
    ax.scatter(N[N <= 0], a[N <= 0], s=15, c=BLUE, marker='s', edgecolors=BLACK, linewidths=.4, zorder=3)
    for y, off in ((1998, (2.5, 2)), (2016, (-12, -7)), (2024, (-14, 2))):
        i = an['years'].index(y)
        ax.annotate(str(y), (an['N'][i], an['anom_Bm'][i]), fontsize=5.2, xytext=off, textcoords='offset points', color=BLACK)
    ax.axhline(0, color=BLACK, lw=.5)
    ax.axvline(0, color=BLACK, lw=.5)
    for k, (t, c) in enumerate((('El Niño years (circles): c$^+$ = %s (%s–%s)' % (num(b2['c_plus']), num(pl), num(ph)), RED),
                                ('La Niña years (squares): c$^-$ = %s (%s–%s)' % (num(b2['c_minus']), num(ml), num(mh)), BLUE),
                                ('dotted: La Niña response if symmetric', BLUE))):
        ax.text(.03, .955-.07*k, t, transform=ax.transAxes, color=c, fontsize=5.5, va='top', zorder=6,
                bbox=dict(fc='white', ec='none', pad=.6, alpha=.85))
    ax.set_xlabel('Niño-3.4, August–July mean (°C)')
    ax.set_ylabel('Land anomaly (PgC yr$^{-1}$)\nrelease (+) / uptake (−)')
    ax.set_ylim(top=4.9)
    ax.text(.97, .04, 'budget 1959–2024,\n%d non-volcanic years' % len(N), transform=ax.transAxes, ha='right', fontsize=5.4, linespacing=1.0)
    ss.letter(ax, 'a', x=-.17)
    B2m = P['B2_monthly']
    ratio = lambda m: {'rho': m['ratio'], 'rho_90': m['ratio_90']}  # noqa: E731
    BROWN = '#8C5A2B'
    groups = [('carbon per °C of Niño-3.4', GREY, [
                  ('Budget, global', '1959–2024, %d yr' % b2['n'], b2, BLACK, 'o', True),
                  ('CAMS, global', '1980–2024, %d mo' % B2m['CAMS_surface']['global_land']['n'], B2m['CAMS_surface']['global_land'], BLUE, 's', True),
                  ('Jena, global', '1980–2024, %d mo' % B2m['Jena_r57_v2025']['global_land']['n'], B2m['Jena_r57_v2025']['global_land'], TEAL, '^', True),
                  ('CAMS, tropics', '1980–2024, %d mo' % B2m['CAMS_surface']['tropical_land']['n'], B2m['CAMS_surface']['tropical_land'], BLUE, 's', False),
                  ('Jena, tropics', '1980–2024, %d mo' % B2m['Jena_r57_v2025']['tropical_land']['n'], B2m['Jena_r57_v2025']['tropical_land'], TEAL, '^', False)]),
              ('tropical T per °C of Niño-3.4', BROWN, [
                  ('ERA5, tropical T', '%d–%d, %d yr' % (*OC['era5']['period'], OC['era5']['n']), OC['era5'], BROWN, 'D', False),
                  ('GHCN-CAMS, tropical T', '%d–%d, %d yr' % (*OC['ghcn']['period'], OC['ghcn']['n']), OC['ghcn'], BROWN, 'D', False)]),
              ('carbon per °C of tropical T', BLACK, [
                  ('Budget, GHCN-CAMS T', '1959–2024, %d yr' % km(s1, 'M_Tasym')['n'], ratio(km(s1, 'M_Tasym')), BLACK, 'h', True),
                  ('Budget, GHCN-CAMS T, GPCP P', '1979–2024, %d yr' % km(s2, 'M_Tasym_P')['n'], ratio(km(s2, 'M_Tasym_P')), BLACK, 'h', False)])]
    ax = fig.add_subplot(top[1])
    labels, y = [], 0.
    for g, (head, hc, rows) in enumerate(groups):
        if g:
            y -= .6
            ax.axhline(y+.75, color=ss.LGREY, lw=.4, ls=(0, (3, 2)))
        ax.text(.02, y+.38, head, fontsize=5.0, color=hc, ha='left', va='bottom', style='italic')
        for nm, per, v, c, mk, filled in rows:
            ax.plot(v['rho_90'], [y, y], color=c, lw=1.3, solid_capstyle='butt')
            ax.plot(v['rho'], y, marker=mk, color=c, mfc=c if filled else 'white', mec=BLACK if filled else c, mew=.6 if filled else .8,
                    ms=4.6, ls='none')
            labels.append((y, '%s\n(%s)' % (nm, per)))
            y -= 1.
    ax.axvline(1, color=BLACK, lw=.6, ls='--')
    ax.text(1.0, 1.01, 'symmetric', transform=ax.get_xaxis_transform(), fontsize=5.2, color=GREY, ha='center', va='bottom')
    ax.set_yticks([v for v, _ in labels])
    ax.set_yticklabels([t for _, t in labels], fontsize=5.0, linespacing=1.0)
    ax.set_xlim(0, 1.45)
    ax.set_ylim(y+.5, .85)
    ax.set_xlabel('Asymmetry ratio (negative / positive anomaly)')
    ss.letter(ax, 'b', x=-.66)
    ax = fig.add_subplot(bot[0])
    rows = [('Budget', b2, BLACK, 'o'), ('CAMS', B2m['CAMS_surface']['global_land'], BLUE, 's'), ('Jena', B2m['Jena_r57_v2025']['global_land'], TEAL, '^')]
    for i, (nm, v, c, mk) in enumerate(rows):
        yy = len(rows)-1-i
        ax.plot(v['mean_anomaly_90'], [yy, yy], color=c, lw=1.3, solid_capstyle='butt')
        ax.plot(v['mean_anomaly_PgC_yr'], yy, marker=mk, color=c, mec=BLACK, mew=.6, ms=4.6, ls='none')
    ax.axvline(0, color=BLACK, lw=.6, ls='--')
    ax.text(.02, len(rows)-.45, 'no net effect', fontsize=5.2, color=GREY, ha='left')
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([nm+', global' for nm, *_ in rows][::-1], fontsize=5.4)
    ax.set_ylim(-.6, len(rows)-.2)
    ax.set_xlabel('Mean anomaly (PgC yr$^{-1}$)')
    ss.letter(ax, 'c', x=-.62)
    ax = fig.add_subplot(bot[1])
    rows = [('Niño-3.4 only', km(s1, 'M0'), False), ('Niño-3.4, T (GHCN-CAMS)', km(s1, 'M_T'), False),
            ('Niño-3.4 only', km(s2, 'M0'), False), ('Niño-3.4, T (GHCN-CAMS), P', km(s2, 'M_TP'), True),
            ('Niño-3.4, T (ERA5), P', km(s3, 'M_TP'), False)]
    ys = [4.5, 3.5, 2.0, 1.0, 0.0]
    for (lab, m, main), yy in zip(rows, ys):
        for k, (c, mk, dy) in enumerate(((RED, 'o', .16), (BLUE, 's', -.16))):
            ax.plot(m['coef_90'][k], [yy+dy]*2, color=c, lw=1.2, solid_capstyle='butt')
            ax.plot(m['coef'][k], yy+dy, marker=mk, color=c, mec=BLACK, mew=.5, ms=4.0, ls='none')
        lo, hi = m['ratio_90']
        ax.text(1.04, yy, '%s (%s%s%s)' % (num(m['ratio']), num(lo), ' to ' if lo < 0 else '–', num(hi)), transform=ax.get_yaxis_transform(),
                fontsize=5.2, va='center', ha='left', fontweight='bold' if main else 'normal', clip_on=False)
    ax.text(1.04, 5.2, 'c$^-$/c$^+$ (90%)', transform=ax.get_yaxis_transform(), fontsize=5.2, va='center', ha='left', color=GREY, clip_on=False)
    for yy, t in ((5.2, '1959–2024 (%d yr)' % km(s1, 'M0')['n']), (2.6, '1979–2024 (%d yr)' % km(s2, 'M0')['n'])):
        ax.text(2.2, yy, t, fontsize=5.2, va='center', ha='right', color=BLACK, style='italic')
    ax.axhline(2.95, color=ss.LGREY, lw=.4, ls=(0, (3, 2)))
    ax.axvline(0, color=BLACK, lw=.6)
    ax.set_yticks(ys)
    ax.set_yticklabels([r[0] for r in rows], fontsize=5.2)
    for t, (_, _, main) in zip(ax.get_yticklabels(), rows):
        if main:
            t.set_fontweight('bold')
    ax.set_xlim(-.75, 2.25)
    ax.set_ylim(-.55, 5.6)
    ax.plot([], [], 'o', color=RED, mec=BLACK, mew=.5, ms=4, label='c$^+$, El Niño')
    ax.plot([], [], 's', color=BLUE, mec=BLACK, mew=.5, ms=4, label='c$^-$, La Niña')
    ss.legend(ax, loc='lower right', bbox_to_anchor=(1.0, 1.0), ncol=2, fontsize=5.1, handlelength=.8, box='none', borderpad=.2,
              columnspacing=1.0)
    ax.set_xlabel('Land response per °C of Niño-3.4 (PgC yr$^{-1}$ °C$^{-1}$)\nwith tropical land temperature T and precipitation P as further predictors')
    ss.letter(ax, 'd', x=-.48)
    save(fig, 'fig3_asymmetry')


# ------------------------------------------------------------------------------------------------ Fig. 4
def fig4(G, F, P, O, B5):
    seas = ['DJF', 'JFM', 'FMA', 'MAM', 'AMJ', 'MJJ', 'JJA', 'JAS', 'ASO', 'SON', 'OND', 'NDJ']
    oni = [(int(r.split()[1]), seas.index(r.split()[0])+1, float(r.split()[-1])) for r in (EC/'data/raw/enso_indices/oni.ascii.txt').read_text().split('\n')
           if r.split() and r.split()[0] in seas]
    oni = [(y+(m-.5)/12, v) for y, m, v in oni if y >= 2022]
    m5 = B5['B5_2_monthly_2023_2026']
    on = B5['onset_2026_oni_ge_0p5']
    fig = plt.figure(figsize=(180*MM, 112*MM))
    gs = fig.add_gridspec(3, 2, width_ratios=[2.15, 1.0], height_ratios=[.8, .75, 2.0], hspace=.12, wspace=.5)
    ax = fig.add_subplot(gs[0, 0])
    t, v = np.array([x for x, _ in oni]), np.array([y for _, y in oni])
    ax.fill_between(t, .5, v, where=v > .5, color=ss.RED_L, lw=0, interpolate=True)
    ax.fill_between(t, -.5, v, where=v < -.5, color=ss.BLUE_L, lw=0, interpolate=True)
    ax.plot(t, v, color=BLACK, lw=1.0)
    ax.axhline(0, color=GREY, lw=.4)
    for yv in (.5, -.5):
        ax.axhline(yv, color=GREY, lw=.4, ls=':')
    w = (t > 2023.4) & (t < 2024.6)
    ax.text(t[w][np.argmax(v[w])], v[w].max()+.18, '2023–24 El Niño', ha='center', fontsize=5.8, color=RED, fontweight='bold')
    first = sorted(on)[0]
    ax.text(2026.2, 2.45, '2026–27 El Niño (observed):\nONI ≥ +0.5 °C since %s %s' % (('Apr–Jun' if first.endswith('-05') else first), first[:4]),
            ha='right', va='center', fontsize=5.4, color=ss.RED_D, linespacing=1.0)
    ax.set_ylim(-1.15, 3.3)
    ax.set_ylabel('ONI (°C)')
    ax.tick_params(labelbottom=False)
    ax.set_xlim(2022.9, 2026.9)
    ss.letter(ax, 'a', x=-.1, y=1.04)
    b4 = F['B4_global_monthly']
    tm = np.array([int(s[:4])+(int(s[5:])-.5)/12 for s in b4['months']])
    ax = fig.add_subplot(gs[1, 0], sharex=ax)
    ax.axvspan(2023.5, 2025.0, color=ss.PALE, lw=0, zorder=0)
    ax.axvspan(2025.0, 2026.5, color=EVB['2023'], alpha=.45, lw=0, zorder=0)
    for x_, y_ in zip(tm, b4['anom_Bm']):
        ss.lollipop(ax, x_, y_, RED if y_ > 0 else BLUE, mfc='white' if x_ > 2025 else (RED if y_ > 0 else BLUE), lw=.7, ms=2.2)
    ax.axhline(0, color=BLACK, lw=.5)
    ax.axvline(2025.0, color=BLACK, lw=.6, ls=(0, (2, 1.5)))
    ax.set_ylabel('Monthly\n(PgC)')
    ax.set_ylim(-.55, .75)
    ax.tick_params(labelbottom=False)
    ss.letter(ax, 'b', x=-.1, y=1.0)
    ax = fig.add_subplot(gs[2, 0], sharex=ax)
    ax.axvspan(2023.5, 2025.0, color=ss.PALE, lw=0, zorder=0)
    ax.axvspan(2025.0, 2026.5, color=EVB['2023'], alpha=.45, lw=0, zorder=0)
    env = m5['envelope']
    ax.fill_between(tm, env['combined_p5'], env['combined_p95'], color='#BDBDBD', alpha=.6, lw=0, zorder=1)
    for k, lw, ls2 in (('Bm', 1.7, (0, (3, 1.6))), ('B2', .9, (0, (1.2, 1.2)))):
        c = np.cumsum(b4['anom_'+k])
        i24 = 17
        ax.plot(tm[:i24+1], c[:i24+1], color=BLACK, lw=lw, ls='-' if k == 'Bm' else (0, (4, 1.5)), zorder=3)
        ax.plot(tm[i24:], c[i24:], color=BLACK, lw=lw, ls=ls2, zorder=3)
    for name, c, lab in (('CAMS_surface', BLUE, 'CAMS'), ('CT2026', PURPLE, 'CT2026')):
        pm = F['cumulative_event_curves']['2023'][name]
        tt = np.array([int(s[:4])+(int(s[5:])-.5)/12 for s in pm['months']])
        cc = np.asarray(pm['global_land'])
        ax.plot(tt, cc, color=c, lw=1.0, zorder=2)
        ax.text(tt[-1]+.04, cc[-1], lab, fontsize=5.4, color=c, va='center')
    ax.axhline(0, color=BLACK, lw=.5)
    ax.axvline(2025.0, color=BLACK, lw=.6, ls=(0, (2, 1.5)))
    ax.text(2025.04, 7.6, 'from 2025: ocean and land-use terms extrapolated,\nfossil emissions from Carbon Monitor', fontsize=5.2, va='top', color=BLACK, linespacing=1.0)
    ax.text(2023.56, 7.6, 'loss window', fontsize=5.6, color=GREY, va='top')
    bl = G['B4_global']['baselines']
    Lm, L2, dm, d2 = bl['Bm']['L'], bl['B2']['L'], bl['Bm']['D_18mo'], bl['B2']['D_18mo']
    ax.annotate('loss L = %s–%s PgC' % (num(Lm, 1), num(L2, 1)), (2024.97, (Lm+L2)/2), xytext=(2024.12, 1.15), fontsize=5.8, color=RED,
                arrowprops=dict(arrowstyle='->', lw=.6, color=RED))
    ax.plot([tm[-1]+.06]*2, [dm, d2], color=ss.RED_D, lw=2.4, solid_capstyle='butt', zorder=4)
    q = m5['combined']['D_p5_p50_p95']
    ax.annotate('still missing in June 2026\nD = %s–%s PgC (5–95%%: %s–%s)' % (num(dm, 1), num(d2, 1), num(q[0], 1), num(q[2], 1)),
                (tm[-1]+.06, (dm+d2)/2), xytext=(2025.12, .55), fontsize=5.6, color=ss.RED_D, fontweight='bold',
                arrowprops=dict(arrowstyle='->', lw=.6, color=ss.RED_D))
    ax.set_ylabel('Cumulative land anomaly since July 2023\n(PgC; + net loss to the atmosphere)')
    ax.set_ylim(-.4, 7.75)
    ax.set_xticks([2023, 2024, 2025, 2026])
    ax.plot([], [], color=BLACK, lw=1.7, label='budget, linear baseline (dashed: extrapolated terms)')
    ax.plot([], [], color=BLACK, lw=.9, ls=(0, (4, 1.5)), label='budget, quadratic baseline')
    ax.fill_between([], [], [], color='#BDBDBD', alpha=.6, lw=0, label='budget-term variants, 5–95%')
    ax.plot([], [], color=BLUE, lw=1.0, label='inversions, land (to December 2025)')
    ss.legend(ax, loc='upper center', bbox_to_anchor=(.5, -.1), ncol=2, fontsize=5.3, handlelength=1.8, columnspacing=1.0, box='grey')
    ss.letter(ax, 'c', x=-.1, y=1.0)
    # d: R in the budget and in the inversions
    ax = fig.add_subplot(gs[:, 1])
    class_bands(ax)
    one = m5['one_at_a_time']
    sb = G['B4_global']['baselines']
    rws = [('budget, linear', 'Jan 2025–Jun 2026', sb['Bm']['R_18mo'], None, BLACK, 'o'), ('budget, quadratic', 'Jan 2025–Jun 2026', sb['B2']['R_18mo'], None, BLACK, 's'),
           ('budget, all variants', '5–95%', m5['combined']['R_p5_p50_p95'][1], m5['combined']['R_p5_p50_p95'], GREY, 'D'), None]
    bp = P
    for reg, rl_ in (('global_land', 'global'), ('tropical_land', 'tropical')):
        rws.append(('CAMS, %s land' % rl_, '2025', B5_inv(bp, 'CAMS_surface', reg), None, BLUE, 's'))
        rws.append(('CT2026, %s land' % rl_, '2025', B5_inv(bp, 'CT2026', reg), None, PURPLE, '^'))
        rws.append(('this study, %s land' % rl_, 'calendar 2025', O[reg]['R'], None, BLACK, 'D'))
        if reg == 'global_land':
            rws.append(None)
    ys = list(range(len(rws)))[::-1]
    labs = []
    for y, r in zip(ys, rws):
        if r is None:
            ax.axhline(y, color=GREY, lw=.4, ls=(0, (3, 2)))
            continue
        nm, per, v, rg, c, mk = r
        if rg is not None:
            ax.add_patch(Rectangle((rg[0], y-.25), rg[2]-rg[0], .5, fc='#BDBDBD', ec='none', alpha=.8, zorder=2))
        ax.plot(v, y, marker=mk, color=c, mfc=c if mk != 'D' or c != BLACK else BLACK, mec=BLACK, mew=.5, ms=4.4, ls='none', zorder=4)
        labs.append((y, '%s\n(%s)' % (nm, per)))
    ax.set_yticks([y for y, _ in labs])
    ax.set_yticklabels([t for _, t in labs], fontsize=5.2, linespacing=1.0)
    ax.set_xlim(-.45, 1.05)
    ax.set_ylim(-.7, len(rws)-.3)
    ax.set_xlabel('Repaid fraction of the 2023–24 loss')
    ss.letter(ax, 'd', x=-1.0, y=1.0)
    save(fig, 'fig4_back_to_back')


def B5_inv(P, prod, reg):
    e = P[prod]['events']['2023'][reg]
    return e['R']['1']
# ------------------------------------------------------------------------------------------------ Fig. 5
def fig5(F, Fi, F4, PR):
    fig = plt.figure(figsize=(180*MM, 128*MM))
    outer = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.0], hspace=.5)
    top = outer[0].subgridspec(1, 2, wspace=.2)
    prods = (('CAMS_surface', BLUE, 'CAMS'), ('Jena_r57_v2025', TEAL, 'Jena'), ('CT2026', PURPLE, 'CT2026'))
    for k, (reg, lab) in enumerate((('tropical_land', 'tropical land'), ('extratropical_land', 'extratropical land'))):
        ax = fig.add_subplot(top[k])
        ax.axvspan(2015.5, 2017.0, color=ss.PALE, lw=0, zorder=0)
        for name, c, nm in prods:
            pm = F['cumulative_event_curves']['2015'][name]
            tt = np.array([int(s[:4])+(int(s[5:])-.5)/12 for s in pm['months']])
            cc = np.asarray(pm[reg])
            ax.plot(tt, cc, color=c, lw=1.3)
            dy = {'tropical_land': {'CAMS_surface': .12, 'Jena_r57_v2025': -.25, 'CT2026': .05},
                  'extratropical_land': {'CAMS_surface': -.25, 'Jena_r57_v2025': .1, 'CT2026': 0}}[reg][name]
            ax.text(2020.03, cc[-1]+dy, nm, fontsize=5.4, color=c, va='center')
        ax.axhline(0, color=BLACK, lw=.5)
        ax.set_xlim(2015.5, 2020.0)
        ax.set_ylim(-.7, 4.9)
        ax.set_xticks([2016, 2017, 2018, 2019, 2020])
        ax.text(.03, .96, lab, transform=ax.transAxes, fontsize=6.0, fontweight='bold', va='top')
        ax.text(2016.25, -.5, 'loss window', fontsize=5.4, color=GREY, ha='center')
        if k == 0:
            ax.set_ylabel('Cumulative anomaly since July 2015\n(PgC; + loss to the atmosphere)')
        else:
            ax.tick_params(labelleft=False)
        ss.letter(ax, 'ab'[k], x=-.15 if k == 0 else -.05)
    ax = fig.add_subplot(outer[1])
    PART = (('nonfire', -.08, BLUE, 'o', 'not burnt'), ('fast', .18, ss.GOLD, 's', 'savanna, grass, crop fire'),
            ('slow', .44, ss.RED_D, 'D', 'forest, peat, deforestation fire'))
    W = .05                                                              # GFED5.1 (filled) left, GFED4.1s (open) right of each part
    for i, y0 in enumerate(('1997', '2009', '2015', '2023')):
        e4, e5 = F4['events'][y0], Fi['events'][y0]
        L = e4['L_median']
        if y0 == '1997':                                                 # GFED5.1 has no class split before 2002
            Lp = {k: PR[k]['events']['1997']['tropical_land']['L'] for k in ('CAMS_surface', 'Jena_r57_v2025')}
            assert abs(float(np.median(list(Lp.values())))-L) < 1e-12
            v5 = {'nonfire': L-e5['total_PgC']}
        else:
            Lp = e5['L_tropical_by_product']
            assert abs(e5['L_median']-L) < 1e-12
            g = e5['fire_anomaly_PgC']
            v5 = {'slow': g['slow'], 'fast': g['fast'], 'nonfire': L-e5['total_PgC']}
        g4 = e4['fire_anomaly_PgC']
        v4 = {'slow': g4['slow'], 'fast': g4['fast'], 'nonfire': L-e4['total_PgC']}
        x0 = i-.34
        ax.plot([x0]*2, [min(Lp.values()), max(Lp.values())], color=BLACK, lw=.8, zorder=2)
        for nm, mk in (('CAMS_surface', 's'), ('CT2026', '^'), ('Jena_r57_v2025', 'o')):
            if nm in Lp:
                ax.plot(x0, Lp[nm], marker=mk, ms=2.8, color=BLACK, mfc='white', mew=.6, ls='none', zorder=3)
        ss.lollipop(ax, x0, L, BLACK, ms=4.8, lw=0)
        ax.text(x0, max(Lp.values())+.1, 'L %s' % num(L), ha='center', va='bottom', fontsize=5.4)
        for key, dx, c, mk, _ in PART:
            for vals, sx, filled in ((v5, -W, True), (v4, W, False)):
                if key not in vals:
                    continue
                x, v = i+dx+sx, vals[key]
                ax.plot([x]*2, [0, v], color=c, lw=.9, solid_capstyle='butt', zorder=2)
                ax.plot(x, v, marker=mk, ms=3.6, color=c, mfc=c if filled else 'white', mec=BLACK if filled else c, mew=.5 if filled else .8,
                        ls='none', zorder=3)
                ax.text(x, max(v, 0)+.07, num(100*v/L, 0)+'%', ha='center', va='bottom', fontsize=4.7, color=c)
    ax.text(0+.18, 1.95, 'GFED5.1:\nclasses only\nfrom 2002', ha='center', va='bottom', fontsize=4.9, color=GREY, linespacing=1.0)
    ax.axhline(0, color=BLACK, lw=.5)
    for xs in (.58, 1.58, 2.58):                                         # group i spans i-0.34 to i+0.49
        ax.axvline(xs, color=ss.LGREY, lw=.5, ls=(0, (3, 2)), zorder=0)
    ax.set_xticks([i+.075 for i in range(4)])
    ax.set_xticklabels(['1997–98', '2009–10', '2015–16', '2023–24'])
    ax.set_ylabel('Tropical land loss L\nand its parts (PgC)')
    ax.set_xlim(-.55, 3.62)
    ax.set_ylim(-.3, 3.75)
    ax.text(.995, .97, 'filled: GFED5.1; open: GFED4.1s (beta after 2016)', transform=ax.transAxes, fontsize=5.4, va='top', ha='right', color=BLACK)
    ax.plot([], [], 'o', color=BLACK, ms=4, label='L, median of the inversions')
    ax.plot([], [], 's', color=BLACK, mfc='white', ms=2.8, mew=.6, label='L in CAMS (square), CT2026 (triangle), Jena (circle)')
    for key, dx, c, mk, lab in PART:
        ax.plot([], [], mk, color=c, mec=BLACK, mew=.5, ms=3.6, label=lab)
    ss.legend(ax, loc='upper center', bbox_to_anchor=(.5, -.13), ncol=5, handlelength=1.0, fontsize=5.1, columnspacing=1.0, box='grey')
    ss.letter(ax, 'c', x=-.065)
    save(fig, 'fig5_inversions_fire')
# ------------------------------------------------------------------------------------------------ Supplementary figures
def sfig1_baselines(F, G):
    """Residual land sink and its linear and quadratic baselines (former Fig. 1a)."""
    an, ev, st = F['annual'], G['B1_global']['events'], G['setup']
    ys, a, a2 = np.array(an['years']), np.array(an['anom_Bm']), np.array(an['anom_B2'])
    volc, fit, sink = np.array(an['volcanic']), np.array(an['fit_year']), np.array(an['residual_sink'])
    base, base2 = sink+a, sink+a2
    assert np.abs(np.diff(base, 2)).max() < 1e-9 and np.abs(np.diff(base2, 3)).max() < 1e-9
    assert sorted(ys[fit].tolist()) == sorted(st['fit_years_Bm'])
    fig, ax = plt.subplots(figsize=(180*MM, 62*MM))
    for y0, e in ev.items():
        y = int(y0)
        ax.axvspan(y-.5, y+1.5, color=EVB[y0], lw=0, zorder=0)
        rec = e['Bm'].get('recovery_years') or []
        if rec:
            ax.axvspan(rec[0]-.5, rec[-1]+.5, color=EVB[y0], alpha=.45, lw=0, zorder=0)
        ax.text(y+.5, 5.15, evname(y0), ha='center', fontsize=5.6, fontweight='bold', color=EVC[y0] if y0 not in ('1972', '2009') else GREY)
    ax.plot(ys, base, color=BLACK, lw=1.0, label='linear baseline (Bm)', zorder=2)
    ax.plot(ys, base2, color=BLACK, lw=.8, ls='--', label='quadratic baseline (B2)', zorder=2)
    ax.plot(ys[fit], sink[fit], 'o', color=BLACK, mec=BLACK, mew=.5, ms=3.4, label='fit years (ENSO-neutral, n = %d)' % fit.sum(), zorder=4)
    other = ~fit & ~volc
    ax.plot(ys[other], sink[other], 'o', color='white', mec=BLACK, mew=.5, ms=3.4, label='other years', zorder=4)
    ax.plot(ys[volc], sink[volc], 'X', color=GREY, mec=BLACK, mew=.3, ms=3.6, label='volcanic years', zorder=4)
    ax.set_xlim(1958, 2026)
    ax.set_ylim(-.6, 5.6)
    ax.set_ylabel('Residual land sink\n(PgC yr$^{-1}$, uptake +)')
    ss.legend(ax, loc='lower right', ncol=2, handlelength=1.4, columnspacing=.9, fontsize=5.6)
    save(fig, 'sfig1_baselines')


def sfig2_asymmetry(B5):
    v = B5['B5_3_asymmetry']['variants']
    names = list(v)
    fig, ax = plt.subplots(figsize=(120*MM, 92*MM))
    for i, k in enumerate(names):
        y = len(names)-1-i
        r = v[k]
        c = BLACK if i == 0 else (BLUE if r['rho_90'][1] < 1 else ORANGE)
        ax.plot(r['rho_90'], [y, y], color=c, lw=1.2, solid_capstyle='butt')
        ax.plot(r['rho'], y, 'o', color=c, mec=BLACK, mew=.5, ms=4.0 if i else 4.8)
        ax.text(1.27, y, 'n = %d' % r['n'], fontsize=5.0, va='center', color=GREY)
    ax.axvline(1, color=BLACK, lw=.6, ls='--')
    ax.axvline(v[names[0]]['rho'], color=BLACK, lw=.5, ls=':')
    lab = {names[0]: 'primary: Niño-3.4 Aug–Jul, linear baseline'}
    ax.set_yticks(range(len(names)))
    ax.set_yticklabels([lab.get(k, k).replace('Nino', 'Niño').replace('(window ends in month ', '(to month ') for k in names][::-1], fontsize=5.4)
    ax.set_xlim(0, 1.36)
    ax.set_ylim(-.7, len(names)-.3)
    ax.set_xlabel('Apparent asymmetry ratio c$^-$/c$^+$ (global carbon budget; 90% interval)')
    ax.plot([], [], 'o', color=BLUE, mec=BLACK, mew=.5, ms=3.6, label='upper limit below 1')
    ax.plot([], [], 'o', color=ORANGE, mec=BLACK, mew=.5, ms=3.6, label='interval includes 1')
    ss.legend(ax, loc='lower right', fontsize=5.4, bbox_to_anchor=(.93, .0))
    save(fig, 'sfig2_asymmetry_sensitivity')


REG_ROWS = (('global_land', 'Global land'), ('tropical_land', 'Tropical land'), ('extratropical_land', 'Extratropical land'),
            ('SA_tropical', 'Tropical South America'), ('N_Africa', 'Northern Africa'), ('S_Africa', 'Southern Africa'),
            ('Trop_Asia', 'Tropical Asia'))
PROD_STYLE = (('CAMS_surface', 'CAMS (in situ)', 'o', ss.PRODUCT['CAMS_surface']), ('Jena_r57_v2025', 'Jena CarboScope', 's', ss.PRODUCT['Jena_r57_v2025']),
              ('CT2026', 'CarbonTracker CT2026', '^', ss.PRODUCT['CT2026']))
DESC_STYLE = (('CAMS_satellite', 'CAMS (satellite), descriptive', 'o'), ('MIP_LNLGOGIS_EnsMean', 'OCO-2 v10 MIP mean, descriptive', 's'))


def region_order(P, ev, h):
    """the three aggregates first, then the four tropical regions by the median R of the inversions with a clear loss (largest first;
    regions without a clear loss last)"""
    def med(reg):
        v = [P[p]['events'][ev][reg]['R'][h] for p, *_ in PROD_STYLE if (P[p]['events'].get(ev, {}).get(reg) or {}).get('clear_loss')
             and P[p]['events'][ev][reg]['R'].get(h) is not None]
        return float(np.median(v)) if v else None
    regs = sorted(REG_ROWS[3:], key=lambda r: (med(r[0]) is None, -(med(r[0]) or 0)))
    return list(REG_ROWS[:3])+regs


def sfig3_regions(P, O):
    """Repaid fraction by region in the inversions (former Fig. 5); filled: clear loss; open grey: descriptive products; the
    tropical regions of each panel sorted by their median R (review R1b)."""
    fig, axs = plt.subplots(1, 2, figsize=(180*MM, 82*MM), gridspec_kw={'wspace': .62})
    for ax, ev, h, title in ((axs[0], '2015', '3', '2015–16, R(3)'), (axs[1], '2023', '1', '2023–24, R in 2025')):
        class_bands(ax, alpha=.8)
        n_rows = len(REG_ROWS)
        rows = region_order(P, ev, h)
        cover = [prod for prod, *_ in PROD_STYLE if (P[prod]['events'].get(ev, {}).get('global_land') or {}).get('n_recovery_months', 0) > 0]
        ax.axhline(n_rows-3-.5, color=ss.LGREY, lw=.5, ls=(0, (3, 2)), zorder=1)
        for i, (reg, _) in enumerate(rows):
            y = n_rows-1-i
            shown = 0
            for k, (prod, _, mk, col) in enumerate(PROD_STYLE):
                e = P[prod]['events'].get(ev, {}).get(reg)
                if e and e.get('clear_loss') and e['R'].get(h) is not None:
                    ax.plot(e['R'][h], y+.18-.12*k, mk, color=col, ms=4.4, mec=BLACK, mew=.45, zorder=4)
                    shown += 1
            if ev == '2015':
                for k, (prod, _, mk) in enumerate(DESC_STYLE):
                    e = P[prod]['events'].get(ev, {}).get(reg)
                    if e and e.get('clear_loss') and e['R'].get(h) is not None:
                        ax.plot(e['R'][h], y-.24-.1*k, mk, color=GREY, mfc='white', ms=3.2, mew=.6, zorder=3)
            else:
                o = O.get(reg)
                if o and o.get('R') is not None:
                    ax.plot(o['R'], y-.24, 'D', color=ss.INK, ms=4.2, mec=BLACK, mew=.45, zorder=5)
            ax.text(1.62, y, '%d of %d' % (shown, len(cover)), fontsize=5.4, va='center', ha='right', color=BLACK)
        ax.text(1.62, n_rows-.42, 'clear loss', fontsize=5.0, va='bottom', ha='right', color=GREY)
        ax.set_xlim(-2.1, 1.65)
        ax.set_ylim(-.7, n_rows-.05)
        ax.set_xlabel('Repaid fraction R')
        ax.text(.02, .99, title, transform=ax.transAxes, fontsize=6.0, va='top', ha='left', color=BLACK, zorder=6,
                bbox=dict(fc='white', ec='none', pad=.8, alpha=.9))
        ax.set_yticks(range(n_rows))
        ax.set_yticklabels([lab for _, lab in rows][::-1])
    for ax, s in zip(axs, 'ab'):
        ss.letter(ax, s, x=-.33, y=1.02)
    for prod, lab, mk, col in PROD_STYLE:
        axs[1].plot([], [], mk, color=col, ms=4, label=lab)
    axs[1].plot([], [], 'D', color=ss.INK, ms=4, label='this study (calendar years)')
    for prod, lab, mk in DESC_STYLE:
        axs[1].plot([], [], mk, color=GREY, mfc='white', ms=3.5, label=lab)
    lg = fig.legend(*axs[1].get_legend_handles_labels(), loc='upper center', bbox_to_anchor=(.5, -.02), ncol=3, fontsize=5.8)
    lg.get_frame().set_facecolor(ss.PALE)
    lg.get_frame().set_edgecolor(ss.PALE)
    save(fig, 'sfig3_regions')


def sfig4_biomass():
    rf.fig6()                                                            # writes fig6_biomass in FIG
    for ext in ('png', 'pdf'):
        (FIG/('fig6_biomass.'+ext)).replace(FIG/('sfig4_biomass.'+ext))
    (FIG/'hires'/'fig6_biomass.png').replace(FIG/'hires'/'sfig4_biomass.png')


def esm_R(ax, E, G):
    """Conditional repaid fraction of the Earth system models at the observed post-event states."""
    jud = G['B1_global']['judgement']
    for i, y0 in enumerate(('1987', '1997', '2015')):
        R = [r for r in jud[y0]['R'].values() if r is not None]
        ms = [(k, m['C4']['per_event_obs'][y0], m['C4']['class']) for k, m in E['models'].items() if 'C4' in m and m['C4']['per_event_obs'].get(y0)]
        xs = i+np.linspace(-.3, .3, len(ms))
        for x, (k, r, c_) in zip(xs, sorted(ms, key=lambda t: t[1]['pred'])):
            c = RED if c_ == 'faster' else ORANGE
            ax.plot([x, x], r['pred_90'], color=c, lw=.6, alpha=.7)
            ax.plot(x, r['pred'], 'o', ms=2.8, color=c, mfc=c if c_ == 'faster' else 'white', mec=BLACK if c_ == 'faster' else c, mew=.55)
        ax.add_patch(plt.Rectangle((i-.42, min(R)), .84, max(max(R)-min(R), .02), color=BLACK, alpha=.35, lw=0, zorder=1))
        ax.text(i, -1.9, 'n = %d' % len(ms), ha='center', fontsize=5.2, color=GREY)
    ax.axhline(0, color=BLACK, lw=.4)
    ax.axhline(1, color=BLACK, lw=.5, ls='--')
    ax.set_xticks(range(3))
    ax.set_xticklabels(['1987–88, R(2)', '1997–98, R(3)', '2015–16, R(3)'], fontsize=5.8)
    ax.set_ylabel('Repaid fraction R')
    ax.set_ylim(-2.0, 2.5)
    ax.plot([], [], 'o', color=ORANGE, mfc='white', ms=3, label='Earth system model, conditional R (90% interval)')
    ax.plot([], [], 'o', color=RED, ms=3, label='model judged to repay faster')
    ax.add_patch(plt.Rectangle((0, 0), 0, 0, color=BLACK, alpha=.35, label='global carbon budget, range over three baselines'))
    ss.legend(ax, loc='upper left', bbox_to_anchor=(1.02, 1.0), fontsize=5.6, handlelength=1.2, borderaxespad=0)


def sfig5_esms(E, G, SL):
    rho_obs = E['references']['global']['GCB']
    items = [(k, m['C2_global'], m['C2_class']) for k, m in E['models'].items() if 'C2_global' in m]
    obs = {'c_plus': SL['point']['c_plus'], 'c_minus': SL['point']['c_minus'], 'c_plus_90': SL['c_plus_90'], 'c_minus_90': SL['c_minus_90']}
    fig = plt.figure(figsize=(180*MM, 150*MM))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.15, 1.0], height_ratios=[1.0, .62], wspace=.42, hspace=.62)
    ax = fig.add_subplot(gs[0, 0])
    S = av.J('repay_summary.json')['B2']['values']['GCB_annual']
    af.wedge(ax, rho_obs, S['rho_90'], 2.3)
    af.scatter(ax, items, obs, (-.5, 2.25), (-.5, 1.75), ORANGE)
    af.legend_points(ax, ORANGE, 'Earth system model')
    ss.legend(ax, loc='upper center', bbox_to_anchor=(.5, -.17), ncol=2, fontsize=5.6, handlelength=1.5, columnspacing=1., box='grey')
    ax.text(.03, .97, 'n = %d models' % len(items), transform=ax.transAxes, fontsize=5.6, va='top')
    ss.letter(ax, 'a')
    ax = fig.add_subplot(gs[0, 1])
    items = sorted(items, key=lambda t: t[1]['f']['GCB'])
    for i, (name, r, c_) in enumerate(items):
        c = GREY if c_ == 'no_clear_el_nino_response' else ORANGE
        ss.lollipop(ax, i, max(r['f']['GCB'], 1e-4), c, base=1e-4, mfc=c if c_ == 'more_symmetric' else 'white', ms=3.8, lw=.8, horizontal=True)
    ax.axvline(.05, color=BLACK, lw=.7, ls='--')
    ax.text(.056, -.55, '0.05', fontsize=5.6, va='bottom')
    ax.set_xscale('log')
    ax.set_xlim(1e-4, 2.)
    ax.set_yticks(range(len(items)))
    ax.set_yticklabels([n for n, _, _ in items], fontsize=5.4)
    ax.set_ylim(-.7, len(items)-.3)
    ax.set_xlabel('Probability of a 57-year record with ρ ≤ %.2f' % rho_obs)
    ax.plot([], [], 'o', color=ORANGE, ms=3.4, mec=BLACK, mew=.5, label='more symmetric than observed')
    ax.plot([], [], 'o', color=ORANGE, mfc='white', ms=3.4, mew=.6, label='not more symmetric')
    ax.plot([], [], 'o', color=GREY, mfc='white', ms=3.4, mew=.6, label='no clear El Niño response')
    ss.legend(ax, loc='lower right', fontsize=5.2, handlelength=1.0)
    ss.letter(ax, 'b')
    ax = fig.add_subplot(gs[1, 0])
    esm_R(ax, E, G)
    ss.letter(ax, 'c')
    save(fig, 'sfig5_esms')


def sfig6_climate(E):
    oc = E['obs_climate']
    ms = sorted([(k, m['C3']) for k, m in E['models'].items() if 'C3' in m], key=lambda kv: kv[1]['T']['rho'])
    fig, ax = plt.subplots(figsize=(120*MM, 92*MM))
    ax.axvspan(*oc['ghcn']['rho_90'], color=GREY, alpha=.2, lw=0)
    ax.axvline(oc['ghcn']['rho'], color=GREY, lw=1)
    ax.axvspan(*oc['era5']['rho_90'], color=SKY, alpha=.18, lw=0)
    ax.axvline(oc['era5']['rho'], color=SKY, lw=1)
    ax.axvline(1, color=BLACK, lw=.6, ls='--')
    for i, (k, c) in enumerate(ms):
        col = {'within': ORANGE, 'above': RED, 'below': BLUE}[c['T']['vs_obs']]
        ax.plot(min(max(c['T']['rho'], -1.5), 3.5), i, 'o', color=col, mec=BLACK, mew=.5, ms=3.8)
    ax.text(oc['ghcn']['rho_90'][1]+.03, len(ms)-.2, 'GHCN-CAMS 1959–2014\n(90% interval)', fontsize=5.4, color='#555555', va='top')
    ax.text(oc['era5']['rho_90'][0]-.03, len(ms)-.2, 'ERA5 1979–2014\n(90% interval)', fontsize=5.4, color=ss.BLUE_D, va='top', ha='right')
    ax.set_yticks(range(len(ms)))
    ax.set_yticklabels([k for k, _ in ms], fontsize=5.6)
    ax.set_xlim(-1.5, 3.5)
    ax.set_ylim(-.7, len(ms)+1.6)
    ax.set_xlabel('Asymmetry ratio of tropical land temperature, ρ$_T$ (n = %d models)' % len(ms))
    for col, t in ((BLUE, 'below the observed interval'), (ORANGE, 'within'), (RED, 'above')):
        ax.plot([], [], 'o', color=col, mec=BLACK, mew=.5, ms=3.4, label=t)
    ss.legend(ax, loc='lower right', fontsize=5.6)
    save(fig, 'sfig6_climate')


def sfig7_future(Fu):
    fig, ax = plt.subplots(figsize=(110*MM, 95*MM))
    ms = sorted([(k, v) for k, v in Fu['models'].items() if 'ssp585' in v], key=lambda kv: kv[1]['ssp585']['dM_point_PgC_yr'])
    for i, (k, v) in enumerate(ms):
        for s, dy, c in (('ssp245', .17, BLUE), ('ssp585', -.17, RED)):
            d = v[s]['dM_PgC_yr']
            ax.plot([d['p10'], d['p90']], [i+dy, i+dy], color=c, lw=.9)
            ax.plot(v[s]['dM_point_PgC_yr'], i+dy, 'o', color=c, mec=BLACK, mew=.45, ms=3.2)
            if v[s]['dM_own_PgC_yr'] is not None:
                ax.plot(v[s]['dM_own_PgC_yr'], i+dy, 'o', color=c, mfc='white', ms=2.8, mew=.6)
    for s, y, c in (('ssp245', len(ms)+.9, BLUE), ('ssp585', len(ms)+.4, RED)):
        d = Fu[s]['dM_2071_2100_PgC_yr']
        ax.plot([d['p10'], d['p90']], [y, y], color=c, lw=2.2, solid_capstyle='butt')
        ax.plot(d['median'], y, '|', color=BLACK, ms=6)
    ax.axvline(0, color=BLACK, lw=.5)
    ax.set_yticks(list(range(len(ms)))+[len(ms)+.65])
    ax.set_yticklabels([k for k, _ in ms]+['all models (n = %d)' % len(ms)], fontsize=5.4)
    ax.set_ylim(-.7, len(ms)+1.4)
    ax.set_xlabel('Change of the mean land anomaly, 2071–2100 (PgC yr$^{-1}$)')
    ax.plot([], [], 'o', color=BLUE, mec=BLACK, mew=.45, ms=3, label='SSP2-4.5, observed coefficients (10–90%)')
    ax.plot([], [], 'o', color=RED, mec=BLACK, mew=.45, ms=3, label='SSP5-8.5, observed coefficients (10–90%)')
    ax.plot([], [], 'o', color=GREY, mfc='white', ms=3, label="model's own coefficients")
    ss.legend(ax, loc='upper center', bbox_to_anchor=(.45, -.12), ncol=2, fontsize=5.6, handlelength=1.2, columnspacing=1., box='grey')
    save(fig, 'sfig7_future')


def main():
    rf.check()
    av.check_sums()
    rf.style()
    FIG.mkdir(exist_ok=True)
    for f in list(FIG.glob('*.png'))+list(FIG.glob('*.pdf'))+list(FIG.glob('hires/*.png')):   # no stale figures
        f.unlink()
    rf.FIG = af.FIG = FIG
    G, F, PP, SL = rf.J('repay_global.json'), rf.J('repay_figdata.json'), rf.J('repay_products.json'), rf.J('repay_slope_ci.json')
    O = rf.J('repay_own2025.json')['configs']['all']
    E, Fu = av.J('asym_esm.json'), av.J('asym_future.json')
    B5 = load_b5()
    K, F4 = load_sd('repay_posthoc_b6_climate.json'), load_sd('repay_posthoc_b6_fire.json')
    fig1(G, F, B5)
    fig2(G, PP['products'], O, B5)
    fig3(G, F, PP, SL, E['obs_climate'], K)
    fig4(G, F, PP['products'], O, B5)
    fig5(F, rf.J('repay_fire.json'), F4, PP['products'])
    sfig1_baselines(F, G)
    sfig2_asymmetry(B5)
    sfig3_regions(PP['products'], O)
    sfig4_biomass()
    sfig5_esms(E, G, SL)
    sfig6_climate(E)
    sfig7_future(Fu)
    sys.path.insert(0, str(HERE))
    import mg_schematic                                                  # Fig. 6, the mechanism schematic
    mg_schematic.main()
    print('figures written:', ', '.join(sorted(p.stem for p in FIG.glob('*.png'))))


if __name__ == '__main__':
    raise SystemExit('Since 2026-11-26 the figures are drawn by mg_redraw_main.py and mg_redraw_si.py (author redraw); '
                     'running this module would overwrite them.')
