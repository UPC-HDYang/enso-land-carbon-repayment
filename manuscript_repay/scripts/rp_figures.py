"""Figures of the repayment manuscript (direction B), all read from manuscript_repay/source_data (copies of analysis workstation analysis files,
sha256 in SHA256SUMS). Style of 2026-11-19 (figstyle/sci_style.py, after Lin et al. 2026, Science): boxed axes, red/blue with
shades, black-edged markers, framed legends, raincloud and dot plots instead of bar charts, no titles inside the figures.
Usage: python3 -B rp_figures.py"""
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT.parent/'figstyle'))
import sci_style as ss  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

SD, FIG = ROOT.parent/'analysis', ROOT/'figures'
RED, BLUE, GREY, ORANGE, GREEN, PURPLE, SKY, BLACK = ss.RED, ss.BLUE, ss.GREY, ss.ORANGE, ss.TEAL, ss.PURPLE, ss.SKY, ss.INK
EVC, EVB = ss.EVENT, ss.EVENT_BG
MM = ss.MM


def check():
    for line in (SD/'SHA256SUMS').read_text().split('\n'):
        if line.strip():
            h, n = line.split()
            assert hashlib.sha256((SD/n).read_bytes()).hexdigest() == h, n


def J(n):
    return json.loads((SD/n).read_text())


def style():
    ss.apply()


def save(fig, name):
    ss.save(fig, FIG/name)


def label(ax, s, x=-0.07, y=1.03):
    ss.letter(ax, s, x=x, y=y)


def evname(y0):
    return '%s–%s' % (y0, str(int(y0)+1)[2:])


def fig1():
    F, G = J('repay_figdata.json'), J('repay_global.json')
    an, ev, st = F['annual'], G['B1_global']['events'], G['setup']
    ys, a, a2 = np.array(an['years']), np.array(an['anom_Bm']), np.array(an['anom_B2'])
    volc, fit, sink = np.array(an['volcanic']), np.array(an['fit_year']), np.array(an['residual_sink'])
    base, base2 = sink+a, sink+a2                     # the baselines follow from the stored anomalies (a = baseline − sink)
    assert np.abs(np.diff(base, 2)).max() < 1e-9 and np.abs(np.diff(base2, 3)).max() < 1e-9      # linear and quadratic
    assert sorted(ys[fit].tolist()) == sorted(st['fit_years_Bm'])
    sd_fit = a[fit].std(ddof=1)                       # year-to-year variability of the neutral fit years (descriptive)
    fig = plt.figure(figsize=(180*MM, 150*MM))
    gs = fig.add_gridspec(3, 2, height_ratios=[1, 1.05, 1.25], width_ratios=[1.0, 1.0], hspace=.42, wspace=.26)

    def events(ax, ytxt=None):
        for y0, e in ev.items():
            y = int(y0)
            ax.axvspan(y-.5, y+1.5, color=EVB[y0], lw=0, zorder=0)
            rec = e['Bm'].get('recovery_years') or []
            if rec:
                ax.axvspan(rec[0]-.5, rec[-1]+.5, color=EVB[y0], alpha=.4, lw=0, zorder=0)
            if ytxt:
                ax.text(y+.5, ytxt, evname(y0), ha='center', fontsize=5.6, fontweight='bold', color=EVC[y0] if y0 not in ('1972', '2009') else GREY)
        ax.set_xlim(1958, 2026)

    ax = fig.add_subplot(gs[0, :])
    events(ax)
    ax.plot(ys, base, color=BLACK, lw=1.0, label='linear baseline', zorder=2)
    ax.plot(ys, base2, color=BLACK, lw=.8, ls='--', label='quadratic baseline', zorder=2)
    ax.plot(ys[fit], sink[fit], 'o', color=BLACK, mec=BLACK, mew=.5, ms=3.4, label='fit years (ENSO-neutral, n = %d)' % fit.sum(), zorder=4)
    other = ~fit & ~volc
    ax.plot(ys[other], sink[other], 'o', color='white', mec=BLACK, mew=.5, ms=3.4, label='other years', zorder=4)
    ax.plot(ys[volc], sink[volc], 'X', color=GREY, mec=BLACK, mew=.3, ms=3.6, label='volcanic years', zorder=4)
    ax.set_ylabel('Residual land sink\n(PgC yr$^{-1}$, uptake +)')
    ss.legend(ax, loc='upper left', ncol=5, handlelength=1.4, columnspacing=.9, fontsize=5.6)
    ax.set_ylim(top=ax.get_ylim()[1]+1.3)
    label(ax, 'a', x=-.045)

    ax = fig.add_subplot(gs[1, :])
    events(ax, 3.35)
    ax.axhspan(-sd_fit, sd_fit, color=GREY, alpha=.22, lw=0, zorder=1)
    for y, v, vo in zip(ys, a, volc):
        if vo:
            ss.lollipop(ax, y, v, GREY, mfc='white', ls=(0, (1.5, 1.2)), lw=.7, ms=2.8)
        else:
            ss.lollipop(ax, y, v, RED if v > 0 else BLUE, lw=.9, ms=3.0)
    ax.axhline(0, color=BLACK, lw=.5, zorder=2)
    ax.set_ylim(-3.35, 3.9)
    ax.set_ylabel('Land anomaly (PgC yr$^{-1}$)\nrelease (+) / uptake (−)')
    ax.plot([], [], 'o', color=RED, mec=BLACK, mew=.5, ms=3, label='release (loss)')
    ax.plot([], [], 'o', color=BLUE, mec=BLACK, mew=.5, ms=3, label='extra uptake')
    ax.plot([], [], 'o', color='white', mec=BLACK, mew=.5, ms=3, label='volcanic year (excluded)')
    ax.fill_between([], [], [], color=GREY, alpha=.22, lw=0, label='±1 s.d. of the fit-year anomalies (%.2f PgC yr$^{-1}$)' % sd_fit)
    ss.legend(ax, loc='lower left', ncol=4, fontsize=5.6, handlelength=1.2, columnspacing=.9)
    label(ax, 'b', x=-.045)

    ax = fig.add_subplot(gs[2, 0])
    for y0 in ('1972', '2009', '1987', '1997', '2015'):
        rec = ev[y0]['Bm']['recovery_years']
        yy = list(range(int(y0), int(y0)+2))+rec
        idx = [list(ys).index(y) for y in yy]
        c, c2 = np.cumsum(a[idx]), np.cumsum(a2[idx])
        main = y0 in ('1987', '1997', '2015')
        col = EVC[y0]
        if main:
            ax.plot(range(len(yy)), c2, color=col, lw=.7, ls='--', zorder=3)
            ax.plot(range(len(yy)), c, marker='o', ms=3.4, color=col, mec=BLACK, mew=.5, lw=1.3, zorder=4)
        else:
            ax.plot(range(len(yy)), c, marker='o', ms=2.2, color=GREY, mec=GREY, lw=.6, ls=':', zorder=2)
        ax.text(len(yy)-1+.12, c[-1], evname(y0), fontsize=5.6, va='center', color=col if main else GREY,
                fontweight='bold' if main else 'normal')
    s2 = st['sigma2_PgC']
    ax.plot([.72, 1.28], [s2, s2], color=BLACK, lw=1.0)
    ax.text(1.32, s2, 'clear-loss\nthreshold σ$_2$', fontsize=5.4, va='center', color=BLACK)
    ax.axhline(0, color=BLACK, lw=.5)
    ax.axvspan(-.3, 1.3, color=ss.PALE, lw=0, zorder=0)
    ax.text(.5, 6.35, 'loss years', ha='center', fontsize=5.6, color=GREY)
    ax.set_xticks(range(5))
    ax.set_xticklabels(['y0', 'y0+1', 'y0+2', 'y0+3', 'y0+4'])
    ax.set_xlim(-.3, 4.75)
    ax.set_ylabel('Cumulative land anomaly (PgC)')
    ax.set_ylim(-3.8, 6.9)
    ax.plot([], [], color=BLACK, lw=1.3, marker='o', ms=3, mec=BLACK, label='linear baseline')
    ax.plot([], [], color=BLACK, lw=.7, ls='--', label='quadratic baseline')
    ss.legend(ax, loc='lower left', ncol=1, handlelength=1.8, fontsize=5.6)
    label(ax, 'c')

    ax = fig.add_subplot(gs[2, 1])
    J1, op = G['B1_global']['judgement'], G['B1_global']['ocean_products']
    for yv, c in ((0.8, BLUE), (0.2, RED)):
        ax.axhline(yv, color=c, lw=.5, ls=':', zorder=1)
    ax.axhline(0, color=BLACK, lw=.5)
    ax.axhline(1, color=BLACK, lw=.5, ls='--')
    for i, y0 in enumerate(('1987', '1997', '2015')):
        vals = [p[y0]['R'] for p in op['per_product'].values() if y0 in p and p[y0]['R'] is not None]
        assert len(vals) == op['R_range'][y0]['n'] and abs(min(vals)-op['R_range'][y0]['min']) < 1e-12
        ss.raincloud(ax, vals, i, EVC[y0], light=EVB[y0] if y0 != '2015' else ss.RED_L, width=.3, seed=int(y0))
        for k, (dx, mk) in zip(('Bm', 'B2', 'B3'), ((.42, 'o'), (.53, 's'), (.64, '^'))):
            v = J1[y0]['R'].get(k)
            if v is not None:
                ax.plot(i+dx, v, marker=mk, color=EVC[y0], mec=BLACK, mew=.5, ms=3.8, mfc=EVC[y0] if k == 'Bm' else 'white', ls='none', zorder=5)
    p = G['B1_global']['pooled_R2']
    ax.errorbar(3.25, p['mean'], yerr=[[p['mean']-p['p10_p90'][0]], [p['p10_p90'][1]-p['mean']]], fmt='D', color=BLACK, mfc=GREY,
                ms=3.6, lw=.8, capsize=2, zorder=5)
    ax.text(3.25, p['p10_p90'][0]-.06, 'n = 3\nevents', ha='center', va='top', fontsize=5.2)
    for yv, t, c in ((1.12, 'repaid', BLUE), (.5, 'partly\nrepaid', GREY), (-.12, 'not\nrepaid', RED)):
        ax.text(3.72, yv, t, fontsize=5.2, color=c, va='center', ha='left')
    ax.set_xticks([0, 1, 2, 3.25])
    ax.set_xticklabels(['1987–88\n2 yr', '1997–98\n3 yr', '2015–16\n3 yr', 'mean\n2 yr'], fontsize=5.8)
    ax.set_xlim(-.45, 3.7)
    ax.set_ylim(-.38, 1.5)
    ax.set_ylabel('Repaid fraction R')
    ax.fill_between([], [], [], color=ss.LGREY, label='12 ocean products')
    ax.plot([], [], 'o', color=GREY, mec=BLACK, mew=.5, ms=3.4, label='linear')
    ax.plot([], [], 's', color=GREY, mfc='white', mec=BLACK, mew=.5, ms=3.4, label='quadratic')
    ax.plot([], [], '^', color=GREY, mfc='white', mec=BLACK, mew=.5, ms=3.4, label='local')
    ss.legend(ax, loc='upper left', ncol=4, handlelength=1.1, columnspacing=.7, fontsize=5.4)
    label(ax, 'd')
    save(fig, 'fig1_global_repayment.png')


def fig2():
    F, G, P = J('repay_figdata.json'), J('repay_global.json'), J('repay_products.json')
    an, b2 = F['annual'], G['B2_annual_GCB']
    sel = [i for i, v in enumerate(an['volcanic']) if not v]
    N, a = np.array(an['N'])[sel], np.array(an['anom_Bm'])[sel]
    fig = plt.figure(figsize=(180*MM, 62*MM))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.35, 1.0, 0.9], wspace=0.55)
    ax = fig.add_subplot(gs[0])
    xp, xm = np.linspace(0, N.max(), 20), np.linspace(N.min(), 0, 20)
    SL = J('repay_slope_ci.json')                 # addendum B4: 90 % intervals from the same bootstrap samples as rho
    assert abs(SL['point']['c_plus']-b2['c_plus']) < 1e-12 and abs(SL['point']['c_minus']-b2['c_minus']) < 1e-12
    (pl, ph), (ml, mh) = SL['c_plus_90'], SL['c_minus_90']
    ax.fill_between(xp, pl*xp, ph*xp, color=ss.RED_L, alpha=.5, lw=0, zorder=1)
    ax.fill_between(xm, ml*xm, mh*xm, color=ss.BLUE_L, alpha=.5, lw=0, zorder=1)
    ax.plot(xp, b2['c_plus']*xp, color=RED, lw=1.4, zorder=2)
    ax.plot(xm, b2['c_minus']*xm, color=BLUE, lw=1.4, zorder=2)
    ax.plot(xm, b2['c_plus']*xm, color=BLUE, lw=.8, ls=':', zorder=2)
    ax.scatter(N, a, s=14, c=[RED if n > 0 else BLUE for n in N], edgecolors=BLACK, linewidths=.4, zorder=3)
    for y in (1973, 1988, 1998, 2010, 2016, 2024):
        i = an['years'].index(y)
        if i in sel:
            ax.annotate(str(y), (an['N'][i], an['anom_Bm'][i]), fontsize=5.2, xytext=(2.5, 2), textcoords='offset points', color=BLACK)
    ax.axhline(0, color=BLACK, lw=.5)
    ax.axvline(0, color=BLACK, lw=.5)
    for k, (t, c) in enumerate((('El Niño slope c$^+$ = %.2f (%.2f–%.2f)' % (b2['c_plus'], pl, ph), RED),
                                ('La Niña slope c$^-$ = %.2f (%.2f–%.2f)' % (b2['c_minus'], ml, mh), BLUE),
                                ('dotted: La Niña if symmetric', BLUE))):
        ax.text(.03, .95-.075*k, t, transform=ax.transAxes, color=c, fontsize=5.8, va='top', zorder=6,
                bbox=dict(fc='white', ec='none', pad=.6, alpha=.85))
    ax.set_xlabel('Niño-3.4, Aug–Jul mean (°C)')
    ax.set_ylabel('Land anomaly (PgC yr$^{-1}$)\nrelease (+) / uptake (−)')
    ax.set_ylim(top=4.75)
    ax.text(.97, .04, 'n = %d non-volcanic years' % len(N), transform=ax.transAxes, ha='right', fontsize=5.6)
    label(ax, 'a', x=-.16)
    rows = [('GCB budget', b2, BLACK, 'o'), ('CAMS in situ', P['B2_monthly']['CAMS_surface']['global_land'], BLUE, 's'),
            ('Jena', P['B2_monthly']['Jena_r57_v2025']['global_land'], GREEN, '^')]
    trop = [('CAMS, tropics', P['B2_monthly']['CAMS_surface']['tropical_land'], BLUE, 's'),
            ('Jena, tropics', P['B2_monthly']['Jena_r57_v2025']['tropical_land'], GREEN, '^')]
    for k, (key, ci, ref, ttl, lab) in enumerate((('rho', 'rho_90', 1., 'b', 'Asymmetry ratio ρ = c$^-$/c$^+$'),
                                                   ('mean_anomaly_PgC_yr', 'mean_anomaly_90', 0., 'c', 'Mean anomaly (PgC yr$^{-1}$)'))):
        ax = fig.add_subplot(gs[k+1])
        items = rows+(trop if key == 'rho' else [])
        for i, (nm, v, c, mk) in enumerate(items):
            yy = len(items)-1-i
            ax.plot([v[ci][0], v[ci][1]], [yy, yy], color=c, lw=1.3, solid_capstyle='butt')
            ax.plot(v[key], yy, marker=mk, color=c, mfc=c if i < 3 else 'white', mec=BLACK if i < 3 else c, mew=.6, ms=4.6, ls='none')
        ax.axvline(ref, color=BLACK, lw=.6, ls='--')
        ax.set_yticks(range(len(items)))
        ax.set_yticklabels(['%s\n(%d %s)' % (nm, v['n'], 'years' if nm == 'GCB budget' else 'months') for nm, v, *_ in items][::-1], fontsize=5.6)
        ax.set_xlabel(lab)
        ax.set_ylim(-.6, len(items)-.1)
        ax.text(ref-.02 if key == 'rho' else ref+.02, len(items)-.35, 'symmetric' if key == 'rho' else 'no net effect', fontsize=5.4,
                color=GREY, ha='right' if key == 'rho' else 'left')
        label(ax, ttl, x=-.62 if key == 'rho' else -.66)
    save(fig, 'fig2_asymmetry.png')


def fig3():
    F, G, P = J('repay_figdata.json'), J('repay_global.json'), J('repay_products.json')
    seas = ['DJF', 'JFM', 'FMA', 'MAM', 'AMJ', 'MJJ', 'JJA', 'JAS', 'ASO', 'SON', 'OND', 'NDJ']
    oni = [(int(l.split()[1]), seas.index(l.split()[0])+1, float(l.split()[-1])) for l in (ROOT.parent/'data/raw/enso_indices/oni.ascii.txt').read_text().split('\n')
           if l.split() and l.split()[0] in seas]
    oni = [(y+(m-.5)/12, v) for y, m, v in oni if y >= 2022]
    fig, axs = plt.subplots(2, 1, figsize=(180*MM, 92*MM), sharex=True, gridspec_kw={'height_ratios': [1, 2.0], 'hspace': .1})
    ax = axs[0]
    t, v = np.array([x for x, _ in oni]), np.array([y for _, y in oni])
    ax.fill_between(t, .5, v, where=v > .5, color=ss.RED_L, lw=0, interpolate=True)
    ax.fill_between(t, -.5, v, where=v < -.5, color=ss.BLUE_L, lw=0, interpolate=True)
    ax.plot(t, v, color=BLACK, lw=1.0)
    ax.axhline(0, color=GREY, lw=.4)
    for yv in (.5, -.5):
        ax.axhline(yv, color=GREY, lw=.4, ls=':')
    ax.text(2025.32, .6, '+0.5 °C', fontsize=5.4, color=GREY)
    ax.text(2025.32, -.9, '−0.5 °C', fontsize=5.4, color=GREY)
    w = (t > 2023.4) & (t < 2024.6)
    ax.text(t[w][np.argmax(v[w])], v[w].max()+.15, '2023–24 El Niño', ha='center', fontsize=5.8, color=RED, fontweight='bold')
    ax.text(t[-1]-.05, v[-1]+.1, '2026–27 El Niño', ha='right', fontsize=5.8, color=ss.RED_D, fontweight='bold')
    ax.set_ylim(-1.15, 3.2)
    ax.set_ylabel('ONI (°C)')
    label(ax, 'a', x=-.075, y=1.04)
    ax = axs[1]
    b4 = F['B4_global_monthly']
    tm = np.array([int(s[:4])+(int(s[5:])-.5)/12 for s in b4['months']])
    ax.axvspan(2023.5, 2025.0, color=ss.PALE, lw=0, zorder=0)
    ax.axvspan(2025.0, 2026.5, color=EVB['2023'], alpha=.45, lw=0, zorder=0)
    for k, ls, lab in (('Bm', '-', 'global budget, linear baseline'), ('B2', '--', 'global budget, quadratic baseline')):
        ax.plot(tm, np.cumsum(b4['anom_'+k]), color=BLACK, ls=ls, lw=1.6, label=lab, zorder=3)
    for name, c, lab in (('CAMS_surface', BLUE, 'CAMS in situ'), ('CT2026', PURPLE, 'CarbonTracker CT2026')):
        pm = F['products_monthly'][name]
        i0 = pm['months'].index('2023-07')
        tt = np.array([int(s[:4])+(int(s[5:])-.5)/12 for s in pm['months'][i0:]])
        ax.plot(tt, np.cumsum(pm['global_land'][i0:]), color=c, lw=1.0, label=lab+' (land, to 2025)', zorder=2)
    ax.axhline(0, color=BLACK, lw=.5)
    bl = G['B4_global']['baselines']
    dm, d2 = bl['Bm']['D_18mo'], bl['B2']['D_18mo']
    assert abs(np.cumsum(b4['anom_Bm'])[-1]-dm) < 1e-6 and abs(np.cumsum(b4['anom_B2'])[-1]-d2) < 1e-6
    ax.plot([tm[-1]+.07]*2, [dm, d2], color=ss.RED_D, lw=2.4, solid_capstyle='butt', zorder=4)
    ax.annotate('still missing in June 2026:\n%.1f–%.1f PgC' % (min(dm, d2), max(dm, d2)), (tm[-1]+.07, (dm+d2)/2), xytext=(2025.5, .75),
                fontsize=6.0, arrowprops={'arrowstyle': '->', 'lw': .6, 'color': ss.RED_D}, color=ss.RED_D, fontweight='bold')
    ax.text(2023.56, 6.55, 'loss window', fontsize=5.8, color=GREY)
    ax.text(2025.06, 6.55, 'recovery window, cut short', fontsize=5.8, color=ss.RED_D)
    ax.set_ylabel('Cumulative land anomaly\nsince July 2023 (PgC)')
    ax.set_xlim(2022.9, 2026.85)
    ax.set_ylim(-.4, 7.0)
    ax.set_xticks([2023, 2024, 2025, 2026])
    ss.legend(ax, loc='upper left', handlelength=1.8, fontsize=5.6, bbox_to_anchor=(.0, .9))
    label(ax, 'b', x=-.075, y=1.02)
    save(fig, 'fig3_back_to_back.png')


def fig4():
    F, Fi = J('repay_figdata.json'), J('repay_fire.json')
    fig = plt.figure(figsize=(180*MM, 64*MM))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.3, 1.0], wspace=0.24)
    ax = fig.add_subplot(gs[0])
    ax.axvspan(2015.5, 2017.0, color=ss.PALE, lw=0, zorder=0)
    for name, c, lab in (('CAMS_surface', BLUE, 'CAMS in situ'), ('Jena_r57_v2025', GREEN, 'Jena CarboScope'), ('CT2026', PURPLE, 'CarbonTracker')):
        pm = F['products_monthly'][name]
        i0, i1 = pm['months'].index('2015-07'), pm['months'].index('2019-12')+1
        tt = np.array([int(s[:4])+(int(s[5:])-.5)/12 for s in pm['months'][i0:i1]])
        ax.plot(tt, np.cumsum(pm['tropical_land'][i0:i1]), color=c, lw=1.4, label=lab+', tropics')
        ax.plot(tt, np.cumsum(pm['extratropical_land'][i0:i1]), color=c, lw=.8, ls='--', label=lab+', extratropics')
    ax.axhline(0, color=BLACK, lw=.5)
    ax.set_xlim(2015.5, 2020.0)
    ax.set_ylim(-.6, 7.2)
    ax.set_xticks([2016, 2017, 2018, 2019, 2020])
    ax.set_ylabel('Cumulative land anomaly\nsince July 2015 (PgC)')
    ss.legend(ax, loc='upper left', ncol=2, handlelength=1.8, columnspacing=.8, fontsize=5.6)
    ax.text(2016.25, -.42, 'loss window', fontsize=5.6, color=GREY, ha='center')
    label(ax, 'a', x=-.1)
    ax = fig.add_subplot(gs[1])
    evs = ('2009', '2015', '2023')
    PART = (('nonfire', -.10, BLUE, 'o', 'non-fire remainder'), ('fast', .07, ss.GOLD, 's', 'savanna, grass, crop fire'),
            ('slow', .24, ss.RED_D, 'D', 'forest, peat, deforestation fire'))
    for i, y0 in enumerate(evs):
        e = Fi['events'][y0]
        L, sl, fa = e['L_median'], e['fire_anomaly_PgC']['slow'], e['fire_anomaly_PgC']['fast']
        val = {'slow': sl, 'fast': fa, 'nonfire': L-sl-fa-e['fire_anomaly_PgC']['other']}
        Lp = e['L_tropical_by_product']
        ax.plot([i-.3]*2, [min(Lp.values()), max(Lp.values())], color=BLACK, lw=.8, zorder=2)
        for (nm, v), mk in zip(sorted(Lp.items()), ('s', '^', 'o')):
            ax.plot(i-.3, v, marker=mk, ms=2.8, color=BLACK, mfc='white', mew=.6, ls='none', zorder=3)
        ss.lollipop(ax, i-.3, L, BLACK, ms=5.0, lw=0)
        for key, dx, c, mk, _ in PART:
            ax.plot([i+dx]*2, [0, val[key]], color=c, lw=1.0, solid_capstyle='butt', zorder=2)
            ax.plot(i+dx, val[key], marker=mk, ms=4.0, color=c, mec=BLACK, mew=.5, ls='none', zorder=3)
        top = max(L, max(Lp.values()))
        ax.annotate('L = %.2f' % L, (i-.3, top), xytext=(0, 3), textcoords='offset points', ha='center', va='bottom', fontsize=5.6)
        ax.annotate(('%.0f%% forest, peat,\ndeforestation fire' % (100*sl/L)).replace('-', '−'), (i-.3, top), xytext=(0, 11),
                    textcoords='offset points', ha='center', va='bottom', fontsize=5.0, color=ss.RED_D, linespacing=.95)
    ax.axhline(0, color=BLACK, lw=.5)
    ax.set_xticks(range(3))
    ax.set_xticklabels(['2009–10', '2015–16', '2023–24'])
    ax.set_ylabel('Tropical land loss and its parts (PgC)')
    ax.set_xlim(-.6, 2.6)
    ax.set_ylim(-.25, 4.4)
    ax.plot([], [], 'o', color=BLACK, ms=4, label='loss L, median of 3 inversions')
    for mk, nm in (('s', 'CAMS'), ('^', 'CarbonTracker'), ('o', 'Jena')):
        ax.plot([], [], mk, color=BLACK, mfc='white', ms=2.8, mew=.6, label='L in '+nm)
    for key, dx, c, mk, lab in PART:
        ax.plot([], [], mk, color=c, mec=BLACK, mew=.5, ms=3.6, label=lab)
    ss.legend(ax, loc='upper left', bbox_to_anchor=(1.02, 1.0), ncol=1, handlelength=1.0, borderaxespad=0, fontsize=5.2, labelspacing=.35)
    label(ax, 'b', x=-.2)
    save(fig, 'fig4_products_fire.png')


def fig5():
    G = J('repay_global.json')
    pm, J1, orng = G['B6_dgvm']['per_model'], G['B1_global']['judgement'], G['B1_global']['ocean_products']['R_range']
    fig, ax = plt.subplots(figsize=(89*MM, 66*MM))
    evs = ('1972', '1987', '1997', '2015')
    allv = [m[y0]['R'] for n, m in pm.items() if n != 'Multi-model mean' for y0 in evs
            if y0 in m and m[y0]['R'] is not None and m[y0]['clear_loss']]
    lo, hi = min(allv)-.25, max(allv)+.35                   # every model value inside the axis
    for i, y0 in enumerate(evs):
        vals = [m[y0]['R'] for n, m in pm.items() if n != 'Multi-model mean' and y0 in m and m[y0]['R'] is not None and m[y0]['clear_loss']]
        xs = i+np.linspace(-.22, .22, len(vals)) if len(vals) > 1 else [i]
        ax.plot(xs, vals, marker='o', ms=2.8, color=GREEN, ls='none')
        if len(vals) >= 3:
            q1, md, q3 = np.percentile(vals, [25, 50, 75])
            ax.plot([i-.3, i+.3], [md, md], color=GREEN, lw=1.6)
            ax.add_patch(plt.Rectangle((i-.3, q1), .6, q3-q1, fill=False, ec=GREEN, lw=.7))
        ax.text(i, lo+.05, 'n = %d' % len(vals), ha='center', fontsize=5.6, color=GREEN)
        j, x = J1[y0], i+.4
        if j['class'] == 'loss_not_clear':                  # R is not computed when the loss is not clear (Methods)
            ax.text(x, -.95, 'budget:\nloss not\nclear', fontsize=5.0, ha='center', va='bottom', color=BLACK)
            continue
        R = [v for v in j['R'].values() if v is not None]
        ax.plot([x, x], [orng[y0]['min'], orng[y0]['max']], color=BLACK, lw=2.4, alpha=.25, solid_capstyle='butt')
        ax.plot([x, x], [min(R), max(R)], color=BLACK, lw=.9)
        ax.plot(x, j['R']['Bm'], marker='D', ms=4.2, color=BLACK, ls='none')
    ax.axhline(0, color=BLACK, lw=.5)
    ax.axhline(1, color=BLACK, lw=.5, ls='--')
    ax.set_ylim(lo, hi)
    ax.set_xlim(-.55, 3.65)
    ax.set_xticks(range(len(evs)))
    ax.set_xticklabels(['1972–73', '1987–88', '1997–98', '2015–16'])
    ax.set_ylabel('Repaid fraction R')
    ax.plot([], [], 'o', color=GREEN, ms=3, label='DGVM with a clear loss (box: median, IQR)')
    ax.plot([], [], 'D', color=BLACK, ms=3.5, label='global budget, linear baseline')
    ax.plot([], [], color=BLACK, lw=.9, label='budget, range over three baselines')
    ax.plot([], [], color=BLACK, lw=2.4, alpha=.25, label='budget, range over ocean products')
    ax.legend(loc='upper right', fontsize=5.4, handlelength=1.3)
    save(fig, 'fig5_dgvm.png')


def fig6():
    """Fig. 6: SMOS-IB L-VOD and ESA CCI AGB (addendum B3; descriptive)."""
    B = J('repay_biomass.json')
    lv, cc = B['lvod'], B['cci_agb']
    yrs = np.arange(2011, 2025)
    TR, HB, LO = 'tropical_land', 'tropical_high_biomass_agb2015_ge150', 'tropical_other'
    REGC = (('SA_tropical', BLUE, 'South American Tropical'), ('N_Africa', ss.GOLD, 'Northern Africa'), ('S_Africa', PURPLE, 'Southern Africa'),
            ('Trop_Asia', RED, 'Tropical Asia'))

    def rel(k):
        x = lv[k]
        b = x['main_base_2013_2014']['baseline']
        return np.array([100*(x['series'][str(y)]/b-1) for y in yrs]), 100*x['sigma_2011_2014']/b

    def shade(ax, x0=2010.5, x1=2024.5):
        ax.axvspan(2012.5, 2014.5, color=ss.PALE, lw=0, zorder=0)
        ax.axvspan(2015.5, 2016.5, color=EVB['2015'], lw=0, zorder=0)
        ax.axvspan(2016.5, 2019.5, color=EVB['2015'], alpha=.4, lw=0, zorder=0)
        ax.axvspan(2020.5, 2022.5, color=ss.PALE, lw=0, zorder=0)
        ax.axvspan(2023.5, 2024.5, color=EVB['2023'], lw=0, zorder=0)
        ax.axhline(0, color=BLACK, lw=.5)
        ax.set_xlim(x0, x1)

    def line(ax, x, y, c, lab, ms=3.2, lw=1.1):
        ax.plot(x, y, '-o', color=c, lw=lw, mec=BLACK, mew=.45, ms=ms, label=lab, zorder=3)

    fig, axs = plt.subplots(2, 2, figsize=(180*MM, 112*MM), gridspec_kw={'hspace': .36, 'wspace': .26})
    a = axs[0, 0]
    shade(a)
    v, s = rel(TR)
    a.fill_between(yrs, -s, s, color=GREY, alpha=.25, lw=0, label='±1 s.d. of 2011–2014', zorder=1)
    line(a, yrs, v, BLACK, 'Tropical land')
    i13, i24 = list(yrs).index(2013), list(yrs).index(2024)
    a.plot([2013, 2024], [v[i13], v[i24]], color=BLACK, lw=.7, ls='--', label='mean decline 2013–2024', zorder=2)
    R = lv[TR]['main_base_2013_2014']['R']
    ss.rich_text(a, .36, .9, [('R$_V$(1), R$_V$(2), R$_V$(3) =  ', {'color': BLACK}), ('%.2f, ' % R['1'], {'color': BLUE}),
                               ('%.2f, ' % R['2'], {'color': GREY}), (('%.2f' % R['3']).replace('-', '−'), {'color': RED})],
                 transform=a.transAxes, fontsize=6.0)
    a.set_ylabel('Relative to 2013–14 mean (%)')
    ss.legend(a, loc='lower left')
    label(a, 'a', x=-.12)
    b = axs[0, 1]
    shade(b)
    for k, c, nm in ((HB, GREEN, 'AGB ≥ 150 Mg ha$^{-1}$'), (LO, ss.GOLD, 'AGB < 150 Mg ha$^{-1}$')):
        v, s = rel(k)
        b.fill_between(yrs, -s, s, color=c, alpha=.14, lw=0, zorder=1)
        line(b, yrs, v, c, nm)
    b.set_ylim(top=None, bottom=-3.4)
    b.set_ylabel('Relative to 2013–14 mean (%)')
    ss.legend(b, loc='lower left')
    label(b, 'b', x=-.12)
    c_ = axs[1, 0]
    shade(c_)
    for k, c, nm in REGC:
        line(c_, yrs, rel(k)[0], c, nm, ms=2.8, lw=.9)
    c_.set_ylim(top=7.2)
    c_.set_ylabel('Relative to 2013–14 mean (%)')
    ss.legend(c_, loc='upper left', ncol=2)
    label(c_, 'c', x=-.12)
    d = axs[1, 1]
    cy = np.arange(2015, 2025)
    shade(d, 2014.5, 2024.5)
    for k, c, nm in ((TR, BLACK, 'Tropical land'), (HB, GREEN, 'AGB ≥ 150 Mg ha$^{-1}$'))+REGC:
        sr = cc[k]['series_Mg_ha']
        line(d, cy, [100*(sr[str(y)]/sr['2015']-1) for y in cy], c, nm, ms=2.8, lw=.9)
    d.set_ylim(top=1.95)
    d.set_ylabel('AGB relative to 2015 (%)')
    ss.legend(d, loc='upper left', ncol=3, fontsize=5.4, columnspacing=.8, handlelength=1.2)
    label(d, 'd', x=-.12)
    for ax in axs.flat:
        ax.set_xticks(range(2011, 2025, 2) if ax is not d else range(2015, 2025, 2))
    save(fig, 'fig6_biomass.png')


def main():
    check()
    style()
    for f in (fig1, fig2, fig3, fig4, fig5, fig6):
        f()
        print(f.__name__, 'ok')


if __name__ == '__main__':
    main()
