"""Figures of the asymmetry letter (direction C), all read from manuscript_asym/source_data (sha256 checked). PNG (300 dpi) and PDF.
Usage: python3 -I as_figures.py"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'figstyle'))
import as_values as av  # noqa: E402
import sci_style as ss  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
FIG = ROOT/'figures'
BLUE, ORANGE, GREY, BLACK, RED, SKY, GREEN = ss.BLUE, ss.ORANGE, ss.GREY, ss.INK, ss.RED, ss.SKY, ss.TEAL
MM = ss.MM


def style():
    ss.apply()


def save(fig, name):
    ss.save(fig, FIG/(name+'.png'))


def label(ax, s):
    ss.letter(ax, s)


def wedge(ax, rho, rho90, xmax):
    x = np.array([0., xmax])
    ax.fill_between(x, rho90[0]*x, rho90[1]*x, color=GREY, alpha=.18, lw=0, label='observed ρ, 90% interval')
    ax.plot(x, rho*x, color=GREY, lw=1.0, label='observed ρ = %.2f' % rho)
    ax.plot(x, x, color=BLACK, lw=.7, ls='--', label='symmetric (ρ = 1)')


def scatter(ax, items, obs, xlim, ylim, colour):
    """c+ against c- with 90% intervals; items: (name, record, class)."""
    for name, r, cls in items:
        fc = colour if cls == 'more_symmetric' else 'white'
        mk = 'x' if cls == 'no_clear_el_nino_response' else 'o'
        c = GREY if mk == 'x' else colour
        ax.errorbar(r['c_plus'], r['c_minus'], xerr=[[r['c_plus']-r['c_plus_90'][0]], [r['c_plus_90'][1]-r['c_plus']]],
                    yerr=[[r['c_minus']-r['c_minus_90'][0]], [r['c_minus_90'][1]-r['c_minus']]], fmt='none', ecolor=c, elinewidth=.35, alpha=.5)
        ax.plot(r['c_plus'], r['c_minus'], marker=mk, ms=3.8, mfc=fc if mk == 'o' else c, mec=BLACK if (mk == 'o' and fc != 'white') else c, mew=.6 if fc != 'white' else .8, ls='none')
    ax.errorbar(obs['c_plus'], obs['c_minus'], xerr=[[obs['c_plus']-obs['c_plus_90'][0]], [obs['c_plus_90'][1]-obs['c_plus']]],
                yerr=[[obs['c_minus']-obs['c_minus_90'][0]], [obs['c_minus_90'][1]-obs['c_minus']]], fmt='s', color=BLACK, ms=4.5, elinewidth=.9, capsize=1.5)
    ax.axhline(0, color=BLACK, lw=.4)
    ax.axvline(0, color=BLACK, lw=.4)
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_xlabel('El Niño release per °C, c$^+$ (PgC yr$^{-1}$ °C$^{-1}$)')
    ax.set_ylabel('La Niña uptake per °C, c$^-$ (PgC yr$^{-1}$ °C$^{-1}$)')


def legend_points(ax, colour, kind):
    ax.plot([], [], 's', color=BLACK, ms=4, label='global carbon budget (observed)')
    ax.plot([], [], 'o', color=colour, mfc=colour, ms=3.5, label='%s, more symmetric than observed' % kind)
    ax.plot([], [], 'o', color=colour, mfc='white', ms=3.5, label='%s, consistent with observed' % kind)
    ax.plot([], [], 'x', color=GREY, ms=3.5, label='%s, no clear El Niño response' % kind)


def rho_dots(ax, items, obs_rho, obs90, colour, xlim):
    items = sorted(items, key=lambda t: t[1]['rho'])
    ax.axvspan(obs90[0], obs90[1], color=GREY, alpha=.18, lw=0)
    ax.axvline(obs_rho, color=GREY, lw=1.0)
    ax.axvline(1, color=BLACK, lw=.7, ls='--')
    for i, (name, r, cls) in enumerate(items):
        lo, hi = max(r['rho_90'][0], xlim[0]), min(r['rho_90'][1], xlim[1])
        c = GREY if cls == 'no_clear_el_nino_response' else colour
        ax.plot([lo, hi], [i, i], color=c, lw=.9)
        for v, edge in ((r['rho_90'][0], xlim[0]), (r['rho_90'][1], xlim[1])):
            if (v < xlim[0] and edge == xlim[0]) or (v > xlim[1] and edge == xlim[1]):
                ax.plot(edge, i, marker='<' if edge == xlim[0] else '>', color=c, ms=2.5)
        mk = 'x' if cls == 'no_clear_el_nino_response' else ('D' if name == 'Multi-model mean' else 'o')
        ax.plot(min(max(r['rho'], xlim[0]), xlim[1]), i, marker=mk, ms=3.4, mfc=(colour if cls == 'more_symmetric' else 'white') if mk in 'oD' else c,
                mec=c, mew=.8, ls='none')
    ax.set_yticks(range(len(items)))
    ax.set_yticklabels(['land-model mean' if n == 'Multi-model mean' else n for n, _, _ in items], fontsize=5.4)
    ax.set_ylim(-.7, len(items)-.3)
    ax.set_xlim(*xlim)
    ax.set_xlabel('Asymmetry ratio ρ = c$^-$/c$^+$')


def fig1(C, SL):
    c1 = C['C1']
    obs = {'c_plus': SL['point']['c_plus'], 'c_minus': SL['point']['c_minus'], 'c_plus_90': SL['c_plus_90'], 'c_minus_90': SL['c_minus_90']}
    g = c1['gcb']
    items = [(k, v, v['class']) for k, v in c1.items() if k not in ('gcb', 'Multi-model mean')]
    fig = plt.figure(figsize=(170*MM, 78*MM))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.15, 1.0], wspace=.42)
    ax = fig.add_subplot(gs[0])
    wedge(ax, g['rho'], g['rho_90'], 2.3)
    scatter(ax, items, obs, (-.1, 2.25), (-.15, 1.75), BLUE)
    mm = c1['Multi-model mean']
    ax.errorbar(mm['c_plus'], mm['c_minus'], xerr=[[mm['c_plus']-mm['c_plus_90'][0]], [mm['c_plus_90'][1]-mm['c_plus']]],
                yerr=[[mm['c_minus']-mm['c_minus_90'][0]], [mm['c_minus_90'][1]-mm['c_minus']]], fmt='D', color=BLUE, mfc=BLUE, mec='white', ms=5,
                elinewidth=.9, capsize=1.5)
    legend_points(ax, BLUE, 'land model')
    ax.plot([], [], 'D', color=BLUE, ms=4, label='land-model mean')
    ax.legend(loc='upper center', bbox_to_anchor=(.5, -.16), ncol=2, fontsize=5.6, handlelength=1.5, columnspacing=1.)
    label(ax, 'a')
    ax = fig.add_subplot(gs[1])
    rho_dots(ax, items+[('Multi-model mean', mm, mm['class'])], g['rho'], g['rho_90'], BLUE, (-1., 4.))
    label(ax, 'b')
    save(fig, 'fig1_land_models')


def fig2(E, SL):
    obs = {'c_plus': SL['point']['c_plus'], 'c_minus': SL['point']['c_minus'], 'c_plus_90': SL['c_plus_90'], 'c_minus_90': SL['c_minus_90']}
    rho_obs = E['references']['global']['GCB']
    items = [(k, dict(m['C2_global'], **{'f': m['C2_global']['f']}), m['C2_class']) for k, m in E['models'].items() if 'C2_global' in m]
    fig = plt.figure(figsize=(170*MM, 78*MM))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.15, 1.0], wspace=.42)
    ax = fig.add_subplot(gs[0])
    S = av.J('repay_summary.json')['B2']['values']['GCB_annual']
    wedge(ax, rho_obs, S['rho_90'], 2.3)
    scatter(ax, items, obs, (-.5, 2.25), (-.5, 1.75), ORANGE)
    legend_points(ax, ORANGE, 'Earth system model')
    ax.legend(loc='upper center', bbox_to_anchor=(.5, -.16), ncol=2, fontsize=5.6, handlelength=1.5, columnspacing=1.)
    label(ax, 'a')
    ax = fig.add_subplot(gs[1])
    items = sorted(items, key=lambda t: t[1]['f']['GCB'])
    for i, (name, r, cls) in enumerate(items):
        v = max(r['f']['GCB'], 1e-4)
        c = GREY if cls == 'no_clear_el_nino_response' else ORANGE
        ax.barh(i, v, left=1e-4, height=.65, color=c if cls == 'more_symmetric' else 'white', edgecolor=c, lw=.7)
    ax.axvline(.05, color=BLACK, lw=.7, ls='--')
    ax.text(.056, -.55, '0.05', fontsize=5.6, va='bottom')
    ax.set_xscale('log')
    ax.set_xlim(1e-4, 1.)
    ax.set_yticks(range(len(items)))
    ax.set_yticklabels([n for n, _, _ in items], fontsize=5.4)
    ax.set_ylim(-.7, len(items)-.3)
    ax.set_xlabel('Probability of a 57-year record with ρ ≤ %.2f' % rho_obs)
    label(ax, 'b')
    save(fig, 'fig2_esms')


def fig3(E, F, G):
    fig = plt.figure(figsize=(170*MM, 70*MM))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.15], wspace=.35)
    ax = fig.add_subplot(gs[0])
    ev = E['references']['events_obs']
    jud = G['B1_global']['judgement']
    for i, y0 in enumerate(('1987', '1997', '2015')):
        R = [r for r in jud[y0]['R'].values() if r is not None]
        ms = [(k, m['C4']['per_event_obs'][y0], m['C4']['class']) for k, m in E['models'].items() if 'C4' in m and m['C4']['per_event_obs'].get(y0)]
        xs = i+np.linspace(-.3, .3, len(ms))
        for x, (k, r, cls) in zip(xs, sorted(ms, key=lambda t: t[1]['pred'])):
            c = RED if cls == 'faster' else ORANGE
            ax.plot([x, x], r['pred_90'], color=c, lw=.6, alpha=.7)
            ax.plot(x, r['pred'], 'o', ms=2.4, color=c, mfc=c if cls == 'faster' else 'white', mew=.6)
        ax.add_patch(plt.Rectangle((i-.42, min(R)), .84, max(max(R)-min(R), .02), color=BLACK, alpha=.35, lw=0, zorder=1))
        ax.plot([i-.42, i-.36], [np.mean(R)]*2, color=BLACK, lw=2.2, zorder=6, solid_capstyle='butt')
    ax.axhline(0, color=BLACK, lw=.4)
    ax.axhline(1, color=BLACK, lw=.5, ls='--')
    ax.set_xticks(range(3))
    ax.set_xticklabels(['%s\n(%s, z = %s)' % (lab, h, ('%.2f' % ev[y]['z_obs']).replace('-', '−'))
                        for y, lab, h in (('1987', '1987–88', '2 yr'), ('1997', '1997–98', '3 yr'), ('2015', '2015–16', '3 yr'))], fontsize=5.8)
    ax.set_ylabel('Repaid fraction R')
    ax.set_ylim(-2.0, 2.5)  # all 90% intervals inside
    ax.plot([], [], 'o', color=ORANGE, mfc='white', ms=3, label='Earth system model, conditional R (90% interval)')
    ax.plot([], [], 'o', color=RED, ms=3, label='model judged to repay faster')
    ax.add_patch(plt.Rectangle((0, 0), 0, 0, color=BLACK, alpha=.35, label='observed, range over three baselines'))
    ax.legend(loc='upper center', bbox_to_anchor=(.5, -.2), ncol=1, fontsize=5.6, handlelength=1.2)
    label(ax, 'a')
    ax = fig.add_subplot(gs[1])
    ms = sorted([(k, v) for k, v in F['models'].items() if 'ssp585' in v], key=lambda kv: kv[1]['ssp585']['dM_point_PgC_yr'])
    for i, (k, v) in enumerate(ms):
        for s, dy, c in (('ssp245', .17, SKY), ('ssp585', -.17, ORANGE)):
            d = v[s]['dM_PgC_yr']
            ax.plot([d['p10'], d['p90']], [i+dy, i+dy], color=c, lw=.9)
            ax.plot(v[s]['dM_point_PgC_yr'], i+dy, 'o', color=c, ms=2.6)
            if v[s]['dM_own_PgC_yr'] is not None:
                ax.plot(v[s]['dM_own_PgC_yr'], i+dy, 'o', color=c, mfc='white', ms=2.6, mew=.6)
    for s, y, c in (('ssp245', len(ms)+.9, SKY), ('ssp585', len(ms)+.4, ORANGE)):
        d = F[s]['dM_2071_2100_PgC_yr']
        ax.plot([d['p10'], d['p90']], [y, y], color=c, lw=2.2, solid_capstyle='butt')
        ax.plot(d['median'], y, '|', color=BLACK, ms=6)
    ax.axvline(0, color=BLACK, lw=.5)
    ax.set_yticks(list(range(len(ms)))+[len(ms)+.65])
    ax.set_yticklabels([k for k, _ in ms]+['all models'], fontsize=5.4)
    ax.set_ylim(-.7, len(ms)+1.4)
    ax.set_xlabel('Change of the mean land anomaly, 2071–2100 (PgC yr$^{-1}$)')
    ax.plot([], [], 'o', color=SKY, ms=3, label='SSP2-4.5, observed coefficients (10–90%)')
    ax.plot([], [], 'o', color=ORANGE, ms=3, label='SSP5-8.5, observed coefficients (10–90%)')
    ax.plot([], [], 'o', color=GREY, mfc='white', ms=3, label="model's own coefficients")
    ax.legend(loc='upper center', bbox_to_anchor=(.45, -.17), ncol=2, fontsize=5.6, handlelength=1.2, columnspacing=1.)
    label(ax, 'b')
    save(fig, 'fig3_recovery_future')


def figS1(E):
    oc = E['obs_climate']
    ms = sorted([(k, m['C3']) for k, m in E['models'].items() if 'C3' in m], key=lambda kv: kv[1]['T']['rho'])
    fig, ax = plt.subplots(figsize=(110*MM, 80*MM))
    ax.axvspan(*oc['ghcn']['rho_90'], color=GREY, alpha=.2, lw=0, label='GHCN-CAMS 1959–2014, 90%')
    ax.axvline(oc['ghcn']['rho'], color=GREY, lw=1)
    ax.axvspan(*oc['era5']['rho_90'], color=SKY, alpha=.18, lw=0, label='ERA5 1979–2014, 90%')
    ax.axvline(1, color=BLACK, lw=.6, ls='--')
    for i, (k, c) in enumerate(ms):
        col = {'within': ORANGE, 'above': RED, 'below': BLUE}[c['T']['vs_obs']]
        ax.plot(min(max(c['T']['rho'], -1.5), 3.5), i, 'o', color=col, mec=BLACK, mew=.5, ms=3.6)
    ax.set_yticks(range(len(ms)))
    ax.set_yticklabels([k for k, _ in ms], fontsize=5.4)
    ax.set_xlim(-1.5, 3.5)
    ax.set_xlabel('Asymmetry ratio of tropical land temperature, ρ$_T$')
    ss.legend(ax, loc='lower right', fontsize=5.6)
    save(fig, 'figS1_climate')


def main():
    av.check_sums()
    style()
    C, E, F, G, SL = (av.J(n) for n in ('asym_c1_trendy.json', 'asym_esm.json', 'asym_future.json', 'repay_global.json', 'repay_slope_ci.json'))
    fig1(C, SL)
    fig2(E, SL)
    fig3(E, F, G)
    figS1(E)
    print('figures written')


if __name__ == '__main__':
    main()
