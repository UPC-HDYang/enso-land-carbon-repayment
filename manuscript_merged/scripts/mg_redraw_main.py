"""NC Figs 1–6 as redrawn by the author on 2026-11-26 (redraw_main.py, SHA-256 38d4d2b70eace03e), run on the project instead of a
submission package. It restyles Figs 1–5 of mg_figures.py (same data and checks) and draws Fig. 6 anew; the map of Fig. 6 uses the
Natural Earth 1:50m grey shaded relief of figstyle/data.
Changes to the author's script (2026-11-26): bold panel letters only, no titles inside the figures (the information of
a dropped title is kept as an axis or panel label); PNG at 600 dpi (documents) and 1,200 dpi (hires/, submission) plus vector PDF,
with the project's file names.

Usage (from manuscript_merged/scripts): python3 -I -B mg_redraw_main.py [--figures 1 2 ...]
Requires Python 3.12, Matplotlib 3.9, NumPy and Pillow (the base environment, in which the author drew it).
"""
import argparse
import hashlib
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, Patch, FancyArrow
from PIL import Image

HERE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--relief', type=Path, default=HERE.parents[1]/'figstyle'/'data'/'ne_gray_50m_sr_w_75N_60S.png')
parser.add_argument('--out', type=Path, default=HERE.parent/'figures')
parser.add_argument('--figures', nargs='+', type=int, default=[1, 2, 5])
parser.add_argument('--dpi', type=int, default=600)
parser.add_argument('--dpi-hires', type=int, default=1200)
args = parser.parse_args()
sys.path.insert(0,str(HERE))
from provider_inputs import annual_nino34, verify_oni
if 4 in args.figures:
    verify_oni()
if 6 in args.figures and not args.relief.is_file():
    raise SystemExit('Figure 6 needs the prepared Natural Earth backdrop. See README.md.')
sys.path.insert(0, str(HERE))
import mg_figures as mg

ss, rf, av = mg.ss, mg.rf, mg.av
rf.check()
av.check_sums()
G, F, PP, SL = (rf.J(key + '.json') for key in ('repay_global','repay_figdata','repay_products','repay_slope_ci'))
if 3 in args.figures:
    F['annual']['N'] = annual_nino34(F['annual']['years'])
P = PP['products']
O = rf.J('repay_own2025.json')['configs']['all']
B5, K, F4 = mg.load_b5(), mg.load_sd('repay_posthoc_b6_climate.json'), mg.load_sd('repay_posthoc_b6_fire.json')
FC = rf.J('repay_fire.json')
OC = av.J('asym_esm.json')['obs_climate']
(args.out/'hires').mkdir(exist_ok=True, parents=True)
ss.apply()
INK, MUTED, RULE = '#17272d', '#465760', '#ccd4d7'
plt.rcParams.update({'axes.spines.right':False,'axes.spines.top':False,
                     'axes.edgecolor':'#79878d', 'axes.linewidth':.5,
                     'axes.labelcolor':INK, 'text.color':INK,
                     'axes.labelsize':7, 'xtick.labelsize':6.5,'ytick.labelsize':6.5,
                     'xtick.major.width':.5,'ytick.major.width':.5,'legend.frameon': False,
                     'font.family':'Arial','axes.labelpad':3,'hatch.linewidth':.4})
mm=1/25.4
ss.letter=lambda *a,**k: None  # panel headings are aligned to the page grid below
ss.GREY='#788389'
HEAD = {'fontsize':8.5,'fontweight':'bold','color':INK,'ha':'left','va':'center'}

def panel(fig,x,y,letter,title):
    """bold panel letter only (no titles inside the figures); the author's title stays in the call as a note"""
    fig.text(x,y,letter,fontsize=8,fontweight='bold',color=INK,ha='left',va='center')

def axis(fig, bounds):
    return fig.add_axes(bounds)

def legend(ax, ncol=2, y=-.16, fs=5.6, labels=None):
    h, old = ax.get_legend_handles_labels()
    return ax.legend(h,labels or old,loc='upper left',bbox_to_anchor=(-.015,y),ncol=ncol,
                     fontsize=fs,frameon=False,handlelength=1.4,labelspacing=.5,columnspacing=1.05,
                     borderaxespad=0,borderpad=0)

def align_letters(fig):
    """move each bold panel letter down to the top of its panel, closing the space the dropped titles took; letters of one row
    keep one height, and a letter is left alone where a panel reaches above it"""
    letters = sorted((t for t in fig.texts if t.get_text() in tuple('abcdefgh') and t.get_fontweight() in ('bold', 700)),
                     key=lambda t: -t.get_position()[1])
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    W, H = fig.bbox.width, fig.bbox.height
    boxes = [b for b in (ax.get_tightbbox(r) for ax in fig.axes if ax.get_visible()) if b is not None]
    top = {}
    for L in letters:
        x, y = L.get_position()
        right = min([t.get_position()[0] for t in letters if t is not L and abs(t.get_position()[1]-y) < .02
                     and t.get_position()[0] > x]+[1.01])
        col = [b for b in boxes if b.x1/W > x+.005 and b.x0/W < right]
        if any(b.y0/H < y < b.y1/H for b in col):
            continue
        below = [b.y1/H for b in col if b.y1/H <= y]
        if below:
            top[L] = max(below)
    rows = []
    for L in letters:
        if L in top:
            if rows and abs(rows[-1][0].get_position()[1]-L.get_position()[1]) < .02:
                rows[-1].append(L)
            else:
                rows.append([L])
    for row in rows:
        y = max(top[L] for L in row)
        for L in row:
            L.set_va('top'); L.set_y(y)

def crop_box(fig, pad_mm=1.5):
    """full 180 mm width; white space above and below the drawn content cropped (inches, for savefig)"""
    from matplotlib.transforms import Bbox
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    ext = [ax.get_tightbbox(r) for ax in fig.axes if ax.get_visible()]
    ext += [t.get_window_extent(r) for t in fig.texts if t.get_visible() and t.get_text().strip()]
    ext += [a.get_window_extent(r) for a in list(fig.legends)+list(fig.artists) if a.get_visible()]
    ext = [b for b in ext if b is not None and b.height > 0]
    dpi, (w, h) = fig.dpi, fig.get_size_inches()
    return Bbox([[0, max(0, min(b.y0 for b in ext)/dpi-pad_mm/25.4)], [w, min(h, max(b.y1 for b in ext)/dpi+pad_mm/25.4)]])

def save(fig,stem):
    assert fig.get_size_inches()[0]*25.4 <= 180.05, stem                          # Nature width
    for t in fig.texts+[t for ax in fig.axes for t in ax.texts]+[ax.title for ax in fig.axes]:
        assert not (t.get_text() and t.get_fontweight() in ('bold', 700) and t.get_fontsize() > 8.05), (stem, t.get_text())
    align_letters(fig)
    box = crop_box(fig)
    file=args.out/stem
    fig.savefig(file.with_suffix('.pdf'),dpi=500,metadata={'CreationDate':None,'Title':file.name},bbox_inches=box)
    fig.savefig(file.with_suffix('.png'),dpi=args.dpi,metadata={'Software':None},bbox_inches=box)
    fig.savefig(args.out/'hires'/(stem+'.png'),dpi=args.dpi_hires,metadata={'Software':None},bbox_inches=box)
    plt.close(fig)
    print(stem, flush=True)

def clear_text(ax, test):
    for tx in list(ax.texts):
        if test(tx.get_text()): tx.remove()

def place(ax,pos):
    ax.set_position(pos)

def grid(ax,direction='y'):
    ax.set_axisbelow(True)
    ax.grid(axis=direction,color='#d6dcdf',alpha=.75,linewidth=.35)

def fig1(fig):
    fig.set_size_inches(180*mm,145*mm)
    a,b,c=fig.axes
    place(a,[.106,.695,.86,.214])
    place(b,[.101,.217,.372,.297]); place(c,[.635,.217,.268,.297])
    panel(fig,.022,.967,'a','Annual land carbon anomalies')
    panel(fig,.022,.565,'b','Cumulative event balance')
    panel(fig,.508,.565,'c','Repayment across budget variants')
    a.set_ylabel('Land anomaly\n(PgC yr$^{-1}$)')
    a.text(0,1.055,'Release (+) / uptake (−)',transform=a.transAxes,fontsize=6,color=MUTED)
    a.set_ylim(-2.3,3.9); a.set_yticks([-2,-1,0,1,2,3])
    legend(a,5,-.17,5.6,['loss years','recovery years','other years','volcanic years','±1 s.d. of neutral fit years (0.75 PgC yr$^{-1}$)'])
    clear_text(b,lambda t:('L ' in t or t in ['loss years','recovery years'] or '–' in t))
    b.set_xlim(-.30,4.62); b.set_ylim(-3.8,4.9); b.set_ylabel('Cumulative anomaly (PgC)')
    b.set_xticklabels(['$y_0$','$y_0$+1','$y_0$+2','$y_0$+3','$y_0$+4'])
    b.text(.04,.94,'Loss',transform=b.transAxes,fontsize=6,color=MUTED)
    b.text(.57,.94,'Recovery',transform=b.transAxes,fontsize=6,color=MUTED)
    for event in ('1972','2009','1987','1997','2015'):
        e=G['B1_global']['events'][event]['Bm']; idx=[F['annual']['years'].index(v) for v in [int(event),int(event)+1]+e['recovery_years']]
        yy=np.cumsum(np.array(F['annual']['anom_Bm'])[idx]); col=ss.EVENT[event]
        if event=='1987': col='#8b6108'
        b.annotate(mg.evname(event), (len(idx)-1,yy[-1]),xytext=(4,-1),textcoords='offset points',va='center',fontsize=5.6,color=col if event not in ['1972','2009'] else MUTED)
    b.get_legend().remove()
    legend(b,2,-.115,5.5,['linear baseline','quadratic baseline','clear-loss threshold (1.36 PgC)','loss below threshold'])
    for i,(lab,x) in enumerate(zip(('Event','L','P(h)','D(h)'),[.104,.232,.304,.396])):
        fig.text(x,.101,lab,fontsize=6,fontweight='bold')
    fig.text(.104,.126,'Linear baseline (PgC)',fontsize=6,color=MUTED)
    for i,k in enumerate(mg.CLEAR):
        e=G['B1_global']['events'][k]['Bm']; h=str(len(e['recovery_years']))
        for lab,x in zip((mg.evname(k),mg.num(e['L']),mg.num(e['P'][h]),mg.num(e['D'][h])),[.104,.232,.304,.396]):
            fig.text(x,.079-.023*i,lab,fontsize=6)
    # The 1987 recovery ends in 1990, before the Pinatubo eruption.
    for tx in c.texts:
        if tx.get_position()[0]==1.27:
            tx.set_x(1.30);tx.set_fontsize(5.5)
            tx.set_text(tx.get_text().replace(' of variants',''))
    c.set_yticklabels(['1987–88, R(2)','1997–98, R(3)','2015–16, R(3)','2023–24, R*','Mean, R(2)'],fontsize=5.9)
    c.set_xticks([-.5,0,.5,1]);c.set_xlabel('Repaid fraction, R')
    c.get_legend().remove()
    legend(c,2,-.26,5.6,['linear baseline','quadratic baseline','local baseline','12 ocean products','5–95% of variants','mean (80% interval)'])
    c.plot([B5['B5_1_annual']['pooled_R2']['p5_p50_p95'][1]]*2,[-.35,.05],lw=.8,color=INK,zorder=4)

def fig2(fig):
    fig.set_size_inches(180*mm,160*mm)
    old,*forests=fig.axes;old.remove()
    panel(fig,.022,.967,'a','Repayment under individual data and baseline choices')
    # Two matrix blocks keep the events on rows and give the product names
    # enough width at print size. The combined-class percentages are on the right.
    rows=mg.matrix_rows(G,P,O,B5)
    years=list(rows)
    cols=rows['1987']
    cb=B5['B5_1_annual']['combined'];cm=B5['B5_2_monthly_2023_2026']['combined']
    def matrix(bounds,keys,summary):
        ax=axis(fig,bounds); ax.set_xlim(0,1);ax.set_ylim(0,1);ax.axis('off')
        sel=[i for i,(g,_,_) in enumerate(cols) if g in keys]
        start=.116;end=.792
        count=len(sel); gap=.009
        ngrp=len(dict.fromkeys(cols[i][0] for i in sel));cw=(end-start-(ngrp-1)*gap)/count
        xs=[];x=start
        for j,ii in enumerate(sel):
            if j and cols[ii][0]!=cols[sel[j-1]][0]: x+=gap
            xs.append(x);x+=cw
        for g in dict.fromkeys(cols[i][0] for i in sel):
            indices=[j for j,ii in enumerate(sel) if cols[ii][0]==g]
            lo=xs[indices[0]];hi=xs[indices[-1]]+cw
            ax.text((lo+hi)/2,.993,g,va='top',ha='center',fontsize=6.5,fontweight='bold')
            ax.plot([lo,hi],[.908,.908],color=RULE,lw=.9)
        for j,(ii,x) in enumerate(zip(sel,xs)):
            lab=cols[ii][1]
            if cols[ii][0]=='Ocean sink':
                lab=sorted(B5['ocean_products'],key=str.lower)[j].replace('FESOM-REcoM','FESOM-\nREcoM').replace('CESM-ETHZ','CESM-\nETHZ').replace('LDEO-HPD','LDEO-\nHPD').replace('Jena-MLS','Jena-\nMLS')
            ax.text(x+cw/2,.844,lab,ha='center',va='center',fontsize=5.55,linespacing=.98)
        if summary:
            ax.text(.814,.993,'All budget variants',va='top',fontsize=6.5,fontweight='bold')
            ax.plot([.813,.99],[.908,.908],color=RULE,lw=.9)
        for yidx,k in enumerate(years):
            yy=.735-.126*yidx
            ax.text(start-.012,yy,mg.evname(k)+({'1987':', R(2)','1997':', R(3)','2015':', R(3)','2023':', R*'}.get(k,'')),va='center',ha='right',fontsize=6.0)
            for ii,x in zip(sel,xs):
                v=rows[k][ii][2]
                fc=mg.ccol(v) if isinstance(v,(float,int)) else 'white'
                ax.add_patch(Rectangle((x,yy-.056),cw-.0015,.112,fc=fc,ec='#b7c1c5' if v=='nc' else '#e1e5e6',lw=.35,hatch='////' if v=='nc' else None))
                if v!='nc':ax.text(x+cw/2,yy,'–' if v is None else mg.num(v),fontsize=5.8,ha='center',va='center')
            if summary:
                data=cm if k=='2023' else cb[k]
                if k in ('1972','2009'):
                    s=f"{100*data['share_clear_loss']:.0f}% clear loss"
                else:
                    share=data['class_share']; cls={'not_repaid':'not repaid','partial':'partly repaid','repaid':'repaid'}
                    pairs=[f'{100*v:.0f}% {cls[n]}' for n,v in sorted(share.items(),key=lambda a:-a[1]) if n in cls and v>=.005]
                    s=pairs[0]+('\n'+', '.join(pairs[1:]) if len(pairs)>1 else '')
                ax.text(.812,yy,s,fontsize=5.4,ha='left',va='center',linespacing=1.03)
        return ax
    matrix([.027,.684,.944,.238],['Ocean sink'],True)
    low=matrix([.027,.426,.944,.238],['Baseline','Land use','Fossil','Inversions'],False)
    handles=[Patch(fc=v,ec='#b7c1c5',lw=.4) for v in (mg.C_NOT,mg.C_PART,mg.C_REP)]+[Patch(fc='white',ec='#b7c1c5',hatch='////'),Line2D([],[],marker='_',ls='none',color=INK)]
    low.legend(handles,['R ≤ 0.2, not repaid','0.2 < R < 0.8, partly repaid','R ≥ 0.8, repaid','loss below threshold','unavailable'],loc='upper left',bbox_to_anchor=(.805,.84),fontsize=5.6,frameon=False,labelspacing=.85,handlelength=1.4)
    panel(fig,.022,.367,'b','Sensitivity of repayment to each budget term')
    for j,(ax,k) in enumerate(zip(forests,['1987','1997','2015','2023'])):
        place(ax,[.125+.218*j,.075,.193,.235])
        ax.set_ylim(-.6,6.6)                                          # the event label stays inside the panel (no title)
        for tx in ax.texts:
            if tx.get_text()==mg.evname(k):tx.set_fontsize(6.5)
        ax.set_xticks([-.5,0,.5,1]);ax.set_xlabel(mg.HLAB[k] if k!='2023' else 'R*')
    fig.text(.125,.014,'R* uses the 18-month recovery window through June 2026.',fontsize=5.8,color=MUTED)

def fig3(fig):
    fig.set_size_inches(180*mm,145*mm)
    a,b,c,d=fig.axes
    place(a,[.095,.559,.324,.335]);place(b,[.679,.558,.29,.337])
    place(c,[.101,.139,.185,.258]);place(d,[.568,.139,.246,.258])
    for x,y,s,t in [( .022,.96,'a','Annual ENSO response'),(.459,.96,'b','Asymmetry ratios'),(.022,.468,'c','Mean land anomaly'),(.355,.468,'d','Climate-adjusted responses')]: panel(fig,x,y,s,t)
    for tx in a.texts:
        s=tx.get_text()
        if s.startswith('El Niño years'):tx.set_text(s.replace(' years (circles):', ' (●)'))
        if s.startswith('La Niña years'):tx.set_text(s.replace(' years (squares):', ' (■)'))
        if s.startswith('dotted:'):tx.set_text('Dotted line: symmetric response')
        if s=='1998':tx.set_position((-6,6))
    a.set_ylabel('Land anomaly (PgC yr$^{-1}$)');a.set_xlabel('Niño-3.4, August–July (°C)')
    a.grid(False);a.set_xticks([-1.5,-1,-.5,0,.5,1,1.5])
    b.set_xlabel('Response ratio (negative / positive)')
    c.set_xlabel('Mean anomaly\n(PgC yr$^{-1}$)')
    for ax in (b,c,d): grid(ax,'x')
    c.set_xlim(-.14,.77);c.set_xticks([0,.3,.6]);d.set_xticks([-.5,0,.5,1,1.5,2])
    d.set_xlabel('Land response per °C of Niño-3.4\n(PgC yr$^{-1}$ °C$^{-1}$)')
    for tx in d.texts:
        if tx.get_transform()==d.get_yaxis_transform():tx.set_fontsize(5.7)

def fig4(fig):
    fig.set_size_inches(180*mm,121*mm)
    a,b,c,d=fig.axes
    place(a,[.108,.752,.466,.153]);place(b,[.108,.552,.466,.137]);place(c,[.108,.193,.466,.291]);place(d,[.784,.193,.185,.712])
    for x,y,l,t in [( .022,.958,'a','Oceanic Niño Index'),(.022,.72,'b','Monthly land anomaly'),(.022,.511,'c','Cumulative land anomaly'),(.628,.958,'d','Repaid fraction')]:panel(fig,x,y,l,t)
    # Include all observed annual and monthly data, including the minimum below -0.55 PgC.
    b.set_ylim(-.79,.69);b.set_yticks([-.5,0,.5]);b.set_ylabel('Monthly anomaly\n(PgC)')
    a.set_yticks([-1,0,1,2,3])
    for tx in a.texts:
        if 'since' in tx.get_text():
            tx.set_text('2026–27 El Niño\nONI ≥ 0.5 °C since\nApr–Jun 2026')
            tx.set_position((2026.10,1.72))
    for tx in c.texts:
        s=tx.get_text()
        if s.startswith('from 2025'):tx.set_text('2025–26 extrapolated terms');tx.set_fontsize(5.5)
        if s.startswith('still missing'):tx.set_text(s.replace('still missing in June 2026','June 2026').replace(' (5–95%:', '\n(5–95%:'));tx.set_position((2025.12,.56))
        if s.startswith('loss L'):tx.set_text(s.replace('loss L','L'));tx.set_position((2024.00,.46))
    c.set_ylabel('Cumulative anomaly\nsince July 2023 (PgC)')
    # The caption specifies both baselines solid through December 2024.
    for line in c.lines:
        if len(line.get_xdata())==18 and np.isclose(line.get_xdata()[0],2023.5+.5/12):line.set_linestyle('-')
    for line in c.lines:
        if line.get_label()=='budget, quadratic baseline':line.set_linestyle('-')
    # The lower anomaly curve and the observed/extrapolated segments remain independently labelled.
    legend(c,2,-.175,5.6,['budget, linear baseline','budget, quadratic baseline','5–95% of budget variants','inversions through Dec 2025'])
    c.text(0,-.45,'Solid budget lines use reported terms through 2024. Dashed and dotted lines use extrapolated terms.',transform=c.transAxes,fontsize=5.5,color=MUTED)
    d.set_xlabel('Repaid fraction, R');d.set_xticks([0,.5,1]);d.tick_params(axis='y',labelsize=5.8)

def fig5(fig):
    fig.set_size_inches(180*mm,129*mm)
    a,b,c=fig.axes;place(a,[.091,.647,.362,.244]);place(b,[.554,.647,.358,.244]);place(c,[.092,.172,.874,.358])
    panel(fig,.022,.958,'a','Tropical land');panel(fig,.49,.958,'b','Extratropical land');panel(fig,.022,.584,'c','Tropical loss and fire contributions')
    for ax in [a,b]:
        for tx in ax.texts:                                           # region label inside the panel (no title)
            if tx.get_text() in ('tropical land','extratropical land'):tx.set_text(tx.get_text().capitalize());tx.set_fontsize(6.5)
        grid(ax)
    a.set_ylabel('Cumulative anomaly (PgC)')
    for tx in c.texts:
        s=tx.get_text()
        if s.startswith('filled:'):tx.remove()
        elif s.startswith('GFED5.1'):tx.set_text('GFED5.1 class split\nstarts in 2002');tx.set_x(.19);tx.set_y(1.63)
        elif s.endswith('%'):
            x,y=tx.get_position();tx.set_fontsize(5.4);tx.set_color('#885b00' if tx.get_color()==ss.GOLD else tx.get_color())
            if min(abs(x-(i+delta)) for i in range(4) for delta in (.13,.39,-.13))<.005:
                tx.set_ha('right');tx.set_x(x+.013)
            else:
                tx.set_ha('left');tx.set_x(x-.013)
    c.text(1,1.027,'Filled: GFED5.1     Open: GFED4.1s (beta after 2016)',ha='right',transform=c.transAxes,fontsize=6,color=MUTED)
    c.set_ylabel('Tropical land loss (PgC)')
    grid(c)
    c.get_legend().remove()
    legend(c,3,-.177,5.8,['median inversion loss','CAMS (square), CT2026 (triangle), Jena (circle)','not burnt','savanna, grass and crop fire','forest, peat and deforestation fire'])

def fig6():
    from matplotlib import colors
    fig=plt.figure(figsize=(180*mm,143*mm))
    panel(fig,.022,.966,'a','Regional land carbon balance, 2015–19')
    e=G['B1_global']['events']['2015']['Bm']
    fire=[f['events']['2015'] for f in (FC,F4)]
    q=e['D']['3']
    h=axis(fig,[.022,.845,.956,.088]);h.axis('off')
    h.add_patch(Rectangle((0,0),1,1,transform=h.transAxes,fc='#edf2f3',ec='none'))
    h.text(.012,.72,'GLOBAL BUDGET',va='center',fontweight='bold',fontsize=5.8,color=MUTED)
    h.text(.19,.72,f"Land loss {e['L']:.2f} PgC in 2015–16  ·  {q:.2f} PgC ({q*av.GTCO2:.1f} GtCO$_2$) still missing in 2019",va='center',fontsize=6.7)
    h.text(.012,.30,'TROPICAL INVERSIONS',va='center',fontweight='bold',fontsize=5.8,color=MUTED)
    def share(key):
        v=[100*(1-f['total_PgC']/f['L_median'] if key=='nonfire' else f['share_of_L'][key]) for f in fire]
        return f'{min(v):.0f}–{max(v):.0f}%'
    h.text(.19,.30,f"{fire[0]['L_median']:.2f} PgC lost  ·  {share('nonfire')} not burnt  ·  {share('slow')} forest, peat and deforestation fire  ·  {share('fast')} savanna and crop fire",va='center',fontsize=5.8)
    # Geographic locator. Neutral terrain is only a backdrop; the arrows are regional totals.
    if hashlib.sha256(args.relief.read_bytes()).hexdigest()!='14ae407419f27eff5903298ec47f5c570ae1530da0a8b38be7393bf91882a656':
        raise ValueError('Use the packaged Natural Earth 1:50m relief (75°N to 60°S).')
    ax=axis(fig,[.022,.534,.956,.305])
    extent=(-98,145,-31,33)
    with Image.open(args.relief) as im:
        nx,ny=im.size;x0,x1,y0,y1=extent
        box=(round((x0+180)*nx/360),round((75-y1)*ny/135),round((x1+180)*nx/360),round((75-y0)*ny/135))
        raw=np.array(im.crop(box).resize((2450,645),Image.Resampling.NEAREST))
    water=raw==106
    # Pixel values are pre-shaded intensity, not elevations. No synthetic hill shading is added.
    v=np.clip((raw.astype(float)-88)/130,0,1)
    rgb=np.array([.47,.53,.51])+(np.array([.94,.95,.90])-np.array([.47,.53,.51]))*v[:,:,None]
    rgb[water]=[.957,.970,.978]
    ax.imshow(rgb,extent=extent,origin='upper',interpolation='antialiased',aspect='auto')
    ax.set_xlim(x0,x1);ax.set_ylim(y0,y1);ax.set_xticks([]);ax.set_yticks([])
    for sp in ax.spines.values():sp.set_visible(True);sp.set_color(RULE);sp.set_linewidth(.5)
    regions=[('SA_tropical','Tropical South America',-58,-10),('N_Africa','Northern Africa',14,6),('S_Africa','Southern Africa',25,-19),('Trop_Asia','Tropical Asia',111,-3)]
    scale=16.0
    def arrow(x,y,length,fc,hatch=None):
        d=length*scale; sign=np.sign(d);head=min(2.7,np.abs(d)*.47)
        ar=FancyArrow(x,y,0,d,width=1.9,head_width=4.0,head_length=head,length_includes_head=True,
                      fc=fc,ec=INK,lw=.55,hatch=hatch,zorder=5)
        ax.add_patch(ar)
    def valueblock(i,title,records):
        loss=np.median([r['L'] for r in records]);pay=np.median([r['P']['3'] for r in records]);ratios=[r['R']['3'] for r in records]
        rr=mg.num(min(ratios))+((' to '+mg.num(max(ratios))) if len(ratios)>1 else '')
        x=.026+i*.241
        fig.text(x,.485,title,fontsize=6.35,fontweight='bold')
        fig.text(x,.460,f'Loss {loss:.2f}  ·  '+('Payback' if pay>=0 else 'Further loss')+f' {abs(pay):.2f} PgC',fontsize=5.8)
        fig.text(x,.438,f'R = {rr}  ·  {len(records)}/3 inversions',fontsize=5.55,color=MUTED)
        return loss,pay
    for i,(reg,title,x,y) in enumerate(regions):
        records=[P[p]['events']['2015'][reg] for p in ['CAMS_surface','CT2026','Jena_r57_v2025'] if P[p]['events']['2015'][reg]['clear_loss']]
        loss,pay=valueblock(i,title,records)
        arrow(x-1.75,y,loss,ss.RED)
        arrow(x+1.75,y, -pay if pay>0 else abs(pay),ss.BLUE if pay>0 else 'white',None if pay>0 else '////')
        # Offsets refer only to label placement, never to data-arrow lengths.
        tx,ty,ha=[(-61,-19,'center'),(6,22,'right'),(35,-20,'left'),(116,13,'center')][i]
        ax.text(tx,ty,title,ha=ha,va='center',fontsize=6.2,fontweight='bold',color=INK,
                bbox=dict(fc='white',alpha=.88,ec='none',pad=1.4))
    ax.plot([-90,-90],[-27,-27+scale],color=INK,lw=1)
    ax.text(-87,-23,'1 PgC',fontsize=5.9,va='center')
    handles=[Patch(fc=ss.RED,ec=INK,lw=.5),Patch(fc=ss.BLUE,ec=INK,lw=.5),Patch(fc='white',ec=INK,lw=.5,hatch='////')]
    fig.legend(handles,['loss in 2015–16','payback in 2017–19','further loss in 2017–19'],loc='center',bbox_to_anchor=(.50,.514),ncol=3,fontsize=5.7,frameon=False)
    panel(fig,.022,.379,'b','Global cumulative loss')
    panel(fig,.539,.379,'c','Response per degree of warming or cooling')
    b=axis(fig,[.091,.112,.394,.207]);c=axis(fig,[.625,.112,.336,.207])
    yr=np.arange(2015,2020);yy=np.cumsum([F['annual']['anom_Bm'][F['annual']['years'].index(int(y))] for y in yr]);assert np.isclose(yy[-1],q)
    b.axvspan(2014.55,2016.5,color=ss.EVENT_BG['2015'],alpha=.6,lw=0)
    b.axhline(0,color=INK,lw=.5)
    b.plot(yr,yy,marker='o',color=ss.RED_D,mec=INK,ms=3.7,lw=1.6)
    b.plot([2016,2019],[e['L'],0],ls='--',color=ss.BLUE,lw=1)
    b.set_xlim(2014.55,2019.40);b.set_ylim(-.2,3.4);b.set_yticks([0,1,2,3]);b.set_xticks(yr);b.set_ylabel('Global land carbon loss (PgC)')
    b.annotate(f"Loss {e['L']:.2f}",(2016,yy[1]),xytext=(-2,8),textcoords='offset points',ha='center',fontsize=6.3,color=ss.RED_D)
    b.annotate(f"{q:.2f} still missing",(2019,yy[-1]),xytext=(2,8),textcoords='offset points',ha='right',fontsize=6.3,color=ss.RED_D)
    b.text(2017.32,.18,'Full repayment\n(reference)',fontsize=5.8,color=ss.BLUE_D)
    b.text(2017.12,2.93,f"R(3) = {mg.num(e['R']['3'])}",fontsize=6.1,color=MUTED)
    pos,neg=SL['point']['c_plus'],SL['point']['c_minus']; ratio=G['B2_annual_GCB']['rho']
    c.axhline(0,color=INK,lw=.55)
    c.add_patch(FancyArrow(0,0,0,pos,width=.22,head_width=.39,head_length=.17,length_includes_head=True,fc=ss.RED,ec=INK,lw=.55))
    c.add_patch(FancyArrow(1,0,0,-neg,width=.22,head_width=.39,head_length=.16,length_includes_head=True,fc=ss.BLUE,ec=INK,lw=.55,zorder=3))
    c.add_patch(FancyArrow(1,0,0,-pos,width=.22,head_width=.39,head_length=.17,length_includes_head=True,fill=False,ec=ss.BLUE,ls=(0,(3,2)),lw=1))
    for x,val,ci in [(0,pos,SL['c_plus_90']),(1,-neg,[-SL['c_minus_90'][1],-SL['c_minus_90'][0]])]:
        c.errorbar(x-.23,val,yerr=[[val-ci[0]],[ci[1]-val]],fmt='none',color=INK,lw=.8,capsize=2)
    c.set_xlim(-.54,1.55);c.set_ylim(-1.85,2.2);c.set_xticks([0,1],['El Niño','La Niña'])
    c.set_ylabel('Carbon response\n(PgC yr$^{-1}$ °C$^{-1}$)');c.set_yticks([-1,0,1,2])
    c.text(.23,pos,f'{pos:.2f}',ha='left',va='center',fontsize=6.6,color=ss.RED_D)
    c.text(1.23,-neg,f'{neg:.2f}',ha='left',va='center',fontsize=6.6,color=ss.BLUE_D)
    c.text(1.44,1.82,f'ρ = {ratio:.2f}',ha='right',fontsize=6.8,fontweight='bold')
    fig.text(.09,.039,'Dashed path shows the payback required to restore the 2015–16 loss.',fontsize=5.55,color=MUTED)
    fig.text(.539,.046,f"ERA5 tropical temperature ratio: {OC['era5']['rho']:.2f}.",fontsize=5.55,color=MUTED)
    fig.text(.539,.023,'Carbon asymmetry persists with temperature and precipitation in the regression.',fontsize=5.25,color=MUTED)
    return fig

def finish(fig,name):
    n=int(name[3]); [fig1,fig2,fig3,fig4,fig5][n-1](fig);save(fig,name)

mg.save=finish
jobs=[lambda:mg.fig1(G,F,B5),lambda:mg.fig2(G,P,O,B5),lambda:mg.fig3(G,F,PP,SL,OC,K),lambda:mg.fig4(G,F,P,O,B5),lambda:mg.fig5(F,FC,F4,P),lambda:save(fig6(),'fig6_mechanism')]
for n in args.figures:
    jobs[n-1]()
