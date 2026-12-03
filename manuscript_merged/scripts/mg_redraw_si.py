"""NC Supplementary Figs. 1–7 as redrawn by the author on 2026-11-26 (redraw_supplement.py, SHA-256 3da0fcda8aea3b0b), run on the
project: the results and the helpers of mg_figures.py, whose source-data checksums are verified.
Changes to the author's script (2026-11-26): bold panel letters only, no titles inside the figures (the event, horizon
or region of a dropped title moved to an axis label), at most 180 mm wide; PNG at 600 dpi (documents) and 1,200 dpi (hires/,
submission) plus vector PDF.

Usage (from manuscript_merged/scripts): python3 -I -B mg_redraw_si.py
Requires Python 3.12, NumPy and Matplotlib 3.11 (the nature-figures environment, in which the author drew it).
"""
import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.transforms import blended_transform_factory
import numpy as np

HERE = Path(__file__).resolve().parent
PARSER = argparse.ArgumentParser(description=__doc__)
PARSER.add_argument('output', nargs='?', type=Path, default=HERE.parent/'figures')
PARSER.add_argument('--dpi', type=int, default=600)
PARSER.add_argument('--dpi-hires', type=int, default=1200)
ARGS = PARSER.parse_args()
sys.path.insert(0, str(HERE))
import mg_figures as original
from mg_figures import rf, af, av, ss

rf.check()
av.check_sums()
(ARGS.output/'hires').mkdir(parents=True, exist_ok=True)

INK, GREY = '#202830', '#606A73'
RULE, ROW = '#CAD1D5', '#F3F5F6'
BLUE, RED, ORANGE = '#2676AD', '#B9413E', '#CC7325'
plt.rcParams.update({
    'font.family':'DejaVu Sans', 'font.size':7.2, 'axes.labelsize':7.5, 'xtick.labelsize':6.7,
    'ytick.labelsize':6.8, 'axes.spines.right':False, 'axes.spines.top':False, 'axes.linewidth':.6,
    'axes.edgecolor':GREY, 'axes.labelcolor':INK, 'text.color':INK, 'xtick.color':GREY, 'ytick.color':INK,
    'xtick.major.size':2.7, 'ytick.major.size':2.7, 'xtick.major.width':.6, 'ytick.major.width':.6,
    'legend.frameon':False, 'legend.fontsize':6.3, 'legend.handlelength':1.5, 'axes.axisbelow':True,
    'grid.color':'#DDE2E5','grid.linewidth':.45, 'lines.solid_capstyle':'round', 'pdf.fonttype':42,
    'mathtext.fontset':'dejavusans','savefig.facecolor':'white',
})

def marker(color, shape='o', hollow=False):
    return Line2D([], [], marker=shape, ls='', color=color, markeredgewidth=.8,
                  markerfacecolor='white' if hollow else color, markersize=4.2)

LETTERS = []                                   # (axes, letter) of the figure being drawn


def heading(ax, letter, title=None):
    """bold panel letter, placed by save() above the top left of the panel; no titles inside the figures (the author's title
    stays in the call as a note)"""
    LETTERS.append((ax, letter))


def place_letters(fig):
    """bold 8 pt letters just above the top left of each panel (its tight box), letters of one row at one height"""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    W, H = fig.bbox.width, fig.bbox.height
    spots = sorted(((ax.get_tightbbox(r), letter) for ax, letter in LETTERS), key=lambda t: -t[0].y1)
    rows = []
    for b, letter in spots:
        if rows and abs(rows[-1][0][0].y1-b.y1)/H < .04:
            rows[-1].append((b, letter))
        else:
            rows.append([(b, letter)])
    for row in rows:
        y = max(b.y1 for b, _ in row)/H+.6/25.4/fig.get_size_inches()[1]
        for b, letter in row:
            fig.text(b.x0/W, y, letter, fontsize=8, fontweight='bold', va='bottom', ha='left', color=INK)
    LETTERS.clear()

def rows(ax, n):
    for y in range(0, n, 2):
        ax.axhspan(y-.48, y+.48, color=ROW, zorder=-4, lw=0)
    ax.tick_params(axis='y', length=0, pad=4)
    ax.spines['left'].set_visible(False)

def save(fig, stem):
    place_letters(fig)
    for t in fig.texts+[t for ax in fig.axes for t in ax.texts]+[ax.title for ax in fig.axes]:
        assert not (t.get_text() and t.get_fontweight() in ('bold', 700) and t.get_fontsize() > 8.05), (stem, t.get_text())
    fig.canvas.draw()                                    # one tight box (inches) for all outputs: PDF and PNGs of the same shape
    box = fig.get_tightbbox(fig.canvas.get_renderer()).padded(.085)
    fig.savefig(ARGS.output / (stem + '.pdf'), bbox_inches=box,
                metadata={'CreationDate':None, 'Title':stem})
    fig.savefig(ARGS.output / (stem + '.png'), dpi=ARGS.dpi, bbox_inches=box, metadata={'Software':None})
    fig.savefig(ARGS.output / 'hires' / (stem + '.png'), dpi=ARGS.dpi_hires, bbox_inches=box, metadata={'Software':None})
    plt.close(fig)
    from PIL import Image
    with Image.open(ARGS.output / (stem + '.png')) as im:
        w = im.size[0]/ARGS.dpi*25.4
    assert w <= 180.05, (stem, w)                                                 # Nature width (after the tight crop)
    print(stem, '%.1f mm' % w, flush=True)

def baselines(F, G):
    a=F['annual']
    year,sink,fit,volc=(np.array(a[key]) for key in ['years','residual_sink','fit_year','volcanic'])
    linear=sink+np.array(a['anom_Bm'])
    quad=sink+np.array(a['anom_B2'])
    assert set(year[fit])==set(G['setup']['fit_years_Bm'])
    assert np.max(abs(np.diff(linear,2)))<1e-9 and np.max(abs(np.diff(quad,3)))<1e-9
    fig,ax=plt.subplots(figsize=(7.2,2.35))
    for key,event in G['B1_global']['events'].items():
        y=int(key)
        ax.axvspan(y-.5,y+1.5,color=ss.EVENT_BG[key],lw=0,zorder=-2)
        recovery=event['Bm']['recovery_years']
        if recovery:
            ax.axvspan(recovery[0]-.5,recovery[-1]+.5,color=ss.EVENT_BG[key],alpha=.45,lw=0,zorder=-2)
        ax.text(y+.5,5.35,original.evname(key),ha='center',fontsize=6.8,color=INK)
    ax.plot(year,linear,c=INK,lw=1.45,label='Linear baseline')
    ax.plot(year,quad,c=GREY,lw=1.1,ls='--',label='Quadratic baseline')
    for mask,style,face,label in [(fit,'o',INK,f'Fit years (n = {fit.sum()})'),(~fit & ~volc,'o','white','Other years'),(volc,'x',GREY,'Volcanic years')]:
        ax.plot(year[mask],sink[mask],style,ms=3.5,mec=INK,mew=.75,mfc=face,color=face,label=label)
    ax.set(xlim=(1958,2026),ylim=(-.6,5.7),ylabel='Residual land sink\n(PgC yr$^{-1}$, uptake positive)')
    ax.set_yticks([0,1,2,3,4,5])
    ax.grid(axis='y')
    ax.legend(loc='upper center',bbox_to_anchor=(.5,-.14),ncol=5)
    save(fig,'sfig1_baselines')

def sensitivity(B):
    variants=B['B5_3_asymmetry']['variants']
    labels=['Primary · August–July, linear baseline','ONI · August–July']
    labels += [f'{m}-month lead · ends in {s}' for m,s in zip([0,2,4,6,8],['December','October','August','June','April'])]
    labels += ['Include volcanic years']+[k.replace('without','Exclude').replace('-','–') for k in variants if k.startswith('without')]+['Quadratic baseline']
    assert len(variants)==len(labels) and list(variants)[0].startswith('primary')
    fig,ax=plt.subplots(figsize=(6.95,3.65)); fig.subplots_adjust(left=.33,right=.77)
    ax.set(xlim=(0,1.12),ylim=(-.65,len(labels)-.4),xlabel='Asymmetry ratio, $c^-/c^+$')
    rows(ax,len(labels)); ax.set_yticks(range(len(labels)),labels[::-1])
    t=blended_transform_factory(ax.transAxes,ax.transData)
    for i,r in enumerate(variants.values()):
        y=len(labels)-1-i; c=INK if i==0 else BLUE if r['rho_90'][1]<1 else ORANGE
        lo,hi=r['rho_90']
        ax.plot([lo,hi],[y,y],c=c,lw=1.45);ax.plot(r['rho'],y,'o',c=c,ms=4.3,mec='white',mew=.45)
        ax.text(1.03,y,f"{r['rho']:.2f}  [{lo:.2f}, {hi:.2f}]", transform=t,va='center',fontsize=6.5)
        ax.text(1.46,y,str(r['n']), transform=t,va='center',ha='center',fontsize=6.5)
    for x,ls in [(1,'--'),(next(iter(variants.values()))['rho'],':')]:ax.axvline(x,c=GREY,lw=.8,ls=ls,zorder=-1)
    ax.text(1.03,1.02,'Ratio [90% interval]',transform=ax.transAxes,fontsize=6.8,weight='bold')
    ax.text(1.46,1.02,'n',transform=ax.transAxes,fontsize=6.8,weight='bold',ha='center')
    ax.legend([marker(BLUE),marker(ORANGE)],['Upper limit below 1','Interval includes 1'],loc='upper center',bbox_to_anchor=(.49,-.14),ncol=2)
    save(fig,'sfig2_asymmetry_sensitivity')

def regions(P,O):
    fig,axs=plt.subplots(1,2,figsize=(6.9,2.9));fig.subplots_adjust(left=.14,right=.95,wspace=.91,top=.91,bottom=.29)
    all_vals=[]
    for ax,letter,key,h,title in zip(axs,'ab',['2015','2023'],['3','1'],['2015–16 · three years','2023–24 · one year']):
        ordering=original.region_order(P,key,h)
        included=[p for p,*_ in original.PROD_STYLE if (P[p]['events'].get(key,{}).get('global_land') or {}).get('n_recovery_months',0)>0]
        for i,(reg,_) in enumerate(ordering):
            y=6-i;shown=0
            for j,(p,_,shape,c) in enumerate(original.PROD_STYLE):
                cell=P[p]['events'].get(key,{}).get(reg)
                if cell and cell['clear_loss'] and cell['R'].get(h) is not None:
                    val=cell['R'][h];all_vals.append(val);shown+=1
                    ax.plot(val,y+.21-j*.16,shape,c=c,ms=4.2,mec=INK,mew=.45)
            if key=='2015':
                for j,(p,_,shape) in enumerate(original.DESC_STYLE):
                    cell=P[p]['events'].get(key,{}).get(reg)
                    if cell and cell['clear_loss'] and cell['R'].get(h) is not None:
                        val=cell['R'][h];all_vals.append(val);ax.plot(val,y-.18-j*.14,shape,c=GREY,mfc='white',ms=3.5,mew=.8)
            elif O.get(reg,{}).get('R') is not None:
                v=O[reg]['R'];all_vals.append(v);ax.plot(v,y-.20,'D',c=INK,ms=3.8)
            ax.text(1.04,y,f'{shown}/{len(included)}',transform=blended_transform_factory(ax.transAxes,ax.transData),va='center',fontsize=6.7)
        ax.set_yticks(range(7),[name.replace('Tropical South America','Tropical S. America') for _,name in ordering][::-1],fontsize=6.4)
        ax.tick_params(axis='y',length=0)
        ax.set(ylim=(-.55,6.65),xlabel={'2015':'Repaid fraction $R$(3), 2015–16 event','2023':'Repaid fraction $R$ in 2025, 2023–24 event'}[key])
        ax.axhline(3.5,ls=(0,(3,2)),color=GREY,lw=.5)
        ax.text(1.04,1.014,'Clear\nloss',transform=ax.transAxes,fontsize=6,ha='left')
        heading(ax,letter,title)
    bounds=(min(-2.05,min(all_vals)-.12),max(1.15,max(all_vals)+.12))
    for ax in axs:
        original.class_bands(ax,*bounds,alpha=.64);ax.set_xlim(bounds);ax.set_xticks([-2,-1,0,1])
    handles=[marker(c,m) for _,_,m,c in original.PROD_STYLE]+[marker(INK,'D')]+[marker(GREY,m,True) for _,_,m in original.DESC_STYLE]
    fig.legend(handles,['CAMS (in situ)','Jena CarboScope','CT2026','This study (calendar years)','CAMS (satellite), descriptive','OCO-2 v10 mean, descriptive'],loc='lower center',ncol=3)
    save(fig,'sfig3_regions')

def biomass(B):
    lv,cc=B['lvod'],B['cci_agb']
    trop,high,low='tropical_land','tropical_high_biomass_agb2015_ge150','tropical_other'
    region=[('SA_tropical','Tropical S. America',BLUE,'o'),('N_Africa','Northern Africa','#B97916','s'),
            ('S_Africa','Southern Africa','#78579D','^'),('Trop_Asia','Tropical Asia',RED,'D')]
    time=np.arange(2011,2025); cy=np.arange(2015,2025)
    def relative(key):
        base=lv[key]['main_base_2013_2014']['baseline']
        return [(lv[key]['series'][str(y)]/base-1)*100 for y in time], lv[key]['sigma_2011_2014']/base*100
    def plot(ax,x,y,c,m,label):
        ax.plot(x,y,color=c,marker=m,mfc='white',mec=c,ms=3,lw=1.1,mew=.8,label=label,zorder=3)
    fig,axs=plt.subplots(2,2,figsize=(7.1,4.7))
    fig.subplots_adjust(left=.11,right=.99,top=.95,bottom=.14,hspace=1.0,wspace=.27)
    for i,ax in enumerate(axs.flat):
        for lo,hi,col,alpha in [(2012.5,2014.5,'#DFE2E4',.55),(2015.5,2016.5,ss.EVENT_BG['2015'],.9),(2016.5,2019.5,ss.EVENT_BG['2015'],.34),(2020.5,2022.5,'#DFE2E4',.55),(2023.5,2024.5,ss.EVENT['2023'],.25)]:
            ax.axvspan(lo,hi,color=col,alpha=alpha,lw=0,zorder=-3)
        ax.axhline(0,c=GREY,lw=.55,zorder=-1)
        ax.set_xlim((2014.6,2024.4) if i==3 else (2010.6,2024.4));ax.set_xticks(range(2015 if i==3 else 2011,2026,3))
        ax.set_ylabel('AGB anomaly (%)' if i==3 else 'Tropical land\nVOD anomaly (%)' if i<2 else 'VOD anomaly (%)')
    a,b,c,d=axs.flat
    v,s=relative(trop);a.fill_between(time,-s,s,color=GREY,alpha=.19,lw=0,label='2011–14 ±1 s.d.')
    plot(a,time,v,INK,'o','Tropical land');a.plot([2013,2024],[v[2],v[-1]],'--',lw=.8,c=GREY,label='2013–24 mean decline')
    r=lv[trop]['main_base_2013_2014']['R']
    heading(a,'a','Tropical land');a.text(0,-.46,'$R_V$(1–3)  '+', '.join(f'{r[str(h)]:.2f}' for h in (1,2,3)).replace('-','−'),transform=a.transAxes,fontsize=6.4)
    for key,col,m,n in [(high,'#167E72','o','AGB ≥ 150 Mg ha$^{-1}$'),(low,'#B97916','s','AGB < 150 Mg ha$^{-1}$')]:
        v,s=relative(key);b.fill_between(time,-s,s,color=col,alpha=.13,lw=0);plot(b,time,v,col,m,n)
    heading(b,'b','Biomass classes')
    for key,n,col,m in region:
        plot(c,time,relative(key)[0],col,m,n)
    heading(c,'c','Regional vegetation optical depth')
    for key,n,col,m in [(trop,'Tropical land',INK,'o'),(high,'AGB ≥ 150 Mg ha$^{-1}$','#167E72','v')]+region:
        sr=cc[key]['series_Mg_ha'];plot(d,cy,[(sr[str(y)]/sr['2015']-1)*100 for y in cy],col,m,n)
    heading(d,'d','Above-ground biomass')
    for ax in [a,b,c,d]:
        ax.legend(loc='upper left',bbox_to_anchor=(-.03,-.14),ncol=2,fontsize=5.9,handlelength=1.5,columnspacing=.8)
    save(fig,'sfig4_biomass')

def models(E,G,SL):
    items=[(k,m['C2_global'],m['C2_class']) for k,m in E['models'].items() if 'C2_global' in m]
    rho=E['references']['global']['GCB'];s=av.J('repay_summary.json')['B2']['values']['GCB_annual']
    obs={**SL['point'],'c_plus_90':SL['c_plus_90'],'c_minus_90':SL['c_minus_90']}
    fig=plt.figure(figsize=(6.95,5.35))
    gs=fig.add_gridspec(2,2,left=.095,right=.99,top=.95,bottom=.14,wspace=.78,hspace=.89,width_ratios=[1.21,1])
    a=fig.add_subplot(gs[0,0]);b=fig.add_subplot(gs[:,1]);c=fig.add_subplot(gs[1,0])
    af.wedge(a,rho,s['rho_90'],2.5)
    af.scatter(a,items,obs,(-.58,2.45),(-.58,1.9),ORANGE)
    a.set_xlabel('El Niño release, $c^+$ (PgC yr$^{-1}$ °C$^{-1}$)')
    a.set_ylabel('La Niña uptake, $c^-$\n(PgC yr$^{-1}$ °C$^{-1}$)')
    heading(a,'a','Land carbon response')
    a.legend([marker(INK,'s'),marker(ORANGE),marker(ORANGE,hollow=True),marker(GREY,'x'),Line2D([],[],color=GREY),Line2D([],[],color=INK,ls='--')],
             ['Observed budget','More symmetric','Consistent','No clear El Niño response','Observed ratio (90% band)','Symmetry (ρ = 1)'],loc='upper left',bbox_to_anchor=(-.05,-.29),ncol=2,fontsize=6.2,columnspacing=.8)
    items.sort(key=lambda x:x[1]['f']['GCB'])
    rows(b,len(items))
    for i,(_,v,cl) in enumerate(items):
        f=v['f']['GCB']; col=GREY if cl=='no_clear_el_nino_response' else ORANGE
        b.plot([1e-4,f],[i,i],lw=.9,color=col,alpha=.74)
        b.plot(f,i,'o',color=col,mfc=col if cl=='more_symmetric' else 'white',ms=3.8)
    b.axvline(.05,ls='--',c=INK,lw=.8);b.text(.05,len(items)-.4,'0.05',ha='center',fontsize=6.2)
    b.set(xscale='log',xlim=(1e-4,1.5),ylim=(-.6,len(items)+.3),xlabel=f'Probability of ρ ≤ {rho:.2f}\nin a 57-year record')
    b.set_yticks(range(len(items)),[k for k,_,_ in items],fontsize=6.3);heading(b,'b','Short-record probability')
    j=G['B1_global']['judgement']; labels=[]
    for i,y0 in enumerate(['1987','1997','2015']):
        vals=[r for r in j[y0]['R'].values() if r is not None]
        data=[(m['C4']['per_event_obs'][y0],m['C4']['class']) for m in E['models'].values() if m.get('C4',{}).get('per_event_obs',{}).get(y0)]
        c.add_patch(Rectangle((i-.43,min(vals)),.86,max(vals)-min(vals),ec='none',fc='#ACB3B9',alpha=.8))
        for x,(r,cl) in zip(i+np.linspace(-.32,.32,len(data)),sorted(data,key=lambda p:p[0]['pred'])):
            faster=cl=='faster'; color=RED if faster else ORANGE
            c.plot([x,x],r['pred_90'],lw=.65,color=color,alpha=.85)
            c.plot(x,r['pred'],'o',color=color,mfc=color if faster else 'white',ms=2.8,mew=.6)
        labels.append(original.evname(y0)+'\n'+f'$R$({2 if i==0 else 3}), n={len(data)}')
    c.axhline(0,c=GREY,lw=.55);c.axhline(1,c=GREY,ls='--',lw=.7)
    c.set(xlim=(-.5,2.5),ylim=(-2.08,2.55),ylabel='Repaid fraction, $R$');c.set_xticks(range(3),labels);heading(c,'c','Conditional recovery')
    c.legend([marker(ORANGE,hollow=True),marker(RED),Patch(color='#ACB3B9')],['Model (90% interval)','Faster recovery','Budget baseline range'],loc='upper left',bbox_to_anchor=(-.05,-.23),ncol=2,fontsize=6.1)
    save(fig,'sfig5_esms')

def climate(E):
    obs=E['obs_climate'];ms=sorted([(k,m['C3']['T']) for k,m in E['models'].items() if 'C3' in m],key=lambda kv:kv[1]['rho'])
    fig,ax=plt.subplots(figsize=(6.8,4.3));fig.subplots_adjust(left=.23,right=.98,top=.96,bottom=.15)
    rows(ax,len(ms))
    for key,col in [('ghcn',GREY),('era5',BLUE)]:
        ax.axvspan(*obs[key]['rho_90'],color=col,alpha=.15,lw=0);ax.axvline(obs[key]['rho'],color=col,lw=1.1)
    ax.axvline(1,c=INK,lw=.7,ls='--')
    for i,(k,r) in enumerate(ms):
        col={'within':ORANGE,'above':RED,'below':BLUE}[r['vs_obs']]; val=r['rho']; x=np.clip(val,-1.5,3.5)
        ax.plot(x,i,'<' if val<x else '>' if val>x else 'o',c=col,ms=4.3,mec='white',mew=.4,clip_on=False)
        if val!=x:ax.annotate(f'{val:.2f}'.replace('-','−'),(x,i),xytext=(6 if x<0 else -6,0),textcoords='offset points',va='center',ha='left' if x<0 else 'right',fontsize=6.5)
    ax.set(xlim=(-1.5,3.5),ylim=(-.65,len(ms)-.35),xlabel='Tropical land temperature asymmetry, $ρ_T$')
    ax.set_yticks(range(len(ms)),[k for k,_ in ms],fontsize=6.5)
    legend=[Patch(facecolor=GREY,alpha=.35),Patch(facecolor=BLUE,alpha=.35)]+[marker(i) for i in (BLUE,ORANGE,RED)]
    ax.legend(legend,['GHCN-CAMS (1959–2014)','ERA5 (1979–2014)','Below GHCN-CAMS interval','Within interval','Above interval'],loc='upper center',bbox_to_anchor=(.38,-.12),ncol=3,fontsize=6.1)
    save(fig,'sfig6_climate')

def future(F):
    ms=sorted([(k,v) for k,v in F['models'].items() if 'ssp585' in v], key=lambda kv:kv[1]['ssp585']['dM_point_PgC_yr'])
    fig,ax=plt.subplots(figsize=(6.8,4.95));fig.subplots_adjust(left=.24,right=.98,top=.98,bottom=.15)
    rows(ax,len(ms));ax.axvline(0,c=INK,lw=.75)
    for i,(_,v) in enumerate(ms):
        for s,dy,col in [('ssp245',.19,BLUE),('ssp585',-.19,RED)]:
            r=v[s];ci=r['dM_PgC_yr'];y=i+dy
            ax.plot([ci['p10'],ci['p90']],[y,y],c=col,lw=1.2)
            ax.plot(r['dM_point_PgC_yr'],y,'o',mfc=col,mec=col,ms=3.5)
            if r['dM_own_PgC_yr'] is not None:ax.plot(r['dM_own_PgC_yr'],y,'o',mfc='white',mec=col,mew=.8,ms=3.3)
    for s,y,col in [('ssp245',len(ms)+.75,BLUE),('ssp585',len(ms)+.2,RED)]:
        r=F[s]['dM_2071_2100_PgC_yr'];ax.plot([r['p10'],r['p90']],[y,y],color=col,lw=2.5);ax.plot(r['median'],y,'|',c=INK,ms=6)
    ax.axhline(len(ms)-.42,c=RULE,lw=.6);ax.set_yticks([*range(len(ms)),len(ms)+.49],[name for name,_ in ms]+[f'All models (n = {len(ms)})'],fontsize=6.4)
    ax.set(ylim=(-.6,len(ms)+1.35),xlabel='Mean land anomaly change, 2071–2100 relative to 1985–2014 (PgC yr$^{-1}$)')
    ax.legend([marker(BLUE),marker(RED),marker(GREY,hollow=True)],['SSP2-4.5 · observed coefficients','SSP5-8.5 · observed coefficients','Model coefficients'],loc='upper center',bbox_to_anchor=(.41,-.11),ncol=3,fontsize=6.0)
    save(fig,'sfig7_future')

if __name__=='__main__':
    G=rf.J('repay_global.json')
    E=av.J('asym_esm.json')
    baselines(rf.J('repay_figdata.json'),G)
    sensitivity(original.load_b5())
    regions(rf.J('repay_products.json')['products'],rf.J('repay_own2025.json')['configs']['all'])
    biomass(rf.J('repay_biomass.json'))
    models(E,G,rf.J('repay_slope_ci.json'))
    climate(E)
    future(av.J('asym_future.json'))
