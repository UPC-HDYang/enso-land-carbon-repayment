"""Shared figure style of the ENSO-carbon manuscripts (2026-11-19), after the figures of Lin et al. (2026, Science, 'Accelerated
Himalayan river meandering and dynamics due to climate change'): saturated red and blue with light and dark shades (here El Nino,
loss and warm in red; La Nina, uptake and cool in blue), black-edged markers, boxed axes, framed legends, grey uncertainty bands,
annotation text in the colour of its series, raincloud and dot plots instead of bar charts, and black-framed maps with grey
shaded-relief land on white water. Nature conventions are kept: 180 mm (double column) or 88 mm width, Arial 5.5-7 pt, bold
lowercase panel letters and no titles inside the figures (they are in the legends).

save() writes PNG at 300 dpi (embedded in the documents), PNG at 1,200 dpi (hires/, for submission) and vector PDF with editable
text. Usage: import sci_style as ss; ss.apply()"""
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
DATA = HERE/'data'
MM = 1/25.4
W2, W1 = 180*MM, 88*MM

# palette (sampled from the Lin et al. figures and extended with shades of the same hues)
RED, RED_L, RED_D = '#E3261E', '#F99B92', '#8E0F0F'
BLUE, BLUE_L, BLUE_D = '#1E78E0', '#8CC4F8', '#0F3F86'
ORANGE, GOLD, TEAL, PURPLE, SKY, PINK = '#F07F1A', '#E8A317', '#16A089', '#7B54B5', '#5DADE2', '#D9468F'
INK, GREY, LGREY, PALE = '#1A1A1A', '#8C8C8C', '#D4D4D4', '#F2F2F2'
EVENT = {'1972': '#B5B5B5', '1982': '#C8C8C8', '1987': '#F2B134', '1991': '#C8C8C8', '1997': ORANGE, '2009': '#9A9A9A',
         '2015': RED, '2023': RED_D}                            # warm gradient by time; grey: loss not clear or volcanic
EVENT_BG = {'1972': '#EDEDED', '1982': '#EDEDED', '1987': '#FCEACB', '1991': '#EDEDED', '1997': '#FCDDC4', '2009': '#EDEDED',
            '2015': '#FBD3CF', '2023': '#EFC6C6'}               # light versions for time shading
PRODUCT = {'CAMS_surface': BLUE, 'CAMS_satellite': SKY, 'Jena_r57_v2025': TEAL, 'CT2026': PURPLE, 'CT2026_grid': PURPLE,
           'MIP_LNLGOGIS_EnsMean': GOLD, 'this_project_2015_2020': INK, 'own': INK}
FS = 6.4

RC = {'font.family': 'Arial', 'font.size': FS, 'axes.labelsize': 6.8, 'axes.titlesize': FS, 'xtick.labelsize': 6.2,
      'ytick.labelsize': 6.2, 'legend.fontsize': 6.0, 'legend.title_fontsize': 6.0,
      'axes.linewidth': .6, 'axes.edgecolor': INK, 'axes.labelcolor': INK, 'text.color': INK, 'axes.labelpad': 2.5,
      'axes.spines.top': True, 'axes.spines.right': True,            # boxed axes, as in Lin et al.
      'xtick.color': INK, 'ytick.color': INK, 'xtick.direction': 'out', 'ytick.direction': 'out',
      'xtick.major.size': 2.5, 'ytick.major.size': 2.5, 'xtick.minor.size': 1.4, 'ytick.minor.size': 1.4,
      'xtick.major.width': .6, 'ytick.major.width': .6, 'xtick.minor.width': .45, 'ytick.minor.width': .45,
      'xtick.major.pad': 1.8, 'ytick.major.pad': 1.8,
      'legend.frameon': True, 'legend.framealpha': 1.0, 'legend.edgecolor': INK, 'legend.fancybox': False,
      'legend.borderpad': .45, 'legend.handlelength': 1.4, 'legend.handletextpad': .45, 'legend.labelspacing': .3,
      'legend.borderaxespad': .5, 'legend.columnspacing': 1.0,
      'lines.linewidth': 1.0, 'lines.markersize': 3.6, 'lines.markeredgewidth': .5, 'patch.linewidth': .5,
      'scatter.edgecolors': INK, 'hatch.linewidth': .5, 'grid.color': '#E3E3E3', 'grid.linewidth': .45,
      'axes.titleweight': 'normal', 'axes.titlelocation': 'left', 'axes.titlepad': 3, 'axes.unicode_minus': True,
      'mathtext.fontset': 'custom', 'mathtext.rm': 'Arial', 'mathtext.it': 'Arial:italic', 'mathtext.bf': 'Arial:bold',
      'mathtext.default': 'regular', 'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none',
      'savefig.facecolor': 'white', 'figure.facecolor': 'white', 'figure.dpi': 110, 'savefig.dpi': 300}


def apply():
    plt.rcParams.update(RC)


def letter(ax, s, x=-0.09, y=1.03, fig=None):
    """bold lowercase panel letter (8 pt) at the top left of the axes (axes fraction)"""
    ax.text(x, y, s, transform=ax.transAxes, fontsize=8, fontweight='bold', va='bottom', ha='left', color='k')


def legend(ax, *args, box='frame', **kw):
    """framed legend (thin black frame, white fill) or a pale grey box without frame (box='grey'), or none ('none')"""
    lg = ax.legend(*args, **kw)
    fr = lg.get_frame()
    if box == 'grey':
        fr.set_facecolor(PALE)
        fr.set_edgecolor(PALE)
    elif box == 'none':
        lg.set_frame_on(False)
    else:
        fr.set_linewidth(.5)
        fr.set_edgecolor(INK)
    return lg


def halo(color='white', w=1.6, alpha=.9):
    import matplotlib.patheffects as pe
    return [pe.withStroke(linewidth=w, foreground=color, alpha=alpha)]


def rich_text(ax, x, y, parts, transform=None, fontsize=None, va='baseline', zorder=10, dy=0.0):
    """differently coloured or styled text parts, left-aligned at (x, y); parts = [(text, dict(color=..., ...)), ...]"""
    from matplotlib.transforms import offset_copy
    fig = ax.figure
    trans = transform or ax.transData
    dpi0 = fig.dpi
    fig.set_dpi(1200)                                  # measure widths at the output resolution
    r = fig.canvas.get_renderer()
    dx, out = 0.0, []
    for s, kw in parts:
        t = ax.text(x, y, s, transform=offset_copy(trans, fig=fig, x=dx, y=dy, units='points'), fontsize=fontsize or FS, va=va,
                    ha='left', zorder=zorder, **kw)
        dx += t.get_window_extent(renderer=r).width/fig.dpi*72+.3
        out.append(t)
    fig.set_dpi(dpi0)
    return out


def raincloud(ax, values, x, color, light=None, width=.32, dots=True, seed=0, zorder=3, horizontal=False):
    """raincloud at position x: half violin (Gaussian kernel density) to the right, jittered dots to the left, and the median
    (dot) with the interquartile range (thick bar) and the full range (thin line) in the middle; the values are not changed"""
    from scipy.stats import gaussian_kde
    v = np.asarray([u for u in values if u is not None and np.isfinite(u)], float)
    if v.size == 0:
        return
    light = light or color
    q1, md, q3 = np.percentile(v, [25, 50, 75])
    if v.size >= 3 and np.ptp(v) > 0:
        kde = gaussian_kde(v)
        grid = np.linspace(v.min()-.25*np.ptp(v), v.max()+.25*np.ptp(v), 200)
        dens = kde(grid)
        dens = dens/dens.max()*width
        if horizontal:
            ax.fill_between(grid, x, x+dens, color=light, alpha=.85, lw=0, zorder=zorder)
        else:
            ax.fill_betweenx(grid, x, x+dens, color=light, alpha=.85, lw=0, zorder=zorder)
    if dots:
        jit = np.random.default_rng(seed).uniform(-.75, -.25, v.size)*width*.6
        if horizontal:
            ax.scatter(v, x+jit, s=7, color=color, edgecolors='white', linewidths=.3, zorder=zorder+1)
        else:
            ax.scatter(x+jit, v, s=7, color=color, edgecolors='white', linewidths=.3, zorder=zorder+1)
    seg = (lambda a, b, **k: ax.plot([a, b], [x, x], **k)) if horizontal else (lambda a, b, **k: ax.plot([x, x], [a, b], **k))
    seg(v.min(), v.max(), color=INK, lw=.6, zorder=zorder+2, solid_capstyle='butt')
    seg(q1, q3, color=INK, lw=2.2, zorder=zorder+2, solid_capstyle='butt')
    if horizontal:
        ax.plot(md, x, 'o', ms=3.2, mfc='white', mec=INK, mew=.6, zorder=zorder+3)
    else:
        ax.plot(x, md, 'o', ms=3.2, mfc='white', mec=INK, mew=.6, zorder=zorder+3)


def lollipop(ax, x, y, color, base=0.0, ms=3.2, lw=.8, mfc=None, ls='-', zorder=3, horizontal=False):
    """stem from base to y with a black-edged dot (used instead of bars)"""
    if horizontal:
        ax.plot([base, y], [x, x], color=color, lw=lw, ls=ls, zorder=zorder, solid_capstyle='butt')
        ax.plot(y, x, 'o', ms=ms, mfc=mfc or color, mec=INK, mew=.5, zorder=zorder+1)
    else:
        ax.plot([x, x], [base, y], color=color, lw=lw, ls=ls, zorder=zorder, solid_capstyle='butt')
        ax.plot(x, y, 'o', ms=ms, mfc=mfc or color, mec=INK, mew=.5, zorder=zorder+1)


def relief(ax, extent, lo=.42, hi=.86, frame=1.0):
    """black-framed Plate Carree map: grey shaded-relief land (Natural Earth 1:50m) on white water, extent = (lon0, lon1, lat0, lat1)
    within 60S-75N; equal aspect, degrees on both axes"""
    from PIL import Image
    Image.MAX_IMAGE_PIXELS = None
    raw = np.asarray(Image.open(DATA/'ne_gray_50m_sr_w_75N_60S.png'))
    ny, nx = raw.shape
    x0, x1, y0, y1 = extent
    c0, c1 = int(np.floor((x0+180)/360*nx)), int(np.ceil((x1+180)/360*nx))
    r0, r1 = int(np.floor((75-y1)/135*ny)), int(np.ceil((75-y0)/135*ny))
    sub = raw[max(r0, 0):min(r1, ny), max(c0, 0):min(c1, nx)]
    water = sub == 106
    img = sub.astype(float)
    a, b = np.percentile(raw[raw != 106][::50], [1, 99.5])
    g = lo+(hi-lo)*np.clip((img-a)/(b-a), 0, 1)
    rgb = np.dstack([g, g, g*1.01]).clip(0, 1)
    rgb[water] = 1.0
    ext = (-180+max(c0, 0)*360/nx, -180+min(c1, nx)*360/nx, 75-min(r1, ny)*135/ny, 75-max(r0, 0)*135/ny)
    ax.imshow(rgb, extent=ext, origin='upper', interpolation='antialiased', zorder=0)
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_aspect('equal')
    for s in ax.spines.values():
        s.set_visible(True)
        s.set_linewidth(frame)
        s.set_edgecolor('#111111')
    return ax


def lon_lat_ticks(ax, xs, ys, fs=5.6):
    ax.set_xticks(xs)
    ax.set_xticklabels([('%d° W' % -x if x < 0 else ('%d° E' % x if x > 0 else '0°')) for x in xs], fontsize=fs)
    ax.set_yticks(ys)
    ax.set_yticklabels([('%d° S' % -y if y < 0 else ('%d° N' % y if y > 0 else '0°')) for y in ys], fontsize=fs)


def save(fig, png, hires=True, dpi_hi=1200):
    """PNG 300 dpi (documents), PNG dpi_hi in hires/ (submission) and vector PDF next to the PNG; deterministic metadata"""
    png = Path(png)
    png.parent.mkdir(parents=True, exist_ok=True)
    kw = dict(bbox_inches='tight', pad_inches=.03, facecolor='white')
    fig.savefig(png, dpi=300, metadata={'Software': None}, **kw)
    fig.savefig(png.with_suffix('.pdf'), metadata={'Creator': None, 'Producer': None, 'CreationDate': None}, **kw)
    if hires:
        (png.parent/'hires').mkdir(exist_ok=True)
        fig.savefig(png.parent/'hires'/png.name, dpi=dpi_hi, metadata={'Software': None}, **kw)
    plt.close(fig)
