#!/usr/bin/env python3
"""R1 regional land-flux anomalies of several inversions and H1 (RESEARCH_DESIGN_20261105.md 3.2 and 4; ADDENDUM_1 C; ADDENDUM_2 A).

Products: CAMS surface (latest, 1979-2025), CAMS satellite (latest, 2015-2025), Jena CarboScope r57NnbetEXToc v2025 (1957-2024), OCO-2 v10
MIP LNLGOGIS ensemble mean (2015-2020; single models descriptive), plus the stored CarbonTracker CT2026 result (analysis/
r1_regional_ct2026.json) and this project's 2015-2020 joint updates (annual, sign only). Gridded land fluxes are summed per cell
(PgC per month), remapped conservatively to the GEOS-Chem 4x5 grid (overlap fractions in sin(latitude) and longitude) and split over the
11 TransCom land regions with fullyear_2018/transcom_land_weights_4x5.nc. Anomaly: minus the calendar-month mean of the product's months in
2001-2024 (MIP: 2015-2020), minus a linear trend fitted on ENSO-neutral months (|ONI| < 0.5) of the same period. Event window Jul y0 -
Jun y0+1 (and Jan-Dec y0+1, descriptive), y0 = 2009, 2015, 2023. H1: per event, the share of available products with a positive
tropical-land anomaly (SA tropical, N Africa, S Africa, Trop Asia) >= 0.8 and at least 3 products -> consistent.
Output analysis/r1_regional_products.json. Usage: python3 -B r1_regional_products.py
"""
import datetime as dt
import json
import os
import shutil
import sys
import tarfile
import tempfile
import zipfile
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import enso_io as io  # noqa: E402

sys.path.insert(0, str(io.ROOT/'external/gcb2d/science_restart_20260929/main_line/holdout_201808'))
from ncreader import NC  # noqa: E402

OUT = io.ROOT/'analysis/r1_regional_products.json'
ML = (io.ROOT/'external/gcb2d/science_restart_20260929/main_line')
WEIGHTS = io.ROOT/'fetch/cmip6_ref/transcom_land_weights_4x5.nc'
JENA = (io.ROOT/'external/gcb2d/data/validation/jena_carboscope/r57NnbetEXToc_v2025.flux.nc')
NI = ML/'multiyear_2015_2020/oco_noind'
REGIONS = ['NA_boreal', 'NA_temperate', 'SA_tropical', 'SA_temperate', 'N_Africa', 'S_Africa', 'Eurasia_boreal', 'Eurasia_temperate',
           'Trop_Asia', 'Australia', 'Europe']
TROP = [2, 4, 5, 8]
EVENTS = [2009, 2015, 2023]
LAT45 = np.concatenate([[-90.], -88.+4.*np.arange(45), [90.]])
LON45 = -182.5+5.*np.arange(73)


def overlap(src, dst, period=None):
    """M[i, j] = fraction of source interval i inside target interval j (edges ascending)."""
    M = np.zeros((len(src)-1, len(dst)-1))
    shifts = (0.,) if period is None else (-period, 0., period)
    for i in range(len(src)-1):
        for j in range(len(dst)-1):
            M[i, j] = sum(max(0., min(src[i+1], dst[j+1]+s)-max(src[i], dst[j]+s)) for s in shifts)/(src[i+1]-src[i])
    assert np.allclose(M.sum(axis=1), 1.0, atol=1e-9)
    return M


class Remap:
    """Cell totals on a regular lat-lon grid (given by edges, ascending) -> TransCom region totals via the 4x5 grid."""
    def __init__(self, lat_edges, lon_edges):
        self.LY = overlap(np.sin(np.radians(lat_edges)), np.sin(np.radians(LAT45)))
        self.LX = overlap(lon_edges, LON45, 360.)
        with NC(WEIGHTS) as f:
            self.W = np.array([np.asarray(f.read('R%02d' % k), float)[0] for k in range(1, 12)])   # (11, 46, 72)
            lat = np.asarray(f.read('lat'), float)
        assert lat[0] < lat[-1], 'weights expected south to north'
        self.has = self.W.sum(axis=0) > 0

    def regions(self, cell_totals):
        t45 = np.einsum('ja,...ji,ib->...ab', self.LY, cell_totals, self.LX, optimize=True)
        reg = np.einsum('...ab,rab->...r', t45, self.W, optimize=True)
        lost = np.where(self.has, 0., t45).sum(axis=(-2, -1))
        return reg, lost, t45.sum(axis=(-2, -1))


def edges_from_centers(c):
    c = np.asarray(c, float)
    d = np.diff(c).mean()
    return np.concatenate([[c[0]-d/2], (c[:-1]+c[1:])/2, [c[-1]+d/2]])


def oriented(lat, lon, arr):
    """Return ascending lat/lon centers and the array reordered on its last two axes."""
    lat, lon = np.asarray(lat, float), np.asarray(lon, float)
    if lat[0] > lat[-1]:
        lat, arr = lat[::-1], arr[..., ::-1, :]
    lon = np.where(lon >= 180., lon-360., lon)
    o = np.argsort(lon)
    return lat, lon[o], arr[..., o]


def cams(obs, y0, y1):
    out, months = [], []
    rm = None
    tmp = tempfile.mkdtemp(prefix='cams_', dir='/tmp')
    try:
        for y in range(y0, y1+1):
            z = io.path('cams_inversion', 'cams_co2_surface_flux_monthly_%s_latest_%d.zip' % (obs, y))
            with zipfile.ZipFile(z) as zf:
                names = sorted(n for n in zf.namelist() if n.endswith('.nc'))
                assert len(names) == 12 or (y == y1 and len(names) >= 1), (z, names)   # the last year may be partial
                for n in names:
                    p = zf.extract(n, tmp)
                    with NC(p) as f:
                        flux = np.asarray(f.read('flux_apos_bio'), float)    # kgC m-2 month-1
                        area = np.asarray(f.read('area'), float)
                        lat, lon = f.read('latitude'), f.read('longitude')
                    os.remove(p)
                    lat_, lon_, tot = oriented(lat, lon, flux*area*1e-12)      # PgC per cell and month
                    if rm is None:
                        rm = Remap(np.clip(edges_from_centers(lat_), -90, 90), edges_from_centers(lon_))
                    out.append(tot)
                    months.append((y, int(n[-5:-3])))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    reg, lost, glob = rm.regions(np.array(out))
    return months, reg, {'unassigned_PgC_per_month_mean': float(lost.mean()), 'global_land_PgC_per_month_mean': float(glob.mean())}


def jena():
    with NC(JENA) as f:
        lat_b, lon_b = np.asarray(f.read('lat_bounds'), float), np.asarray(f.read('lon_bounds'), float)
        t = np.asarray(f.read('mtime'), float)
        y1, y2 = np.asarray(f.read('myear1'), float), np.asarray(f.read('myear2'), float)
        flux = np.asarray(f.read('co2flux_land'), np.float32)     # PgC/yr per cell, daily output
    io.USED[str(JENA)] = io.sha(JENA)
    lat_e = np.concatenate([lat_b[:, 0], lat_b[-1:, 1]])
    lon_e = np.concatenate([lon_b[:, 0], lon_b[-1:, 1]])
    if lat_e[0] > lat_e[-1]:
        lat_e, flux = lat_e[::-1], flux[:, ::-1, :]
    rm = Remap(lat_e, lon_e)
    dates = [dt.datetime(2000, 1, 1)+dt.timedelta(seconds=s) for s in t]
    key = np.array([d.year*12+d.month-1 for d in dates])
    assert np.all(y2 == y1)                                       # daily snapshot outputs (no averaging interval)
    dur = np.array([1./(366. if d.year % 4 == 0 and (d.year % 100 or d.year % 400 == 0) else 365.) for d in dates], np.float32)  # years per day
    months, tots = [], []
    for k in np.unique(key):
        idx = np.where(key == k)[0]
        months.append((int(k//12), int(k % 12+1)))
        tots.append(np.tensordot(dur[idx], flux[idx], axes=(0, 0)))
    reg, lost, glob = rm.regions(np.array(tots, float))
    return months, reg, {'unassigned_PgC_per_month_mean': float(lost.mean()), 'global_land_PgC_per_month_mean': float(glob.mean())}


def mip(member):
    tar = io.path('oco2_v10mip', 'OCO-2-v10MIP.gridded_fluxes.LNLGOGIS.tar.gz')
    tmp = tempfile.mkdtemp(prefix='mip_', dir='/tmp')
    try:
        with tarfile.open(tar) as tf:
            tf.extract('%s_gridded_fluxes_LNLGOGIS.nc4' % member, tmp)
        p = os.path.join(tmp, '%s_gridded_fluxes_LNLGOGIS.nc4' % member)
        with NC(p) as f:
            land = np.asarray(f.read('land'), float)                   # gC m-2 yr-1
            try:
                sd = np.asarray(f.read('start_date'), float)
            except RuntimeError:                                       # LoFI has no start_date; all MIP files are 2015-01..2020-12
                assert land.shape[0] == 72, (member, land.shape)
                sd = np.array([[2015+i//12, i % 12+1, 1] for i in range(72)], float)
            lat, lon = f.read('latitude'), f.read('longitude')
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    lat_, lon_, land = oriented(lat, lon, land)
    le, oe = np.clip(edges_from_centers(lat_), -90, 90), edges_from_centers(lon_)
    area = 6371.0e3**2*np.outer(np.diff(np.sin(np.radians(le))), np.radians(np.diff(oe)))   # m2 per cell
    months = [(int(a), int(b)) for a, b, c in sd]
    days = np.array([(dt.date(y+(m == 12), m % 12+1, 1)-dt.date(y, m, 1)).days for y, m in months], float)
    tot = np.nan_to_num(land)*area[None]*1e-15*(days/365.25)[:, None, None]   # PgC per cell and month
    rm = Remap(le, oe)
    reg, lost, glob = rm.regions(tot)
    return months, reg, {'unassigned_PgC_per_month_mean': float(lost.mean()), 'global_land_PgC_per_month_mean': float(glob.mean())}


def anomalies(months, reg, base_years):
    oni = io.oni()
    months = list(months)
    base = np.array([base_years[0] <= y <= base_years[1] for y, m in months])
    clim = np.array([reg[[i for i in range(len(months)) if base[i] and months[i][1] == m]].mean(axis=0) for m in range(1, 13)])
    a = reg-clim[[m-1 for y, m in months]]
    neutral = np.array([base[i] and abs(oni.get(months[i], 9.)) < 0.5 for i in range(len(months))])
    tt = np.arange(len(months), dtype=float)
    tr = np.array([np.polyval(np.polyfit(tt[neutral], a[neutral, r], 1), tt) for r in range(a.shape[1])]).T
    a = a-tr
    ev = {}
    for y0 in EVENTS:
        win = {'event_Jul_y0_Jun_y1': [i for i, (y, m) in enumerate(months) if (y == y0 and m >= 7) or (y == y0+1 and m <= 6)],
               'lag_Jan_Dec_y1': [i for i, (y, m) in enumerate(months) if y == y0+1]}
        if len(win['event_Jul_y0_Jun_y1']) < 12:
            continue
        ev[str(y0)] = {w: {'regions': dict(zip(REGIONS, a[idx].sum(axis=0).tolist())), 'tropical_land': float(a[idx][:, TROP].sum()),
                           'global_land': float(a[idx].sum()), 'n_months': len(idx)} for w, idx in win.items() if len(idx) == 12}
    return ev, int(neutral.sum())


def own_inversion():
    vals = {}
    for y in range(2015, 2021):
        p = NI/('y%d_orig.json' % y)
        d = json.loads(p.read_text())
        io.USED[str(p)] = io.sha(p)
        assert d['regions'] == REGIONS, d['regions']
        vals[y] = np.array(d['configs']['all']['B0']['annual_absolute_PgC_yr'])
    an = np.mean([vals[2015], vals[2016]], axis=0)-np.mean([vals[2017], vals[2018], vals[2020]], axis=0)
    return {'2015': {'annual_mean_2015_2016_minus_2017_2018_2020': {'regions': dict(zip(REGIONS, an.tolist())),
                                                                    'tropical_land': float(an[TROP].sum()), 'global_land': float(an.sum())}}}


def main():
    io.check_docs()
    assert not OUT.exists(), OUT
    res = {'design_sha256': io.DESIGN_SHA, 'addendum1_sha256': io.ADD1_SHA, 'addendum2_sha256': io.ADD2_SHA,
           'script_sha256': io.sha(Path(__file__).resolve()), 'products': {}}
    ct = json.loads((io.ROOT/'analysis/r1_regional_ct2026.json').read_text())
    io.USED[str(io.ROOT/'analysis/r1_regional_ct2026.json')] = io.sha(io.ROOT/'analysis/r1_regional_ct2026.json')
    names = ct['regions'][:11]
    res['products']['CT2026'] = {y0: {w: {'tropical_land': e['tropical_land_net'], 'global_land': e['global_land_net'],
                                          'regions': dict(zip(REGIONS, [e['land_net'][n] for n in names]))} for w, e in ev.items()}
                                 for y0, ev in ct['events'].items()}
    for name, fn, base in (('CAMS_surface', lambda: cams('surface', 1979, 2025), (2001, 2024)),
                           ('CAMS_satellite', lambda: cams('satellite', 2015, 2025), (2015, 2024)),
                           ('Jena_r57_v2025', jena, (2001, 2024)),
                           ('MIP_LNLGOGIS_EnsMean', lambda: mip('EnsMean'), (2015, 2020))):
        months, reg, diag = fn()
        ev, nn = anomalies(months, reg, base)
        res['products'][name] = ev
        res.setdefault('diagnostics', {})[name] = dict(diag, first_month='%d-%02d' % months[0], last_month='%d-%02d' % months[-1],
                                                       n_neutral_months=nn, base_years=base)
        print(name, {y0: round(e['event_Jul_y0_Jun_y1']['tropical_land'], 2) for y0, e in ev.items()}, flush=True)
    res['products']['this_project_2015_2020'] = own_inversion()
    members = ['Ames', 'Baker', 'CAMS', 'CMS-Flux', 'COLA', 'CSU', 'CT', 'JHU', 'LoFI', 'NIES', 'OU', 'TM5-4DVAR', 'UT', 'WOMBAT']
    res['mip_members_descriptive'] = {}
    for m in members:
        months, reg, diag = mip(m)
        ev, _ = anomalies(months, reg, (2015, 2020))
        res['mip_members_descriptive'][m] = ev.get('2015')
    h1 = {}
    for y0 in map(str, EVENTS):
        signs = {}
        for name, ev in res['products'].items():
            if y0 in ev:
                e = ev[y0]
                v = e['event_Jul_y0_Jun_y1']['tropical_land'] if 'event_Jul_y0_Jun_y1' in e else \
                    e['annual_mean_2015_2016_minus_2017_2018_2020']['tropical_land']
                signs[name] = v
        n, pos = len(signs), sum(1 for v in signs.values() if v > 0)
        h1[y0] = {'tropical_land_by_product': signs, 'n_products': n, 'n_positive': pos,
                  'H1': 'consistent' if n >= 3 and pos/n >= 0.8 else 'not_consistent'}
    res['H1'] = h1
    res['inputs_sha256'] = io.USED
    OUT.write_text(json.dumps(res, indent=1))
    print(json.dumps({y0: {k: (round(v, 2) if isinstance(v, float) else v) for k, v in d['tropical_land_by_product'].items()} | {'H1': d['H1']}
                      for y0, d in h1.items()}, indent=1))


if __name__ == '__main__':
    main()
