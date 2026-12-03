#!/usr/bin/env python3
"""R3 step 1: Equatorial-Asia fire carbon by class and drought (RESEARCH_DESIGN_20261105.md 3.4; ADDENDUM_4), read-only.

EQAS = GFED basis region 13 (GFED5.1 ecosystem file, 0.25 deg). Totals: GFED5.1 regional table. Classes peat (C_15), deforestation
(C_16), tropical forest (C_12): GFED5.1 ecosystem partitioning 2002-2022, GFED5.1NRT monthly ecosystem files 2023-2025 (units checked
against the table, < 5 %), GFED5.1NRT daily ecosystem files 2026-01-01..2026-11-03 (lower bound of the year). Drought: GPCP v2.3,
EQAS-area-fraction x cos(lat) weighted Jul-Oct precipitation deficit vs 1991-2020 (mm over 123 days, positive = drier). Normalised
fire = total / deficit (deficit > 0 only); pre-policy (1997, 2006, 2015) vs post-policy (2019, 2023, 2026) means; upper bound of the
policy effect = 1 - post/pre (confounded, not causal). Conversions: remaining 1.5 C budget from 2026 (170 GtCO2 GCB2025, 130 GtCO2
IGCC 2025), Indonesia 2024 fossil CO2 (GCB2025 national table). Output analysis/r3_fire_peat.json. Usage: python3 -B r3_fire_peat.py
"""
import ctypes as ct
import datetime as dt
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import enso_io as io  # noqa: E402

sys.path.insert(0, str(io.ROOT/'external/gcb2d/science_restart_20260929/main_line/holdout_201808'))
import ncreader  # noqa: E402
from ncreader import NC  # noqa: E402

OUT = io.ROOT/'analysis/r3_fire_peat.json'
ADD4_SHA = '34694f9418c46c081b2922beeb51a33f588e24078bcd4cf65c6953cc47b0da5d'
EQAS = 13
CLASSES = {'peat': ('C_15_Peat', 14), 'deforestation': ('C_16_Deforestation', 15), 'tropical_forest': ('C_12_Tropical forest', 11)}
PRE, POST = (1997, 2006, 2015), (2019, 2023, 2026)
BUDGET_GTCO2 = {'GCB2025': 170., 'IGCC2025': 130.}
LIB = ncreader._lib


def group_var(path, group, var):
    ncid, gid, vid, nd = ct.c_int(), ct.c_int(), ct.c_int(), ct.c_int()
    assert LIB.nc_open(str(path).encode(), 0, ct.byref(ncid)) == 0, path
    try:
        assert LIB.nc_inq_grp_ncid(ncid, group.encode(), ct.byref(gid)) == 0, group
        assert LIB.nc_inq_varid(gid, var.encode(), ct.byref(vid)) == 0, var
        LIB.nc_inq_varndims(gid, vid, ct.byref(nd))
        dims = (ct.c_int*nd.value)()
        LIB.nc_inq_vardimid(gid, vid, dims)
        shape = []
        for d in dims:
            n = ct.c_size_t()
            LIB.nc_inq_dimlen(gid, d, ct.byref(n))
            shape.append(n.value)
        a = np.empty(shape, np.float32)
        assert LIB.nc_get_var_float(gid, vid, a.ctypes.data_as(ct.POINTER(ct.c_float))) == 0
        return a
    finally:
        LIB.nc_close(ncid)


def table():
    t = open(io.path('gfed5_tables', 'GFED5.1_C.txt')).read().splitlines()
    i = next(k for k, l in enumerate(t) if l.startswith('Year'))
    hdr = t[i].split()
    out = {}
    for l in t[i+1:]:
        f = l.split()
        if not f or not f[0].isdigit():
            break
        out[int(f[0])] = dict(zip(hdr[1:], map(float, f[1:])))
    return out


def main():
    io.check_docs()
    assert io.sha(io.DOCS/'ADDENDUM_4_R3_FIRE_PEAT_20261106.md') == ADD4_SHA
    assert not OUT.exists(), OUT
    eco15 = io.path('gfed5.1_ecosystem', 'GFED5.1_ecosystem_2015.nc')
    with NC(eco15) as f:
        reg = np.asarray(f.read('basis_regions'), float)
        lat0, lon0 = np.asarray(f.read('lat'), float), np.asarray(f.read('lon'), float)
    mask = reg == EQAS
    tab = table()
    res = {'design_sha256': io.DESIGN_SHA, 'addendum4_sha256': ADD4_SHA, 'script_sha256': io.sha(Path(__file__).resolve()),
           'eqas_cells_0.25deg': int(mask.sum()), 'years': {}}
    for y in range(2002, 2023):
        p = io.path('gfed5.1_ecosystem', 'GFED5.1_ecosystem_%d.nc' % y)
        with NC(p) as f:
            tot = np.nansum(np.asarray(f.read('carbon_emissions'), float)[:, mask])/1e12
        cls = {k: float(np.nansum(group_var(p, 'carbon_emissions_partitioning', v)[:, mask])/1e12) for k, (v, _) in CLASSES.items()}
        res['years'][y] = dict(total_TgC_grid=float(tot), total_TgC_table=tab[y]['EQAS'], source='GFED5.1 ecosystem', **cls)
    for y in (2023, 2024, 2025):
        acc = np.zeros(16)
        for m in range(1, 13):
            with NC(io.path('gfed5.1nrt_monthly_eco_cmb', 'GFED5NRTeco_CMB_%d-%02d.nc' % (y, m))) as f:
                em = np.asarray(f.read('EM'), float)[0]                # (lct, lat, lon)
                la = np.asarray(f.read('lat'), float)
            assert np.allclose(la, lat0), 'NRT grid differs from the ecosystem grid'
            acc += np.nansum(em[:, mask], axis=1)/1e12
        res['years'][y] = dict(total_TgC_grid=float(acc.sum()), total_TgC_table=tab[y]['EQAS'], source='GFED5.1NRT monthly CMB',
                               **{k: float(acc[i]) for k, (_, i) in CLASSES.items()})
    unit_check = {y: res['years'][y]['total_TgC_grid']/res['years'][y]['total_TgC_table']-1 for y in (2023, 2024, 2025)}
    res['nrt_unit_check_rel'] = unit_check
    assert all(abs(v) < 0.05 for v in unit_check.values()), unit_check
    acc, acc_sep28, last, missing = np.zeros(16), np.zeros(16), None, []
    d = dt.date(2026, 1, 1)
    while d <= dt.date(2026, 11, 3):
        try:
            pth = io.path('gfed5.1nrt_2026_daily', 'GFED5NRTeco_CMB_%s.nc' % d.isoformat())
        except KeyError:                    # day not published on the GFED server (counted as missing, total stays a lower bound)
            missing.append(d.isoformat())
            d += dt.timedelta(days=1)
            continue
        with NC(pth) as f:
            em = np.asarray(f.read('EM'), float)[:, 0]
        s = np.nansum(em[:, mask], axis=1)/1e12
        acc += s
        if d <= dt.date(2026, 9, 28):
            acc_sep28 += s
        last = d
        d += dt.timedelta(days=1)
    res['years'][2026] = dict(total_TgC_grid=float(acc.sum()), total_TgC_table_to_sep28=tab[2026]['EQAS'],
                              total_TgC_grid_to_sep28=float(acc_sep28.sum()), last_day=last.isoformat(), missing_days=missing,
                              source='GFED5.1NRT daily CMB, 1 Jan - 3 Nov (lower bound)', **{k: float(acc[i]) for k, (_, i) in CLASSES.items()})
    res['years'][1997] = dict(total_TgC_table=tab[1997]['EQAS'], source='GFED5.1 table (no class split)')
    for y in (1998, 1999, 2000, 2001):
        res['years'][y] = dict(total_TgC_table=tab[y]['EQAS'], source='GFED5.1 table (no class split)')
    # drought: GPCP
    p = io.path('gpcp_v23', 'precip.mon.mean.nc')
    with NC(p) as f:
        pr = np.asarray(f.read('precip'), float)
        glat, glon = np.asarray(f.read('lat'), float), np.asarray(f.read('lon'), float)
        tt = np.asarray(f.read('time'), float)
        tunits = f.attr('units', 'time')
    base = dt.datetime.strptime(tunits.split('since')[1].strip().split()[0], '%Y-%m-%d')   # e.g. 'days since 1800-1-1 00:00:00'
    months = [(base+dt.timedelta(days=v)) for v in tt] if 'day' in tunits else [(base+dt.timedelta(hours=v)) for v in tt]
    ym = [(m.year, m.month) for m in months]
    lon0p = np.where(lon0 < 0, lon0+360., lon0)
    frac = np.zeros((len(glat), len(glon)))
    for i, la in enumerate(glat):
        rows = np.abs(lat0-la) < 1.25
        for j, lo in enumerate(glon):
            cols = np.abs(((lon0p-lo+180.) % 360.)-180.) < 1.25
            sub = mask[np.ix_(rows, cols)]
            frac[i, j] = sub.mean() if sub.size else 0.
    w = frac*np.cos(np.radians(glat))[:, None]
    series = {k: float(np.nansum(pr[n]*w)/w.sum()) for n, k in enumerate(ym)}
    def jaso(y):
        v = [series.get((y, m)) for m in (7, 8, 9, 10)]
        return None if any(x is None for x in v) else float(np.mean(v))
    clim = np.mean([jaso(y) for y in range(1991, 2021)])
    deficit = {y: (clim-jaso(y))*123. for y in range(1979, 2027) if jaso(y) is not None}
    res['gpcp'] = {'eqas_weight_sum': float(w.sum()), 'jaso_clim_mm_per_day_1991_2020': float(clim),
                   'jaso_deficit_mm': deficit, 'last_month': '%d-%02d' % ym[-1]}
    fire = {y: (res['years'][y]['total_TgC_grid'] if y == 2026 else res['years'][y]['total_TgC_table']) for y in res['years']}
    norm = {y: fire[y]/deficit[y] for y in PRE+POST if y in deficit and deficit[y] > 0}
    pre = [norm[y] for y in PRE if y in norm]
    post = [norm[y] for y in POST if y in norm]
    res['normalised_TgC_per_mm'] = norm
    res['policy_comparison'] = {'pre_mean': float(np.mean(pre)) if pre else None, 'post_mean': float(np.mean(post)) if post else None,
                                'n_pre': len(pre), 'n_post': len(post),
                                'upper_bound_effect': float(1-np.mean(post)/np.mean(pre)) if pre and post else None}
    # conversions
    rows = io.xlsx_sheet(io.path('gcb2025', 'National_Fossil_Carbon_Emissions_2025_v1.0.xlsx'), 'Territorial Emissions')
    names = next(r for r in rows if r and r[0] is None and 'Indonesia' in [x for x in r if isinstance(x, str)])
    col = names.index('Indonesia')
    idn = {int(r[0]): r[col] for r in rows if r and isinstance(r[0], float) and isinstance(r[col], float)}
    peat26 = res['years'][2026]['peat']
    conv = {'indonesia_fossil_2024_MtC': idn[2024],
            'eqas_2026_total_vs_indonesia_fossil_2024': res['years'][2026]['total_TgC_grid']/idn[2024],
            'eqas_2015_total_vs_indonesia_fossil_2015': fire[2015]/idn[2015],
            'eqas_2026_peat_GtCO2': peat26*3.664/1000., 'eqas_2015_peat_GtCO2': res['years'][2015]['peat']*3.664/1000.,
            'eqas_2026_peat_share_of_budget': {k: peat26*3.664/1000./v for k, v in BUDGET_GTCO2.items()},
            'eqas_2015_peat_share_of_budget': {k: res['years'][2015]['peat']*3.664/1000./v for k, v in BUDGET_GTCO2.items()}}
    res['conversions'] = conv
    res['inputs_sha256'] = io.USED
    OUT.write_text(json.dumps(res, indent=1, default=float))
    for y in (2006, 2015, 2019, 2023, 2026):
        r = res['years'][y]
        print(y, {k: round(r[k], 1) for k in ('total_TgC_grid', 'peat', 'deforestation', 'tropical_forest')}, 'table', r.get('total_TgC_table', r.get('total_TgC_table_to_sep28')),
              'deficit_mm', round(deficit.get(y, float('nan')), 1))
    print('1997 total', fire[1997], 'deficit', round(deficit[1997], 1))
    print(json.dumps({'unit_check': unit_check, 'norm': {k: round(v, 3) for k, v in norm.items()}, 'policy': res['policy_comparison'],
                      'conv': conv, 'sep28_check': [res['years'][2026]['total_TgC_grid_to_sep28'], tab[2026]['EQAS']]}, indent=1, default=float))


if __name__ == '__main__':
    main()
