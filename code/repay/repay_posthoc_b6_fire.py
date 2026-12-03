#!/usr/bin/env python3
"""Direction B addendum 6, part 1 (with B6a): the slow/fast fire split of repay_fire.py with GFED4.1s instead of GFED5.1 (post hoc,
descriptive). GFED4.1s 0.25-degree monthly carbon emissions 1997-2025 (2017-2025 beta), classes from emissions/MM/partitioning/C_*:
slow = BORF + TEMF + DEFO + PEAT, fast = SAVA + AGRI; remapped with split_lib.Remap13 (the R1 remap with the EQAS split), summed over the
four tropical TransCom regions; climatology over the ENSO-neutral years of repay_fire.json; anomalies over July y0 - December y0+1.
Writes processed/repay/gfed41s_regional_monthly.npz (13 regions x total and 6 classes, PgC per month; read by r1_fire4_split.py) and
analysis/repay_posthoc_b6_fire.json. Usage (analysis workstation): python3 -B repay_posthoc_b6_fire.py
"""
import ctypes as ct
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import repay_lib as rl  # noqa: E402
io, rp = rl.io, rl.rp
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import r3_fire_peat as fp  # noqa: E402  (ctypes netCDF library)
import split_lib as sl  # noqa: E402
OUT = io.ROOT/'analysis/repay_posthoc_b6_fire.json'
NPZ = io.ROOT/'processed/repay/gfed41s_regional_monthly.npz'
DOCS = {'ADDENDUM_B6_REPAY_FIRE4_CLIMATE_20261121.md': '4107c5eec254e5e2315247fa055c9a9c708ae06da0d509753e70b0fc0178ac43',
        'ADDENDUM_B6a_14a_FIRE4_LOCAL_20261121.md': '59c4ac5d5293444e828d974b4c69b68de3dbf7077c043419e4353188180eafea',
        'ADDENDUM_B6b_14b_GFED41S_BETA_CLASSES_20261121.md': '4ef198ab2c24b68ac4edcae35bfd0d5ec99048ac82215bd79ae40a0fcb340758'}
CLASSES = ['SAVA', 'BORF', 'TEMF', 'DEFO', 'PEAT', 'AGRI']
GROUPS = {'slow': ['BORF', 'TEMF', 'DEFO', 'PEAT'], 'fast': ['SAVA', 'AGRI']}
YEARS = range(1997, 2026)
EV = (1997, 2009, 2015, 2023)
LIB = fp.LIB


def fname(y):
    return 'GFED4.1s_%d%s.hdf5' % (y, '_beta' if y >= 2017 else '')


class H5:
    """Minimal reader of float variables in (nested) groups through the netCDF library."""
    def __init__(self, path):
        self.ncid = ct.c_int()
        assert LIB.nc_open(str(path).encode(), 0, ct.byref(self.ncid)) == 0, path

    def var(self, group, name):
        gid, vid, nd = ct.c_int(), ct.c_int(), ct.c_int()
        if group:
            assert LIB.nc_inq_grp_full_ncid(self.ncid, group.encode(), ct.byref(gid)) == 0, group
        else:
            gid = self.ncid
        assert LIB.nc_inq_varid(gid, name.encode(), ct.byref(vid)) == 0, (group, name)
        LIB.nc_inq_varndims(gid, vid, ct.byref(nd))
        dims = (ct.c_int*nd.value)()
        LIB.nc_inq_vardimid(gid, vid, dims)
        shape = []
        for d in dims:
            n = ct.c_size_t()
            LIB.nc_inq_dimlen(gid, d, ct.byref(n))
            shape.append(n.value)
        a = np.empty(shape, np.float32)
        assert LIB.nc_get_var_float(gid, vid, a.ctypes.data_as(ct.POINTER(ct.c_float))) == 0, (group, name)
        return a

    def close(self):
        LIB.nc_close(self.ncid)


def read_year(y, area, lat0, lon0, ef=None):
    """Monthly cell totals (12, 7, lat, lon) in PgC: total and the 6 classes. Final years: C_* partitioning; beta years (ef given):
    C x DM_k EF_k / sum_j DM_j EF_j (addendum B6b). Also returns, per class, sum(C C_k area) and sum(DM DM_k area) of final years."""
    h = H5(io.path('gfed4.1s', fname(y)))
    out, num, den = [], np.zeros(6), np.zeros(6)
    try:
        lat, lon = h.var('', 'lat'), h.var('', 'lon')
        assert np.array_equal(lat, lat0) and np.array_equal(lon, lon0), y
        for m in range(1, 13):
            g = 'emissions/%02d' % m
            c = np.nan_to_num(h.var(g, 'C').astype(float))
            dmf = [np.nan_to_num(h.var(g+'/partitioning', 'DM_'+k).astype(float)) for k in CLASSES]
            if y <= 2016:
                cf = [np.nan_to_num(h.var(g+'/partitioning', 'C_'+k).astype(float)) for k in CLASSES]
                dm = np.nan_to_num(h.var(g, 'DM').astype(float))
                num += [np.sum(c*f*area) for f in cf]
                den += [np.sum(dm*f*area) for f in dmf]
            if ef is not None:
                w = np.array([f*e for f, e in zip(dmf, ef)])
                ws = w.sum(axis=0)
                cf = list(np.where(ws > 0, w/np.where(ws > 0, ws, 1.), 0.))
            ct_ = c*area*1e-15
            out.append(np.array([ct_]+[ct_*f for f in cf]))
    finally:
        h.close()
    return np.array(out), num, den


def regional_monthly():
    rm = sl.Remap13(np.arange(-90., 90.01, .25), np.arange(-180., 180.01, .25))
    h = H5(io.path('gfed4.1s', fname(2016)))
    lat0, lon0, area = h.var('', 'lat'), h.var('', 'lon'), h.var('ancill', 'grid_cell_area').astype(float)
    h.close()
    flip = lat0[0, 0] > lat0[-1, 0]
    assert abs(lon0[0, 0]+179.875) < 1e-3 and abs(lon0[0, -1]-179.875) < 1e-3, (lon0[0, 0], lon0[0, -1])
    reg_of = lambda x: rm.regions(x[:, :, ::-1, :] if flip else x)[0]  # noqa: E731  (south to north)
    months, rows, NUM, DEN = [], [], {}, {}
    for y in range(1997, 2017):
        cells, NUM[y], DEN[y] = read_year(y, area, lat0, lon0)
        rows += list(reg_of(cells))
        months += [(y, m) for m in range(1, 13)]
        print(y, flush=True)
    ef = np.sum([NUM[y] for y in NUM], axis=0)/np.sum([DEN[y] for y in DEN], axis=0)        # g C per kg DM, per class
    dev = {k: float(max(abs(NUM[y][i]/DEN[y][i]/ef[i]-1) for y in NUM if DEN[y][i] > 0)) for i, k in enumerate(CLASSES)}
    assert max(dev.values()) < .01, dev                                                       # addendum B6b item 3
    c16, _, _ = read_year(2016, area, lat0, lon0, ef=ef)                                      # item 4: both methods for 2016
    t_dm = reg_of(c16)[:, :, rl.TROP].sum(axis=2)
    t_c = np.array(rows[-12:])[:, :, rl.TROP].sum(axis=2)
    chk = float(np.max(np.abs(t_dm[:, 1:]-t_c[:, 1:]))/np.max(np.abs(t_c[:, 1:])))
    for y in range(2017, 2026):
        cells, _, _ = read_year(y, area, lat0, lon0, ef=ef)
        rows += list(reg_of(cells))
        months += [(y, m) for m in range(1, 13)]
        print(y, flush=True)
    return months, np.array(rows), {'EF_gC_per_kgDM': dict(zip(CLASSES, map(float, ef))), 'EF_max_rel_dev_between_years': dev,
                                    'check_2016_DM_EF_vs_C_partition_max_rel_diff_of_tropical_class_totals': chk}


def main():
    rl.check_docs()
    for n, s in DOCS.items():
        assert io.sha(io.DOCS/n) == s, n
    assert not OUT.exists() and not NPZ.exists(), (OUT, NPZ)
    months, R, efinfo = regional_monthly()
    NPZ.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(NPZ, months=np.array(months), regional=R, names13=np.array(sl.NAMES13), components=np.array(['total']+CLASSES))
    trop = R[:, :, rl.TROP].sum(axis=2)                                 # (n_months, 7)
    key = {mm: i for i, mm in enumerate(months)}
    old = json.loads((io.ROOT/'analysis/repay_fire.json').read_text())
    io.USED[str(io.ROOT/'analysis/repay_fire.json')] = io.sha(io.ROOT/'analysis/repay_fire.json')
    prod = json.loads((io.ROOT/'analysis/repay_products.json').read_text())
    io.USED[str(io.ROOT/'analysis/repay_products.json')] = io.sha(io.ROOT/'analysis/repay_products.json')
    neutral = old['neutral_years']
    clim = {m: np.mean([trop[key[(y, m)]] for y in neutral], axis=0) for m in range(1, 13)}
    res = {'label': 'post hoc, not pre-specified (addendum B6 part 1, B6a); GFED4.1s, 2017-2025 beta', 'docs_sha256': DOCS,
           'design_sha256': rl.DESIGN_SHA, 'script_sha256': io.sha(Path(__file__).resolve()), 'lib_sha256': io.sha(Path(rl.__file__).resolve()),
           'neutral_years': neutral, 'groups': GROUPS, 'npz_sha256': io.sha(NPZ), 'beta_class_method': efinfo, 'events': {}}
    for y0 in EV:
        win = [(y0, m) for m in range(7, 13)]+[(y0+1, m) for m in range(1, 13)]
        an = sum(trop[key[k]]-clim[k[1]] for k in win)                  # total, then the 6 classes
        cls = dict(zip(CLASSES, map(float, an[1:])))
        g = {n: float(sum(cls[c] for c in cs)) for n, cs in GROUPS.items()}
        if str(y0) in old['events'] and 'L_median' in old['events'][str(y0)]:
            Lm, src = old['events'][str(y0)]['L_median'], 'repay_fire.json L_median'
            gfed51 = {'slow': old['events'][str(y0)]['fire_anomaly_PgC']['slow'], 'fast': old['events'][str(y0)]['fire_anomaly_PgC']['fast'],
                      'total': old['events'][str(y0)]['total_PgC']}
        else:
            Ls = [prod['products'][k]['events'][str(y0)]['tropical_land']['L'] for k in ('CAMS_surface', 'Jena_r57_v2025')]
            Lm, src = float(np.median(Ls)), 'median of CAMS and Jena tropical L (repay_products.json)'
            gfed51 = {'total': old['events'][str(y0)]['total_PgC']}
        res['events'][str(y0)] = {'fire_anomaly_PgC': g, 'total_PgC': float(an[0]), 'classes_PgC': cls, 'sum_classes_minus_total': float(an[1:].sum()-an[0]),
                                  'L_median': Lm, 'L_source': src, 'share_of_L': {n: v/Lm for n, v in g.items()}, 'gfed51': gfed51}
    res['inputs_sha256'] = io.USED
    OUT.write_text(json.dumps(res, indent=1))
    OUT.chmod(0o444)
    NPZ.chmod(0o444)
    for y0, e in res['events'].items():
        print(y0, {k: round(v, 3) for k, v in e['fire_anomaly_PgC'].items()}, 'total %.3f' % e['total_PgC'],
              {k: round(v, 3) for k, v in e['share_of_L'].items()}, 'GFED5.1', {k: round(v, 3) for k, v in e['gfed51'].items()})
    print('OUTPUT sha256', io.sha(OUT), 'NPZ', io.sha(NPZ))


if __name__ == '__main__':
    main()
