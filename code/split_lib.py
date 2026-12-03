#!/usr/bin/env python3
"""Readers shared by r1_process_split.py and r1_ocean_sources.py (ADDENDUM_8): TransCom weights with the Tropical-Asia split, GFED5.1 /
NRT fire per region, CarbonTracker flux1x1 products, GFED5.1 regional table check. Read-only; no output of its own."""
import datetime as dt
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import enso_io as io  # noqa: E402
import r1_regional_products as rp  # noqa: E402
from ncreader import NC  # noqa: E402  (path set by r1_regional_products)

R_EARTH = 6371.0e3
NAMES13 = rp.REGIONS+['TA_EQAS_part', 'TA_rest']
GFED_CODES = {'CEAM': 3, 'NHSA': 4, 'SHSA': 5, 'NHAF': 8, 'SHAF': 9, 'SEAS': 12, 'EQAS': 13}


def cell_area(lat_e, lon_e):
    return R_EARTH**2*np.outer(np.diff(np.sin(np.radians(lat_e))), np.radians(np.diff(lon_e)))


def gfed_grid():
    with NC(io.path('gfed5.1_ecosystem', 'GFED5.1_ecosystem_2015.nc')) as f:
        reg = f.read('basis_regions')
        lat, lon = f.read('lat'), f.read('lon')
    assert lat[0] < lat[-1] and lon[0] < lon[-1]
    return np.nan_to_num(reg), np.arange(-90., 90.01, 0.25), np.arange(-180., 180.01, 0.25), lat, lon


def eqas_share():
    """Per 4x5 cell: EQAS land area / land area (GFED basis regions), and the EQAS land area itself (m2)."""
    reg, le, oe, _, _ = gfed_grid()
    A = cell_area(le, oe)
    LY = rp.overlap(np.sin(np.radians(le)), np.sin(np.radians(rp.LAT45)))
    LX = rp.overlap(oe, rp.LON45, 360.)
    to45 = lambda x: LY.T @ x @ LX  # noqa: E731
    eq, land = to45((reg == 13)*A), to45((reg > 0)*A)
    return np.where(land > 0, eq/np.where(land > 0, land, 1.), 0.), eq, land


class Remap13(rp.Remap):
    """11 TransCom land regions plus Tropical Asia split into its EQAS part and the rest (ADDENDUM_8 C)."""
    share = None

    def __init__(self, lat_edges, lon_edges):
        super().__init__(lat_edges, lon_edges)
        if Remap13.share is None:
            Remap13.share = eqas_share()[0]
        ta = self.W[8]
        part = np.minimum(ta, Remap13.share)
        self.W = np.concatenate([self.W, part[None], (ta-part)[None]], axis=0)


def eqas_captured():
    """Share of the GFED EQAS land area that falls in the TransCom Tropical-Asia EQAS part."""
    share, eq, land = eqas_share()
    with NC(rp.WEIGHTS) as f:
        ta = np.asarray(f.read('R09'), float)[0]
    return float((np.minimum(ta, share)*land).sum()/eq.sum())


def gfed_fire():
    """Monthly GFED fire carbon per region (PgC/month): GFED5.1 monthly 1997-2022 (1 deg to 2000, 0.25 deg after) + NRT 0.25-deg monthly 2023-2025."""
    months, rows, rm = [], [], {}
    for y in range(1997, 2023):                     # 1-deg files before 2001, 0.25-deg files from 2001
        with NC(io.path('gfed5.1_monthly', 'GFED5.1_monthly_%d.nc' % y)) as f:
            lat, lon = f.read('lat'), f.read('lon')
            assert lat[0] < 0 and lon[0] < 0
            c = np.nan_to_num(f.read('C'))*1e-15
        d = 180./len(lat)
        if d not in rm:
            rm[d] = Remap13(np.arange(-90., 90.+d/2, d), np.arange(-180., 180.+d/2, d))
        reg, _, _ = rm[d].regions(c)
        rows += list(reg)
        months += [(y, m) for m in range(1, 13)]
    reg0, le, oe, lat0, _ = gfed_grid()
    r4 = Remap13(le, oe)
    nrt = {}
    for y in (2023, 2024, 2025):
        for m in range(1, 13):
            with NC(io.path('gfed5.1nrt_monthly_eco_cmb', 'GFED5NRTeco_CMB_%d-%02d.nc' % (y, m))) as f:
                assert np.allclose(f.read('lat'), lat0)
                e = np.nan_to_num(f.read('EM'))[0].sum(axis=0)*1e-15
            rows.append(r4.regions(e)[0])
            months.append((y, m))
            for k, code in GFED_CODES.items():
                nrt[(y, k)] = nrt.get((y, k), 0.)+float(e[reg0 == code].sum())*1e3       # TgC
    return months, np.array(rows), nrt


def ct_flux1x1(fname):
    """CarbonTracker flux1x1 monthly fields as PgC per 1x1 cell and month: land (bio_flux_opt + fire_flux_imp), fire, ocean."""
    with NC(io.path('carbontracker', fname)) as f:
        lat, lon = f.read('latitude'), f.read('longitude')
        cal = f.read('calendar_components')
        raw = {k: np.nan_to_num(f.read(v)) for k, v in (('bio', 'bio_flux_opt'), ('fire', 'fire_flux_imp'), ('ocean', 'ocn_flux_opt'))}
    months = [(int(c[0]), int(c[1])) for c in cal]
    assert len(set(months)) == len(months)
    secs = np.array([(dt.date(y+(m == 12), m % 12+1, 1)-dt.date(y, m, 1)).days*86400. for y, m in months])
    out = {}
    for k, v in raw.items():
        lat_, lon_, vv = rp.oriented(lat, lon, v)
        out[k] = vv
    le, oe = np.clip(rp.edges_from_centers(lat_), -90, 90), rp.edges_from_centers(lon_)
    conv = cell_area(le, oe)[None]*secs[:, None, None]*12.011e-15        # mol m-2 s-1 -> PgC per cell and month
    return months, le, oe, {'land': (out['bio']+out['fire'])*conv, 'fire': out['fire']*conv, 'ocean': out['ocean']*conv}
