#!/usr/bin/env python3
"""R1 regional, CarbonTracker CT2026 TransCom-23 monthly region fluxes (RESEARCH_DESIGN_20261105.md 3.2; ADDENDUM_1 C), read-only.

Per region: optimized biosphere (bio_flux_opt), imposed fire (fire_flux_imp), land net = bio + fire, ocean (ocn_flux_opt), in PgC per
month (mol s-1 x seconds_in_month x 12.011e-15). Anomaly = flux - 2001-2024 mean of the same calendar month, minus a linear trend
fitted on ENSO-neutral months (|ONI| < 0.5) of 2001-2024. Event windows: Jul y0 - Jun y0+1 and Jan-Dec y0+1, y0 = 2009, 2015, 2023,
summed (PgC; positive = more CO2 to the atmosphere). Also the tropical-land total (SA tropical, N Africa, S Africa, Trop Asia).
Output analysis/r1_regional_ct2026.json. Usage: python3 -B r1_regional_ct.py
"""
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


def read_text(f, name, shape):
    """char variable (n, len) -> list of stripped strings (ncreader reads numbers only)."""
    import ctypes as ct
    vid = ct.c_int()
    f._ok(ncreader._lib.nc_inq_varid(f.id, name.encode(), ct.byref(vid)))
    buf = ct.create_string_buffer(shape[0]*shape[1])
    f._ok(ncreader._lib.nc_get_var_text(f.id, vid, buf))
    raw = buf.raw
    return [raw[i*shape[1]:(i+1)*shape[1]].split(b'\x00')[0].decode().strip() for i in range(shape[0])]

OUT = io.ROOT/'analysis/r1_regional_ct2026.json'
EVENTS = [2009, 2015, 2023]
TROPICAL = ('South American Tropical', 'Northern Africa', 'Southern Africa', 'Tropical Asia')


def main():
    io.check_docs()
    assert not OUT.exists(), OUT
    p = io.path('carbontracker', 'CT2026.regionfluxes_monthly_tc23.nc')
    with NC(p) as f:
        names = read_text(f, 'region_name', f.shape('region_name'))
        t = np.asarray(f.read('time'), float)
        sec = np.asarray(f.read('seconds_in_month'), float)
        flx = {k: np.asarray(f.read(k+'_tc23'), float) for k in ('bio_flux_opt', 'fire_flux_imp', 'ocn_flux_opt', 'ff_flux_imp')}
    dates = [dt.datetime(1970, 1, 1)+dt.timedelta(seconds=s) for s in t]
    ym = [(d.year, d.month) for d in dates]
    conv = sec[:, None]*12.011e-15
    pg = {k: v*conv for k, v in flx.items()}
    pg['land_net'] = pg['bio_flux_opt']+pg['fire_flux_imp']
    oni = io.oni()
    base = np.array([2001 <= y <= 2024 for y, m in ym])
    neutral = np.array([base[i] and abs(oni.get(ym[i], 9.)) < 0.5 for i in range(len(ym))])
    tt = np.arange(len(ym), dtype=float)
    res = {'design_sha256': io.DESIGN_SHA, 'addendum1_sha256': io.ADD1_SHA, 'script_sha256': io.sha(Path(__file__).resolve()),
           'regions': names, 'first_month': '%d-%02d' % ym[0], 'last_month': '%d-%02d' % ym[-1], 'n_neutral_months': int(neutral.sum()),
           'events': {}}
    anom = {}
    for k, v in pg.items():
        clim = np.array([v[[i for i in range(len(ym)) if base[i] and ym[i][1] == m]].mean(axis=0) for m in range(1, 13)])
        a = v-clim[[m-1 for y, m in ym]]
        tr = np.array([np.polyval(np.polyfit(tt[neutral], a[neutral, r], 1), tt) for r in range(a.shape[1])]).T
        anom[k] = a-tr
    trop = [names.index(n) for n in TROPICAL]
    for y0 in EVENTS:
        win = {'event_Jul_y0_Jun_y1': [i for i, (y, m) in enumerate(ym) if (y == y0 and m >= 7) or (y == y0+1 and m <= 6)],
               'lag_Jan_Dec_y1': [i for i, (y, m) in enumerate(ym) if y == y0+1]}
        ev = {}
        for wn, idx in win.items():
            ev[wn] = {k: {names[r]: float(anom[k][idx, r].sum()) for r in range(len(names))} for k in ('land_net', 'bio_flux_opt', 'fire_flux_imp', 'ocn_flux_opt')}
            ev[wn]['tropical_land_net'] = float(anom['land_net'][idx][:, trop].sum())
            ev[wn]['tropical_fire'] = float(anom['fire_flux_imp'][idx][:, trop].sum())
            ev[wn]['global_land_net'] = float(anom['land_net'][idx][:, :11].sum())
            ev[wn]['global_ocean'] = float(anom['ocn_flux_opt'][idx].sum())
            ev[wn]['n_months'] = len(idx)
        res['events'][str(y0)] = ev
    res['inputs_sha256'] = io.USED
    OUT.write_text(json.dumps(res, indent=1))
    for y0 in EVENTS:
        e = res['events'][str(y0)]['event_Jul_y0_Jun_y1']
        top = sorted(e['land_net'].items(), key=lambda kv: -abs(kv[1]))[:5]
        print(y0, 'global land %.2f, tropical land %.2f (fire %.2f), ocean %.2f;' % (e['global_land_net'], e['tropical_land_net'], e['tropical_fire'], e['global_ocean']),
              [(n, round(v, 2)) for n, v in top])


if __name__ == '__main__':
    main()
